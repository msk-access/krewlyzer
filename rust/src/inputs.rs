//! Opening a BAM or a reference FASTA, so that a file htslib cannot read is an error naming the
//! file and the reason. Every BAM and FASTA open in this crate goes through here, which a test
//! below asserts.
//!
//! rust-htslib 0.51 has two holes here, and its 1.0 still has both:
//!
//! - `faidx::Reader::from_path` never checks htslib's `fai_load` for NULL. A FASTA htslib cannot
//!   index -- a zero-byte one, say -- comes back `Ok` around a null handle, and the first call on
//!   it dereferences that. Extract, motif and run-all segfaulted on a zero-byte reference.
//! - `bam::IndexedReader::from_path` never checks `sam_hdr_read` for NULL. A BAM whose header is
//!   cut short but whose index is intact opens `Ok` with a null header, and reading its contigs
//!   panics.
//!
//! And htslib itself only warns when a BAM has no end-of-file marker. A BAM cut short by an
//! interrupted copy was read up to the cut and featurised as if it were whole: extract, motif,
//! run-all, mfsd and region-mds exited 0. Here it is refused.

use std::ffi::CString;
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};

use pyo3::exceptions::PyIOError;
use pyo3::prelude::*;
use rust_htslib::bam::{self, Read};
use rust_htslib::errors::Error as HtsError;
use rust_htslib::{faidx, htslib};

/// The file is there, is a file, and is not empty: the cases htslib reports least clearly.
fn require_nonempty_file(path: &Path, what: &str) -> Result<(), String> {
    let shown = path.display();
    let meta = std::fs::metadata(path).map_err(|e| format!("{what} {shown}: {e}"))?;
    if !meta.is_file() {
        return Err(format!("{what} {shown} is not a file"));
    }
    if meta.len() == 0 {
        return Err(format!("{what} {shown} is empty (0 bytes)"));
    }
    Ok(())
}

/// Open an indexed BAM, refusing one that is empty, that htslib cannot read, that has no usable
/// index, whose header cannot be read, or that has no end-of-file marker.
pub fn open_bam(path: &Path) -> Result<bam::IndexedReader, String> {
    require_nonempty_file(path, "BAM")?;
    let shown = path.display();
    let reader = bam::IndexedReader::from_path(path).map_err(|e| match e {
        HtsError::BamOpen { .. } => format!(
            "BAM {shown} cannot be read: htslib does not recognise it as BAM, SAM or CRAM \
             (it is corrupt, cut short in its first block, or another kind of file)"
        ),
        HtsError::BamInvalidIndex { .. } => format!(
            "BAM {shown} has no index htslib can read: index it (samtools index) so that a \
             .bai or .csi is beside it"
        ),
        other => format!("BAM {shown} cannot be opened: {other}"),
    })?;
    if reader.header().inner_ptr().is_null() {
        return Err(format!(
            "BAM {shown} has a header htslib cannot read: it is truncated or corrupt"
        ));
    }
    // SAFETY: `reader` owns this open handle for the length of the call.
    match unsafe { htslib::hts_check_EOF(reader.htsfile()) } {
        0 => Err(format!(
            "BAM {shown} is truncated: it has no end-of-file marker, so its reads may not all \
             be there (an interrupted copy or write leaves a BAM like this)"
        )),
        -1 => Err(format!("BAM {shown}: its end cannot be read to check that it is whole")),
        // 1: the marker is there; 2: a stream, which cannot be checked; 3: not BGZF (plain SAM).
        _ => Ok(reader),
    }
}

/// Open a reference FASTA through its `.fai` (htslib writes one if there is none), refusing one
/// htslib cannot index instead of handing back the null handle rust-htslib would.
pub fn open_reference(path: &Path) -> Result<faidx::Reader, String> {
    require_nonempty_file(path, "reference FASTA")?;
    let shown = path.display();
    let c_path = CString::new(path.as_os_str().as_bytes())
        .map_err(|_| format!("reference FASTA {shown}: the path holds a NUL byte"))?;
    // rust-htslib wraps whatever `fai_load` returns, so load once here, where NULL can be seen;
    // the load in `from_path` then reads the index this one found or wrote. (Its `Reader` hides
    // the pointer, so a file replaced between the two loads is not caught.)
    // SAFETY: `c_path` outlives the call, and a non-null result is ours to destroy.
    let probe = unsafe { htslib::fai_load(c_path.as_ptr()) };
    if probe.is_null() {
        return Err(format!(
            "reference FASTA {shown} cannot be indexed by htslib: it is not a FASTA (plain or \
             bgzip), or its .fai cannot be read or written"
        ));
    }
    unsafe { htslib::fai_destroy(probe) };
    faidx::Reader::from_path(path).map_err(|e| format!("reference FASTA {shown}: {e}"))
}

/// `_core.check_bam(path)`: the check [`open_bam`] makes, for a caller to run before it writes
/// anything. Raises `OSError` naming the file and the reason.
#[pyfunction]
pub fn check_bam(path: PathBuf) -> PyResult<()> {
    open_bam(&path).map(drop).map_err(PyIOError::new_err)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::{Header, HeaderRecord};
    use rust_htslib::bam::record::{Cigar, CigarString, Record};
    use std::fs;

    /// An indexed BAM on one 100 kb contig, with `comments` @CO lines of 200 pseudo-random
    /// letters each (they barely compress, so a few thousand put the header across many BGZF
    /// blocks).
    fn write_bam(path: &Path, comments: usize) {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1").push_tag(b"LN", 100_000);
        header.push_record(&sq);
        let mut state: u64 = 1;
        for _ in 0..comments {
            let text: Vec<u8> = (0..200)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b'A' + ((state >> 33) % 26) as u8
                })
                .collect();
            header.push_comment(&text);
        }
        {
            let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
            for i in 0..2000i64 {
                let mut record = Record::new();
                let cigar = CigarString(vec![Cigar::Match(50)]);
                record.set(format!("r{i}").as_bytes(), Some(&cigar), &[b'A'; 50], &[30; 50]);
                record.set_tid(0);
                record.set_pos(100 + i * 40);
                record.set_mapq(60);
                writer.write(&record).unwrap();
            }
        }
        bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
    }

    /// A copy of `src` holding only its first `len` bytes, with `src`'s intact index beside it.
    fn cut(src: &Path, dst: &Path, len: usize) {
        fs::write(dst, &fs::read(src).unwrap()[..len]).unwrap();
        fs::copy(format!("{}.bai", src.display()), format!("{}.bai", dst.display())).unwrap();
    }

    fn refusal(path: &Path) -> String {
        match open_bam(path) {
            Ok(_) => panic!("{} was opened", path.display()),
            Err(e) => e,
        }
    }

    #[test]
    fn an_intact_bam_opens_and_reads() {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 0);
        let mut reader = open_bam(&bam).unwrap();
        assert_eq!(reader.header().target_count(), 1);
        reader.fetch(0).unwrap();
        assert_eq!(reader.records().count(), 2000);
    }

    #[test]
    fn a_zero_byte_bam_is_refused_as_empty() {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 0);
        let empty = dir.path().join("empty.bam");
        cut(&bam, &empty, 0);
        let e = refusal(&empty);
        assert!(e.contains("empty.bam") && e.contains("is empty"), "{e}");
    }

    #[test]
    fn a_bam_cut_among_its_reads_is_refused_as_truncated() {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 0);
        let len = fs::metadata(&bam).unwrap().len() as usize;
        // Without its 28-byte end-of-file block, and cut in the middle of a block.
        for (name, at) in [("no_eof.bam", len - 28), ("half.bam", len / 2)] {
            let short = dir.path().join(name);
            cut(&bam, &short, at);
            let e = refusal(&short);
            assert!(e.contains(name) && e.contains("is truncated"), "{e}");
        }
    }

    #[test]
    fn a_bam_cut_inside_its_header_is_refused_not_a_panic() {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 2000); // 400 kB of header text, ~250 kB compressed
        assert!(open_bam(&bam).is_ok());
        let short = dir.path().join("cut_in_header.bam");
        cut(&bam, &short, 100_000);
        // rust-htslib alone opens this one `Ok`, with a null header.
        let raw = bam::IndexedReader::from_path(&short).unwrap();
        assert!(raw.header().inner_ptr().is_null());
        let e = refusal(&short);
        assert!(e.contains("cut_in_header.bam") && e.contains("header"), "{e}");
    }

    #[test]
    fn a_file_that_is_not_a_bam_or_has_no_index_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let text = dir.path().join("text.bam");
        fs::write(&text, b"not a bam\n".repeat(10)).unwrap();
        assert!(refusal(&text).contains("does not recognise it"));

        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 0);
        fs::remove_file(format!("{}.bai", bam.display())).unwrap();
        assert!(refusal(&bam).contains("has no index htslib can read"));

        assert!(refusal(&dir.path().join("absent.bam")).contains("absent.bam"));
    }

    #[test]
    fn a_reference_htslib_cannot_index_is_an_error_not_a_null_handle() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        fs::write(&fasta, ">chr1\nACGTACGTAC\nGTACGTACGT\n").unwrap();
        let reader = open_reference(&fasta).unwrap();
        assert_eq!(reader.n_seqs(), 1);
        assert_eq!(reader.fetch_seq_string("chr1", 0, 3).unwrap(), "ACGT");

        let empty = dir.path().join("empty.fa");
        fs::write(&empty, b"").unwrap();
        let e = open_reference(&empty).err().unwrap();
        assert!(e.contains("empty.fa") && e.contains("is empty"), "{e}");

        // Not empty, still not a FASTA htslib can index: the null `fai_load` itself.
        let binary = dir.path().join("binary.fa");
        fs::write(&binary, [0x1f, 0x8b, 0x08, 0x00, 0xff, 0xff]).unwrap();
        let e = open_reference(&binary).err().unwrap();
        assert!(e.contains("binary.fa") && e.contains("cannot be indexed"), "{e}");
    }

    /// One way to open each: a raw `from_path` elsewhere would bring both holes back.
    #[test]
    fn every_open_goes_through_this_module() {
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut raw = Vec::new();
        for entry in fs::read_dir(&src).unwrap() {
            let path = entry.unwrap().path();
            if path.file_name().unwrap() == "inputs.rs" || path.extension().unwrap() != "rs" {
                continue;
            }
            for (n, line) in fs::read_to_string(&path).unwrap().lines().enumerate() {
                let code = line.trim_start();
                if !code.starts_with("//")
                    && (code.contains("IndexedReader::from_path")
                        || code.contains("faidx::Reader::from_path")
                        || code.contains("bam::Reader::from_path"))
                {
                    raw.push(format!("{}:{}", path.file_name().unwrap().to_string_lossy(), n + 1));
                }
            }
        }
        assert!(raw.is_empty(), "open through inputs.rs instead: {raw:?}");
    }
}
