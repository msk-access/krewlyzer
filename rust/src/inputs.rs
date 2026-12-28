//! Opening a BAM or a reference FASTA, so that a file htslib cannot read is an error naming the
//! file and the reason. Every BAM and FASTA open in this crate goes through here, and no other
//! module uses rust-htslib's `faidx`, which a test below asserts.
//!
//! rust-htslib 0.51 has three holes here, and its 1.0 still has all three:
//!
//! - `faidx::Reader::from_path` never checks htslib's `fai_load` for NULL. A FASTA htslib cannot
//!   index -- a zero-byte one, say -- comes back `Ok` around a null handle, and the first call on
//!   it dereferences that. Extract, motif and run-all segfaulted on a zero-byte reference.
//! - `faidx::Reader::fetch_seq` never checks `faidx_fetch_seq64` for NULL either, and htslib
//!   returns NULL for a name the index lacks and for a read that fails: a FASTA cut short beside
//!   the index made when it was whole crashed at the first fetch past the cut. [`Reference`]
//!   replaces that reader, and its fetch returns the NULL as an error.
//! - `bam::IndexedReader::from_path` never checks `sam_hdr_read` for NULL. A BAM whose header is
//!   cut short or damaged but whose index is intact opens `Ok` with a null header, and reading its
//!   contigs panics.
//!
//! And htslib itself only warns when a BAM has no end-of-file marker. A BAM cut short by an
//! interrupted copy was read up to the cut and featurised as if it were whole: extract, motif,
//! run-all, mfsd and region-mds exited 0. Here it is refused. A BAM that is whole but has a block
//! htslib cannot decode passes here; the reads in that block fail as they are read
//! ([`undecodable_read`]).

use std::ffi::{c_void, CStr, CString};
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};
use std::ptr::NonNull;

use pyo3::exceptions::PyIOError;
use pyo3::prelude::*;
use rust_htslib::bam::{self, Read};
use rust_htslib::errors::Error as HtsError;
use rust_htslib::htslib;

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
            "BAM {shown} has no index htslib can read: the .bai or .csi beside it is missing, \
             empty or corrupt; index it again (samtools index)"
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

/// The error for a read htslib cannot decode, part-way through a BAM that opened whole: a block
/// there is damaged, and reading on would featurise part of the sample as all of it.
pub fn undecodable_read(path: &Path, chrom: &str, start: u64, end: u64, e: HtsError) -> String {
    format!(
        "BAM {}: a read in {chrom}:{start}-{end} cannot be decoded ({e}); the file is damaged \
         there, so its reads cannot all be counted",
        path.display()
    )
}

/// A reference FASTA open through htslib's faidx: rust-htslib's `faidx::Reader`, with every NULL
/// htslib can return checked (see the module notes).
pub struct Reference {
    inner: NonNull<htslib::faidx_t>,
    path: PathBuf,
}

impl Drop for Reference {
    fn drop(&mut self) {
        // SAFETY: `inner` came from `fai_load` and is destroyed only here.
        unsafe { htslib::fai_destroy(self.inner.as_ptr()) }
    }
}

impl Reference {
    /// How many sequences the index lists.
    pub fn n_seqs(&self) -> u64 {
        // SAFETY: `inner` is a live handle.
        unsafe { htslib::faidx_nseq(self.inner.as_ptr()) }.max(0) as u64
    }

    /// The name of the index's `i`th sequence.
    pub fn seq_name(&self, i: i32) -> Result<String, String> {
        let shown = self.path.display();
        // `faidx_iseq` does not check its bound.
        if i < 0 || i as u64 >= self.n_seqs() {
            return Err(format!("reference FASTA {shown} has no sequence number {i}"));
        }
        // SAFETY: `i` is in range, and htslib keeps the name for the life of the handle.
        let name = unsafe { htslib::faidx_iseq(self.inner.as_ptr(), i) };
        if name.is_null() {
            return Err(format!("reference FASTA {shown} has no name for sequence {i}"));
        }
        unsafe { CStr::from_ptr(name) }
            .to_str()
            .map(str::to_owned)
            .map_err(|_| format!("reference FASTA {shown}: the name of sequence {i} is not UTF-8"))
    }

    /// The length the index gives `name`; 0 for a name it lacks.
    pub fn fetch_seq_len<N: AsRef<str>>(&self, name: N) -> u64 {
        let Ok(c_name) = CString::new(name.as_ref()) else { return 0 };
        // SAFETY: `inner` is a live handle and `c_name` outlives the call.
        unsafe { htslib::faidx_seq_len64(self.inner.as_ptr(), c_name.as_ptr()) }.max(0) as u64
    }

    /// Bases `begin..=end` (0-based, both ends included, as htslib counts them) of `name`, in upper
    /// case: a soft-masked reference has its repeats in lower case, and a motif is counted as ACGT.
    /// htslib clips the range to the sequence; a name the index lacks, or a read that fails, is
    /// an error naming the file.
    pub fn fetch_seq<N: AsRef<str>>(&self, name: N, begin: usize, end: usize) -> Result<Vec<u8>, String> {
        let (name, shown) = (name.as_ref(), self.path.display());
        let c_name = CString::new(name)
            .map_err(|_| format!("reference FASTA {shown}: {name:?} holds a NUL byte"))?;
        let (Ok(b), Ok(e)) = (htslib::hts_pos_t::try_from(begin), htslib::hts_pos_t::try_from(end))
        else {
            return Err(format!("reference FASTA {shown}: {name}:{begin}-{end} is out of range"));
        };
        let mut len: htslib::hts_pos_t = 0;
        // SAFETY: `inner` is a live handle and `c_name` outlives the call.
        let seq = unsafe {
            htslib::faidx_fetch_seq64(self.inner.as_ptr(), c_name.as_ptr(), b, e, &mut len)
        };
        if seq.is_null() {
            return Err(if len == -2 {
                format!("reference FASTA {shown} has no sequence named {name}")
            } else {
                format!(
                    "reference FASTA {shown}: {name}:{begin}-{end} cannot be read; the file is \
                     shorter than its index says (cut short, or the .fai is another file's) or \
                     cannot be read"
                )
            });
        }
        // SAFETY: htslib returned `len` bases it allocated, which are ours to free once copied.
        let bases = unsafe { std::slice::from_raw_parts(seq as *const u8, len.max(0) as usize) }.to_ascii_uppercase();
        unsafe { htslib::hts_free(seq as *mut c_void) };
        Ok(bases)
    }
}

/// Open a reference FASTA through its `.fai` (htslib writes one if there is none), refusing one
/// htslib cannot index, and one cut short beside the index made when it was whole.
pub fn open_reference(path: &Path) -> Result<Reference, String> {
    require_nonempty_file(path, "reference FASTA")?;
    let shown = path.display();
    let c_path = CString::new(path.as_os_str().as_bytes())
        .map_err(|_| format!("reference FASTA {shown}: the path holds a NUL byte"))?;
    // SAFETY: `c_path` outlives the call; a non-null result is owned by the `Reference`.
    let inner = NonNull::new(unsafe { htslib::fai_load(c_path.as_ptr()) }).ok_or_else(|| {
        format!(
            "reference FASTA {shown} cannot be indexed by htslib: it is not a FASTA (plain or \
             bgzip), or its .fai cannot be read or written"
        )
    })?;
    let reference = Reference { inner, path: path.to_path_buf() };
    // An index lists its sequences in file order (samtools and htslib write it so), so the last
    // base of the last one is the end of the file: if it cannot be read, the file is cut short.
    if let Some(last) = reference.n_seqs().checked_sub(1) {
        let name = reference.seq_name(last as i32)?;
        let len = reference.fetch_seq_len(&name);
        if len > 0 && reference.fetch_seq(&name, len as usize - 1, len as usize - 1).is_err() {
            return Err(format!(
                "reference FASTA {shown} is cut short: its index says {name} runs to {len} \
                 bases, and the file ends before that (an interrupted copy leaves a FASTA like \
                 this, as does a .fai built for another file)"
            ));
        }
    }
    Ok(reference)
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

    /// Where each BGZF block of `path` starts, its end-of-file block included.
    fn bgzf_blocks(path: &Path) -> Vec<usize> {
        let data = fs::read(path).unwrap();
        let mut starts = Vec::new();
        let mut at = 0;
        while at < data.len() {
            assert_eq!(&data[at..at + 4], b"\x1f\x8b\x08\x04", "no BGZF block at {at}");
            starts.push(at);
            at += u16::from_le_bytes([data[at + 16], data[at + 17]]) as usize + 1;
        }
        starts
    }

    /// A whole copy of `src` whose BGZF block at `start` htslib cannot read (its magic zeroed),
    /// with `src`'s intact index beside it.
    fn damage(src: &Path, dst: &Path, start: usize) {
        let mut data = fs::read(src).unwrap();
        data[start..start + 4].fill(0);
        fs::write(dst, data).unwrap();
        fs::copy(format!("{}.bai", src.display()), format!("{}.bai", dst.display())).unwrap();
    }

    /// A FASTA of `n` sequences (`chr1`, `chr2`, ...) of `len` bases each, in 60-base lines.
    fn write_fasta(path: &Path, n: usize, len: usize) {
        let mut text = String::new();
        for s in 0..n {
            text.push_str(&format!(">chr{}\n", s + 1));
            let bases: Vec<u8> = (0..len).map(|i| b"ACGT"[(i * 7 + s) % 4]).collect();
            for line in bases.chunks(60) {
                text.push_str(std::str::from_utf8(line).unwrap());
                text.push('\n');
            }
        }
        fs::write(path, text).unwrap();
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
        assert!(
            e.contains("cut_in_header.bam") && e.contains("has a header htslib cannot read"),
            "{e}"
        );
    }

    /// Whole, end-of-file marker and all, so only the header check can refuse it.
    #[test]
    fn a_bam_whose_header_cannot_be_decoded_is_refused_not_a_panic() {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("intact.bam");
        write_bam(&bam, 2000); // the header fills the first few blocks
        let damaged = dir.path().join("bad_header_block.bam");
        damage(&bam, &damaged, bgzf_blocks(&bam)[1]);
        let raw = bam::IndexedReader::from_path(&damaged).unwrap();
        assert!(raw.header().inner_ptr().is_null());
        assert_eq!(unsafe { htslib::hts_check_EOF(raw.htsfile()) }, 1, "the marker is there");
        let e = refusal(&damaged);
        assert!(
            e.contains("bad_header_block.bam") && e.contains("has a header htslib cannot read"),
            "{e}"
        );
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
        assert_eq!(reader.fetch_seq("chr1", 0, 3).unwrap(), b"ACGT");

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

    /// Cut short beside the index made when it was whole: it opens, and fails only at the cut.
    #[test]
    fn a_reference_cut_short_beside_its_index_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        write_fasta(&fasta, 2, 100_000);
        drop(open_reference(&fasta).unwrap()); // writes ref.fa.fai
        let whole = fs::read(&fasta).unwrap();
        fs::write(&fasta, &whole[..whole.len() / 2]).unwrap();
        let e = open_reference(&fasta).err().unwrap();
        assert!(e.contains("ref.fa") && e.contains("is cut short"), "{e}");
    }

    /// htslib answers NULL for a name the index lacks and for a read that fails; rust-htslib's
    /// `fetch_seq` wrapped that NULL as a `Vec`.
    #[test]
    fn a_fetch_htslib_cannot_answer_is_an_error_not_a_null_vec() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("ref.fa");
        write_fasta(&fasta, 2, 100_000);
        let reference = open_reference(&fasta).unwrap();
        assert_eq!(reference.fetch_seq("chr2", 99_990, 99_999).unwrap().len(), 10);
        assert!(reference.fetch_seq("chrZ", 0, 9).is_err());
        // Cut short after it was opened: the read past the cut fails.
        let whole = fs::read(&fasta).unwrap();
        fs::write(&fasta, &whole[..10_000]).unwrap();
        assert!(reference.fetch_seq("chr2", 50_000, 50_009).is_err());
    }

    /// One way to open each: a BAM reader built elsewhere, or rust-htslib's faidx used at all,
    /// would bring the holes back.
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
                    && (code.contains("IndexedReader::from_")
                        || code.contains("bam::Reader")
                        || code.contains("faidx::")
                        || code.contains("rust_htslib::faidx"))
                {
                    raw.push(format!("{}:{}", path.file_name().unwrap().to_string_lossy(), n + 1));
                }
            }
        }
        assert!(raw.is_empty(), "open through inputs.rs instead: {raw:?}");
    }
}
