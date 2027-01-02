//! BED file parsing and fragment counting
//!
//! Handles both standard gzip and BGZF-compressed BED files for fragment analysis.
//! Uses noodles::bgzf for BGZF files (optimal for tabix-indexed files) with
//! flate2::MultiGzDecoder as fallback for standard gzip.

use std::path::Path;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use anyhow::{bail, Result};

/// The 28 bytes every whole BGZF file ends with: an empty block, which bgzip, htslib and noodles
/// write when they close it. A file cut between two blocks decompresses without an error, so this
/// marker is the only sign that the rest is missing.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
    0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// A file as an error names it: its name, without the folders, which are named for the sample.
pub(crate) fn shown(path: &Path) -> String {
    path.file_name().unwrap_or(path.as_os_str()).to_string_lossy().into_owned()
}

/// Open a file, or say which one could not be and why. The reason goes in the message: callers show
/// an error with `{}`, which drops a context's cause.
pub(crate) fn open(path: &Path) -> Result<File> {
    File::open(path).map_err(|e| anyhow::anyhow!("{} cannot be opened ({:?})", shown(path), e.kind()))
}

pub(crate) fn unreadable(path: &Path, e: std::io::Error) -> anyhow::Error {
    anyhow::anyhow!("{} cannot be read ({:?})", shown(path), e.kind())
}

/// Refuse a BGZF file without its end-of-file marker, leaving `file` at its start.
fn require_bgzf_eof(file: &mut (impl Read + Seek), path: &Path) -> Result<()> {
    let mut tail = [0u8; BGZF_EOF.len()];
    let unreadable = |e: std::io::Error| {
        anyhow::anyhow!("{}: its end cannot be read to check that it is whole ({:?})", shown(path), e.kind())
    };
    if file.seek(SeekFrom::End(0)).map_err(unreadable)? >= tail.len() as u64 {
        file.seek(SeekFrom::End(-(tail.len() as i64))).map_err(unreadable)?;
        file.read_exact(&mut tail).map_err(unreadable)?;
        file.seek(SeekFrom::Start(0)).map_err(unreadable)?;
    }
    if tail != BGZF_EOF {
        bail!(
            "{} is cut short: it has no BGZF end-of-file marker, so its lines may not all be \
             there (an interrupted copy or write leaves a file like this)",
            shown(path)
        );
    }
    Ok(())
}

/// Whether `head`, a file's first 18 bytes, starts a BGZF file: gzip with the extra field
/// (FEXTRA) holding the `BC` subfield.
fn is_bgzf(head: &[u8]) -> bool {
    head.len() >= 18 && head.starts_with(&[0x1f, 0x8b]) && head[3] & 0x04 != 0 && &head[12..14] == b"BC"
}

/// Open a text file, compressed or not, for reading lines: the one opener for every BED,
/// fragment file, GC table and variant file the Rust core reads.
///
/// Compression is read from the content, never the name: Nextflow stages an input under the name
/// a samplesheet gives it. BGZF is read with noodles, other gzip with flate2's `MultiGzDecoder`,
/// which reads every member (bgzip writes many), not just the first; anything else is plain text.
///
/// A file named `.gz` must be gzip: one of 0 bytes, or an unfetched Git LFS pointer in place of
/// a bundled `.bed.gz`, would read as a file of no lines. A compressed file must be whole: a BGZF
/// file without its end-of-file marker is an error naming it. Damage further in (a block that
/// cannot be decoded, a gzip stream cut short, a line that is not UTF-8) is an error from the
/// reader when it is reached; every caller must pass that error on, never take it for the end of
/// the file.
///
/// The file must be seekable, to read its head and, for BGZF, its end-of-file marker: a pipe or
/// FIFO is an error, though nothing in krewlyzer or its pipeline passes one.
pub fn get_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    reader_over(open(path)?, path)
}

/// [`get_reader`] over the content of the file `path`, for a caller that holds it already.
pub(crate) fn reader_over<'a>(mut file: impl Read + Seek + 'a, path: &Path) -> Result<Box<dyn BufRead + 'a>> {
    let mut head = Vec::with_capacity(18);
    (&mut file).take(18).read_to_end(&mut head).map_err(|e| unreadable(path, e))?;
    file.seek(SeekFrom::Start(0)).map_err(|e| unreadable(path, e))?;
    if is_bgzf(&head) {
        require_bgzf_eof(&mut file, path)?;
        Ok(Box::new(BufReader::new(noodles::bgzf::io::Reader::new(file))))
    } else if head.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file))))
    } else if path.extension().is_some_and(|ext| ext == "gz") {
        if head.is_empty() {
            bail!("{} is empty (0 bytes): it is not gzip, so it holds no lines", shown(path));
        }
        bail!(
            "{} is not gzip although its name ends in .gz: an unfetched Git LFS pointer \
             (git lfs pull), or a damaged or misnamed file",
            shown(path)
        );
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

/// Count fragments in a region by size category
#[derive(Debug, Default, Clone)]
pub struct FragmentCounts {
    pub short: u32,        // 65-150bp
    pub intermediate: u32, // 151-260bp
    pub long: u32,         // 261-400bp
    pub total: u32,        // 65-400bp
}

impl FragmentCounts {
    pub fn new() -> Self {
        Self::default()
    }
    
    pub fn add_fragment(&mut self, length: u32) {
        if (65..=400).contains(&length) {
            self.total += 1;
            
            if length <= 150 {
                self.short += 1;
            } else if length <= 260 {
                self.intermediate += 1;
            } else {
                self.long += 1;
            }
        }
    }
}

/// Region definition (from BIN file)
#[derive(Debug, Clone)]
pub struct Region {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

impl Region {
    pub fn new(chrom: String, start: u64, end: u64) -> Self {
        Self { chrom, start, end }
    }
}

/// What the fragment BED says where a fragment has no GC fraction, and where it has no GC count.
pub const NO_GC: &str = "NA";
pub const NO_GC_COUNT: &str = ".";

/// Unified Fragment definition for the engine
#[derive(Debug, Clone, Copy)]
pub struct Fragment {
    pub chrom_id: u32,
    pub start: u64,
    pub end: u64,
    pub length: u64,
    /// GC fraction of all its bases; `None` where the reference knows none of them.
    pub gc: Option<f64>,
    /// G and C of the bases the GC model counts ([`crate::gc_model::gc_key`]); `None` where one of
    /// those is unknown, or the fragment is too short to have a count.
    pub gc_count: Option<u16>,
    /// Whether it shares a base with a repeat that the panel's probes also capture. Extraction decides
    /// it, by the assay's list; without one no fragment does.
    pub captured: bool,
}

/// Helper to map string chromosomes to integer IDs
#[derive(Debug, Default, Clone)]
pub struct ChromosomeMap {
    pub name_to_id: std::collections::HashMap<String, u32>,
    pub id_to_name: Vec<String>,
}

impl ChromosomeMap {
    pub fn new() -> Self {
        Self::default()
    }
    
    pub fn get_id(&mut self, chrom: &str) -> u32 {
        if let Some(&id) = self.name_to_id.get(chrom) {
            id
        } else {
            let id = self.id_to_name.len() as u32;
            self.id_to_name.push(chrom.to_string());
            self.name_to_id.insert(chrom.to_string(), id);
            id
        }
    }
    
    pub fn get_name(&self, id: u32) -> Option<&str> {
        if (id as usize) < self.id_to_name.len() {
            Some(&self.id_to_name[id as usize])
        } else {
            None
        }
    }
}

// Note: Fragment counting functions are implemented in:
//   - fsc.rs: calc_fsc() - fragment size coverage with GC correction
//   - fsr.rs: calc_fsr() - fragment size ratios

#[cfg(test)]
mod tests {
    use super::*;

    /// An error says why as well as which file: callers show it with `{}`, which drops a cause
    /// attached as context, so the reason is in the message itself.
    #[test]
    fn get_reader_says_why_it_cannot_read_a_file() {
        let dir = tempfile::tempdir().unwrap();
        let folder = dir.path().join("a-folder.bed.gz");
        std::fs::create_dir(&folder).unwrap();
        for (path, why) in [(dir.path().join("absent.bed.gz"), "NotFound"), (folder, "IsADirectory")] {
            let msg = get_reader(&path).err().expect("refused").to_string();
            assert!(msg.contains(&shown(&path)) && msg.contains(why), "message was {msg:?}");
        }
    }
}

/// BED files for the readers' tests: a valid one in each encoding [`get_reader`] accepts,
/// and damaged ones a reader must refuse rather than read as a shorter one.
#[cfg(test)]
pub(crate) mod test_beds {
    use std::io::Write;
    use std::path::{Path, PathBuf};

    /// Enough lines that a BGZF copy spans several blocks and half the compressed bytes stop
    /// mid-file.
    pub const N_REGIONS: usize = 20_000;

    /// `n` region lines, four columns, over `chr1` and `chr2`. Line `i` is
    /// `chr{1 + i % 2}  i*1000  i*1000 + 150 + i % 50  R{i}`.
    pub fn lines(n: usize) -> String {
        (0..n)
            .map(|i| format!("chr{}\t{}\t{}\tR{}\n", 1 + i % 2, i * 1000, i * 1000 + 150 + i % 50, i))
            .collect()
    }

    pub fn gzip(text: &str) -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap()
    }

    pub fn bgzf(text: &str) -> Vec<u8> {
        let mut w = noodles::bgzf::io::Writer::new(Vec::new());
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap()
    }

    pub fn write(dir: &Path, name: &str, bytes: &[u8]) -> PathBuf {
        let path = dir.join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    }

    /// `n` lines of a fragment BED at the places [`lines`] gives, half of each fragment's counted
    /// bases G or C.
    pub fn fragments(n: usize) -> String {
        (0..n)
            .map(|i| {
                let (start, length) = (i * 1000, 150 + i % 50);
                format!("chr{}\t{start}\t{}\t0.5000\t{}\t0\n", 1 + i % 2, start + length, (length - 20) / 2)
            })
            .collect()
    }

    /// `text`, the lines of a region or a fragment file, as plain text, gzip and BGZF, and as gzip under a name without `.gz`:
    /// each must load in full. Nextflow stages an input under the name a samplesheet gives it, so
    /// only the content says whether it is compressed.
    pub fn valid(dir: &Path, text: &str) -> Vec<PathBuf> {
        vec![
            write(dir, "regions.bed", text.as_bytes()),
            write(dir, "regions.gzip.bed.gz", &gzip(text)),
            write(dir, "regions.bgzf.bed.gz", &bgzf(text)),
            write(dir, "regions.gzip-under-a-plain-name.bed", &gzip(text)),
        ]
    }

    /// What a clone without `git lfs pull` holds in place of a bundled `.gz`: text, which no line
    /// of parses as a region or a row.
    pub const LFS_POINTER: &[u8] = b"version https://git-lfs.github.com/spec/v1\n\
        oid sha256:0000000000000000000000000000000000000000000000000000000000000000\n\
        size 4096\n";

    /// The first half of `text`'s lines as whole BGZF blocks, without the rest or the end-of-file
    /// marker: what a write stopped between two blocks leaves, here at the end of a line. Every
    /// line in it decompresses and parses, so only the missing marker shows that it was cut.
    pub fn bgzf_cut_between_blocks(text: &str) -> Vec<u8> {
        let half = text[..text.len() / 2].rfind('\n').unwrap() + 1;
        let whole = bgzf(&text[..half]);
        whole[..whole.len() - super::BGZF_EOF.len()].to_vec()
    }

    /// Copies of `text` a reader cannot read to the end, each with a distinct name so an error that names
    /// the file can be checked. Every one but the missing and the zero-byte file holds the first
    /// regions intact, which is what a reader that stops at the first error returns.
    pub fn damaged(dir: &Path, text: &str) -> Vec<PathBuf> {
        let gz = gzip(text);
        let bgz = bgzf(text);
        // A line that is not UTF-8 halfway down a plain BED: `lines()` cannot decode it.
        let mut not_utf8 = text.as_bytes()[..text.len() / 2].to_vec();
        not_utf8.extend_from_slice(b"chr1\t5\t9\t\xff\xfe\n");
        not_utf8.extend_from_slice(&text.as_bytes()[text.len() / 2..]);
        vec![
            dir.join("missing.bed.gz"),
            // Cut before its first byte, as a disk that filled at once leaves it: not gzip.
            write(dir, "zero-bytes.bed.gz", b""),
            write(dir, "gzip-cut-mid-stream.bed.gz", &gz[..gz.len() / 2]),
            // Only the last 4 bytes (the length in the trailer) are gone: every line
            // decompresses, but nothing checks that they all arrived.
            write(dir, "gzip-cut-in-trailer.bed.gz", &gz[..gz.len() - 4]),
            write(dir, "bgzf-cut-mid-block.bed.gz", &bgz[..bgz.len() / 2]),
            write(dir, "bgzf-cut-between-blocks.bed.gz", &bgzf_cut_between_blocks(text)),
            write(dir, "lfs-pointer.bed.gz", LFS_POINTER),
            write(dir, "plain-not-utf8.bed", &not_utf8),
        ]
    }

    /// The file name, for checking that an error names the file it could not read.
    pub fn name(path: &Path) -> &str {
        path.file_name().unwrap().to_str().unwrap()
    }
}
