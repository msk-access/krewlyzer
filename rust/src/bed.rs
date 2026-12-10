//! BED file parsing and fragment counting
//!
//! Handles both standard gzip and BGZF-compressed BED files for fragment analysis.
//! Uses noodles::bgzf for BGZF files (optimal for tabix-indexed files) with
//! flate2::MultiGzDecoder as fallback for standard gzip.

use std::path::Path;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use anyhow::{Context, Result};

/// Check if a file appears to be BGZF format by examining the header.
/// 
/// BGZF files have the gzip magic bytes (0x1f 0x8b) followed by specific
/// flags indicating extra fields, and a "BC" subfield identifier.
fn is_bgzf_file(path: &Path) -> bool {
    if let Ok(mut file) = File::open(path) {
        let mut header = [0u8; 18];
        if file.read_exact(&mut header).is_ok() {
            // Check gzip magic (0x1f 0x8b)
            if header[0] != 0x1f || header[1] != 0x8b {
                return false;
            }
            // Check FEXTRA flag (bit 2 of FLG byte at position 3)
            if header[3] & 0x04 == 0 {
                return false;
            }
            // Check for BC subfield at position 12-13
            if header[12] == b'B' && header[13] == b'C' {
                return true;
            }
        }
    }
    false
}

/// Open a file and return a buffered reader, handling compression transparently.
/// 
/// For .gz files:
/// - First checks if the file is BGZF format (via magic bytes)
/// - Uses noodles::bgzf::io::Reader for BGZF files (optimal for tabix-indexed)
/// - Falls back to flate2::MultiGzDecoder for standard gzip files
/// 
/// This is critical for tabix-indexed BED.gz files which use BGZF compression.
pub fn get_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let is_gz = path.extension()
        .map(|ext| ext == "gz")
        .unwrap_or(false);
        
    if is_gz {
        if is_bgzf_file(path) {
            // Use noodles::bgzf for proper BGZF reading (supports seeking, multi-block)
            let file = File::open(path)
                .with_context(|| format!("Failed to open BGZF file: {:?}", path))?;
            let bgzf_reader = noodles::bgzf::io::Reader::new(file);
            Ok(Box::new(BufReader::new(bgzf_reader)))
        } else {
            // Fallback to MultiGzDecoder for standard gzip files
            let file = File::open(path)
                .with_context(|| format!("Failed to open gzip file: {:?}", path))?;
            use flate2::read::MultiGzDecoder;
            Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
        }
    } else {
        let file = File::open(path)
            .with_context(|| format!("Failed to open file: {:?}", path))?;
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

/// Unified Fragment definition for the engine
#[derive(Debug, Clone, Copy)]
pub struct Fragment {
    pub chrom_id: u32,
    pub start: u64,
    pub end: u64,
    pub length: u64,
    pub gc: f64,
    /// GC correction weight (default 1.0)
    pub weight: f64,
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
//   - fsd.rs: calculate_fsd() - fragment size distributions

/// BED files for the region readers' tests: a valid one in each encoding [`get_reader`] accepts,
/// and damaged ones a reader must refuse rather than read as a shorter region set.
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

    /// The same regions as plain text, gzip and BGZF: each must load in full.
    pub fn valid(dir: &Path) -> Vec<PathBuf> {
        let text = lines(N_REGIONS);
        vec![
            write(dir, "regions.bed", text.as_bytes()),
            write(dir, "regions.gzip.bed.gz", &gzip(&text)),
            write(dir, "regions.bgzf.bed.gz", &bgzf(&text)),
        ]
    }

    /// Files a reader cannot read to the end, each with a distinct name so an error that names
    /// the file can be checked. Every one but the missing and the zero-byte file holds the first
    /// regions intact, which is what a reader that stops at the first error returns.
    pub fn damaged(dir: &Path) -> Vec<PathBuf> {
        let text = lines(N_REGIONS);
        let gz = gzip(&text);
        let bgz = bgzf(&text);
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
            write(dir, "plain-not-utf8.bed", &not_utf8),
        ]
    }

    /// The file name, for checking that an error names the file it could not read.
    pub fn name(path: &Path) -> &str {
        path.file_name().unwrap().to_str().unwrap()
    }
}
