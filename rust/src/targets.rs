//! The one reader of a targets file: which bases a panel captures.
//!
//! Every on/off-target decision reads its intervals from here, so a fragment is on-target by the
//! same rule in every table: it shares at least one base with a target. Intervals are half-open,
//! as in the BED (`[start, end)`), and every contig is kept; names go through
//! [`contigs::norm_chrom`], so `chr1` and `1` are one contig.
//!
//! The file is refused, with its name (never its directory) and the line, when a line has fewer
//! than three fields, a coordinate that is not a non-negative integer, or an end before its start;
//! and when it holds no interval at all. Blank, `#`, `track` and `browser` lines are skipped.
//!
//! A zero-length entry (`start == end`) is counted and digested but covers no base: no fragment
//! is on-target by it. The bundled XS1 targets hold four.
//!
//! [`Targets::digest`] identifies the intervals, not the file's bytes: the same targets plain or
//! gzipped, `chr`-prefixed or not, in any order, give one digest.

use std::collections::{BTreeMap, HashMap};
use std::io::BufRead;
use std::path::Path;

use coitrees::{COITree, IntervalNode, IntervalTree};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use sha2::{Digest, Sha256};

use crate::bed::{self, ChromosomeMap};
use crate::contigs::norm_chrom;

#[derive(thiserror::Error, Debug)]
pub enum TargetsError {
    /// From [`bed::get_reader`], whose message names the file.
    #[error("{0}")]
    Open(String),
    #[error("{file} cannot be read at line {line}: {source}")]
    Read { file: String, line: usize, #[source] source: std::io::Error },
    #[error("{file} line {line}: {reason}")]
    Malformed { file: String, line: usize, reason: &'static str },
    #[error("{file} holds no target interval")]
    Empty { file: String },
}

/// One contig's intervals, sorted by start, and the running maximum of their ends, so a query
/// finds any overlap with one binary search even when intervals overlap each other.
#[derive(Debug, Default)]
struct Contig {
    /// Every entry, zero-length ones included: the digest and the count read these.
    all: Vec<(u64, u64)>,
    /// The entries that cover a base, sorted by start.
    covering: Vec<(u64, u64)>,
    /// `max_end[i]` is the largest end among `covering[..=i]`.
    max_end: Vec<u64>,
}

#[derive(Debug)]
pub struct Targets {
    /// Keyed by the contig without `chr`; a `BTreeMap`, so the digest reads contigs in order.
    contigs: BTreeMap<String, Contig>,
    n: usize,
}

/// The largest coordinate accepted: `COITree` stores `i32`, and a larger value would wrap.
const MAX_COORD: u64 = i32::MAX as u64;

impl Targets {
    pub fn read(path: &Path) -> Result<Targets, TargetsError> {
        let file = bed::shown(path);
        let reader = bed::get_reader(path).map_err(|e| TargetsError::Open(e.to_string()))?;
        let mut contigs: BTreeMap<String, Contig> = BTreeMap::new();
        let mut n = 0;
        for (i, line) in reader.lines().enumerate() {
            let line_no = i + 1;
            let line = line.map_err(|source| TargetsError::Read { file: file.clone(), line: line_no, source })?;
            let line = line.trim();
            let head = line.split_whitespace().next().unwrap_or("");
            if head.is_empty() || head.starts_with('#') || head == "track" || head == "browser" {
                continue;
            }
            let malformed = |reason| TargetsError::Malformed { file: file.clone(), line: line_no, reason };
            let mut fields = line.split('\t');
            let (Some(contig), Some(start), Some(end)) = (fields.next(), fields.next(), fields.next()) else {
                return Err(malformed("fewer than 3 tab-separated fields"));
            };
            let coord = |s: &str| s.parse::<u64>().map_err(|_| malformed("a coordinate is not a non-negative integer"));
            let (start, end) = (coord(start)?, coord(end)?);
            if end < start {
                return Err(malformed("the end is before the start"));
            }
            if end > MAX_COORD {
                return Err(malformed("a coordinate is larger than 2147483647"));
            }
            contigs.entry(norm_chrom(contig).to_string()).or_default().all.push((start, end));
            n += 1;
        }
        if n == 0 {
            return Err(TargetsError::Empty { file });
        }
        for c in contigs.values_mut() {
            c.all.sort_unstable();
            c.covering = c.all.iter().copied().filter(|&(s, e)| s < e).collect();
            let mut running = 0;
            c.max_end = c.covering.iter().map(|&(_, e)| { running = running.max(e); running }).collect();
        }
        Ok(Targets { contigs, n })
    }

    /// sha256, in hex, of `"{contig}\t{start}\t{end}\n"` for every interval sorted by
    /// (contig, start, end), duplicates kept, contig without `chr`.
    pub fn digest(&self) -> String {
        let mut hasher = Sha256::new();
        for (contig, c) in &self.contigs {
            for (start, end) in &c.all {
                hasher.update(format!("{contig}\t{start}\t{end}\n").as_bytes());
            }
        }
        hasher.finalize().iter().map(|b| format!("{b:02x}")).collect()
    }

    /// Every entry read, zero-length and duplicate ones included.
    #[allow(clippy::len_without_is_empty)] // never empty: `read` refuses a file with no interval
    pub fn len(&self) -> usize {
        self.n
    }

    /// Whether `[start, end)` shares at least one base with a target.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        if start >= end {
            return false;
        }
        let Some(c) = self.contigs.get(norm_chrom(contig)) else {
            return false;
        };
        // Every covering interval that starts before `end`; one of them shares a base with the
        // query exactly when the largest end among them is past `start`.
        let k = c.covering.partition_point(|&(s, _)| s < end);
        k > 0 && c.max_end[k - 1] > start
    }

    /// One interval tree per contig, keyed by `chrom_map`'s id for the contig without `chr`,
    /// holding the entries that cover a base, in the closed coordinates `COITree` uses.
    pub fn trees(&self, chrom_map: &mut ChromosomeMap) -> HashMap<u32, COITree<(), u32>> {
        let mut trees = HashMap::new();
        for (contig, c) in &self.contigs {
            if c.covering.is_empty() {
                continue;
            }
            // `read` caps coordinates at `i32::MAX`, so these casts cannot wrap.
            let nodes: Vec<IntervalNode<(), u32>> =
                c.covering.iter().map(|&(s, e)| IntervalNode::new(s as i32, (e - 1) as i32, ())).collect();
            trees.insert(chrom_map.get_id(contig), COITree::new(&nodes));
        }
        trees
    }
}

/// `(digest, number of entries)` of a targets file, or `ValueError` naming the file and line.
#[pyfunction]
pub fn summary(path: &str) -> PyResult<(String, usize)> {
    let t = Targets::read(Path::new(path)).map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((t.digest(), t.len()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A targets file named `panel.bed` in a fresh directory, and that directory.
    fn file(body: &str) -> (tempfile::TempDir, std::path::PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("panel.bed");
        std::fs::File::create(&path).unwrap().write_all(body.as_bytes()).unwrap();
        (dir, path)
    }

    fn targets(body: &str) -> Targets {
        let (_dir, path) = file(body);
        Targets::read(&path).unwrap()
    }

    #[test]
    fn refuses_malformed_lines() {
        for bad in ["chr1\t5", "chr1\tx\t9", "chr1\t9\t5", "chr1\t1\t3000000000"] {
            let (dir, path) = file(&format!("chr1\t1\t2\n{bad}\n"));
            let err = Targets::read(&path).unwrap_err();
            assert!(matches!(err, TargetsError::Malformed { line: 2, .. }), "{bad:?}: {err:?}");
            let msg = err.to_string();
            assert!(msg.contains("panel.bed"), "{bad:?}: {msg}");
            assert!(!msg.contains(&*dir.path().to_string_lossy()), "{bad:?} names the directory: {msg}");
        }
    }

    #[test]
    fn refuses_a_file_with_no_interval() {
        let (_dir, path) = file("# header only\ntrack name=x\n\n");
        assert!(matches!(Targets::read(&path), Err(TargetsError::Empty { .. })));
    }

    #[test]
    fn skips_comments_and_headers() {
        let t = targets("# comment\ntrack name=panel\nbrowser position chr1\n\nchr1\t10\t20\n");
        assert_eq!(t.len(), 1);
    }

    #[test]
    fn keeps_every_contig() {
        let t = targets("chrUn_gl000220\t100\t200\nMT\t5\t9\n");
        assert!(t.overlaps("Un_gl000220", 150, 151));
        assert!(t.overlaps("chrMT", 0, 6));
    }

    #[test]
    fn overlap_is_half_open() {
        let t = targets("chr1\t10\t20\n");
        assert!(t.overlaps("1", 19, 30));
        assert!(!t.overlaps("1", 20, 30));
        assert!(!t.overlaps("1", 0, 10));
    }

    #[test]
    fn overlapping_targets_hide_nothing() {
        // Unsorted, a duplicate, and a short target inside a long one: the long one still counts.
        let t = targets("chr1\t10\t20\nchr1\t0\t100\nchr1\t10\t20\n");
        assert!(t.overlaps("1", 50, 60));
        assert!(!t.overlaps("1", 100, 110));
        assert_eq!(t.len(), 3);
    }

    #[test]
    fn a_zero_length_entry_covers_nothing() {
        let t = targets("chr1\t5\t5\n");
        assert!(!t.overlaps("1", 0, 100));
        assert_eq!(t.len(), 1);
    }
}
