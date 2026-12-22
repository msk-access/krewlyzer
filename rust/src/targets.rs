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

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use sha2::{Digest, Sha256};

use crate::bed::{self, ChromosomeMap, Fragment};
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

/// One contig's intervals that cover a base, sorted by start, and the running maximum of their
/// ends, so a query finds any overlap with one binary search even when intervals overlap each
/// other. The one on-target rule, whether a contig is looked up by name or by id.
#[derive(Debug, Clone, Default)]
struct Covering {
    intervals: Vec<(u64, u64)>,
    /// `max_end[i]` is the largest end among `intervals[..=i]`.
    max_end: Vec<u64>,
}

impl Covering {
    /// From every entry of a contig, sorted: the zero-length ones cover no base and are left out.
    fn new(all: &[(u64, u64)]) -> Covering {
        let intervals: Vec<(u64, u64)> = all.iter().copied().filter(|&(s, e)| s < e).collect();
        let mut running = 0;
        let max_end = intervals.iter().map(|&(_, e)| { running = running.max(e); running }).collect();
        Covering { intervals, max_end }
    }

    /// Whether `[start, end)` shares at least one base with an interval.
    fn overlaps(&self, start: u64, end: u64) -> bool {
        if start >= end {
            return false;
        }
        // Every interval that starts before `end`; one of them shares a base with the query
        // exactly when the largest end among them is past `start`.
        let k = self.intervals.partition_point(|&(s, _)| s < end);
        k > 0 && self.max_end[k - 1] > start
    }
}

#[derive(Debug, Default)]
struct Contig {
    /// Every entry, zero-length ones included: the digest and the count read these.
    all: Vec<(u64, u64)>,
    covering: Covering,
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
            c.covering = Covering::new(&c.all);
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

    /// Whether `[start, end)` on `contig` (with or without `chr`) shares at least one base with a
    /// target.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.contigs.get(norm_chrom(contig)).is_some_and(|c| c.covering.overlaps(start, end))
    }

    /// Whether a target base lies in `[start, end)` on `contig` or within `reach` bases of it.
    pub fn within(&self, contig: &str, start: u64, end: u64, reach: u64) -> bool {
        self.overlaps(contig, start.saturating_sub(reach), end.saturating_add(reach))
    }

    /// The targets keyed by `chrom_map`'s id for each contig, named without `chr` as the fragment
    /// reader names them, for the consumers that see a fragment's contig only as an id.
    pub fn by_id(&self, chrom_map: &mut ChromosomeMap) -> TargetsById {
        TargetsById(
            self.contigs
                .iter()
                .filter(|(_, c)| !c.covering.intervals.is_empty())
                .map(|(contig, c)| (chrom_map.get_id(contig), c.covering.clone()))
                .collect(),
        )
    }

    /// Every interval that covers a base, as `(contig without chr, start, end)`, by contig and
    /// then start.
    pub fn covering(&self) -> impl Iterator<Item = (&str, u64, u64)> + '_ {
        self.contigs
            .iter()
            .flat_map(|(contig, c)| c.covering.intervals.iter().map(move |&(s, e)| (contig.as_str(), s, e)))
    }
}

/// [`Targets`] keyed by a `ChromosomeMap`'s contig ids: the same intervals and the same rule as
/// [`Targets::overlaps`], for FSC, FSD, OCF and region entropy.
#[derive(Debug)]
pub struct TargetsById(HashMap<u32, Covering>);

impl TargetsById {
    /// Whether `fragment` shares at least one base with a target.
    pub fn covers(&self, fragment: &Fragment) -> bool {
        self.0.get(&fragment.chrom_id).is_some_and(|c| c.overlaps(fragment.start, fragment.end))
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
    use crate::bed::test_beds::{self, N_REGIONS};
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
    fn within_extends_both_sides() {
        let t = targets("chr1\t100\t200\n");
        for (start, end, within) in [(205, 215, true), (210, 220, false), (85, 90, false), (85, 91, true)] {
            assert_eq!(t.within("1", start, end, 10), within, "[{start}, {end})");
        }
        assert!(t.within("1", 0, 1, 500), "a reach past base 0 stops there");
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

    #[test]
    fn by_id_is_the_same_rule() {
        let t = targets("chr1\t10\t20\nchr1\t30\t30\nGL000220.1\t0\t100\n");
        let mut chrom_map = ChromosomeMap::new();
        let by_id = t.by_id(&mut chrom_map);
        for (contig, start, end) in [
            ("1", 19, 30), ("1", 20, 30), ("1", 0, 10), ("1", 25, 35), ("1", 30, 30),
            ("GL000220.1", 50, 60), ("2", 10, 20),
        ] {
            let fragment = Fragment {
                chrom_id: chrom_map.get_id(contig), start, end, length: end - start, gc: 0.0, weight: 1.0,
            };
            assert_eq!(by_id.covers(&fragment), t.overlaps(contig, start, end), "{contig}:{start}-{end}");
        }
    }

    /// Counts the fragments a target covers.
    #[derive(Clone)]
    struct OnTarget {
        targets: std::sync::Arc<TargetsById>,
        covered: u64,
    }

    impl crate::engine::FragmentConsumer for OnTarget {
        fn name(&self) -> &str {
            "on_target"
        }
        fn consume(&mut self, fragment: &Fragment) {
            self.covered += u64::from(self.targets.covers(fragment));
        }
        fn merge(&mut self, other: Self) {
            self.covered += other.covered;
        }
    }

    /// The fragment reader and this one name a contig by one rule, so a fragment inside a target
    /// is on-target whatever its contig is called. The fragment reader once stripped every
    /// leading `chr` and this one only the first, so on a `chrchr1` contig none was.
    #[test]
    fn a_fragment_inside_a_target_is_on_target_whatever_its_contig_is_called() {
        let missed: Vec<&str> = ["chr1", "1", "chrchr1", "chrUn_gl000220", "GL000220.1"]
            .into_iter()
            .filter(|contig| {
                let mut chrom_map = ChromosomeMap::new();
                let by_id = targets(&format!("{contig}\t100\t200\n")).by_id(&mut chrom_map);
                let mut bed = tempfile::NamedTempFile::new().unwrap();
                writeln!(bed, "{contig}\t120\t180\t0.5").unwrap();
                bed.flush().unwrap();
                let consumer = OnTarget { targets: std::sync::Arc::new(by_id), covered: 0 };
                let counted = crate::engine::FragmentAnalyzer::new(consumer, 1_000)
                    .process_file(bed.path(), &mut chrom_map, true)
                    .unwrap();
                counted.covered != 1
            })
            .collect();
        assert!(missed.is_empty(), "no fragment on-target on {missed:?}");
    }

    #[test]
    fn reads_every_line_of_a_plain_gzip_or_bgzf_file() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path()) {
            let name = test_beds::name(&path);
            let t = Targets::read(&path).unwrap();
            assert_eq!(t.len(), N_REGIONS, "{name}");
            assert!(t.overlaps("1", 0, 150) && !t.overlaps("chr1", 150, 2000), "{name}");
        }
    }

    /// A targets file read short put the fragments of the intervals it lost off-target, in every
    /// on/off-target table; one that could not be opened did the same to all of them. Neither said
    /// so.
    #[test]
    fn refuses_a_file_it_cannot_read_to_the_end() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match Targets::read(path) {
                Ok(t) => Some(format!("{name}: read as {} of {N_REGIONS} intervals, without an error", t.len())),
                Err(e) if !e.to_string().contains(name) => Some(format!("{name}: the error does not name the file: {e}")),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }
}
