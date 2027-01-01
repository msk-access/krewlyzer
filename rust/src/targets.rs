//! Which bases a panel captures, and the one on-target check.
//!
//! Every on/off-target decision reads its intervals from here, so a fragment is on-target by the
//! same rule in every table: it shares at least one base with a target. How the file is read is in
//! [`region_file`](crate::region_file); one that holds no interval is refused too, for no fragment
//! could be on-target by it.
//!
//! [`Targets::digest`] identifies the intervals, not the file's bytes: the same targets plain or
//! gzipped, `chr`-prefixed or not, in any order, give one digest.

use std::collections::HashMap;
use std::path::Path;

use pyo3::prelude::*;

use crate::bed::{self, ChromosomeMap, Fragment};
use crate::gc_model::sha256_hex;
use crate::intervals::ContigIntervals;
use crate::region_file::{region_file_class, RegionFile, RegionFileError};

/// The intervals of a targets file: at least one, each covering a base.
#[pyclass(frozen, module = "krewlyzer._core")]
#[derive(Debug)]
pub struct Targets(RegionFile);

region_file_class!(Targets);

impl Targets {
    fn new(file: RegionFile) -> Result<Targets, RegionFileError> {
        if file.len() == 0 {
            return Err(RegionFileError::Empty { file: bed::shown(&file.path) });
        }
        Ok(Targets(file))
    }

    pub fn read(path: &Path) -> Result<Targets, RegionFileError> {
        Self::new(RegionFile::read(path)?)
    }

    /// sha256, in hex, of `"{contig}\t{start}\t{end}\n"` for every interval sorted by
    /// (contig, start, end), duplicates kept, contig without `chr`.
    pub fn digest(&self) -> String {
        let lines: String = self.intervals().map(|(contig, start, end)| format!("{contig}\t{start}\t{end}\n")).collect();
        sha256_hex(lines.as_bytes())
    }

    /// The file's name, for a message.
    pub fn name(&self) -> String {
        bed::shown(&self.0.path)
    }

    /// Every entry read, duplicate ones included.
    #[allow(clippy::len_without_is_empty)] // never empty: a file with no interval is refused
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether `[start, end)` on `contig` (with or without `chr`) shares at least one base with a
    /// target. A fragment of length 0 has none to share.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        start < end && self.0.intervals.overlaps(contig, start, end)
    }

    /// Whether a target base lies in `[start, end)` on `contig` or within `reach` bases of it.
    pub fn within(&self, contig: &str, start: u64, end: u64, reach: u64) -> bool {
        self.overlaps(contig, start.saturating_sub(reach), end.saturating_add(reach))
    }

    /// How many bases of `[start, end)` on `contig` lie in a target, each counted once.
    pub fn overlap_bp(&self, contig: &str, start: u64, end: u64) -> u64 {
        self.0.intervals.overlap_bp(contig, start, end)
    }

    /// How many bases lie between `[start, end)` and the nearest target on `contig`: 0 when they
    /// overlap or touch, `None` when the contig has no target.
    pub fn distance(&self, contig: &str, start: u64, end: u64) -> Option<u64> {
        self.0.intervals.distance(contig, start, end)
    }

    /// The targets keyed by `chrom_map`'s id for each contig, named without `chr` as the fragment
    /// reader names them, for the consumers that see a fragment's contig only as an id.
    pub fn by_id(&self, chrom_map: &mut ChromosomeMap) -> TargetsById {
        TargetsById(self.0.intervals.contigs().map(|(contig, c)| (chrom_map.get_id(contig), c.clone())).collect())
    }

    /// Every interval, duplicates kept, as `(contig without chr, start, end)`, sorted.
    pub fn intervals(&self) -> impl Iterator<Item = (&str, u64, u64)> + '_ {
        self.0.intervals.iter()
    }
}

/// [`Targets`] keyed by a `ChromosomeMap`'s contig ids: the same intervals and the same rule as
/// [`Targets::overlaps`], for FSC, FSD, OCF and region entropy.
#[derive(Debug)]
pub struct TargetsById(HashMap<u32, ContigIntervals>);

impl TargetsById {
    /// Whether `fragment` shares at least one base with a target.
    pub fn covers(&self, fragment: &Fragment) -> bool {
        fragment.start < fragment.end
            && self.0.get(&fragment.chrom_id).is_some_and(|c| c.overlaps(fragment.start, fragment.end))
    }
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
    fn refuses_a_file_with_no_interval() {
        let (_dir, path) = file("# header only\ntrack name=x\n\n");
        assert!(matches!(Targets::read(&path), Err(RegionFileError::Empty { .. })));
    }

    /// Every PON and every folder extracted earlier holds this value for its targets: another one
    /// would refuse them all. It is the intervals', whatever their order and contig spelling.
    #[test]
    fn digest_is_of_the_sorted_intervals() {
        for body in ["chr1\t10\t20\nchr1\t5\t8\nchrX\t0\t7\n", "X\t0\t7\tname\n1\t5\t8\n1\t10\t20\n"] {
            assert_eq!(targets(body).digest(), "2a0e2d69f33f32638143b3cc39c9d023ab473a0ac61af79a898d0b5a37de608d");
        }
    }

    #[test]
    fn keeps_every_contig() {
        let t = targets("chrUn_gl000220\t100\t200\nMT\t5\t9\n");
        assert!(t.overlaps("Un_gl000220", 150, 151));
        assert!(t.overlaps("chrMT", 0, 6));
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
        // Nor do they count a base twice, or put a fragment further from the long one.
        for (contig, start, end, overlap, distance) in [
            ("1", 15, 160, 85, Some(0)), ("chr1", 100, 110, 0, Some(0)), ("1", 110, 120, 0, Some(10)),
            ("2", 0, 50, 0, None),
        ] {
            assert_eq!(
                (t.overlap_bp(contig, start, end), t.distance(contig, start, end)), (overlap, distance),
                "{contig}:{start}-{end}"
            );
        }
    }

    #[test]
    fn by_id_is_the_same_rule() {
        let t = targets("chr1\t10\t20\nGL000220.1\t0\t100\n");
        let mut chrom_map = ChromosomeMap::new();
        let by_id = t.by_id(&mut chrom_map);
        for (contig, start, end, covered) in [
            ("1", 19, 30, true), ("1", 20, 30, false), ("1", 0, 10, false),
            ("1", 15, 15, false), // inside a target, but without a base
            ("GL000220.1", 50, 60, true), ("2", 10, 20, false),
        ] {
            let fragment = Fragment {
                chrom_id: chrom_map.get_id(contig), start, end, length: end - start, gc: None, gc_count: None, captured: false,
            };
            assert_eq!(
                (t.overlaps(contig, start, end), by_id.covers(&fragment)), (covered, covered),
                "{contig}:{start}-{end}"
            );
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
                writeln!(bed, "{contig}\t120\t180\t0.5000\t20\t0").unwrap();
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
}
