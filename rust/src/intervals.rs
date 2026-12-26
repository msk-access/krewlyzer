//! Sorted genomic intervals and the one rule for overlapping them: `[start, end)` and an interval
//! share at least one base. The targets and the blacklist are both searched by it, each keeping its
//! own rules for reading its file (`targets.rs`, `extract_motif.rs`).
//!
//! Contig names go through [`norm_chrom`] on the way in and in every query, so `chr1` and `1` are
//! one contig.

use std::collections::BTreeMap;

use crate::contigs::norm_chrom;

/// One contig's intervals, sorted, and the running maximum of their ends, so a query finds any
/// overlap with one binary search even when intervals overlap each other.
#[derive(Debug, Clone)]
pub struct ContigIntervals {
    intervals: Vec<(u64, u64)>,
    /// `max_end[i]` is the largest end among `intervals[..=i]`.
    max_end: Vec<u64>,
}

impl ContigIntervals {
    fn new(mut intervals: Vec<(u64, u64)>) -> Self {
        intervals.sort_unstable();
        let mut running = 0;
        let max_end = intervals.iter().map(|&(_, e)| { running = running.max(e); running }).collect();
        Self { intervals, max_end }
    }

    /// How many intervals start before `end`: the only ones that can share a base with a query
    /// that ends there.
    fn before(&self, end: u64) -> usize {
        self.intervals.partition_point(|&(s, _)| s < end)
    }

    /// Whether `[start, end)` shares at least one base with an interval.
    pub fn overlaps(&self, start: u64, end: u64) -> bool {
        if start >= end {
            return false;
        }
        // One of the intervals that start before `end` shares a base with the query exactly when
        // the largest end among them is past `start`.
        let k = self.before(end);
        k > 0 && self.max_end[k - 1] > start
    }
}

/// Intervals by contig, duplicates kept.
#[derive(Debug, Clone, Default)]
pub struct Intervals {
    /// Keyed by the contig without `chr`; a `BTreeMap`, so [`Intervals::iter`] runs in order.
    contigs: BTreeMap<String, ContigIntervals>,
}

impl<S: AsRef<str>> FromIterator<(S, u64, u64)> for Intervals {
    fn from_iter<I: IntoIterator<Item = (S, u64, u64)>>(entries: I) -> Self {
        let mut by_contig: BTreeMap<String, Vec<(u64, u64)>> = BTreeMap::new();
        for (contig, start, end) in entries {
            by_contig.entry(norm_chrom(contig.as_ref()).to_string()).or_default().push((start, end));
        }
        Self { contigs: by_contig.into_iter().map(|(contig, all)| (contig, ContigIntervals::new(all))).collect() }
    }
}

impl Intervals {
    /// Whether `[start, end)` on `contig` shares at least one base with an interval.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.contigs.get(norm_chrom(contig)).is_some_and(|c| c.overlaps(start, end))
    }

    /// The intervals that share a base with `[start, end)` on `contig`, in order.
    pub fn overlapping(&self, contig: &str, start: u64, end: u64) -> Vec<(u64, u64)> {
        self.contigs.get(norm_chrom(contig)).map_or_else(Vec::new, |c| {
            c.intervals[..c.before(end)].iter().copied().filter(|&(_, e)| e > start).collect()
        })
    }

    /// Each contig, named without `chr`, and its intervals, in the order of the names.
    pub fn contigs(&self) -> impl Iterator<Item = (&str, &ContigIntervals)> + '_ {
        self.contigs.iter().map(|(contig, c)| (contig.as_str(), c))
    }

    /// Every interval, duplicates kept, as `(contig without chr, start, end)`, sorted.
    pub fn iter(&self) -> impl Iterator<Item = (&str, u64, u64)> + '_ {
        self.contigs().flat_map(|(contig, c)| c.intervals.iter().map(move |&(s, e)| (contig, s, e)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every query on a small contig against a direct scan, for the layouts a search over sorted
    /// starts can get wrong: nested, repeated, touching, and the zero-length and reversed entries a
    /// blacklist may hold.
    #[test]
    fn a_search_finds_what_a_direct_scan_finds() {
        let layouts: [&[(u64, u64)]; 6] = [
            &[(10, 20)],
            &[(10, 20), (0, 25), (12, 13), (10, 20)],
            &[(5, 10), (10, 15), (18, 20)],
            &[(8, 8), (20, 24)],
            &[(20, 10), (3, 4)],
            &[],
        ];
        for layout in layouts {
            let intervals: Intervals = layout.iter().map(|&(s, e)| ("chr1", s, e)).collect();
            let mut sorted = layout.to_vec();
            sorted.sort_unstable();
            for start in 0..30 {
                for end in start + 1..=30 {
                    let scan: Vec<(u64, u64)> =
                        sorted.iter().copied().filter(|&(s, e)| start < e && end > s).collect();
                    let query = format!("[{start}, {end}) over {layout:?}");
                    assert_eq!(intervals.overlaps("1", start, end), !scan.is_empty(), "{query}");
                    assert_eq!(intervals.overlapping("chr1", start, end), scan, "{query}");
                    assert!(!intervals.overlaps("2", start, end), "{query}, on another contig");
                }
                assert!(!intervals.overlaps("1", start, start), "no base in [{start}, {start}), {layout:?}");
            }
        }
    }
}
