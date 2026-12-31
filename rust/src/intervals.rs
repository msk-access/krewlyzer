//! Sorted genomic intervals and the one rule for overlapping them: an interval overlaps
//! `[start, end)` when it starts before `end` and ends after `start`. Where both cover a base, that
//! is sharing one. The targets and the blacklist are both searched by it; for a fragment without a
//! base, each has its own rule (`targets.rs`, `blacklist.rs`).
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

    /// How many intervals start before `end`: the only ones that can overlap a query that ends
    /// there.
    fn before(&self, end: u64) -> usize {
        self.intervals.partition_point(|&(s, _)| s < end)
    }

    /// The stretches the intervals cover, in order: those that overlap or touch are joined.
    pub fn merged(&self) -> Vec<(u64, u64)> {
        let mut out: Vec<(u64, u64)> = Vec::new();
        for &(start, end) in &self.intervals {
            match out.last_mut() {
                Some(last) if start <= last.1 => last.1 = last.1.max(end),
                _ => out.push((start, end)),
            }
        }
        out
    }

    /// Whether an interval overlaps `[start, end)`.
    pub fn overlaps(&self, start: u64, end: u64) -> bool {
        // One of the intervals that start before `end` does exactly when the largest end among
        // them is past `start`.
        let k = self.before(end);
        k > 0 && self.max_end[k - 1] > start
    }

    /// How many bases of `[start, end)` at least one interval covers.
    fn overlap_bp(&self, start: u64, end: u64) -> u64 {
        // No interval before the first whose running maximum passes `start` reaches it.
        let from = self.max_end.partition_point(|&e| e <= start);
        let (mut covered, mut counted_to) = (0, start);
        for &(s, e) in self.intervals[from..].iter().take_while(|&&(s, _)| s < end) {
            let (s, e) = (s.max(counted_to), e.min(end));
            covered += e.saturating_sub(s);
            counted_to = counted_to.max(e);
        }
        covered
    }

    /// How many bases lie between `[start, end)` and the nearest interval; 0 when they overlap or
    /// touch.
    fn distance(&self, start: u64, end: u64) -> Option<u64> {
        let k = self.before(end);
        // To the left the nearest is the one that ends last, which need not be the last to start.
        let left = k.checked_sub(1).map(|last| start.saturating_sub(self.max_end[last]));
        let right = self.intervals.get(k).map(|&(s, _)| s - end);
        left.into_iter().chain(right).min()
    }
}

/// Intervals by contig, duplicates kept.
#[derive(Debug, Clone)]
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
    /// The intervals on `contig`, `None` when it has none.
    pub fn contig(&self, contig: &str) -> Option<&ContigIntervals> {
        self.contigs.get(norm_chrom(contig))
    }

    /// Whether an interval overlaps `[start, end)` on `contig`.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.contigs.get(norm_chrom(contig)).is_some_and(|c| c.overlaps(start, end))
    }

    /// The intervals that overlap `[start, end)` on `contig`, in order.
    pub fn overlapping(&self, contig: &str, start: u64, end: u64) -> Vec<(u64, u64)> {
        self.contigs.get(norm_chrom(contig)).map_or_else(Vec::new, |c| {
            c.intervals[..c.before(end)].iter().copied().filter(|&(_, e)| e > start).collect()
        })
    }

    /// How many bases of `[start, end)` on `contig` an interval covers, each counted once.
    pub fn overlap_bp(&self, contig: &str, start: u64, end: u64) -> u64 {
        self.contigs.get(norm_chrom(contig)).map_or(0, |c| c.overlap_bp(start, end))
    }

    /// How many bases lie between `[start, end)` and the nearest interval on `contig`: 0 when they
    /// overlap or touch, `None` when the contig has no interval.
    pub fn distance(&self, contig: &str, start: u64, end: u64) -> Option<u64> {
        self.contigs.get(norm_chrom(contig)).and_then(|c| c.distance(start, end))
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
    /// starts can get wrong: nested, repeated and touching. A read of template length 0 is a query
    /// without a base.
    #[test]
    fn a_search_finds_what_a_direct_scan_finds() {
        let layouts: [&[(u64, u64)]; 4] = [
            &[(10, 20)],
            &[(10, 20), (0, 25), (12, 13), (10, 20)],
            &[(5, 10), (10, 15), (18, 20)],
            &[],
        ];
        for layout in layouts {
            let intervals: Intervals = layout.iter().map(|&(s, e)| ("chr1", s, e)).collect();
            let mut sorted = layout.to_vec();
            sorted.sort_unstable();
            for start in 0..30 {
                for end in start..=30 {
                    let scan: Vec<(u64, u64)> =
                        sorted.iter().copied().filter(|&(s, e)| start < e && end > s).collect();
                    let query = format!("[{start}, {end}) over {layout:?}");
                    assert_eq!(intervals.overlaps("1", start, end), !scan.is_empty(), "{query}");
                    assert_eq!(intervals.overlapping("chr1", start, end), scan, "{query}");
                    assert!(!intervals.overlaps("2", start, end), "{query}, on another contig");
                    let covered = (start..end).filter(|&base| sorted.iter().any(|&(s, e)| s <= base && base < e));
                    assert_eq!(intervals.overlap_bp("1", start, end), covered.count() as u64, "{query}");
                    let gaps = sorted.iter().map(|&(s, e)| s.saturating_sub(end).max(start.saturating_sub(e)));
                    assert_eq!(intervals.distance("chr1", start, end), gaps.min(), "{query}");
                    assert_eq!((intervals.overlap_bp("2", start, end), intervals.distance("2", start, end)), (0, None));
                }
            }
        }
    }
}
