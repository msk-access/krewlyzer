//! The regions a run leaves out: a fragment that overlaps one is in no table.

use std::path::Path;

use pyo3::prelude::*;

use crate::gc_model::sha256_hex;
use crate::region_file::{region_file_class, RegionFile, RegionFileError};

/// The regions of a blacklist, as [`region_file`](crate::region_file) reads them. It may hold none:
/// an empty file is the way to exclude nothing.
#[pyclass(frozen, module = "krewlyzer._core")]
#[derive(Debug)]
pub struct Blacklist(RegionFile);

region_file_class!(Blacklist);

impl Blacklist {
    fn new(file: RegionFile) -> Result<Blacklist, RegionFileError> {
        Ok(Blacklist(file))
    }

    pub fn read(path: &Path) -> Result<Blacklist, RegionFileError> {
        Self::new(RegionFile::read(path)?)
    }

    /// The sha256, in hex, of the file's bytes.
    pub fn digest(&self) -> String {
        sha256_hex(&self.0.data)
    }

    /// Every entry read, duplicate ones included.
    #[allow(clippy::len_without_is_empty)] // nothing may treat a blacklist of no region as none
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Every region, duplicates kept, as `(contig without chr, start, end)`, sorted.
    pub fn intervals(&self) -> impl Iterator<Item = (&str, u64, u64)> + '_ {
        self.0.intervals.iter()
    }

    /// Whether a region overlaps `[start, end)` on `contig` (with or without `chr`). A fragment of
    /// length 0 inside a region does.
    pub fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.0.intervals.overlaps(contig, start, end)
    }

    /// The regions that overlap `[start, end)` on `contig`, in order.
    pub fn overlapping(&self, contig: &str, start: u64, end: u64) -> Vec<(u64, u64)> {
        self.0.intervals.overlapping(contig, start, end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bed::test_beds;

    fn blacklist(body: &str) -> Blacklist {
        let dir = tempfile::tempdir().unwrap();
        Blacklist::read(&test_beds::write(dir.path(), "regions.bed", body.as_bytes())).unwrap()
    }

    /// The documented way to exclude nothing. Its digest says a blacklist was applied.
    #[test]
    fn may_hold_no_region() {
        for body in ["", "# none\n"] {
            let none = blacklist(body);
            assert_eq!(none.len(), 0);
            assert!(!none.overlaps("1", 0, 1_000_000));
        }
        assert_eq!(blacklist("").digest(), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    }

    /// The bytes, not the intervals: a record names the very file.
    #[test]
    fn digest_is_the_files() {
        assert_eq!(blacklist("chr1\t10\t20\n").digest(), "705318cf5dc0ee8b33e44d921abd5f68af28c3d8960508f9ee7bb73af84312d1");
        assert_ne!(blacklist("1\t10\t20\n").digest(), blacklist("chr1\t10\t20\n").digest());
    }

    /// Contig names lose their `chr`, so a `1`-named BAM matches a `chr1` BED.
    #[test]
    fn finds_the_regions_a_fragment_overlaps() {
        let b = blacklist("chr1\t10\t20\nchr1\t15\t40\n2\t0\t5\n");
        assert_eq!(b.overlapping("1", 0, 16), [(10, 20), (15, 40)]);
        assert!(b.overlaps("chr2", 4, 9) && !b.overlaps("chr2", 5, 9));
    }
}
