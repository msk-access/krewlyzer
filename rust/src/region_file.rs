//! What one read of a file of regions gave: a targets file ([`Targets`]) or a blacklist
//! ([`Blacklist`]). A run reads each once, at its start, and every step uses that object, never the
//! file again: a file replaced or deleted during a run once gave tables from two target sets, or a
//! record that named a blacklist no fragment had met.
//!
//! Intervals are half-open, as in the BED (`[start, end)`), and every contig is kept; names go
//! through [`contigs::norm_chrom`], so `chr1` and `1` are one contig: the bundled hg19 blacklist
//! names `chr1` where MSK-ACCESS BAMs name `1`.
//!
//! The file is refused, with its name (never its directory) and the line, when a line has fewer
//! than three fields, a coordinate that is not a non-negative integer, an end before its start, or
//! an end equal to it (a zero-length entry covers no base), or when the file is a Git LFS pointer.
//! Blank, `#`, `track` and `browser` lines are skipped.
//!
//! [`Targets`]: crate::targets::Targets
//! [`Blacklist`]: crate::blacklist::Blacklist
//! [`contigs::norm_chrom`]: crate::contigs::norm_chrom

use std::io::{BufRead, Cursor, Read};
use std::path::{Path, PathBuf};

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::bed;
use crate::intervals::Intervals;

#[derive(thiserror::Error, Debug)]
pub enum RegionFileError {
    /// From [`bed::get_reader`]'s parts, whose messages name the file.
    #[error("{0}")]
    Open(String),
    #[error("{file} cannot be read at line {line}: {source}")]
    Read { file: String, line: usize, #[source] source: std::io::Error },
    #[error("{file} line {line}: {reason}")]
    Malformed { file: String, line: usize, reason: &'static str },
    #[error("{file} is a Git LFS pointer, not the file: run `git lfs pull` in the clone it came from")]
    LfsPointer { file: String },
    #[error("{file} holds no target interval")]
    Empty { file: String },
}

impl From<RegionFileError> for PyErr {
    fn from(e: RegionFileError) -> PyErr {
        PyValueError::new_err(e.to_string())
    }
}

/// The largest coordinate accepted: a position in a BAM is an `i32`, so no base lies past it.
const MAX_COORD: u64 = i32::MAX as u64;

/// How the file begins that a clone without `git lfs pull` holds in place of the regions. Looked
/// for in what was read: a check that opened the file first left the reader the end of it when
/// both openings shared one position, as they do for `/dev/stdin` on macOS.
const LFS_POINTER_PREFIX: &[u8] = b"version https://git-lfs.github.com/spec/v1";

/// A file of regions as it was read: where, its bytes, and the intervals in them.
#[derive(Debug)]
pub struct RegionFile {
    pub path: PathBuf,
    /// Kept so that a worker process makes the same object, by the same checks, without the file.
    pub data: Vec<u8>,
    pub intervals: Intervals,
}

impl RegionFile {
    pub fn read(path: &Path) -> Result<RegionFile, RegionFileError> {
        let unopened = |e: anyhow::Error| RegionFileError::Open(e.to_string());
        let mut data = Vec::new();
        bed::open(path).map_err(unopened)?
            .read_to_end(&mut data).map_err(|e| unopened(bed::unreadable(path, e)))?;
        Self::parse(path, data)
    }

    /// The regions in `data`, the content of the file `path`.
    pub fn parse(path: &Path, data: Vec<u8>) -> Result<RegionFile, RegionFileError> {
        let file = bed::shown(path);
        if data.starts_with(LFS_POINTER_PREFIX) {
            return Err(RegionFileError::LfsPointer { file });
        }
        let reader = bed::reader_over(Cursor::new(&data[..]), path)
            .map_err(|e| RegionFileError::Open(e.to_string()))?;
        let mut read: Vec<(String, u64, u64)> = Vec::new();
        for (i, line) in reader.lines().enumerate() {
            let line_no = i + 1;
            let line = line.map_err(|source| RegionFileError::Read { file: file.clone(), line: line_no, source })?;
            let line = line.trim();
            let head = line.split_whitespace().next().unwrap_or("");
            if head.is_empty() || head.starts_with('#') || head == "track" || head == "browser" {
                continue;
            }
            let malformed = |reason| RegionFileError::Malformed { file: file.clone(), line: line_no, reason };
            let mut fields = line.split('\t');
            let (Some(contig), Some(start), Some(end)) = (fields.next(), fields.next(), fields.next()) else {
                return Err(malformed("fewer than 3 tab-separated fields"));
            };
            let coord = |s: &str| s.parse::<u64>().map_err(|_| malformed("a coordinate is not a non-negative integer"));
            let (start, end) = (coord(start)?, coord(end)?);
            if end < start {
                return Err(malformed("the end is before the start"));
            }
            if end == start {
                return Err(malformed("the interval is zero-length (its end equals its start), so it covers no base"));
            }
            if end > MAX_COORD {
                return Err(malformed("a coordinate is larger than 2147483647"));
            }
            read.push((contig.to_string(), start, end));
        }
        Ok(RegionFile { path: path.to_path_buf(), data, intervals: read.into_iter().collect() })
    }

    /// How many entries were read, duplicate ones included.
    #[allow(clippy::len_without_is_empty)]
    pub fn len(&self) -> usize {
        self.intervals.iter().count()
    }
}

/// What Python sees of a class that holds a [`RegionFile`]. It has no `__len__`: an object of no
/// region would be false, as if there were none.
macro_rules! region_file_class {
    ($class:ident) => {
        #[pyo3::pymethods]
        impl $class {
            #[new]
            fn py_new(path: std::path::PathBuf, data: &[u8]) -> Result<Self, $crate::region_file::RegionFileError> {
                Self::new($crate::region_file::RegionFile::parse(&path, data.to_vec())?)
            }

            #[staticmethod]
            #[pyo3(name = "read")]
            fn py_read(path: std::path::PathBuf) -> Result<Self, $crate::region_file::RegionFileError> {
                Self::read(&path)
            }

            /// For a worker process, which gets what was read and not the file.
            fn __getnewargs__<'py>(&self, py: pyo3::Python<'py>) -> (&std::path::Path, pyo3::Bound<'py, pyo3::types::PyBytes>) {
                (&self.0.path, pyo3::types::PyBytes::new(py, &self.0.data))
            }

            #[getter]
            fn path(&self) -> &std::path::Path {
                &self.0.path
            }

            #[getter]
            fn sha256(&self) -> String {
                self.digest()
            }

            #[getter]
            fn n_intervals(&self) -> usize {
                self.len()
            }
        }
    };
}
pub(crate) use region_file_class;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bed::test_beds::{self, N_REGIONS};
    use crate::blacklist::Blacklist;
    use crate::targets::Targets;

    type Count = Result<usize, RegionFileError>;
    /// Each class that holds a region file, by what it makes of one: how many intervals it read.
    const CLASSES: [(&str, fn(&Path) -> Count); 2] = [
        ("targets", |path| Targets::read(path).map(|t| t.len())),
        ("blacklist", |path| Blacklist::read(path).map(|b| b.len())),
    ];

    /// What each class makes of a file named `regions.bed` that holds `body`.
    fn read_as_each(body: &str) -> Vec<(&'static str, Count)> {
        let dir = tempfile::tempdir().unwrap();
        let path = test_beds::write(dir.path(), "regions.bed", body.as_bytes());
        CLASSES.iter().map(|&(class, read)| (class, read(&path))).collect()
    }

    /// The error names the file, never its folder, which may be named for the sample.
    #[test]
    fn refuses_a_line_it_cannot_read_and_says_which() {
        for (line, reason) in [
            ("chr1\t5", "fewer than 3 tab-separated fields"),
            ("chr1 0 300", "fewer than 3 tab-separated fields"),
            ("chr1\tx\t9", "a coordinate is not a non-negative integer"),
            ("chr1\t0\t3e5", "a coordinate is not a non-negative integer"),
            ("chr1\t0\t300.0", "a coordinate is not a non-negative integer"),
            ("chr1\t9\t5", "the end is before the start"),
            ("chr1\t5\t5", "the interval is zero-length (its end equals its start), so it covers no base"),
            ("chr1\t1\t3000000000", "a coordinate is larger than 2147483647"),
        ] {
            for (class, read) in read_as_each(&format!("chr1\t1\t2\n{line}\n")) {
                assert_eq!(read.unwrap_err().to_string(), format!("regions.bed line 2: {reason}"), "{class}, {line:?}");
            }
        }
    }

    #[test]
    fn skips_comments_and_headers() {
        for (class, read) in read_as_each("# comment\ntrack name=panel\nbrowser position chr1\n\nchr1\t10\t20\n") {
            assert_eq!(read.unwrap(), 1, "{class}");
        }
    }

    #[test]
    fn reads_every_line_of_a_plain_gzip_or_bgzf_file() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path(), &test_beds::lines(N_REGIONS)) {
            for (class, read) in CLASSES {
                assert_eq!(read(&path).unwrap(), N_REGIONS, "{class}, {}", test_beds::name(&path));
            }
        }
    }

    /// A file read short was a shorter panel or blacklist, and one that could not be opened none:
    /// fragments of the lost targets counted off-target, and those of the lost blacklist regions
    /// stayed in. Neither said so.
    #[test]
    fn refuses_a_file_it_cannot_read_to_the_end() {
        let dir = tempfile::tempdir().unwrap();
        let mut wrong = Vec::new();
        for path in test_beds::damaged(dir.path(), &test_beds::lines(N_REGIONS)) {
            let name = test_beds::name(&path);
            for (class, read) in CLASSES {
                match read(&path) {
                    Ok(n) => wrong.push(format!("{class}, {name}: read as {n} of {N_REGIONS} intervals, without an error")),
                    Err(e) if !e.to_string().contains(name) => wrong.push(format!("{class}, {name}: the error does not name the file: {e}")),
                    Err(_) => {}
                }
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    /// What was read is all that is used, whatever becomes of the file.
    #[test]
    fn what_was_read_does_not_follow_the_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = test_beds::write(dir.path(), "regions.bed", b"chr1\t10\t20\n");
        let (targets, blacklist) = (Targets::read(&path).unwrap(), Blacklist::read(&path).unwrap());
        let digests = (targets.digest(), blacklist.digest());

        std::fs::write(&path, "chr1\t30\t40\n").unwrap();
        assert_ne!((Targets::read(&path).unwrap().digest(), Blacklist::read(&path).unwrap().digest()), digests);
        std::fs::remove_file(&path).unwrap();

        assert_eq!((targets.digest(), blacklist.digest()), digests);
        assert!(targets.overlaps("1", 15, 16) && blacklist.overlaps("1", 15, 16));
    }
}
