//! UXM (Fragment-level Methylation) Analysis
//!
//! Classifies the reads over each marker region of a bisulfite BAM by the share of their CpG
//! calls that are methylated (Bismark `XM` tag: `Z` methylated, `z` unmethylated):
//! - U: Unmethylated (ratio <= unmethy_threshold)
//! - X: Mixed (between the thresholds)
//! - M: Methylated (ratio >= methy_threshold)
//!
//! Each read is classified on its own, by every call in its `XM` string, inside the marker or
//! not, so both mates of a pair count: not yet the per-fragment, in-marker count of Loyfer et
//! al. and `wgbstools` (#119).
//!
//! Writes `region total U X M`: the reads classified and the share in each class. A marker with
//! no classified read is written `0 NaN NaN NaN`: no measurement, not three zeros.
//!
//! It fails rather than write a table that counts nothing. It used to open the BAM once per
//! marker and, when that failed (no index), write the marker's row as `0 0 0` with the error as a
//! fifth field and return success; a marker contig spelt differently from the BAM's, a failed
//! fetch, and a BAM with no `XM` methylation string all gave `0 0 0` with no message, and a read
//! that failed was skipped. Now the BAM and its index are opened before any marker is read, then
//! again for each parallel batch of markers; markers find their BAM contig by the repo's one rule
//! ([`crate::contigs`]); a fetch or read error stops the run; a run in which no marker has a
//! classified read is an error that says why; and the TSV is written whole or not at all.

use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};
use rust_htslib::bam::{self, Read};
use rust_htslib::bam::record::Aux;
use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;
use log::{info, warn};

use crate::contigs::ContigNames;
use crate::output_utils::fmt6;

/// One marker region, 0-based half-open as in its BED.
#[derive(Debug, Clone, PartialEq)]
struct Marker {
    chrom: String,
    start: u64,
    end: u64,
}

impl Marker {
    /// The `region` value: the marker file's own spelling, whatever the BAM's.
    fn region(&self) -> String {
        format!("{}:{}-{}", self.chrom, self.start, self.end)
    }
}

/// Markers from a BED: chrom, start and end; further columns are ignored. Blank and `#` lines are
/// skipped, as `validate_file` skips them. Any other line that is not a region is an error naming
/// it, so the bundled marker file, which nothing else checks, cannot lose a marker silently.
fn load_markers<R: BufRead>(reader: R) -> Result<Vec<Marker>, String> {
    let mut markers = Vec::new();
    for (i, line) in reader.lines().enumerate() {
        let n = i + 1;
        let line = line.map_err(|e| format!("line {n}: {e}"))?;
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            return Err(format!("line {n}: expected chrom, start and end, got {line:?}"));
        }
        let position = |s: &str, what: &str| {
            s.trim().parse::<u64>().map_err(|_| format!("line {n}: {what} {s:?} is not a position"))
        };
        let (start, end) = (position(fields[1], "start")?, position(fields[2], "end")?);
        if start >= end {
            return Err(format!("line {n}: start {start} is not before end {end}"));
        }
        markers.push(Marker { chrom: fields[0].to_string(), start, end });
    }
    Ok(markers)
}

/// Each marker's BAM tid: the contig of the same name, else of the other `chr` spelling, the
/// repo's one rule ([`ContigNames`]; a BED carries no length, so none is checked). `None` for a
/// marker whose contig the BAM lacks under both spellings, written with `total` 0. An error when
/// that is every marker: the BAM, the genome or the markers are wrong.
fn resolve_markers(
    bam_contigs: &[(String, u64)],
    markers: &[Marker],
) -> Result<Vec<Option<u32>>, String> {
    let names = ContigNames::new(bam_contigs.iter().cloned());
    let tid: HashMap<&str, u32> = bam_contigs
        .iter()
        .enumerate()
        .map(|(i, (name, _))| (name.as_str(), i as u32))
        .collect();
    let resolved: Vec<Option<u32>> = markers
        .iter()
        .map(|m| names.resolve(&m.chrom, 0).name().map(|n| tid[n]))
        .collect();
    let missing = resolved.iter().filter(|t| t.is_none()).count();
    if !markers.is_empty() && missing == markers.len() {
        let mut marker_contigs: Vec<&str> = markers.iter().map(|m| m.chrom.as_str()).collect();
        marker_contigs.dedup();
        let bam_names: Vec<&str> = bam_contigs.iter().map(|(n, _)| n.as_str()).take(3).collect();
        return Err(format!(
            "no marker's contig is in the BAM under either spelling: the markers are on {} and \
             the BAM's contigs begin {}; the BAM, the genome or the markers are wrong",
            marker_contigs.iter().take(3).cloned().collect::<Vec<_>>().join(", "),
            bam_names.join(", "),
        ));
    }
    if missing > 0 {
        warn!(
            "uxm: {missing} of {} markers are on contigs the BAM lacks; written with total 0",
            markers.len()
        );
    }
    Ok(resolved)
}

/// The classification thresholds, as `uxm.py` passes them.
#[derive(Debug, Clone, Copy)]
struct Thresholds {
    min_cpg: u32,
    methy: f64,
    unmethy: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    U,
    X,
    M,
}

/// A read's class from its `XM` string: the methylated share of its CpG calls (`Z` and `z`).
/// `None` when it has no call, or fewer than `min_cpg`.
fn classify_xm(xm: &[u8], t: Thresholds) -> Option<Class> {
    let methylated = xm.iter().filter(|&&b| b == b'Z').count() as u32;
    let calls = methylated + xm.iter().filter(|&&b| b == b'z').count() as u32;
    if calls == 0 || calls < t.min_cpg {
        return None;
    }
    let ratio = methylated as f64 / calls as f64;
    Some(if ratio >= t.methy {
        Class::M
    } else if ratio <= t.unmethy {
        Class::U
    } else {
        Class::X
    })
}

/// A marker's classified reads.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
struct Counts {
    u: u64,
    x: u64,
    m: u64,
}

impl Counts {
    fn add(&mut self, class: Class) {
        match class {
            Class::U => self.u += 1,
            Class::X => self.x += 1,
            Class::M => self.m += 1,
        }
    }

    fn total(&self) -> u64 {
        self.u + self.x + self.m
    }
}

/// The reads a marker had, classified or not: what the error says when no marker has one.
#[derive(Debug, Default, Clone, Copy)]
struct Seen {
    /// Reads that passed the filters.
    reads: u64,
    /// Of those, reads with an `XM:Z` methylation string. bwa's and bowtie2's `XM:i`, a mismatch
    /// count, is not one.
    with_xm: u64,
}

/// One table row: `region total U X M`, the shares `NaN` when nothing was classified.
fn table_row(region: &str, c: Counts) -> String {
    let total = c.total();
    let share = |n: u64| fmt6(if total == 0 { f64::NAN } else { n as f64 / total as f64 });
    format!("{region}\t{total}\t{}\t{}\t{}", share(c.u), share(c.x), share(c.m))
}

/// Why no marker had a classified read, from what the markers' reads were.
fn nothing_classified(seen: Seen, n_markers: usize, map_quality: u8, min_cpg: u32) -> String {
    if seen.reads == 0 {
        format!(
            "uxm: no read over any of the {n_markers} markers passed the filters (mapq >= \
             {map_quality}; not unmapped, duplicate, secondary or supplementary): the BAM, the \
             genome or the markers are wrong"
        )
    } else if seen.with_xm == 0 {
        format!(
            "uxm: {} reads over the markers and none carries a Bismark methylation call string \
             (an XM:Z tag): not a Bismark bisulfite BAM",
            seen.reads
        )
    } else {
        format!(
            "uxm: {} reads over the markers carry an XM:Z methylation string and none has \
             {min_cpg} or more CpG calls (Z or z)",
            seen.with_xm
        )
    }
}

/// Classify the reads over one marker. A failed fetch or read is an error, not a short count.
fn count_marker(
    bam: &mut bam::IndexedReader,
    tid: u32,
    marker: &Marker,
    map_quality: u8,
    t: Thresholds,
) -> Result<(Counts, Seen), String> {
    bam.fetch((tid, marker.start, marker.end))
        .map_err(|e| format!("cannot fetch {}: {e}", marker.region()))?;
    let mut counts = Counts::default();
    let mut seen = Seen::default();
    let mut record = bam::Record::new();
    while let Some(read) = bam.read(&mut record) {
        read.map_err(|e| format!("cannot read a record in {}: {e}", marker.region()))?;
        if record.mapq() < map_quality
            || record.is_duplicate()
            || record.is_unmapped()
            || record.is_secondary()
            || record.is_supplementary()
        {
            continue;
        }
        seen.reads += 1;
        if let Ok(Aux::String(xm)) = record.aux(b"XM") {
            seen.with_xm += 1;
            if let Some(class) = classify_xm(xm.as_bytes(), t) {
                counts.add(class);
            }
        }
    }
    Ok((counts, seen))
}

/// The whole table or none: written beside `output_file`, then renamed over it.
fn write_table(output_file: &Path, markers: &[Marker], counts: &[Counts]) -> std::io::Result<()> {
    let mut name = output_file.file_name().unwrap_or_default().to_os_string();
    name.push(".partial");
    let partial = output_file.with_file_name(name);
    let written = (|| {
        let mut out = BufWriter::new(File::create(&partial)?);
        writeln!(out, "region\ttotal\tU\tX\tM")?;
        for (marker, c) in markers.iter().zip(counts) {
            writeln!(out, "{}", table_row(&marker.region(), *c))?;
        }
        out.flush()?;
        drop(out);
        std::fs::rename(&partial, output_file)
    })();
    if written.is_err() {
        let _ = std::fs::remove_file(&partial);
    }
    written
}

/// Calculate UXM (fragment-level methylation) and write its table. Raises, writing nothing, when
/// the BAM or the markers cannot be read or no marker has a classified read.
///
/// # Arguments
/// * `bam_path` - Bisulfite BAM, indexed
/// * `marker_path` - Marker BED (plain or gzipped)
/// * `output_file` - Path to the output TSV
/// * `map_quality` - Min mapping quality
/// * `min_cpg` - Min CpG calls per read
/// * `methy_threshold` - Threshold for 'M'
/// * `unmethy_threshold` - Threshold for 'U'
#[pyfunction]
#[pyo3(signature = (bam_path, marker_path, output_file, map_quality, min_cpg, methy_threshold, unmethy_threshold, silent=false))]
pub fn calculate_uxm(
    py: Python<'_>,
    bam_path: PathBuf,
    marker_path: PathBuf,
    output_file: PathBuf,
    map_quality: u8,
    min_cpg: u32,
    methy_threshold: f64,
    unmethy_threshold: f64,
    silent: bool,
) -> PyResult<()> {
    let reader = crate::bed::get_reader(&marker_path)
        .map_err(|e| PyIOError::new_err(format!("uxm: cannot open markers {marker_path:?}: {e}")))?;
    let markers = load_markers(reader)
        .map_err(|e| PyValueError::new_err(format!("uxm: markers {marker_path:?}, {e}")))?;
    if markers.is_empty() {
        return Err(PyValueError::new_err(format!("uxm: markers {marker_path:?} hold no marker")));
    }
    info!("Loaded {} markers from {:?}", markers.len(), marker_path);

    // The BAM and its index, once, before any marker: a BAM that cannot be read fails here.
    let bam_contigs: Vec<(String, u64)> = {
        let bam = bam::IndexedReader::from_path(&bam_path).map_err(|e| {
            PyIOError::new_err(format!("uxm: cannot open {bam_path:?} as an indexed BAM: {e}"))
        })?;
        let header = bam.header();
        header
            .target_names()
            .iter()
            .enumerate()
            .map(|(tid, name)| {
                (String::from_utf8_lossy(name).to_string(), header.target_len(tid as u32).unwrap_or(0))
            })
            .collect()
    };
    let tids = resolve_markers(&bam_contigs, &markers)
        .map_err(|e| PyValueError::new_err(format!("uxm: {e}")))?;
    let thresholds = Thresholds { min_cpg, methy: methy_threshold, unmethy: unmethy_threshold };

    // Progress Bar (hidden when called with silent=true)
    let pb = if silent {
        ProgressBar::hidden()
    } else {
        let pb = ProgressBar::new(markers.len() as u64);
        pb.set_style(ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
            .unwrap()
            .progress_chars("#>-"));
        pb.enable_steady_tick(Duration::from_millis(100));
        pb
    };

    // Release GIL before par_iter to prevent pyo3-log deadlock. One reader per rayon job
    // (`map_init`); collected as a `Result`, in marker order, so any error stops the run.
    let results: Result<Vec<(Counts, Seen)>, String> = py.allow_threads(|| {
        markers
            .par_iter()
            .zip(tids.par_iter())
            .map_init(
                || bam::IndexedReader::from_path(&bam_path),
                |reader, (marker, tid)| {
                    let result = match tid {
                        None => Ok((Counts::default(), Seen::default())),
                        Some(tid) => match reader {
                            Ok(bam) => count_marker(bam, *tid, marker, map_quality, thresholds),
                            Err(e) => Err(format!("cannot reopen {bam_path:?}: {e}")),
                        },
                    };
                    pb.inc(1);
                    result
                },
            )
            .collect()
    });
    pb.finish_with_message("Done!");
    let results = results.map_err(|e| PyIOError::new_err(format!("uxm: {e}")))?;

    if results.iter().all(|(c, _)| c.total() == 0) {
        let seen = results.iter().fold(Seen::default(), |acc, (_, s)| Seen {
            reads: acc.reads + s.reads,
            with_xm: acc.with_xm + s.with_xm,
        });
        return Err(PyValueError::new_err(nothing_classified(
            seen,
            markers.len(),
            map_quality,
            min_cpg,
        )));
    }

    info!("Writing output to {:?}...", output_file);
    let counts: Vec<Counts> = results.iter().map(|(c, _)| *c).collect();
    write_table(&output_file, &markers, &counts)
        .map_err(|e| PyIOError::new_err(format!("uxm: cannot write {output_file:?}: {e}")))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn contigs(names: &[&str]) -> Vec<(String, u64)> {
        names.iter().map(|n| (n.to_string(), 1_000_000)).collect()
    }

    fn marker(chrom: &str, start: u64, end: u64) -> Marker {
        Marker { chrom: chrom.to_string(), start, end }
    }

    #[test]
    fn markers_load_and_skip_blank_and_comment_lines() {
        let bed = "# a header\n\nchr1\t10\t20\tLiver\nchr2\t30\t40\n";
        let got = load_markers(Cursor::new(bed)).unwrap();
        assert_eq!(got, vec![marker("chr1", 10, 20), marker("chr2", 30, 40)]);
    }

    #[test]
    fn a_short_or_unparsable_marker_line_is_an_error_naming_the_line() {
        for (bed, line) in [
            ("chr1\t10\t20\nchr1\t30\n", "line 2"),
            ("chr1\tten\t20\n", "line 1"),
            ("chr1\t10\t20\nchr1\t30\tforty\n", "line 2"),
            ("chr1\t20\t20\n", "line 1"),
            ("chr1\t30\t20\n", "line 1"),
        ] {
            let err = load_markers(Cursor::new(bed)).unwrap_err();
            assert!(err.contains(line), "{bed:?}: {err}");
        }
    }

    #[test]
    fn markers_resolve_by_exact_name_then_the_other_chr_spelling() {
        let markers = [marker("chr1", 0, 5), marker("2", 0, 5), marker("chr9", 0, 5)];
        let got = resolve_markers(&contigs(&["1", "chr2"]), &markers).unwrap();
        assert_eq!(got, vec![Some(0), Some(1), None]);
        let exact = resolve_markers(&contigs(&["chr1", "1"]), &[marker("1", 0, 5)]).unwrap();
        assert_eq!(exact, vec![Some(1)], "an exact name wins over the other spelling");
    }

    #[test]
    fn markers_none_of_which_are_in_the_bam_are_an_error() {
        let err = resolve_markers(&contigs(&["chrUn"]), &[marker("chr1", 0, 5)]).unwrap_err();
        assert!(err.contains("chr1") && err.contains("chrUn"), "{err}");
    }

    #[test]
    fn a_read_is_classified_by_its_cpg_calls() {
        let t = Thresholds { min_cpg: 1, methy: 0.75, unmethy: 0.25 };
        assert_eq!(classify_xm(b"..Z.Z.ZZ", t), Some(Class::M));
        assert_eq!(classify_xm(b"zz.z.hhx", t), Some(Class::U));
        assert_eq!(classify_xm(b"ZZzz", t), Some(Class::X));
        assert_eq!(classify_xm(b"..hHxX..", t), None, "no CpG call");
        let two = Thresholds { min_cpg: 2, ..t };
        assert_eq!(classify_xm(b"Z", two), None, "fewer CpG calls than min_cpg");
    }

    #[test]
    fn a_marker_with_no_classified_read_is_written_empty_not_zero() {
        assert_eq!(table_row("chr1:0-5", Counts::default()), "chr1:0-5\t0\tNaN\tNaN\tNaN");
        let c = Counts { u: 1, x: 0, m: 3 };
        assert_eq!(table_row("chr1:0-5", c), "chr1:0-5\t4\t0.250000\t0.000000\t0.750000");
    }

    #[test]
    fn a_run_that_classifies_nothing_says_why() {
        let none = nothing_classified(Seen::default(), 3, 20, 1);
        assert!(none.contains("no read") && none.contains("mapq >= 20"), "{none}");
        let untagged = nothing_classified(Seen { reads: 5, with_xm: 0 }, 3, 20, 1);
        assert!(untagged.contains("(an XM:Z tag)") && untagged.contains("5 reads"), "{untagged}");
        let few = nothing_classified(Seen { reads: 5, with_xm: 4 }, 3, 20, 2);
        assert!(few.contains("4 reads") && few.contains("2 or more"), "{few}");
        assert!(few.contains("XM:Z"), "{few}");
    }
}
