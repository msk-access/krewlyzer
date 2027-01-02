//! Unified Single-Pass Engine for krewlyzer
//! 
//! This module coordinates the parallel processing of fragments through multiple "Consumers" (FSC, FSR, WPS, etc).
//! It uses Rayon for Map-Reduce parallelism.

use rayon::prelude::*;
use anyhow::{bail, Result};
use std::path::Path;
use std::io::BufRead;

use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;

use crate::bed::{Fragment, ChromosomeMap, NO_GC, NO_GC_COUNT};
use crate::contigs::norm_chrom;
use crate::gc_model::DEFAULT_TRIM_K;

/// Trait for any consumer that wants to process fragments
/// 
/// Consumers must be thread-safe (Send + Sync + Clone).
/// Each piece of a chunk (`PIECE_LEN`) is folded into a clone of the consumer, on one thread,
/// and the pieces are merged into the result in order.
pub trait FragmentConsumer: Send + Sync + Clone {
    /// Name of the consumer (for logging)
    fn name(&self) -> &str;

    /// Process a single fragment.
    /// This is called in a tight loop, so it must be fast.
    /// The consumer should update its internal state (counters, histograms, etc).
    fn consume(&mut self, fragment: &Fragment);

    /// Merge results from another consumer.
    /// `other` is the partial result of the next piece of fragments, in input order.
    fn merge(&mut self, other: Self);
}

/// How many fragments each piece of a chunk holds, for the threads to fold. Fixed, not derived
/// from the thread count: each piece is folded in input order on one thread, and the pieces are
/// merged in order, so every floating-point sum a consumer keeps (a GC-weighted count) is taken
/// in an order the input alone decides. A table is then the same bits in every run, on any number
/// of threads. Rayon's own split of a chunk followed work stealing, so those sums were grouped
/// differently in each run and differed in the last bits: two extractions of one BAM wrote
/// different tables.
/// Each piece costs a clone of the consumer and a merge: at 8,192, 8 and 12 threads counted 8
/// million fragments fastest of 4,096, 8,192 and 16,384, and one thread was no slower than before.
const PIECE_LEN: usize = 8_192;

/// The Main Engine
pub struct FragmentAnalyzer<C: FragmentConsumer> {
    consumer_template: C,
    chunk_size: usize,
}

impl<C: FragmentConsumer> FragmentAnalyzer<C> {
    pub fn new(consumer: C, chunk_size: usize) -> Self {
        Self {
            consumer_template: consumer,
            chunk_size,
        }
    }

    /// Process the BED file in parallel
    /// 
    /// # Arguments
    /// * `bed_path` - Path to the input BED.gz file
    /// * `chrom_map` - Chromosome ID mapping
    /// * `silent` - If true, hide progress bar (for use in wrapper/run-all)
    ///
    /// # Errors
    /// A fragment file that cannot be read to the end: counting the fragments before the damage
    /// would write every table for part of the sample, as if it were all of it. And one with a line
    /// that is not a fragment as extraction writes it, as a BED from before the GC count has.
    pub fn process_file(&self, bed_path: &Path, chrom_map: &mut ChromosomeMap, silent: bool) -> Result<C> {
        let mut reader = crate::bed::get_reader(bed_path)?;
        
        let mut final_consumer = self.consumer_template.clone();
        
        // Progress Bar (Spinner since total count unknown without full scan)
        // Use hidden bar when called from wrapper to avoid double progress
        let pb = if silent {
            ProgressBar::hidden()
        } else {
            let pb = ProgressBar::new_spinner();
            pb.set_style(ProgressStyle::default_spinner()
                .template("{spinner:.green} [{elapsed_precise}] {msg}")
                .unwrap()
                .tick_chars("⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"));
            pb.set_message("Processing fragments...");
            pb.enable_steady_tick(Duration::from_millis(100));
            pb
        };

        // Buffer for current chunk
        let mut fragment_buffer: Vec<Fragment> = Vec::with_capacity(self.chunk_size);
        let mut line_buf = String::new();
        let mut total_processed: u64 = 0;
        let mut line_number: u64 = 0;

        loop {
            fragment_buffer.clear();
            
            // Fill chunk
            for _ in 0..self.chunk_size {
                line_buf.clear();
                match reader.read_line(&mut line_buf) {
                    Ok(0) => break, // EOF
                    Ok(_) => {
                        line_number += 1;
                        let line = line_buf.trim_end_matches(['\n', '\r']);
                        if line.is_empty() { continue; }
                        match parse_line(line, chrom_map) {
                            Ok(fragment) => fragment_buffer.push(fragment),
                            Err(what) => bail!(
                                "{}, line {line_number}: {what}. It is not a fragment as this version's \
                                 extraction writes it: extract the sample again",
                                crate::bed::shown(bed_path)
                            ),
                        }
                    },
                    Err(e) => bail!(
                        "{} cannot be read past its first {} fragments ({:?}): it is damaged or \
                         cut short there, so its fragments cannot all be counted",
                        crate::bed::shown(bed_path),
                        total_processed + fragment_buffer.len() as u64,
                        e.kind()
                    ),
                }
            }
            
            if fragment_buffer.is_empty() {
                break;
            }
            
            let chunk_len = fragment_buffer.len() as u64;

            // Each piece folded in parallel, and merged in input order (`PIECE_LEN`).
            let pieces: Vec<C> = fragment_buffer
                .par_chunks(PIECE_LEN)
                .map(|piece| {
                    let mut consumer = self.consumer_template.clone();
                    for fragment in piece {
                        consumer.consume(fragment);
                    }
                    consumer
                })
                .collect();
            for piece in pieces {
                final_consumer.merge(piece);
            }
            
            // Update Progress
            total_processed += chunk_len;
            pb.set_message(format!("Processed {} fragments...", total_processed));
        }
        
        pb.finish_with_message(format!("Done! Processed {} fragments.", total_processed));
        
        Ok(final_consumer)
    }
}

/// The fragment on one line of the BED, or what is wrong with the line.
fn parse_line(line: &str, chrom_map: &mut ChromosomeMap) -> Result<Fragment, String> {
    let fields: Vec<&str> = line.split('\t').collect();
    let &[chrom, start, end, gc, gc_count, captured] = fields.as_slice() else {
        return Err(format!("it has {} columns, not 6", fields.len()));
    };
    let start: u64 = start.parse().map_err(|_| "its start is not a whole number")?;
    let end = end.parse().ok().filter(|&end: &u64| end >= start).ok_or("its end is not a whole number from its start on")?;
    let length = end - start;
    let gc = match gc {
        NO_GC => None,
        gc => Some(gc.parse().ok().filter(|gc| (0.0..=1.0).contains(gc)).ok_or("its GC fraction is not from 0 to 1")?),
    };
    let gc_count = match gc_count {
        NO_GC_COUNT => None,
        // No more than the bases that are counted.
        n => Some(n.parse().ok().filter(|&n| u64::from(n) + 2 * u64::from(DEFAULT_TRIM_K) <= length)
            .ok_or("its GC count is not a whole number of the bases counted")?),
    };
    let captured = match captured {
        "0" => false,
        "1" => true,
        _ => return Err("it does not say with 0 or 1 whether it is on a captured repeat".to_string()),
    };
    // The contig by the rule every region and targets reader names it with.
    let chrom_id = chrom_map.get_id(norm_chrom(chrom));
    Ok(Fragment { chrom_id, start, end, length, gc, gc_count, captured })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bed::test_beds::{self, fragments, N_REGIONS};
    use std::io::Write;

    /// Sums each fragment's GC, and counts the fragments. Floating-point addition is not
    /// associative, so the sum's bits say how the fragments were grouped into partial sums; the
    /// count says each fragment was counted once.
    #[derive(Clone, Default)]
    struct GcSum {
        sum: f64,
        fragments: u64,
    }

    impl FragmentConsumer for GcSum {
        fn name(&self) -> &str {
            "gc_sum"
        }
        fn consume(&mut self, fragment: &Fragment) {
            self.sum += fragment.gc.unwrap_or(0.0);
            self.fragments += 1;
        }
        fn merge(&mut self, other: Self) {
            self.sum += other.sum;
            self.fragments += other.fragments;
        }
    }

    fn summed_on(threads: usize, bed: &Path) -> GcSum {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                FragmentAnalyzer::new(GcSum::default(), 100_000)
                    .process_file(bed, &mut ChromosomeMap::new(), true)
                    .unwrap()
            })
    }

    /// A GC-weighted table was not the same bits from one run to the next: each chunk was split
    /// among the threads as they stole work, so its sums were grouped differently every time, and
    /// two extractions of one BAM wrote different tables.
    #[test]
    fn the_result_is_the_same_bits_on_any_number_of_threads() {
        // More fragments than one chunk holds, with GC values spread over [0, 1). Every chunk
        // ends in a partial piece.
        const FRAGMENTS: u64 = 250_000;
        let mut bed = tempfile::NamedTempFile::new().unwrap();
        for i in 0..FRAGMENTS {
            let gc = ((i * 2_654_435_761) % 1_000_003) as f64 / 1_000_003.0;
            writeln!(bed, "chr1\t{}\t{}\t{}\t.\t0", i * 10, i * 10 + 167, gc).unwrap();
        }
        bed.flush().unwrap();
        let one = summed_on(1, bed.path());
        for threads in [1, 2, 3, 8] {
            let summed = summed_on(threads, bed.path());
            assert_eq!(summed.fragments, FRAGMENTS, "{threads} threads");
            assert_eq!(summed.sum.to_bits(), one.sum.to_bits(), "{threads} threads");
        }
    }

    /// The fragments the engine counts in `path`, in chunks smaller than the file.
    fn count(path: &Path) -> Result<u64> {
        let analyzer = FragmentAnalyzer::new(GcSum::default(), 1_000);
        Ok(analyzer.process_file(path, &mut ChromosomeMap::new(), true)?.fragments)
    }

    #[test]
    fn every_fragment_of_a_whole_file_is_counted_in_each_encoding() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path(), &fragments(N_REGIONS)) {
            assert_eq!(count(&path).unwrap(), N_REGIONS as u64, "{}", test_beds::name(&path));
        }
    }

    /// A fragment file read short is counted as a smaller sample: every table is written, and
    /// nothing says that part of the sample is missing. The error is all a caller passes on
    /// (`e.to_string()`), so it must name the file itself.
    #[test]
    fn a_fragment_file_it_cannot_read_to_the_end_is_an_error_naming_it() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path(), &fragments(N_REGIONS)).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match count(path) {
                Ok(n) => Some(format!("{}: counted {} of {} fragments, without an error",
                                      name, n, N_REGIONS)),
                Err(e) if !e.to_string().contains(name) =>
                    Some(format!("{}: the error does not name the file: {}", name, e)),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    /// A line extraction did not write says nothing of its fragment's GC: read as GC 0, or left out,
    /// it would change the sample without a word. A BED from before the GC count, or before the captured repeats, is such a file.
    #[test]
    fn a_line_that_cannot_be_read_is_an_error_naming_it() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("S.bed");
        let good = "chr1\t100\t267\t0.4500\t66\t0";
        let read = |line: &str| {
            std::fs::write(&path, format!("{good}\n{line}\n{good}\n")).unwrap();
            count(&path).map_err(|e| e.to_string())
        };
        for (line, want) in [(good, 3), ("chr1\t100\t267\t0.4500\t.\t0", 3), ("chr1\t100\t267\tNA\t.\t1", 3), ("", 2)] {
            assert_eq!(read(line), Ok(want), "{line:?}");
        }
        let mut wrong = Vec::new();
        for (line, what) in [
            ("chr1\t100\t267\t0.4500\t66", "5 columns"),
            ("chr1\t100\t267\t0.4500\t66\t0\t1.0", "7 columns"),
            ("chr1\t100\t267\t0.4500\t66\t", "captured repeat"),
            ("chr1\t100\t267\t0.4500\t66\t2", "captured repeat"),
            ("chr1\tx\t267\t0.4500\t66\t0", "start"),
            ("chr1\t100\t-1\t0.4500\t66\t0", "end"),
            ("chr1\t100\t99\t0.4500\t66\t0", "end"),
            ("chr1\t100\t267\tabc\t66\t0", "GC fraction"),
            ("chr1\t100\t267\t\t66\t0", "GC fraction"),
            ("chr1\t100\t267\tNaN\t66\t0", "GC fraction"),
            ("chr1\t100\t267\t1.5\t66\t0", "GC fraction"),
            ("chr1\t100\t267\t0.4500\tx\t0", "GC count"),
            ("chr1\t100\t267\t0.4500\t-1\t0", "GC count"),
            ("chr1\t100\t267\t0.4500\t\t0", "GC count"),
            ("chr1\t100\t267\t0.4500\t0.45\t0", "GC count"),
            ("chr1\t100\t267\t0.4500\t148\t0", "GC count"), // of the 147 bases that are counted
        ] {
            match read(line) {
                Ok(n) => wrong.push(format!("{line:?}: read as {n} fragments, without an error")),
                Err(e) if ["S.bed", "line 2", what, "extract the sample again"].iter().all(|said| e.contains(said)) => {}
                Err(e) => wrong.push(format!("{line:?}: {e}")),
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }
}
