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

use crate::bed::{Fragment, ChromosomeMap};

/// Trait for any consumer that wants to process fragments
/// 
/// Consumers must be thread-safe (Send + Sync + Clone).
/// Each thread gets a clone of the consumer to maintain thread-local state.
/// At the end, thread-local consumers are merged.
pub trait FragmentConsumer: Send + Sync + Clone {
    /// Name of the consumer (for logging)
    fn name(&self) -> &str;

    /// Process a single fragment.
    /// This is called in a tight loop, so it must be fast.
    /// The consumer should update its internal state (counters, histograms, etc).
    fn consume(&mut self, fragment: &Fragment);

    /// Merge results from another consumer (thread-local reduction).
    /// `other` is the partial result from another thread.
    fn merge(&mut self, other: Self);
}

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
    /// would write every table for part of the sample, as if it were all of it.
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
        
        loop {
            fragment_buffer.clear();
            
            // Fill chunk
            for _ in 0..self.chunk_size {
                line_buf.clear();
                match reader.read_line(&mut line_buf) {
                    Ok(0) => break, // EOF
                    Ok(_) => {
                        let line = line_buf.trim_end();
                        if line.is_empty() { continue; }
                        
                        // Parse fragment
                        if let Some(frag) = parse_line(line, chrom_map) {
                            fragment_buffer.push(frag);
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

            // Process chunk in parallel using Rayon's `fold` + `reduce` pattern
            let chunk_consumer = fragment_buffer.par_iter()
                .fold(
                    || self.consumer_template.clone(), // Init thread-local consumer from template
                    |mut c, frag| {
                        c.consume(frag);
                        c
                    }
                )
                .reduce(
                    || self.consumer_template.clone(), // Identity?
                    // Actually reduce expects (A, A) -> A.
                    // If we use reduce, we need a way to combine.
                    |mut a, b| {
                        a.merge(b);
                        a
                    }
                );
            
            // Merge chunk result into final result
            final_consumer.merge(chunk_consumer);
            
            // Update Progress
            total_processed += chunk_len;
            pb.set_message(format!("Processed {} fragments...", total_processed));
        }
        
        pb.finish_with_message(format!("Done! Processed {} fragments.", total_processed));
        
        Ok(final_consumer)
    }
}

fn parse_line(line: &str, chrom_map: &mut ChromosomeMap) -> Option<Fragment> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 4 { return None; }
    
    let chrom_str = fields[0];
    let start: u64 = fields[1].parse().ok()?;
    let end: u64 = fields[2].parse().ok()?;
    let gc: f64 = fields[3].parse().unwrap_or(0.0);
    
    let length = end.saturating_sub(start);
    
    // Normalize chromosome (remove "chr" if needed? Or let Consumer handle logic?)
    // Best to normalize globally here.
    let chrom_norm = chrom_str.trim_start_matches("chr");
    
    let chrom_id = chrom_map.get_id(chrom_norm);
    
    Some(Fragment {
        chrom_id,
        start,
        end,
        length,
        gc,
        weight: 1.0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bed::test_beds::{self, N_REGIONS};

    /// Counts the fragments it is given.
    #[derive(Clone, Default)]
    struct Count(u64);

    impl FragmentConsumer for Count {
        fn name(&self) -> &str { "count" }
        fn consume(&mut self, _fragment: &Fragment) { self.0 += 1; }
        fn merge(&mut self, other: Self) { self.0 += other.0; }
    }

    /// The fragments the engine counts in `path`, in chunks smaller than the file.
    fn count(path: &Path) -> Result<u64> {
        let analyzer = FragmentAnalyzer::new(Count::default(), 1_000);
        Ok(analyzer.process_file(path, &mut ChromosomeMap::new(), true)?.0)
    }

    #[test]
    fn every_fragment_of_a_whole_file_is_counted_in_each_encoding() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path()) {
            assert_eq!(count(&path).unwrap(), N_REGIONS as u64, "{}", test_beds::name(&path));
        }
    }

    /// A fragment file read short is counted as a smaller sample: every table is written, and
    /// nothing says that part of the sample is missing. The error is all a caller passes on
    /// (`e.to_string()`), so it must name the file itself.
    #[test]
    fn a_fragment_file_it_cannot_read_to_the_end_is_an_error_naming_it() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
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
}
