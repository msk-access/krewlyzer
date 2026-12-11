//! Fragment Size Distribution (FSD) calculation
//!
//! Computes fragment size histograms per chromosome arm for cancer biomarker analysis.
//! Key features:
//! - **Size bins**: 65bp to 400bp (1bp resolution)
//! - **Arm-level aggregation**: Separate histograms for p/q arms
//! - **GC correction**: Per-fragment weight adjustment via correction factors
//! - **Panel mode**: On-target and off-target split outputs
//!
//! Output: TSV with rows=arms (e.g., chr1p, chr1q), columns=fragment counts per size.

use pyo3::prelude::*;
use std::path::PathBuf;
use std::fs::File;
use std::io::{BufRead, Write};
use std::collections::HashMap;
use crate::bed;
use crate::output_utils::fmt6;
use log::{debug, info, warn};


/// Calculate Fragment Size Distribution (FSD)
/// 
/// # Arguments
/// * `bed_path` - Path to the input .bed.gz file (from motif)
/// * `arms_path` - Path to the chromosome arms BED file
/// * `output_path` - Path to the output TSV file
/// * `target_regions` - Optional path to target regions BED for panel mode
#[pyfunction]
#[pyo3(signature = (bed_path, arms_path, output_path, target_regions=None))]
pub fn calculate_fsd(
    bed_path: PathBuf,
    arms_path: PathBuf,
    output_path: PathBuf,
    target_regions: Option<PathBuf>,
) -> PyResult<()> {
    // 1. Parse Arms
    let regions = parse_regions_file(&arms_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

    // 2. Setup Engine
    let mut chrom_map = ChromosomeMap::new();
    
    // Load target regions if provided (panel mode)
    let target_tree = if let Some(ref target_path) = target_regions {
        info!("Panel mode: loading target regions from {:?}", target_path);
        let tree = load_target_regions(target_path.as_path(), &mut chrom_map)
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        Some(Arc::new(tree))
    } else {
        None
    };
    
    let consumer = FsdConsumer::new(regions, &mut chrom_map, None, target_tree);
    
    // 3. Process
    let analyzer = FragmentAnalyzer::new(consumer, 100_000);
    let final_consumer = analyzer.process_file(&bed_path, &mut chrom_map, false)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
        
    // 4. Write Output
    final_consumer.write_output(&output_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

    Ok(())
}

use crate::bed::{Fragment, ChromosomeMap, Region};
use crate::engine::{FragmentConsumer, FragmentAnalyzer};
use std::sync::Arc;
use std::path::Path;
use anyhow::{Result, Context};
use coitrees::{COITree, IntervalNode, IntervalTree};

use crate::gc_correction::CorrectionFactors;

/// FSD Consumer with on-target/off-target split support
/// 
/// When target_regions are provided (panel data like MSK-ACCESS),
/// fragments are split into two separate histograms:
/// - Off-target: Unbiased global signal (written to main output)
/// - On-target: Capture-biased local signal (written to .ontarget.tsv)
#[derive(Clone)]
pub struct FsdConsumer {
    // Shared state
    trees: Arc<HashMap<u32, COITree<usize, u32>>>,
    regions: Arc<Vec<Region>>,
    factors: Option<Arc<CorrectionFactors>>,
    
    // Target regions for on/off-target split (panel data)
    target_tree: Option<Arc<HashMap<u32, COITree<(), u32>>>>,
    
    // Thread-local state: 67 bins (65-400, step 5)
    // Off-target histograms (default output)
    histograms_off: Vec<Vec<f64>>, 
    totals_off: Vec<f64>,
    
    // On-target histograms (only populated if target_tree is Some)
    histograms_on: Vec<Vec<f64>>,
    totals_on: Vec<f64>,
}

impl FsdConsumer {
    pub fn new(
        regions: Vec<Region>, 
        chrom_map: &mut ChromosomeMap, 
        factors: Option<Arc<CorrectionFactors>>,
        target_regions: Option<Arc<HashMap<u32, COITree<(), u32>>>>
    ) -> Self {
        let mut nodes_by_chrom: HashMap<u32, Vec<IntervalNode<usize, u32>>> = HashMap::new();
        let n_regions = regions.len();
        
        for (i, region) in regions.iter().enumerate() {
            // Map chromosome
            let chrom_norm = region.chrom.trim_start_matches("chr");
            let chrom_id = chrom_map.get_id(chrom_norm);
            
            // Add to tree
            let start = region.start as u32;
            let end = region.end as u32; 
            let end_closed = if end > start { end - 1 } else { start };
            
            nodes_by_chrom.entry(chrom_id).or_default().push(
                IntervalNode::new(start as i32, end_closed as i32, i)
            );
        }
        
        let mut trees = HashMap::new();
        for (chrom_id, nodes) in nodes_by_chrom {
            trees.insert(chrom_id, COITree::new(&nodes));
        }
        
        Self {
            trees: Arc::new(trees),
            regions: Arc::new(regions),
            factors,
            target_tree: target_regions,
            histograms_off: vec![vec![0.0; 67]; n_regions],
            totals_off: vec![0.0; n_regions],
            histograms_on: vec![vec![0.0; 67]; n_regions],
            totals_on: vec![0.0; n_regions],
        }
    }
    
    /// Check if fragment overlaps any target region
    fn is_on_target(&self, fragment: &Fragment) -> bool {
        if let Some(ref target_tree) = self.target_tree {
            if let Some(tree) = target_tree.get(&fragment.chrom_id) {
                let start = fragment.start as i32;
                let end_closed = if fragment.end > fragment.start { 
                    (fragment.end - 1) as i32 
                } else { 
                    start 
                };
                
                let mut found = false;
                tree.query(start, end_closed, |_| { found = true; });
                return found;
            }
        }
        false
    }
    
    /// Write histogram to file (raw GC-weighted counts), with optional gzip.
    ///
    /// When `compress` is true, wraps the writer in `flate2::GzEncoder` so
    /// `.tsv.gz` files contain actual gzip data.
    fn write_histogram(&self, histograms: &[Vec<f64>], totals: &[f64], output_path: &Path, compress: bool) -> Result<()> {
        use std::io::BufWriter;
        use flate2::{write::GzEncoder, Compression as GzCompression};

        let file = File::create(output_path)
            .with_context(|| format!("Failed to create output file: {:?}", output_path))?;

        let mut w: Box<dyn Write> = if compress {
            Box::new(GzEncoder::new(BufWriter::new(file), GzCompression::default()))
        } else {
            Box::new(BufWriter::new(file))
        };

        // Header: region + 67 bin columns + total
        let mut header_cols = vec!["region".to_string()];
        for s in (65..400).step_by(5) {
            header_cols.push(format!("{}-{}", s, s + 4));
        }
        header_cols.push("total".to_string());
        writeln!(w, "{}", header_cols.join("\t"))?;
        
        for (i, region) in self.regions.iter().enumerate() {
            let region_str = format!("{}:{}-{}", region.chrom, region.start, region.end);
            let mut row = vec![region_str];
            
            // Output raw GC-weighted counts (not frequencies)
            for count in &histograms[i] {
                row.push(format!("{:.4}", *count));
            }
            row.push(format!("{:.4}", totals[i]));
            
            writeln!(w, "{}", row.join("\t"))?;
        }

        // Flush to finalize gzip stream
        w.flush().context("Flushing FSD histogram writer")?;
        Ok(())
    }
    
    /// Write FSD output in TSV format (delegates to write_output_format).
    ///
    /// # Deprecated
    /// Use `write_output_format(output_path, "tsv", false)` for explicit format control.
    pub fn write_output(&self, output_path: &Path) -> Result<()> {
        self.write_output_format(output_path, "tsv", false)
    }

    /// Write FSD histogram to Parquet (output_utils::write_parquet_batch).
    ///
    /// Schema: region (Utf8) | 65-69 .. 395-399 (Float64 × 67) | total (Float64)
    ///
    /// # Errors
    /// Returns an error if Parquet serialization or I/O fails.
    fn write_parquet_output(&self, histograms: &[Vec<f64>], totals: &[f64], output_path: &Path) -> Result<()> {
        use arrow::array::{ArrayRef, Float64Array, StringArray};
        use arrow::datatypes::{DataType, Field, Schema};
        use crate::output_utils::write_parquet_batch;
        use std::sync::Arc;

        // Build column vectors
        let mut region_col: Vec<String> = Vec::with_capacity(self.regions.len());
        let mut bin_cols: Vec<Vec<f64>> = (0..67).map(|_| Vec::with_capacity(self.regions.len())).collect();
        let mut total_col: Vec<f64> = Vec::with_capacity(self.regions.len());

        for (i, region) in self.regions.iter().enumerate() {
            region_col.push(format!("{}:{}-{}", region.chrom, region.start, region.end));
            for b in 0..67 {
                bin_cols[b].push(histograms[i][b]);
            }
            total_col.push(totals[i]);
        }

        // Build Arrow schema
        let mut fields = vec![Field::new("region", DataType::Utf8, false)];
        for s in (65..400usize).step_by(5) {
            fields.push(Field::new(format!("{}-{}", s, s + 4), DataType::Float64, false));
        }
        fields.push(Field::new("total", DataType::Float64, false));
        let schema = Arc::new(Schema::new(fields));

        // Build Arrow arrays
        let mut arrays: Vec<ArrayRef> = Vec::with_capacity(69);
        arrays.push(Arc::new(StringArray::from(region_col)) as ArrayRef);
        for col in bin_cols {
            arrays.push(Arc::new(Float64Array::from(col)) as ArrayRef);
        }
        arrays.push(Arc::new(Float64Array::from(total_col)) as ArrayRef);

        write_parquet_batch(output_path, Arc::new(Schema::new(schema.fields().to_vec())), arrays)
    }

    /// Write FSD output in the requested format (TSV, Parquet, or both).
    ///
    /// Dispatches between TSV (`write_histogram`) and Parquet (`write_parquet_output`).
    pub fn write_output_format(&self, output_path: &Path, output_format: &str, compress: bool) -> Result<()> {
        use crate::output_utils::{remove_if_present, should_write_tsv, should_write_parquet, tsv_path, validated_output_format};
        let fmt = validated_output_format(output_format);

        debug!("FSD: write_output_format(fmt={}, compress={}) → {:?}", fmt, compress, output_path);

        let total_off: f64 = self.totals_off.iter().sum();
        let total_on: f64 = self.totals_on.iter().sum();

        info!("FSD: {} arms, {:.0} off-target frags, {:.0} on-target frags",
            self.regions.len(), total_off, total_on);

        // Determine output paths.
        // IMPORTANT: Do not use with_extension("") then re-add .tsv — Rust's with_extension()
        // treats anything after the last dot as the extension, so 'test_sample.FSD.tsv'
        // → with_extension("") → 'test_sample.FSD' → with_extension("tsv") → 'test_sample.tsv'
        // (replaces 'FSD' as the extension). Instead, derive Parquet path by replacing .tsv,
        // and use tsv_path(output_path) directly for the TSV write.
        let parquet_path = if output_path.extension().is_some_and(|e| e == "tsv") {
            output_path.with_extension("parquet")
        } else {
            let mut p = output_path.to_path_buf();
            p.set_extension("parquet");
            p
        };
        // TSV path is output_path itself (optionally gzipped)
        let tsv_out = tsv_path(output_path, compress);

        // Off-target
        if should_write_tsv(fmt) {
            self.write_histogram(&self.histograms_off, &self.totals_off, &tsv_out, compress)?;
        }
        if should_write_parquet(fmt) {
            self.write_parquet_output(&self.histograms_off, &self.totals_off, &parquet_path)?;
        }

        // On-target, in panel mode: written when some on-target fragment was counted; otherwise
        // each file this pass would have written is removed, so whichever one is read is this
        // pass's or absent (#143). Other formats' copies are left to the caller.
        if self.target_tree.is_some() {
            // Build on-target paths by inserting '.ontarget' before the final extension
            let stem = output_path
                .file_stem().and_then(|s| s.to_str()).unwrap_or("output");
            let parent = output_path.parent().unwrap_or_else(|| std::path::Path::new("."));
            let on_tsv = tsv_path(&parent.join(format!("{}.ontarget.tsv", stem)), compress);
            let on_parquet = parent.join(format!("{}.ontarget.parquet", stem));
            if total_on > 0.0 {
                if should_write_tsv(fmt) {
                    self.write_histogram(&self.histograms_on, &self.totals_on, &on_tsv, compress)?;
                }
                if should_write_parquet(fmt) {
                    self.write_parquet_output(&self.histograms_on, &self.totals_on, &on_parquet)?;
                }
                info!("FSD on-target: {:?}", on_tsv);
            } else {
                for (wanted, path) in [(should_write_tsv(fmt), &on_tsv), (should_write_parquet(fmt), &on_parquet)] {
                    if wanted && remove_if_present(path)? {
                        // A WARNING naming the file, as Python's for the copies in other formats,
                        // which also says why: the reason lives there alone (`STAGE_UNAVAILABLE`).
                        log::warn!(
                            "FSD on-target: removed {}, which an earlier run left",
                            path.file_name().unwrap_or_default().to_string_lossy()
                        );
                    }
                }
            }
        }

        Ok(())
    }

}

impl FragmentConsumer for FsdConsumer {
    fn name(&self) -> &str {
        "FSD"
    }

    fn consume(&mut self, fragment: &Fragment) {
        // Length check [65, 400)
        let len = fragment.length;
        if (65..400).contains(&len) {
            let bin_idx = ((len - 65) / 5) as usize;
            if bin_idx >= 67 { return; }
            
            if let Some(tree) = self.trees.get(&fragment.chrom_id) {
                let start = fragment.start as i32;
                let end_closed = if fragment.end > fragment.start { 
                    (fragment.end - 1) as i32 
                } else { 
                    start 
                };
                
                // Compute GC weight once
                let gc_pct = (fragment.gc * 100.0).round() as u8;
                let weight = if let Some(ref factors) = self.factors {
                    factors.get_factor(len, gc_pct)
                } else { 1.0 };
                
                // Check if on-target
                let on_target = self.is_on_target(fragment);
                
                tree.query(start, end_closed, |node| {
                    let idx = node.metadata.to_owned();
                    
                    if on_target {
                        if let Some(hist) = self.histograms_on.get_mut(idx) {
                            hist[bin_idx] += weight;
                            self.totals_on[idx] += weight;
                        }
                    } else if let Some(hist) = self.histograms_off.get_mut(idx) {
                        hist[bin_idx] += weight;
                        self.totals_off[idx] += weight;
                    }
                });
            }
        }
    }

    fn merge(&mut self, other: Self) {
        for i in 0..self.histograms_off.len() {
            for (my_bin, other_bin) in self.histograms_off[i].iter_mut().zip(other.histograms_off[i].iter()) {
                *my_bin += *other_bin;
            }
            self.totals_off[i] += other.totals_off[i];
            
            for (my_bin, other_bin) in self.histograms_on[i].iter_mut().zip(other.histograms_on[i].iter()) {
                *my_bin += *other_bin;
            }
            self.totals_on[i] += other.totals_on[i];
        }
    }
}

/// Parse Arms/Regions file (Chrom Start End) - supports both plain and BGZF-compressed
pub fn parse_regions_file(path: &Path) -> Result<Vec<Region>> {
    let reader = bed::get_reader(path)?;
    
    let mut regions = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if let Some(region) = parse_region_line(&line) {
            regions.push(region);
        }
    }
    Ok(regions)
}

/// Parse a single region line
fn parse_region_line(line: &str) -> Option<Region> {
    let line = line.trim();
    if line.is_empty() || line.starts_with('#') {
        return None;
    }
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 3 {
        return None;
    }
    let chrom = fields[0].to_string();
    let start: u64 = fields[1].parse().ok()?;
    let end: u64 = fields[2].parse().ok()?;
    Some(Region::new(chrom, start, end))
}

/// Build target regions tree from BED file
/// Used for on/off-target split in panel data
pub fn load_target_regions(path: &Path, chrom_map: &mut ChromosomeMap) -> Result<HashMap<u32, COITree<(), u32>>> {
    let reader = bed::get_reader(path)?;
    let mut nodes_by_chrom: HashMap<u32, Vec<IntervalNode<(), u32>>> = HashMap::new();
    
    for line in reader.lines() {
        let line = line?;
        if let Some(region) = parse_region_line(&line) {
            let chrom_norm = region.chrom.trim_start_matches("chr");
            let chrom_id = chrom_map.get_id(chrom_norm);
            
            let start = region.start as i32;
            let end_closed = if region.end > region.start { 
                (region.end - 1) as i32 
            } else { 
                start 
            };
            
            nodes_by_chrom.entry(chrom_id).or_default().push(
                IntervalNode::new(start, end_closed, ())
            );
        }
    }
    
    let mut trees = HashMap::new();
    for (chrom_id, nodes) in nodes_by_chrom {
        trees.insert(chrom_id, COITree::new(&nodes));
    }
    
    info!("Loaded {} target region chromosomes", trees.len());
    Ok(trees)
}

// =============================================================================
// PON Log-Ratio Normalization (High-Performance Rust Implementation)
// =============================================================================

/// FSD baseline for a single chromosome arm.
///
/// Moved here verbatim when `pon_model.rs` was deleted. That module held one
/// `PonModel` loader with no callers -- blind to `large_string`, so it would
/// have read zero rows from any shipped PON had anything called it -- plus
/// these two structs, which were the only part of it with a consumer. They
/// live beside that consumer now.
#[derive(Debug, Clone)]
pub struct FsdArmBaseline {
    pub size_bins: Vec<i32>,
    pub expected: Vec<f64>,
    pub std: Vec<f64>,
}

impl FsdArmBaseline {
    /// Interpolate the expected value for a size.
    pub fn get_expected(&self, size: i32) -> f64 {
        if self.size_bins.is_empty() || self.expected.is_empty() {
            return 0.0;
        }

        // Linear interpolation
        if size <= self.size_bins[0] {
            return self.expected[0];
        }
        if size >= *self.size_bins.last().unwrap() {
            return *self.expected.last().unwrap();
        }

        for i in 0..self.size_bins.len() - 1 {
            if size >= self.size_bins[i] && size < self.size_bins[i + 1] {
                let t = (size - self.size_bins[i]) as f64
                    / (self.size_bins[i + 1] - self.size_bins[i]) as f64;
                return self.expected[i] + t * (self.expected[i + 1] - self.expected[i]);
            }
        }
        0.0
    }

    /// Interpolate the spread at a size, mirroring [`Self::get_expected`].
    ///
    /// NaN, not a substituted 1.0, when there is no sigma to report. The
    /// caller gates on `std > 0.0`, which is false for NaN, so an unmeasurable
    /// spread drops out of `pon_stability` instead of contributing a
    /// confident-looking 1.0 -- which with the 0.01 floor would read as a
    /// stability of 0.990, a specific and entirely fabricated number.
    pub fn get_std(&self, size: i32) -> f64 {
        // The loader pushes and sorts all three vectors together, so they are
        // parallel by construction. Checked anyway: indexing `std[i + 1]` off
        // a shorter vector would panic inside a per-arm loop, and the cost of
        // the check is one comparison per lookup.
        if self.size_bins.is_empty() || self.std.len() != self.size_bins.len() {
            return f64::NAN;
        }
        if size <= self.size_bins[0] {
            return self.std[0];
        }
        if size >= *self.size_bins.last().unwrap() {
            return *self.std.last().unwrap();
        }
        for i in 0..self.size_bins.len() - 1 {
            if size >= self.size_bins[i] && size < self.size_bins[i + 1] {
                let t = (size - self.size_bins[i]) as f64
                    / (self.size_bins[i + 1] - self.size_bins[i]) as f64;
                return self.std[i] + t * (self.std[i + 1] - self.std[i]);
            }
        }
        f64::NAN
    }
}

/// FSD baseline model containing per-arm statistics.
#[derive(Debug, Clone, Default)]
pub struct FsdBaseline {
    pub arms: HashMap<String, FsdArmBaseline>,
}

impl FsdBaseline {
    /// Get (expected, std) for an arm at a given size.
    ///
    /// Both are interpolated *at that size*. The sigma used to be
    /// `std.first().copied().unwrap_or(1.0)` -- the first size bin's spread,
    /// returned for every size asked for, and 1.0 when there was none.
    ///
    /// It reaches the output through `pon_stability`, which averages the
    /// sigmas it is handed. Measured on the shipped xs1 all-unique PON: sigma
    /// varies 41.6x (median) across the 67 size bins of an arm, up to 56.4x,
    /// so every arm was handed 67 copies of bin 0's value. `pon_stability`
    /// came out wrong by a median of 4709% on all 41 arms.
    ///
    /// Nothing could have caught it downstream: the column was present,
    /// finite, and varied by arm, so it passed every schema check and the
    /// anti-degeneracy assertion alike.
    pub fn get_stats(&self, arm: &str, size: i32) -> Option<(f64, f64)> {
        self.arms
            .get(arm)
            .map(|baseline| (baseline.get_expected(size), baseline.get_std(size)))
    }
}


/// Apply PON log-ratio normalization to FSD TSV file.
/// 
/// Reads raw FSD counts, computes log2(sample / PON_expected) with pseudocount,
/// and writes enriched output with log-ratio columns.
/// 
/// # Arguments
/// * `fsd_input_path` - Path to raw FSD.tsv from calculate_fsd
/// * `pon_parquet_path` - Path to PON .parquet file containing fsd_baseline
/// * `output_path` - Output path for normalized FSD (optional, defaults to input)
/// 
/// # Returns
/// * Number of arms processed
/// 
/// # Performance
/// 10-50x faster than Python iterrows() implementation
#[pyfunction]
#[pyo3(signature = (fsd_input_path, pon_parquet_path, output_path=None, baseline_table=None))]
pub fn apply_pon_logratio(
    fsd_input_path: PathBuf,
    pon_parquet_path: PathBuf,
    output_path: Option<PathBuf>,
    baseline_table: Option<String>,
) -> PyResult<usize> {
    let table_name = baseline_table.as_deref().unwrap_or("fsd_baseline");
    info!("FSD PON log-ratio: using baseline '{}' from {:?}", table_name, pon_parquet_path);
    
    // 1. Load FSD baseline from PON parquet
    let fsd_baseline = load_fsd_baseline_from_parquet(&pon_parquet_path, table_name)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to load FSD baseline: {}", e)
        ))?;
    
    if fsd_baseline.arms.is_empty() {
        info!("FSD PON: No FSD baseline found in PON, skipping normalization");
        return Ok(0);
    }
    
    info!("FSD PON: Loaded baseline for {} arms", fsd_baseline.arms.len());
    
    // 2. Read input FSD TSV
    let input_file = File::open(&fsd_input_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to open FSD input: {}", e)
        ))?;
    let reader = std::io::BufReader::new(input_file);
    
    // Parse header and data
    let mut lines: Vec<String> = Vec::new();
    for line in reader.lines() {
        lines.push(line.map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?);
    }
    
    if lines.is_empty() {
        return Ok(0);
    }
    
    // Parse header
    let header_line = &lines[0];
    let headers: Vec<&str> = header_line.split('\t').collect();
    
    // Columns this function itself produced on an earlier run.
    //
    // Dropped, not carried through, so normalising twice gives the same answer
    // as normalising once. It previously did not: the bin matcher accepted any
    // header whose text before the first '-' parsed as an integer, so
    // "65-69_logR" matched as bin 65 and each run appended a fresh set of
    // log-ratios *and* log-ratios of the previous log-ratios. Measured on a
    // real 67-bin sample: 69 columns raw, 137 after one pass, 273 after two,
    // with every `_logR` name repeated and pandas writing them back out as
    // `_logR.1` / `_logR.2`. The correct answer was in the file three times
    // with no way to tell which, and `read_csv` takes the first -- the oldest.
    //
    // A log-ratio of a log-ratio is never the intent, so consuming our own
    // output is always a mistake rather than a mode worth supporting.
    let is_derived = |h: &str| h.ends_with("_logR") || h == "pon_stability";
    let carried: Vec<usize> = headers.iter().enumerate()
        .filter(|(_, h)| !is_derived(h))
        .map(|(i, _)| i)
        .collect();
    let n_dropped = headers.len() - carried.len();
    if n_dropped > 0 {
        info!(
            "FSD PON: input already carries {} derived column(s) from an \
             earlier run; replacing them rather than appending again",
            n_dropped
        );
    }

    // A size bin is exactly "{start}-{end}", both integers. Matching merely on
    // "digits before a dash" is what let the derived columns in.
    let bin_indices: Vec<(usize, i32)> = carried.iter()
        .filter_map(|&i| {
            let h = headers[i];
            let (start, end) = h.split_once('-')?;
            let start: i32 = start.parse().ok()?;
            end.parse::<i32>().ok()?;
            Some((i, start))
        })
        .collect();

    info!("FSD PON: Found {} size bin columns", bin_indices.len());
    
    // 3. Process each arm row
    let output_path = output_path.unwrap_or(fsd_input_path.clone());
    let out_file = File::create(&output_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to create output file: {}", e)
        ))?;
    let mut writer = std::io::BufWriter::new(out_file);
    
    // Write extended header, from the carried columns only
    let mut new_headers = carried.iter().map(|&i| headers[i].to_string()).collect::<Vec<_>>();
    for (_, size) in &bin_indices {
        new_headers.push(format!("{}-{}_logR", size, size + 4));
    }
    new_headers.push("pon_stability".to_string());
    writeln!(writer, "{}", new_headers.join("\t"))
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
    
    let mut arms_processed = 0;
    let pseudocount = 1.0_f64;
    
    for line in lines.iter().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.is_empty() {
            continue;
        }
        
        let arm = fields[0];
        let mut new_row = carried.iter()
            .map(|&i| fields.get(i).unwrap_or(&"").to_string())
            .collect::<Vec<_>>();
        
        // Compute log-ratios for each bin
        //
        // Coefficients of variation, not raw sigmas -- see the stability score
        // below for why.
        let mut cvs: Vec<f64> = Vec::new();
        
        for (col_idx, size) in &bin_indices {
            let sample_val: f64 = fields.get(*col_idx)
                .and_then(|v| v.parse().ok())
                .unwrap_or(0.0);
            
            // NaN, not 0.0, when there is nothing to compare against.
            //
            // A log-ratio of zero says "this sample sits exactly at the healthy
            // baseline" -- the most confident statement the column can make,
            // asserted precisely where the arm is absent from the baseline or
            // the baseline measured nothing. Same fabrication removed from
            // `zscore_or_nan`, the FSC log2, the FSR ratio and the entropy z.
            let log_ratio = if let Some((expected, std)) = fsd_baseline.get_stats(arm, *size) {
                if std > 0.0 && expected > 0.0 {
                    cvs.push(std / expected);
                }
                if expected > 0.0 {
                    ((sample_val + pseudocount) / (expected + pseudocount)).log2()
                } else {
                    f64::NAN
                }
            } else {
                f64::NAN
            };

            new_row.push(fmt6(log_ratio));
        }
        
        // How tightly the healthy cohort agreed on this arm, in (0, 1].
        //
        // `1 / (1 + mean(CV^2))` over the arm's size bins, where CV is
        // sigma/expected. 1.0 means the donors agreed exactly; smaller means
        // the baseline itself is uncertain there, so read that arm's
        // log-ratios with less confidence.
        //
        // It used to be `1 / (mean(sigma^2) + 0.01)`, an *unnormalised* inverse
        // variance, and that only ever looked sane because it was fed the wrong
        // sigma: `get_stats` returned the first size bin's spread for every
        // size. Once each bin got its own, the true magnitudes showed --
        // FSD sigma is in fragment counts, 111..4573 on xs1 and 947..35961 on
        // xs2 -- so mean(sigma^2) reached 1.6e6 and 8.3e7, the reciprocal came
        // to 6e-7 and 1.2e-8, and at six decimals every arm wrote 0.000000.
        // The 0.01 floor assumed sigma ~ O(1); it never was. Constant down
        // every row is invariant #1's failure, and the gate caught it.
        //
        // Dividing by `expected` is justified rather than convenient: measured
        // on both shipped models, d log(sigma) / d log(expected) is 0.83 and
        // 0.95 -- close to 1, so the spread is between-donor variation rather
        // than Poisson counting noise (which would give 0.5), and the ratio is
        // genuinely scale-free. That is what makes the score comparable across
        // assays: xs1 sits near 0.73, xs2 near 0.92, and the difference says
        // the 21-donor xs2 cohort agrees more tightly than the 47-donor xs1 one.
        //
        // The spread between arms is small -- about 6% -- but it is real, not
        // estimation noise: splitting an arm's bins into odd and even halves
        // and scoring each separately gives a split-half correlation of 0.834
        // (xs1) and 0.997 (xs2), a full-length reliability of 0.91 and 0.999.
        //
        // No floor is needed: `1 + mean(CV^2)` is at least 1, so the score
        // cannot blow up, and NaN still means no sigma was measurable at all.
        let stability = if !cvs.is_empty() {
            let mean_cv_sq = cvs.iter().map(|c| c * c).sum::<f64>() / cvs.len() as f64;
            1.0 / (1.0 + mean_cv_sq)
        } else {
            f64::NAN
        };
        new_row.push(fmt6(stability));
        
        writeln!(writer, "{}", new_row.join("\t"))
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
        
        arms_processed += 1;
    }
    
    info!("FSD PON: Processed {} arms with log-ratio normalization", arms_processed);
    
    Ok(arms_processed)
}

/// Load FsdBaseline from PON parquet file.
/// 
/// Parses the specified baseline table from the PON parquet.
/// Typically "fsd_baseline" (genome-wide) or "fsd_baseline_ontarget" (panel on-target).
fn load_fsd_baseline_from_parquet(path: &Path, table_name: &str) -> Result<FsdBaseline> {
    use parquet::file::reader::{FileReader, SerializedFileReader};
    use parquet::record::RowAccessor;
    
    let file = File::open(path)?;
    let reader = SerializedFileReader::new(file)?;
    
    let mut arms: HashMap<String, FsdArmBaseline> = HashMap::new();
    let mut n_unreadable_bins = 0usize;
    
    for row_result in reader.get_row_iter(None)? {
        let row = row_result?;
        
        // Check if this row is from fsd_baseline table
        // By name, and skip when absent: `unwrap_or(0)` read column zero,
        // which in a PON parquet is `table` itself -- so a PON without the
        // column would have compared every row against its own first value.
        match row
            .get_column_iter()
            .position(|(n, _)| n == "table")
            .and_then(|i| row.get_string(i).ok())
        {
            Some(table) if table == table_name => {}
            _ => continue,
        }
        
        // Parse arm, size_bin, expected, std.
        //
        // `position(...).unwrap_or(0)` was the quiet defect here, the same one
        // removed from `region_entropy.rs`: a column that could not be found
        // read *column zero* instead, which in a PON parquet is `table`. A
        // renamed `std` column would have been read as the literal string
        // "fsd_baseline", failed to parse as a double, and fallen through to
        // the fabricated default below -- two wrongs producing a plausible
        // number.
        let column = |name: &str| row.get_column_iter().position(|(n, _)| n == name);

        // Whichever width the column happens to have.
        //
        // `size_bin` is an integer in every sense that matters, and it is
        // stored as a **double**: a PON is one long-format table, so every row
        // belonging to another block carries a null there, and the union
        // column comes out float64. `row.get_int()` errors on a Double and
        // returns Err -- it does not coerce.
        //
        // That single Err was the largest defect in this file. Every
        // `size_bin` fell back to 0, so an arm's `size_bins` was 67 zeros,
        // `size >= *size_bins.last()` was true for every size, and
        // `get_expected` returned the **last row's** expectation for all 67
        // bins. Confirmed against a shipped PON and a real sample: the emitted
        // `_logR` columns matched the last-bin baseline exactly and the
        // bin-matched baseline not at all.
        //
        // Nothing downstream could see it. The log-ratios still varied across
        // bins -- the sample numerator varies -- so they were present, finite,
        // non-degenerate, and wrong.
        let numeric = |name: &str| -> Option<f64> {
            let i = column(name)?;
            row.get_double(i)
                .or_else(|_| row.get_float(i).map(|v| v as f64))
                .or_else(|_| row.get_int(i).map(|v| v as f64))
                .or_else(|_| row.get_long(i).map(|v| v as f64))
                .ok()
        };

        let arm = column("arm")
            .and_then(|i| row.get_string(i).ok())
            .map_or("".to_string(), |v| v.to_string());

        let size_bin = match numeric("size_bin") {
            Some(v) if v.is_finite() => v.round() as i32,
            // Skip, rather than collapse the row onto bin 0 and silently
            // corrupt every lookup for the arm.
            _ => {
                n_unreadable_bins += 1;
                continue;
            }
        };

        let expected = numeric("expected").unwrap_or(f64::NAN);

        // NaN, not 1.0. A sigma of 1.0 is a measurement: with the 0.01 floor
        // it yields a `pon_stability` of 0.990, which is indistinguishable
        // from a real reading. The caller gates on `std > 0.0`, false for NaN,
        // so an unreadable sigma now drops out of the average instead of
        // dominating it.
        let std = column("std")
            .and_then(|i| row.get_double(i).ok())
            .unwrap_or(f64::NAN);

        // Add to arm baseline
        let baseline = arms.entry(arm).or_insert_with(|| FsdArmBaseline {
            size_bins: Vec::new(),
            expected: Vec::new(),
            std: Vec::new(),
        });
        
        baseline.size_bins.push(size_bin);
        baseline.expected.push(expected);
        baseline.std.push(std);
    }

    if n_unreadable_bins > 0 {
        warn!(
            "FSD PON: {} rows of '{}' had no readable 'size_bin' and were \
             skipped. Every lookup for the affected arm would otherwise have \
             collapsed onto bin 0 and returned the last bin's baseline.",
            n_unreadable_bins, table_name
        );
    }

    // A row of the right table whose arm did not parse landed under the empty
    // key and was never matched again -- dropped, without a count. Say how
    // many rather than let a renamed column look like a small baseline.
    if let Some(orphans) = arms.remove("") {
        warn!(
            "FSD PON: {} rows of '{}' had no readable 'arm' and were dropped. \
             Check that the PON was built by a matching krewlyzer version.",
            orphans.size_bins.len(),
            table_name
        );
    }
    
    // Sort each arm's bins
    for baseline in arms.values_mut() {
        let mut indices: Vec<usize> = (0..baseline.size_bins.len()).collect();
        indices.sort_by_key(|&i| baseline.size_bins[i]);
        
        let sorted_bins: Vec<i32> = indices.iter().map(|&i| baseline.size_bins[i]).collect();
        let sorted_exp: Vec<f64> = indices.iter().map(|&i| baseline.expected[i]).collect();
        let sorted_std: Vec<f64> = indices.iter().map(|&i| baseline.std[i]).collect();
        
        baseline.size_bins = sorted_bins;
        baseline.expected = sorted_exp;
        baseline.std = sorted_std;
    }
    
    info!("Loaded FSD baseline: {} arms", arms.len());
    
    Ok(FsdBaseline { arms })
}


#[cfg(test)]
mod baseline_tests {
    use super::*;

    /// An arm whose spread genuinely changes across the size range, as real
    /// ones do: measured on the shipped xs1 all-unique PON, sigma varies 41.6x
    /// (median) across the 67 bins of an arm and up to 56.4x.
    fn arm() -> FsdArmBaseline {
        FsdArmBaseline {
            size_bins: vec![100, 150, 200],
            expected: vec![10.0, 40.0, 20.0],
            std: vec![1.0, 8.0, 3.0],
        }
    }

    #[test]
    fn the_sigma_depends_on_the_size_asked_for() {
        // The defect this replaces: `std.first()` returned bin 100's sigma for
        // every size, so `pon_stability` averaged 67 copies of one bin's
        // spread and came out wrong by a median of 4709% on all 41 arms of a
        // shipped PON.
        //
        // Anti-degeneracy, invariant #1: two different inputs must give two
        // different outputs. That single assertion would have caught it.
        let a = arm();
        let low = a.get_std(100);
        let high = a.get_std(150);
        assert_ne!(
            low, high,
            "sigma must vary with size; a constant means `.first()` is back"
        );
        assert_eq!(low, 1.0);
        assert_eq!(high, 8.0);
    }

    #[test]
    fn the_sigma_interpolates_like_the_expectation_does() {
        let a = arm();
        // Halfway between bins 100 and 150: sigma halfway between 1.0 and 8.0.
        assert!((a.get_std(125) - 4.5).abs() < 1e-12, "{}", a.get_std(125));
        // And the expectation it is paired with uses the same scheme.
        assert!((a.get_expected(125) - 25.0).abs() < 1e-12);
    }

    #[test]
    fn outside_the_measured_range_it_clamps_rather_than_extrapolates() {
        let a = arm();
        assert_eq!(a.get_std(50), 1.0, "below the first bin");
        assert_eq!(a.get_std(400), 3.0, "above the last bin");
    }

    #[test]
    fn an_unmeasured_spread_is_nan_not_one() {
        // 1.0 was the old default, and it is a *measurement*: with the 0.01
        // floor it yields a pon_stability of 0.990, indistinguishable from a
        // real reading.
        let empty = FsdArmBaseline {
            size_bins: vec![100, 150],
            expected: vec![1.0, 2.0],
            std: vec![],
        };
        let unmeasured = empty.get_std(120);
        assert!(unmeasured.is_nan());
        // And the caller's `std > 0.0` gate is false for it, so it drops out of
        // the stability average rather than dominating it.
        //
        // Stated as unorderedness rather than as `!(x > 0.0)`, for two reasons:
        // it asserts the reason the gate is false instead of one consequence of
        // it, and it is asked of the value actually measured above rather than
        // of `f64::NAN`, which would only have restated a property of the
        // language. The previous form did the latter and tripped three clippy
        // lints that the gate could not see (see the clippy --tests change).
        assert!(
            unmeasured.partial_cmp(&0.0).is_none(),
            "an unmeasured spread must be unordered against the gate, not below it"
        );
    }

    #[test]
    fn a_ragged_baseline_does_not_panic() {
        // The loader keeps the three vectors parallel; this is the guard for
        // anything that does not.
        let ragged = FsdArmBaseline {
            size_bins: vec![100, 150, 200],
            expected: vec![1.0, 2.0, 3.0],
            std: vec![1.0],
        };
        assert!(ragged.get_std(175).is_nan());
    }

    #[test]
    fn a_baseline_whose_bins_all_collapsed_is_visible() {
        // The shape the loader produced when `size_bin` failed to parse: 67
        // rows, every one at bin 0. `size >= *size_bins.last()` is then true
        // for every query, so every size gets the *last* row's value.
        //
        // On a shipped PON that is exactly what happened -- `size_bin` is
        // stored as a double and the reader called `get_int`, which errors --
        // and every `_logR` column of every sample was scored against the
        // wrong bin. The values still varied across bins, because the sample
        // numerator varies, so nothing downstream saw anything wrong.
        let collapsed = FsdArmBaseline {
            size_bins: vec![0, 0, 0],
            expected: vec![10.0, 40.0, 20.0],
            std: vec![1.0, 8.0, 3.0],
        };
        assert_eq!(collapsed.get_expected(65), 20.0, "the last bin, for any size");
        assert_eq!(collapsed.get_expected(395), 20.0);
        assert_eq!(
            collapsed.get_expected(65),
            collapsed.get_expected(395),
            "collapsed bins make every size identical -- the signature of the bug"
        );

        // Against a properly parsed baseline the two must differ.
        let good = arm();
        assert_ne!(
            good.get_expected(100),
            good.get_expected(200),
            "a real baseline must distinguish sizes (invariant #1)"
        );
    }

    /// The score the log-ratio writer computes, extracted so it can be tested
    /// without driving a whole file through `apply_pon_logratio`.
    fn stability_from(cvs: &[f64]) -> f64 {
        if cvs.is_empty() {
            return f64::NAN;
        }
        let mean_cv_sq = cvs.iter().map(|c| c * c).sum::<f64>() / cvs.len() as f64;
        1.0 / (1.0 + mean_cv_sq)
    }

    #[test]
    fn stability_is_bounded_and_ordered() {
        // Perfect agreement is 1.0; more relative spread is strictly less.
        assert_eq!(stability_from(&[0.0, 0.0]), 1.0);
        let tight = stability_from(&[0.05; 8]);
        let loose = stability_from(&[0.60; 8]);
        assert!(tight > loose, "tighter cohorts must score higher");
        for s in [tight, loose, stability_from(&[5.0; 4])] {
            assert!(s > 0.0 && s <= 1.0, "out of (0,1]: {s}");
        }
    }

    #[test]
    fn stability_does_not_depend_on_the_unit_of_the_counts() {
        // The defect this replaces. `1/(mean(sigma^2)+0.01)` collapsed to zero
        // once each bin got its own sigma, because FSD sigma is in fragment
        // counts (111..4573 on xs1, 947..35961 on xs2): mean(sigma^2) reached
        // 1.6e6 and 8.3e7, so the reciprocal wrote 0.000000 at six decimals on
        // every arm. A ratio of sigma to expected cannot do that -- scaling the
        // whole arm leaves the score untouched.
        let expected: Vec<f64> = (1..=20).map(|i| i as f64 * 100.0).collect();
        let sigma: Vec<f64> = expected.iter().map(|e| e * 0.3).collect();
        let cvs: Vec<f64> = sigma.iter().zip(&expected).map(|(s, e)| s / e).collect();
        let base = stability_from(&cvs);

        // Same arm, counts a thousand times larger.
        let big_cvs: Vec<f64> = sigma
            .iter()
            .zip(&expected)
            .map(|(s, e)| (s * 1000.0) / (e * 1000.0))
            .collect();
        assert!(
            (base - stability_from(&big_cvs)).abs() < 1e-12,
            "score moved with the unit of the counts"
        );
        // And it lands somewhere readable rather than underflowing.
        assert!(base > 0.9 && base < 0.93, "CV=0.3 should score ~0.917, got {base}");
    }

    #[test]
    fn an_arm_with_no_measurable_spread_has_no_stability() {
        assert!(stability_from(&[]).is_nan());
    }

    #[test]
    fn get_stats_pairs_the_two_at_the_same_size() {
        let mut arms = HashMap::new();
        arms.insert("1p".to_string(), arm());
        let baseline = FsdBaseline { arms };

        let (expected, std) = baseline.get_stats("1p", 150).expect("arm present");
        assert_eq!((expected, std), (40.0, 8.0));
        assert!(baseline.get_stats("9q", 150).is_none(), "unknown arm");
    }
}

#[cfg(test)]
mod logratio_tests {
    /// A size bin is exactly `{int}-{int}`; a derived column is not a bin.
    ///
    /// The old matcher accepted anything whose text before the first '-'
    /// parsed as an integer, so `65-69_logR` came back as bin 65 and every
    /// re-run normalised its own output. Measured on a real 67-bin sample:
    /// 69 columns raw, 137 after one pass, 273 after two.
    #[test]
    fn only_exact_size_bins_are_treated_as_bins() {
        let is_bin = |h: &str| -> bool {
            match h.split_once('-') {
                Some((a, b)) => a.parse::<i32>().is_ok() && b.parse::<i32>().is_ok(),
                None => false,
            }
        };
        assert!(is_bin("65-69"));
        assert!(is_bin("395-399"));
        assert!(!is_bin("65-69_logR"), "a derived column is not a size bin");
        assert!(!is_bin("pon_stability"));
        assert!(!is_bin("region"));
        assert!(!is_bin("chr1:10001-121535433"), "a locus is not a size bin");
    }

    /// The columns this function produces, recognised so they can be replaced.
    #[test]
    fn derived_columns_are_recognised_for_replacement() {
        let is_derived = |h: &str| h.ends_with("_logR") || h == "pon_stability";
        assert!(is_derived("65-69_logR"));
        assert!(is_derived("pon_stability"));
        assert!(!is_derived("65-69"));
        assert!(!is_derived("region"));
        // The `.1` names pandas writes after a collision are the symptom, not
        // the cause; a fixed run never produces them, so they are deliberately
        // not matched here.
        assert!(!is_derived("65-69_logR.1"));
    }
}

#[cfg(test)]
mod split_table_tests {
    use super::*;

    const SPLIT_EXTENSIONS: [&str; 3] = ["tsv", "tsv.gz", "parquet"];

    fn plant(dir: &Path) {
        for ext in SPLIT_EXTENSIONS {
            std::fs::write(dir.join(format!("S.FSD.ontarget.{ext}")), "earlier run\n").unwrap();
        }
    }

    fn present(dir: &Path) -> Vec<&'static str> {
        SPLIT_EXTENSIONS
            .into_iter()
            .filter(|ext| dir.join(format!("S.FSD.ontarget.{ext}")).exists())
            .collect()
    }

    /// #143: a panel pass with no on-target fragment removes every on-target file it would
    /// have written in this format, so whichever of them Python reads is this pass's or absent.
    /// The other formats' copies are not this pass's to judge; the Python side removes them.
    #[test]
    fn skipped_ontarget_table_is_removed_in_panel_mode() {
        let cases = [
            ("tsv", false, vec!["tsv.gz", "parquet"]),
            ("tsv", true, vec!["tsv", "parquet"]),
            ("parquet", false, vec!["tsv", "tsv.gz"]),
            ("both", true, vec!["tsv"]),
        ];
        for (fmt, compress, left) in cases {
            let dir = tempfile::tempdir().unwrap();
            plant(dir.path());
            let bed = dir.path().join("far_targets.bed");
            std::fs::write(&bed, "chr1\t1\t2\n").unwrap();
            let mut chrom_map = ChromosomeMap::new();
            let targets = Some(Arc::new(load_target_regions(&bed, &mut chrom_map).unwrap()));
            FsdConsumer::new(vec![], &mut chrom_map, None, targets)
                .write_output_format(&dir.path().join("S.FSD.tsv"), fmt, compress)
                .unwrap();
            assert_eq!(present(dir.path()), left, "{fmt}, compress={compress}");
        }
    }

    /// Without targets the writer has no on-target name to own.
    #[test]
    fn wgs_writer_leaves_split_names_alone() {
        let dir = tempfile::tempdir().unwrap();
        plant(dir.path());
        FsdConsumer::new(vec![], &mut ChromosomeMap::new(), None, None)
            .write_output_format(&dir.path().join("S.FSD.tsv"), "both", false)
            .unwrap();
        assert_eq!(present(dir.path()), SPLIT_EXTENSIONS.to_vec());
    }
}
