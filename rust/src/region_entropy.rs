//! Region Entropy Module for krewlyzer
//!
//! Calculates Shannon entropy of fragment size distributions aggregated by genomic regions.
//! Used for TFBS (transcription factor binding site) and ATAC (cancer peak) analysis.
//!
//! ## Triple-Output (Panel Mode)
//! - ALL fragments (primary, WGS-comparable)
//! - On-target fragments only
//! - Off-target fragments only
//!
//! ## Output Files (6 per type in panel mode)
//! - `{sample}.{TFBS|ATAC}.tsv`: Summary entropy scores (label, count, mean_size, entropy)
//! - `{sample}.{TFBS|ATAC}.sync.tsv`: Detailed size distributions (label, size, count, proportion)
//! - `{sample}.{TFBS|ATAC}.ontarget.tsv`: On-target summary
//! - `{sample}.{TFBS|ATAC}.sync.ontarget.tsv`: On-target detailed
//! - `{sample}.{TFBS|ATAC}.offtarget.tsv`: Off-target summary
//! - `{sample}.{TFBS|ATAC}.sync.offtarget.tsv`: Off-target detailed

use pyo3::prelude::*;
use std::path::Path;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::collections::HashMap;
use std::sync::Arc;
use anyhow::{Result, Context};
use coitrees::{COITree, IntervalNode, IntervalTree};
use rayon::prelude::*;

use crate::bed::{Fragment, ChromosomeMap};
use crate::engine::{FragmentConsumer, FragmentAnalyzer};
use crate::gc_correction::CorrectionFactors;

// Maximum fragment length to track for entropy (covers cfDNA signal 65-400bp, extended to 1000bp)
const MAX_LEN: usize = 1000;

/// Per-label entropy statistics
#[derive(Clone)]
pub struct EntropyStats {
    /// Histogram: index = fragment length (0..1000), value = weighted count
    len_counts: Vec<f64>,
    /// Total weighted fragment count
    total_count: f64,
}

impl Default for EntropyStats {
    fn default() -> Self {
        Self::new()
    }
}

impl EntropyStats {
    pub fn new() -> Self {
        Self {
            len_counts: vec![0.0; MAX_LEN + 1],
            total_count: 0.0,
        }
    }

    /// Merge another EntropyStats into this one
    pub fn merge(&mut self, other: &Self) {
        for (i, count) in other.len_counts.iter().enumerate() {
            self.len_counts[i] += count;
        }
        self.total_count += other.total_count;
    }

    /// Calculate Shannon entropy of the fragment size distribution
    /// 
    /// H = -Σ p(x) * log2(p(x))
    /// 
    /// Higher entropy = more diverse size distribution
    /// Lower entropy = more uniform size distribution
    pub fn calculate_entropy(&self) -> f64 {
        if self.total_count <= 0.0 {
            return 0.0;
        }

        let mut entropy = 0.0;
        for &count in &self.len_counts {
            if count > 0.0 {
                let p = count / self.total_count;
                entropy -= p * p.log2();
            }
        }
        entropy
    }

    /// Calculate mean fragment size
    pub fn mean_size(&self) -> f64 {
        if self.total_count <= 0.0 {
            return 0.0;
        }
        let sum_len: f64 = self
            .len_counts
            .iter()
            .enumerate()
            .map(|(len, count)| len as f64 * count)
            .sum();
        sum_len / self.total_count
    }
}

/// Region Entropy Consumer
/// 
/// Processes fragments and computes size entropy per region label.
/// Implements FragmentConsumer trait for parallel processing.
#[derive(Clone)]
pub struct RegionEntropyConsumer {
    /// Interval trees: ChromID -> IntervalTree -> label_id
    trees: Arc<HashMap<u32, COITree<usize, u32>>>,
    /// Label names indexed by label_id
    labels: Arc<Vec<String>>,
    /// GC correction factors (optional)
    factors: Option<Arc<CorrectionFactors>>,
    /// Per-label statistics
    stats: Vec<EntropyStats>,
}

impl RegionEntropyConsumer {
    /// Create a new RegionEntropyConsumer
    ///
    /// # Arguments
    /// * `region_path` - Path to BED file with regions (chrom, start, end, label)
    /// * `chrom_map` - Chromosome ID mapping
    /// * `factors` - Optional GC correction factors
    pub fn new(
        region_path: &Path,
        chrom_map: &mut ChromosomeMap,
        factors: Option<Arc<CorrectionFactors>>,
    ) -> Result<Self> {
        let reader = crate::bed::get_reader(region_path)?;
        let mut label_map: HashMap<String, usize> = HashMap::new();
        let mut labels: Vec<String> = Vec::new();
        let mut nodes_by_chrom: HashMap<u32, Vec<IntervalNode<usize, u32>>> = HashMap::new();

        for line in reader.lines() {
            let line = line.with_context(|| format!("Failed to read region BED: {:?}", region_path))?;
            if line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }

            let chrom = cols[0].trim_start_matches("chr");
            let start: i32 = cols[1].parse().unwrap_or(0);
            let end: i32 = cols[2].parse().unwrap_or(0);
            let label = cols[3].to_string();

            // Get or create label ID
            let label_id = *label_map.entry(label.clone()).or_insert_with(|| {
                labels.push(label);
                labels.len() - 1
            });

            let chrom_id = chrom_map.get_id(chrom);
            nodes_by_chrom
                .entry(chrom_id)
                .or_default()
                .push(IntervalNode::new(start, end - 1, label_id)); // closed interval
        }

        // Build interval trees
        let mut trees = HashMap::new();
        for (k, v) in nodes_by_chrom {
            trees.insert(k, COITree::new(&v));
        }

        log::info!(
            "RegionEntropy: Loaded {} labels from {} regions",
            labels.len(),
            trees.values().map(|t| t.len()).sum::<usize>()
        );

        Ok(Self {
            trees: Arc::new(trees),
            stats: vec![EntropyStats::new(); labels.len()],
            labels: Arc::new(labels),
            factors,
        })
    }

    /// Write entropy output to TSV file
    /// 
    /// Uses parallel computation for entropy calculation (CPU-bound Shannon entropy).
    /// Output is sorted alphabetically by label for deterministic output.
    pub fn write_output(&self, output_path: &Path) -> Result<()> {
        use std::time::Instant;
        
        // Buffered: `writeln!` on a bare `File` makes one write call per
        // formatted piece -- 9 per row here -- which on network storage made
        // the sync table below take 17-22 minutes of a 40-55 minute run-all.
        let mut f = BufWriter::new(
            File::create(output_path)
                .with_context(|| format!("Failed to create output file: {:?}", output_path))?,
        );
        writeln!(f, "label\tcount\tmean_size\tentropy")?;

        // Sort indices by label name for deterministic output order
        let mut indices: Vec<usize> = (0..self.labels.len()).collect();
        indices.sort_by_key(|&i| &self.labels[i]);

        // =========================================================================
        // PARALLEL ENTROPY COMPUTATION
        // =========================================================================
        // Shannon entropy is CPU-bound (log2 computation over 1000+ histogram bins).
        // Pre-compute all statistics in parallel, then write sequentially.
        // =========================================================================
        let parallel_start = Instant::now();
        
        /// Pre-computed label statistics for parallel collection
        #[derive(Debug)]
        struct LabelResult {
            label: String,
            count: f64,
            mean_size: f64,
            entropy: f64,
        }
        
        // Reference for parallel access
        let stats = &self.stats;
        let labels = &self.labels;
        
        // Parallel entropy calculation
        let computed: Vec<Option<LabelResult>> = indices
            .par_iter()
            .map(|&i| {
                let s = &stats[i];
                
                // Skip labels with no data
                if s.total_count <= 0.0 {
                    return None;
                }
                
                let entropy = s.calculate_entropy();
                let mean_size = s.mean_size();
                
                // Validate floating point results (detect accumulation issues)
                if entropy.is_nan() || entropy.is_infinite() {
                    log::warn!("⚠️ FLOAT ISSUE: Label '{}' has invalid entropy: {}", labels[i], entropy);
                }
                if mean_size.is_nan() || mean_size.is_infinite() {
                    log::warn!("⚠️ FLOAT ISSUE: Label '{}' has invalid mean_size: {}", labels[i], mean_size);
                }
                
                Some(LabelResult {
                    label: labels[i].clone(),
                    count: s.total_count,
                    mean_size,
                    entropy,
                })
            })
            .collect();
        
        let parallel_elapsed = parallel_start.elapsed();
        
        // Count valid results and check for NaN issues
        let valid_results: Vec<&LabelResult> = computed.iter().filter_map(|r| r.as_ref()).collect();
        let n_computed = valid_results.len();
        let nan_count = valid_results.iter().filter(|r| r.entropy.is_nan()).count();
        
        if nan_count > 0 {
            log::warn!("⚠️ {} labels have NaN entropy - check input data", nan_count);
        }
        
        // Log parallel summary
        let n_threads = rayon::current_num_threads();
        log::debug!("RegionEntropy parallel: {} labels in {:.3}s ({} threads)",
            n_computed, parallel_elapsed.as_secs_f64(), n_threads);

        // =========================================================================
        // SEQUENTIAL FILE WRITE
        // =========================================================================
        // Order preserved by sorted indices + par_iter().collect()
        // =========================================================================
        let mut n_written = 0;
        for result in valid_results {
            writeln!(
                f,
                "{}\t{:.1}\t{:.2}\t{:.4}",
                result.label,
                result.count,
                result.mean_size,
                result.entropy
            )?;
            n_written += 1;
        }

        // Explicit, so a failed final write is an error rather than lost in drop.
        f.flush().with_context(|| format!("Failed to flush output file: {:?}", output_path))?;
        log::info!("RegionEntropy: Wrote {} labels to {:?}", n_written, output_path);
        Ok(())
    }

    /// Write sync-style detailed output (per-label, per-size histograms for QC)
    /// 
    /// Format: label, size, count, proportion
    /// This enables downstream QC of fragment size distributions per label.
    pub fn write_sync_output(&self, output_path: &Path) -> Result<()> {
        // Buffered for the reason given in `write_output`: ~520k rows for TFBS.
        let mut f = BufWriter::new(
            File::create(output_path)
                .with_context(|| format!("Failed to create sync output file: {:?}", output_path))?,
        );
        writeln!(f, "label\tsize\tcount\tproportion")?;

        // Sort output by label name for consistency
        let mut indices: Vec<usize> = (0..self.labels.len()).collect();
        indices.sort_by_key(|&i| &self.labels[i]);

        let mut n_written = 0;
        for i in indices {
            let s = &self.stats[i];
            if s.total_count > 0.0 {
                // Write each size bin with count > 0
                for (size, &count) in s.len_counts.iter().enumerate() {
                    if count > 0.0 {
                        let proportion = count / s.total_count;
                        writeln!(
                            f,
                            "{}\t{}\t{:.1}\t{:.6}",
                            self.labels[i],
                            size,
                            count,
                            proportion
                        )?;
                        n_written += 1;
                    }
                }
            }
        }

        f.flush().with_context(|| format!("Failed to flush sync output file: {:?}", output_path))?;
        log::info!("RegionEntropy: Wrote {} sync rows to {:?}", n_written, output_path);
        Ok(())
    }
}

impl FragmentConsumer for RegionEntropyConsumer {
    fn name(&self) -> &str {
        "RegionEntropy"
    }

    fn consume(&mut self, frag: &Fragment) {
        if let Some(tree) = self.trees.get(&frag.chrom_id) {
            let start = frag.start as i32;
            let end = (frag.end - 1) as i32; // closed interval

            // Query for overlapping regions
            tree.query(start, end, |node| {
                let label_id = node.metadata.to_owned();

                // Calculate GC weight
                let gc_pct = (frag.gc * 100.0).round() as u8;
                let weight = self
                    .factors
                    .as_ref()
                    .map(|f| f.get_factor(frag.length, gc_pct))
                    .unwrap_or(1.0);

                // Update histogram
                let len_idx = (frag.length as usize).min(MAX_LEN);
                self.stats[label_id].len_counts[len_idx] += weight;
                self.stats[label_id].total_count += weight;
            });
        }
    }

    fn merge(&mut self, other: Self) {
        for (i, s) in other.stats.iter().enumerate() {
            self.stats[i].merge(s);
        }
    }
}

// ============================================================================
// Python Entry Points
// ============================================================================

/// Run region entropy analysis on a BED.gz fragment file
///
/// # Arguments
/// * `bed_path` - Path to input fragment BED.gz file
/// * `region_path` - Path to region BED file (chrom, start, end, label)
/// * `output_path` - Path to output TSV file (off-target/WGS-style)
/// * `gc_correction_path` - Optional path to GC correction factors TSV
/// * `target_regions_path` - Optional path to target regions BED (panel mode)
/// * `silent` - Suppress progress bar
///
/// # Panel Mode Behavior
/// When `target_regions_path` is provided:
/// - Writes off-target entropy to `output_path` (WGS-like, uses all off-target reads)
/// - Writes on-target entropy to `output_path.ontarget` suffix
/// - This matches the dual-output pattern used by FSD, FSC, OCF
///
/// # GC Correction (Panel Mode)
/// When both `gc_correction_path` and `gc_correction_ontarget_path` are provided:
/// - Off-target fragments use `gc_correction_path` (WGS-like bias model)
/// - On-target fragments use `gc_correction_ontarget_path` (capture-specific bias model)
/// This is critical for accurate entropy calculation as on-target and off-target
/// regions have fundamentally different GC bias profiles due to capture efficiency.
#[pyfunction]
#[pyo3(signature = (bed_path, region_path, output_path, gc_correction_path=None, gc_correction_ontarget_path=None, target_regions_path=None, silent=false))]
pub fn run_region_entropy(
    _py: Python,
    bed_path: String,
    region_path: String,
    output_path: String,
    gc_correction_path: Option<String>,           // GC factors for off-target/WGS fragments
    gc_correction_ontarget_path: Option<String>,  // GC factors for on-target fragments (panel mode)
    target_regions_path: Option<String>,
    silent: bool,
) -> PyResult<(usize, usize)> {
    let mut chrom_map = ChromosomeMap::new();

    // -------------------------------------------------------------------------
    // Load GC correction factors for off-target fragments (WGS-like)
    // These factors correct for GC bias in off-target/genome-wide regions
    // -------------------------------------------------------------------------
    let factors_offtarget = if let Some(ref p) = gc_correction_path {
        // CorrectionFactors::load() reads exactly the table the caller resolved
        match CorrectionFactors::load(p.as_str()) {
            Ok(f) => {
                log::info!("RegionEntropy: Loaded OFF-TARGET GC factors: {} ({} bins)", 
                          p, f.data.len());
                Some(Arc::new(f))
            }
            Err(e) => {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "RegionEntropy: cannot load off-target GC correction factors from {}: {:#}", p, e)));
            }
        }
    } else {
        log::debug!("RegionEntropy: No off-target GC correction factors provided");
        None
    };

    // -------------------------------------------------------------------------
    // Load GC correction factors for on-target fragments (panel mode)
    // These factors correct for capture-specific GC bias in targeted regions
    // Falls back to off-target factors if not provided
    // -------------------------------------------------------------------------
    let factors_ontarget = if let Some(ref p) = gc_correction_ontarget_path {
        // CorrectionFactors::load() reads exactly the table the caller resolved
        match CorrectionFactors::load(p.as_str()) {
            Ok(f) => {
                log::info!("RegionEntropy: Loaded ON-TARGET GC factors: {} ({} bins)", 
                          p, f.data.len());
                Some(Arc::new(f))
            }
            Err(e) => {
                // A table that exists but cannot be read is an error; a *missing* on-target table
                // is the documented off-target fallback below.
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "RegionEntropy: cannot load on-target GC correction factors from {}: {:#}", p, e)));
            }
        }
    } else if target_regions_path.is_some() {
        // Panel mode but no on-target factors - use off-target as fallback
        log::debug!("RegionEntropy: Panel mode without on-target GC factors, using off-target factors");
        factors_offtarget.clone()
    } else {
        None  // WGS mode - no on-target factors needed
    };

    // -------------------------------------------------------------------------
    // Load target regions for panel mode (on/off-target split)
    // -------------------------------------------------------------------------
    let is_panel_mode = target_regions_path.is_some();
    let target_tree: Option<HashMap<u32, COITree<(), u32>>> = if let Some(ref p) = target_regions_path {
        let trees = load_target_tree(Path::new(p), &mut chrom_map)
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{:#}", e)))?;
        let n_regions: usize = trees.values().map(|t| t.len()).sum();
        log::info!("RegionEntropy: Panel mode enabled - {} target regions loaded", n_regions);
        Some(trees)
    } else {
        None
    };

    // -------------------------------------------------------------------------
    // Create consumers with appropriate GC factors
    // - all: uses off-target GC factors (WGS-like, for primary output)
    // - on_target: uses on-target GC factors (capture-specific)
    // - off_target: uses off-target GC factors
    // -------------------------------------------------------------------------
    
    // "all" consumer - receives ALL fragments (primary output, WGS-comparable)
    let consumer_all = RegionEntropyConsumer::new(
        std::path::Path::new(&region_path),
        &mut chrom_map,
        factors_offtarget.clone(),  // Use off-target/WGS GC factors for primary
    )
    .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{:#}", e)))?;
    
    log::debug!("RegionEntropy: Created 'all' consumer (GC factors: {})", 
               factors_offtarget.is_some());

    // Panel mode consumers (on_target and off_target)
    let (consumer_on, consumer_off) = if is_panel_mode {
        // On-target consumer
        let on = RegionEntropyConsumer::new(
            std::path::Path::new(&region_path),
            &mut chrom_map,
            factors_ontarget.clone(),  // ON-TARGET uses capture-specific GC factors
        ).map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{:#}", e)))?;
        
        // Off-target consumer
        let off = RegionEntropyConsumer::new(
            std::path::Path::new(&region_path),
            &mut chrom_map,
            factors_offtarget.clone(),  // OFF-TARGET uses WGS-like GC factors
        ).map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{:#}", e)))?;
        
        log::debug!("RegionEntropy: Created on-target consumer (GC factors: {})", 
                   factors_ontarget.is_some());
        log::debug!("RegionEntropy: Created off-target consumer (GC factors: {})", 
                   factors_offtarget.is_some());
        
        (Some(on), Some(off))
    } else {
        (None, None)
    };

    // Create a triple consumer wrapper for processing
    let triple_consumer = TripleRegionEntropyConsumer {
        all: consumer_all,
        on_target: consumer_on,
        off_target: consumer_off,
        target_tree,
    };

    // Process fragments
    let analyzer = FragmentAnalyzer::new(triple_consumer, 100_000);
    let final_consumer = analyzer
        .process_file(std::path::Path::new(&bed_path), &mut chrom_map, silent)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;

    // -------------------------------------------------------------------------
    // Write outputs - 6 files in panel mode, 2 files in WGS mode
    // Summary files: .tsv (label, count, mean_size, entropy)
    // Sync files: .sync.tsv (label, size, count, proportion)
    // -------------------------------------------------------------------------
    
    // Helper function to construct output paths
    fn make_output_path(base: &str, suffix: &str, is_sync: bool) -> String {
        let sync_suffix = if is_sync { ".sync" } else { "" };
        if base.contains(".raw.tsv") {
            base.replace(".raw.tsv", &format!("{}{}.raw.tsv", suffix, sync_suffix))
        } else {
            base.replace(".tsv", &format!("{}{}.tsv", suffix, sync_suffix))
        }
    }

    // 1. Write "all" output (primary - WGS-comparable)
    let n_all = final_consumer.all.stats.iter().filter(|s| s.total_count > 0.0).count();
    final_consumer.all
        .write_output(std::path::Path::new(&output_path))
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    
    // Write "all" sync output
    let sync_path = make_output_path(&output_path, "", true);
    final_consumer.all
        .write_sync_output(std::path::Path::new(&sync_path))
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

    // 2. Write on-target output (panel mode only)
    let n_on = if let Some(ref on_target) = final_consumer.on_target {
        let ontarget_path = make_output_path(&output_path, ".ontarget", false);
        let ontarget_sync_path = make_output_path(&output_path, ".ontarget", true);
        
        let n = on_target.stats.iter().filter(|s| s.total_count > 0.0).count();
        on_target
            .write_output(std::path::Path::new(&ontarget_path))
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        on_target
            .write_sync_output(std::path::Path::new(&ontarget_sync_path))
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        n
    } else {
        0
    };

    // 3. Write off-target output (panel mode only)
    let n_off = if let Some(ref off_target) = final_consumer.off_target {
        let offtarget_path = make_output_path(&output_path, ".offtarget", false);
        let offtarget_sync_path = make_output_path(&output_path, ".offtarget", true);
        
        let n = off_target.stats.iter().filter(|s| s.total_count > 0.0).count();
        off_target
            .write_output(std::path::Path::new(&offtarget_path))
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        off_target
            .write_sync_output(std::path::Path::new(&offtarget_sync_path))
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        n
    } else {
        0
    };

    if is_panel_mode {
        log::info!("RegionEntropy: Panel mode - {} all, {} on-target, {} off-target labels", 
                  n_all, n_on, n_off);
    } else {
        log::info!("RegionEntropy: WGS mode - {} labels", n_all);
    }

    // Return (n_all, n_on) for backward compatibility
    // Note: n_off is logged but not returned (could extend return type if needed)
    Ok((n_all, n_on))
}

/// Triple consumer wrapper for all/on/off-target output (panel mode)
/// 
/// When in panel mode:
/// - `all`: Receives ALL fragments (WGS-comparable, for primary PON baseline)
/// - `on_target`: Receives only on-target fragments (capture-specific)
/// - `off_target`: Receives only off-target fragments (background)
/// 
/// When NOT in panel mode:
/// - `all`: Receives all fragments (same as WGS)
/// - `on_target`: None
/// - `off_target`: None
#[derive(Clone)]
struct TripleRegionEntropyConsumer {
    /// ALL fragments (primary output, WGS-comparable)
    all: RegionEntropyConsumer,
    /// On-target fragments only (panel mode)
    on_target: Option<RegionEntropyConsumer>,
    /// Off-target fragments only (panel mode)
    off_target: Option<RegionEntropyConsumer>,
    /// Target region interval trees for on/off-target routing
    target_tree: Option<HashMap<u32, COITree<(), u32>>>,
}

impl FragmentConsumer for TripleRegionEntropyConsumer {
    fn name(&self) -> &str {
        "TripleRegionEntropy"
    }

    fn consume(&mut self, frag: &Fragment) {
        // ALL fragments go to the 'all' consumer (WGS-comparable)
        self.all.consume(frag);
        
        // Determine if fragment overlaps target regions (panel mode)
        let is_on_target = if let Some(ref trees) = self.target_tree {
            if let Some(tree) = trees.get(&frag.chrom_id) {
                let start = frag.start as i32;
                let end = (frag.end - 1) as i32;
                let mut overlaps = false;
                tree.query(start, end, |_| { overlaps = true; });
                overlaps
            } else {
                false
            }
        } else {
            false
        };

        // Route to on_target or off_target based on overlap
        if is_on_target {
            if let Some(ref mut on_target) = self.on_target {
                on_target.consume(frag);
            }
        } else if let Some(ref mut off_target) = self.off_target {
            off_target.consume(frag);
        }
    }

    fn merge(&mut self, other: Self) {
        self.all.merge(other.all);
        if let (Some(ref mut on), Some(other_on)) = (&mut self.on_target, other.on_target) {
            on.merge(other_on);
        }
        if let (Some(ref mut off), Some(other_off)) = (&mut self.off_target, other.off_target) {
            off.merge(other_off);
        }
    }
}

// =============================================================================
// PON Z-SCORE NORMALIZATION
// =============================================================================

use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::record::RowAccessor;
use std::path::PathBuf;

/// Baseline statistics for a single label.
#[derive(Debug, Clone)]
struct EntropyBaselineStats {
    entropy_mean: f64,
    entropy_std: f64,
}

/// Load TFBS or ATAC baseline from PON Parquet file.
fn load_entropy_baseline_from_parquet(
    pon_path: &Path,
    table_name: &str,
) -> Result<HashMap<String, EntropyBaselineStats>> {
    let file = File::open(pon_path)
        .with_context(|| format!("Failed to open PON file: {:?}", pon_path))?;
    
    let reader = SerializedFileReader::new(file)
        .with_context(|| "Failed to create Parquet reader")?;
    
    let mut baseline = HashMap::new();
    
    for row_result in reader.get_row_iter(None)? {
        let row = row_result.with_context(|| "Failed to read row")?;
        
        // Check if this row belongs to the specified table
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
        
        // Extract label, entropy_mean, entropy_std.
        //
        // Three fabrications lived in this block. `unwrap_or(1.0)` on the
        // sigma was the worst: paired with a mean it made z the raw
        // difference, so a PON storing NaN for a single-donor label -- which
        // the builder now does -- produced 0.14 rather than no score. A mean
        // defaulting to 0.0 is the same fault, and together they are the
        // standard normal removed from nine baseline classes as
        // `zscore_or_nan`.
        //
        // `position(...).unwrap_or(0)` was quieter and worse: a column that
        // could not be found read *column zero* instead, which in a PON
        // parquet is `table`. A renamed column would have been scored against
        // the literal string "tfbs_baseline".
        //
        // NaN propagates: the z-score branch below treats a non-positive or
        // non-finite sigma as unusable, and `observed - NaN` is NaN anyway.
        let column = |name: &str| row.get_column_iter().position(|(n, _)| n == name);

        let label = column("label")
            .and_then(|i| row.get_string(i).ok())
            .map_or("".to_string(), |v| v.to_string());

        let entropy_mean = column("entropy_mean")
            .and_then(|i| row.get_double(i).ok())
            .unwrap_or(f64::NAN);

        let entropy_std = column("entropy_std")
            .and_then(|i| row.get_double(i).ok())
            .unwrap_or(f64::NAN);

        if !label.is_empty() {
            baseline.insert(label, EntropyBaselineStats { 
                entropy_mean, 
                entropy_std 
            });
        }
    }
    
    Ok(baseline)
}

/// Apply PON z-score normalization to region entropy TSV file.
/// 
/// Reads entropy TSV with label, count, mean_size, entropy columns,
/// joins with PON baseline to compute z-scores.
/// 
/// # Arguments
/// * `entropy_path` - Path to sample entropy TSV
/// * `pon_parquet_path` - Path to PON Parquet
/// * `output_path` - Output path (None = overwrite input)
/// * `baseline_table` - Table name in PON: "tfbs_baseline" or "atac_baseline"
/// 
/// # Returns
/// Number of labels with z-scores computed
#[pyfunction]
#[pyo3(signature = (entropy_path, pon_parquet_path, output_path=None, baseline_table="tfbs_baseline"))]
pub fn apply_pon_zscore(
    entropy_path: PathBuf,
    pon_parquet_path: PathBuf,
    output_path: Option<PathBuf>,
    baseline_table: &str,
) -> PyResult<usize> {
    log::info!("RegionEntropy PON z-score: loading {} from {:?}", baseline_table, pon_parquet_path);
    
    // 1. Load baseline from PON
    let baseline = load_entropy_baseline_from_parquet(&pon_parquet_path, baseline_table)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to load {} baseline: {}", baseline_table, e)
        ))?;
    
    if baseline.is_empty() {
        log::info!("RegionEntropy PON: No {} baseline found, skipping normalization", baseline_table);
        return Ok(0);
    }
    
    log::info!("RegionEntropy PON: Loaded baseline for {} labels", baseline.len());
    
    // 2. Read entropy TSV
    let file = File::open(&entropy_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to open entropy file: {}", e)
        ))?;
    
    let reader = std::io::BufReader::new(file);
    let mut lines: Vec<String> = Vec::new();
    let mut header: Option<String> = None;
    
    for line in reader.lines() {
        let line = line.map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        if header.is_none() {
            header = Some(line);
        } else {
            lines.push(line);
        }
    }
    
    // 3. Parse header
    let header_str = header.unwrap_or_default();
    let header_cols: Vec<&str> = header_str.split('\t').collect();
    
    let label_idx = header_cols.iter().position(|&c| c == "label").unwrap_or(0);
    let entropy_idx = header_cols.iter().position(|&c| c == "entropy").unwrap_or(3);
    
    // 4. Compute z-scores
    let mut output_lines: Vec<String> = Vec::new();
    let mut n_matched = 0;
    let mut n_total = 0;
    
    for line in &lines {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() <= entropy_idx {
            output_lines.push(format!("{}\tNaN", line));
            continue;
        }
        
        n_total += 1;
        let label = cols[label_idx].trim();
        // NaN, not 0.0. An entropy that would not parse was not measured, and
        // substituting zero scores it as a large negative deviation rather
        // than as absent.
        let entropy_value: f64 = cols[entropy_idx].trim().parse().unwrap_or(f64::NAN);

        // Compute z-score.
        //
        // Both kinds of absence give NaN. They used to differ: a label missing
        // from the baseline gave NaN, but a label present with no measurable
        // spread gave 0.0 -- and 0.0 is the single most confident statement
        // this column can make, "exactly at the healthy baseline", asserted
        // precisely where there was nothing to divide by. The fabricating
        // branch was also the one that fired more often.
        //
        // A NaN sigma from the builder takes this branch too: `NaN > 1e-9` is
        // false, so a single-donor baseline now yields no z-score instead of a
        // confident zero for every sample at that label.
        let z_score = if let Some(stats) = baseline.get(label) {
            n_matched += 1;
            if stats.entropy_std > 1e-9 {
                (entropy_value - stats.entropy_mean) / stats.entropy_std
            } else {
                f64::NAN
            }
        } else {
            f64::NAN
        };
        
        output_lines.push(format!("{}\t{:.6}", line, z_score));
    }
    
    // 5. Write output
    let out_path = output_path.unwrap_or_else(|| entropy_path.clone());
    let out_file = File::create(&out_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to create output file: {}", e)
        ))?;
    
    let mut writer = BufWriter::new(out_file);
    
    // Write header with new column
    writeln!(writer, "{}\tz_score", header_str)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    
    // Write data lines
    for line in output_lines {
        writeln!(writer, "{}", line)
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    }
    
    log::info!(
        "RegionEntropy PON z-score: {}/{} labels matched ({:?})",
        n_matched, n_total, out_path.file_name().unwrap_or_default()
    );
    
    Ok(n_matched)
}

/// The target regions of a panel, for the on/off-target split: one interval tree per contig, names
/// without `chr`.
///
/// Not `fsd::load_target_regions`, which FSC, FSD and OCF use: the two read a zero-length entry
/// (`start == end`) differently, and the bundled xs1 targets have four.
///
/// A BED that cannot be opened, or read to its end, is an error naming it. This used to skip the
/// first and stop quietly at the second, keeping the regions before the damage.
fn load_target_tree(path: &Path, chrom_map: &mut ChromosomeMap) -> Result<HashMap<u32, COITree<(), u32>>> {
    let mut nodes_by_chrom: HashMap<u32, Vec<IntervalNode<(), u32>>> = HashMap::new();
    let reader = crate::bed::get_reader(path)?;
    for line in reader.lines() {
        let line = line.with_context(|| format!("Failed to read target BED: {:?}", path))?;
        if line.starts_with('#') { continue; }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() >= 3 {
            let chrom = cols[0].trim_start_matches("chr");
            let start: i32 = cols[1].parse().unwrap_or(0);
            let end: i32 = cols[2].parse().unwrap_or(0);
            let chrom_id = chrom_map.get_id(chrom);
            nodes_by_chrom.entry(chrom_id).or_default()
                .push(IntervalNode::new(start, end - 1, ()));
        }
    }
    Ok(nodes_by_chrom.into_iter().map(|(k, v)| (k, COITree::new(&v))).collect())
}

#[cfg(test)]
mod target_tests {
    use super::*;
    use crate::bed::test_beds::{self, N_REGIONS};

    fn n_regions(trees: &HashMap<u32, COITree<(), u32>>) -> usize {
        trees.values().map(|t| t.len()).sum()
    }

    #[test]
    fn load_target_tree_reads_every_line_of_a_valid_bed() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path()) {
            let mut chrom_map = ChromosomeMap::new();
            let trees = load_target_tree(&path, &mut chrom_map).unwrap();
            assert_eq!(n_regions(&trees), N_REGIONS, "{}", test_beds::name(&path));
            // `chr1` and `chr2` are keyed without `chr`, as the fragments' contigs are.
            let one = trees.get(&chrom_map.get_id("1")).expect("contig 1");
            assert_eq!(one.query_count(0, 149), 1);
            assert_eq!(one.query_count(150, 1999), 0);
        }
    }

    /// A target BED read short puts the fragments of the regions it lost off-target, in every
    /// TFBS and ATAC on/off-target table; one that cannot be opened did the same to all of them
    /// (panel mode stayed on, with no targets). Both used to happen without a message.
    #[test]
    fn load_target_tree_refuses_a_bed_it_cannot_read_to_the_end() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match load_target_tree(path, &mut ChromosomeMap::new()) {
                Ok(trees) => Some(format!("{}: read as {} of {} regions, without an error",
                                          name, n_regions(&trees), N_REGIONS)),
                Err(e) if !format!("{:#}", e).contains(name) =>
                    Some(format!("{}: the error does not name the file: {:#}", name, e)),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    /// The TFBS/ATAC region BED already stopped at a read error, but the error did not say
    /// which file it was.
    #[test]
    fn region_consumer_names_a_region_bed_it_cannot_read() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match RegionEntropyConsumer::new(path, &mut ChromosomeMap::new(), None) {
                Ok(c) => Some(format!("{}: read as {} of {} labels, without an error",
                                      name, c.labels.len(), N_REGIONS)),
                Err(e) if !format!("{:#}", e).contains(name) =>
                    Some(format!("{}: the error does not name the file: {:#}", name, e)),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }
}

#[cfg(test)]
mod writer_tests {
    use super::*;

    /// Two labels with data and one without, out of alphabetical order.
    fn consumer() -> RegionEntropyConsumer {
        let mut b = EntropyStats::new();
        b.len_counts[150] = 1.0;
        b.len_counts[167] = 2.0;
        b.total_count = 3.0;
        let mut a = EntropyStats::new();
        a.len_counts[100] = 4.0;
        a.total_count = 4.0;
        RegionEntropyConsumer {
            trees: Arc::new(HashMap::new()),
            labels: Arc::new(vec!["TFBS_B".to_string(), "TFBS_A".to_string(), "TFBS_EMPTY".to_string()]),
            factors: None,
            stats: vec![b, a, EntropyStats::new()],
        }
    }

    // Byte-for-byte, so buffering the writers (or any later change to them)
    // cannot alter what downstream reads without failing here.
    #[test]
    fn the_sync_table_is_byte_exact() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.sync.tsv");
        consumer().write_sync_output(&path).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "label\tsize\tcount\tproportion\n\
             TFBS_A\t100\t4.0\t1.000000\n\
             TFBS_B\t150\t1.0\t0.333333\n\
             TFBS_B\t167\t2.0\t0.666667\n"
        );
    }

    #[test]
    fn the_label_table_is_byte_exact() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("x.tsv");
        consumer().write_output(&path).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "label\tcount\tmean_size\tentropy\n\
             TFBS_A\t4.0\t100.00\t0.0000\n\
             TFBS_B\t3.0\t161.33\t0.9183\n"
        );
    }
}
