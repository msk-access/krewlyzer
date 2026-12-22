//! Region Entropy Module for krewlyzer
//!
//! Calculates Shannon entropy of fragment size distributions aggregated by genomic regions.
//! Used for TFBS (transcription factor binding site) and ATAC (cancer peak) analysis.
//!
//! ## One fragment population per table
//! - WGS: every fragment, at every site, in the main table.
//! - Panel: off-target fragments at every site in the main table; on-target fragments at the
//!   sites a target overlaps in the `.ontarget` table, the panel's sites derived from its own
//!   targets file.
//!
//! ## Output Files
//! - `{sample}.{TFBS|ATAC}.tsv`: Summary entropy scores (label, count, mean_size, entropy)
//! - `{sample}.{TFBS|ATAC}.sync.tsv`: Detailed size distributions (label, size, count, proportion)
//! - Panel only: `{sample}.{TFBS|ATAC}.ontarget.tsv` and `{sample}.{TFBS|ATAC}.ontarget.sync.tsv`
//!
//! A table with no fragment at any of its sites is not written.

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
use crate::targets::{Targets, TargetsById};
use crate::contigs::norm_chrom;
use crate::output_utils::remove_if_present;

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

/// A region BED's sites as interval trees by contig id; each site's value is its label's id.
type Trees = Arc<HashMap<u32, COITree<usize, u32>>>;

/// The sites of a region BED (chrom, start, end, label), read once for every table: all of them,
/// and in panel mode the sites a target overlaps, with the targets that route each fragment.
struct Sites {
    labels: Arc<Vec<String>>,
    every: Trees,
    panel: Option<(Trees, Arc<TargetsById>)>,
}

/// The number of sites in `trees`.
fn n_sites(trees: &Trees) -> usize {
    trees.values().map(|t| t.len()).sum()
}

/// Reads `region_path`'s sites. With `targets`, a site is also a panel site when it shares at
/// least one base with a target ([`Targets::overlaps`]), the rule the bundled panel subsets were
/// cut with, so the panel's sites follow its own targets file rather than its assay's name.
fn read_sites(
    region_path: &Path,
    chrom_map: &mut ChromosomeMap,
    targets: Option<&Targets>,
) -> Result<Sites> {
    let reader = crate::bed::get_reader(region_path)?;
    let mut label_map: HashMap<String, usize> = HashMap::new();
    let mut labels: Vec<String> = Vec::new();
    let mut every: HashMap<u32, Vec<IntervalNode<usize, u32>>> = HashMap::new();
    let mut panel: HashMap<u32, Vec<IntervalNode<usize, u32>>> = HashMap::new();

    for line in reader.lines() {
        let line = line.with_context(|| format!("Failed to read region BED: {}", crate::bed::shown(region_path)))?;
        if line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 4 {
            continue;
        }

        let chrom = norm_chrom(cols[0]);
        let start: i32 = cols[1].parse().unwrap_or(0);
        let end: i32 = cols[2].parse().unwrap_or(0);
        let label = cols[3].to_string();

        // Get or create label ID
        let label_id = *label_map.entry(label.clone()).or_insert_with(|| {
            labels.push(label);
            labels.len() - 1
        });

        let chrom_id = chrom_map.get_id(chrom);
        let node = IntervalNode::new(start, end - 1, label_id); // closed interval
        if targets.is_some_and(|t| t.overlaps(chrom, start as u64, end as u64)) {
            panel.entry(chrom_id).or_default().push(node.clone());
        }
        every.entry(chrom_id).or_default().push(node);
    }

    let build = |nodes: HashMap<u32, Vec<IntervalNode<usize, u32>>>| -> Trees {
        Arc::new(nodes.into_iter().map(|(k, v)| (k, COITree::new(&v))).collect())
    };
    let every = build(every);
    log::info!("RegionEntropy: Loaded {} labels from {} regions", labels.len(), n_sites(&every));
    Ok(Sites {
        labels: Arc::new(labels),
        every,
        panel: targets.map(|t| (build(panel), Arc::new(t.by_id(chrom_map)))),
    })
}

impl RegionEntropyConsumer {
    /// A table over `trees`' sites, each fragment weighted by `factors` (none: uncorrected).
    fn new(trees: Trees, labels: Arc<Vec<String>>, factors: Option<Arc<CorrectionFactors>>) -> Self {
        Self { trees, stats: vec![EntropyStats::new(); labels.len()], labels, factors }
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
/// * `output_path` - Path of the main table; the others are named after it
/// * `gc_offtarget_path` - GC correction factors for the main table's fragments: off-target ones
///   in a panel, every one in WGS
/// * `gc_ontarget_path` - GC correction factors for on-target fragments (panel mode)
/// * `target_regions_path` - Target regions BED: a panel run
/// * `silent` - Suppress progress bar
///
/// Returns the labels written to the main table and to the `.ontarget` table, 0 for a table not
/// written. A population whose factors are not given runs uncorrected, never with the other
/// population's: its GC bias is not theirs, and the caller, which chose it, says why.
#[pyfunction]
#[pyo3(signature = (bed_path, region_path, output_path, gc_offtarget_path=None, gc_ontarget_path=None, target_regions_path=None, silent=false))]
pub fn run_region_entropy(
    _py: Python,
    bed_path: String,
    region_path: String,
    output_path: String,
    gc_offtarget_path: Option<String>,
    gc_ontarget_path: Option<String>,
    target_regions_path: Option<String>,
    silent: bool,
) -> PyResult<(usize, usize)> {
    // CorrectionFactors::load() reads exactly the table the caller resolved. A table that exists
    // but cannot be read is an error, never "uncorrected".
    let load = |path: &Option<String>, population: &str| -> PyResult<Option<Arc<CorrectionFactors>>> {
        let Some(p) = path else {
            log::debug!("RegionEntropy: No {} GC correction factors provided", population);
            return Ok(None);
        };
        let factors = CorrectionFactors::load(p.as_str()).map_err(|e| {
            pyo3::exceptions::PyValueError::new_err(format!(
                "RegionEntropy: cannot load {} GC correction factors: {:#}", population, e))
        })?;
        log::info!("RegionEntropy: Loaded {} GC factors: {} ({} bins)", population, p, factors.data.len());
        Ok(Some(Arc::new(factors)))
    };
    let factors_offtarget = load(&gc_offtarget_path, "off-target")?;
    let factors_ontarget = load(&gc_ontarget_path, "on-target")?;

    let mut chrom_map = ChromosomeMap::new();
    let targets = target_regions_path
        .as_ref()
        .map(|p| Targets::read(Path::new(p)))
        .transpose()
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
    if targets.is_some() && factors_ontarget.is_none() {
        // A panel run without an on-target model: the caller has warned why there is none.
        log::info!("RegionEntropy: no on-target GC model; on-target fragments run uncorrected");
    }
    let sites = read_sites(Path::new(&region_path), &mut chrom_map, targets.as_ref())
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{:#}", e)))?;
    if let (Some((panel, _)), Some(p)) = (&sites.panel, &target_regions_path) {
        log::info!(
            "panel {}: {} of {} sites, from targets {}",
            crate::bed::shown(Path::new(&region_path)), n_sites(panel), n_sites(&sites.every),
            crate::bed::shown(Path::new(p))
        );
    }

    let tables = FragmentAnalyzer::new(
        PopulationEntropy::new(sites, factors_offtarget, factors_ontarget),
        100_000,
    )
    .process_file(Path::new(&bed_path), &mut chrom_map, silent)
    .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;

    let (n_main, n_on) = tables
        .write_tables(&output_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{:#}", e)))?;
    if tables.ontarget.is_some() {
        log::info!("RegionEntropy: panel mode - {} off-target, {} on-target labels", n_main, n_on);
    } else {
        log::info!("RegionEntropy: WGS mode - {} labels", n_main);
    }
    Ok((n_main, n_on))
}

/// Each fragment to its population's table. WGS: every fragment to `main`. A panel: off-target
/// fragments to `main`, over every site; on-target fragments to `ontarget`, over the sites a
/// target overlaps. No fragment is in two tables, so neither moves with the other population.
#[derive(Clone)]
struct PopulationEntropy {
    main: RegionEntropyConsumer,
    ontarget: Option<(RegionEntropyConsumer, Arc<TargetsById>)>,
}

impl PopulationEntropy {
    /// `main_factors` weights the main table's fragments, `ontarget_factors` the on-target ones;
    /// a population without factors runs uncorrected.
    fn new(
        sites: Sites,
        main_factors: Option<Arc<CorrectionFactors>>,
        ontarget_factors: Option<Arc<CorrectionFactors>>,
    ) -> Self {
        let Sites { labels, every, panel } = sites;
        Self {
            main: RegionEntropyConsumer::new(every, labels.clone(), main_factors),
            ontarget: panel.map(|(trees, targets)| {
                (RegionEntropyConsumer::new(trees, labels, ontarget_factors), targets)
            }),
        }
    }

    /// Writes each table, named after `output_path`, and returns the labels in the main table and
    /// in the `.ontarget` table.
    fn write_tables(&self, output_path: &str) -> Result<(usize, usize)> {
        let n_main = write_population(&self.main, output_path, "")?;
        let n_on = match &self.ontarget {
            Some((ontarget, _)) => write_population(ontarget, output_path, ".ontarget")?,
            None => 0,
        };
        Ok((n_main, n_on))
    }
}

impl FragmentConsumer for PopulationEntropy {
    fn name(&self) -> &str {
        "RegionEntropy"
    }

    fn consume(&mut self, frag: &Fragment) {
        match &mut self.ontarget {
            Some((ontarget, targets)) if targets.covers(frag) => ontarget.consume(frag),
            _ => self.main.consume(frag),
        }
    }

    fn merge(&mut self, other: Self) {
        self.main.merge(other.main);
        if let (Some((ontarget, _)), Some((other_on, _))) = (&mut self.ontarget, other.ontarget) {
            ontarget.merge(other_on);
        }
    }
}

/// `output_path` with `suffix` (`""` or `".ontarget"`), and `.sync` for the sync table, before
/// its `.raw.tsv` or `.tsv`.
fn output_name(output_path: &str, suffix: &str, is_sync: bool) -> String {
    let sync_suffix = if is_sync { ".sync" } else { "" };
    if output_path.contains(".raw.tsv") {
        output_path.replace(".raw.tsv", &format!("{}{}.raw.tsv", suffix, sync_suffix))
    } else {
        output_path.replace(".tsv", &format!("{}{}.tsv", suffix, sync_suffix))
    }
}

/// One population's summary and sync tables, and the number of labels they hold. With no fragment
/// at any of its sites neither is written, and a file an earlier run left at either name is
/// removed, so what is there afterwards is this run's or nothing (#143).
fn write_population(table: &RegionEntropyConsumer, output_path: &str, suffix: &str) -> Result<usize> {
    let summary = output_name(output_path, suffix, false);
    let sync = output_name(output_path, suffix, true);
    let n_labels = table.stats.iter().filter(|s| s.total_count > 0.0).count();
    if n_labels == 0 {
        remove_if_present(Path::new(&summary))?;
        remove_if_present(Path::new(&sync))?;
        log::info!(
            "RegionEntropy: no fragment at any site, so {} is not written",
            crate::bed::shown(Path::new(&summary))
        );
        return Ok(0);
    }
    table.write_output(Path::new(&summary))?;
    table.write_sync_output(Path::new(&sync))?;
    Ok(n_labels)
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

#[cfg(test)]
mod region_bed_tests {
    use super::*;
    use crate::bed::test_beds::{self, N_REGIONS};

    /// The TFBS/ATAC region BED already stopped at a read error, but the error did not say
    /// which file it was.
    #[test]
    fn region_consumer_names_a_region_bed_it_cannot_read() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match read_sites(path, &mut ChromosomeMap::new(), None) {
                Ok(s) => Some(format!("{}: read as {} of {} labels, without an error",
                                      name, s.labels.len(), N_REGIONS)),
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

#[cfg(test)]
mod population_tests {
    use super::*;
    use std::collections::{BTreeMap, BTreeSet};

    /// - A, chr1:100-200, holds a target (chr1:150-160): a panel site.
    /// - B, chr1:300-400, beside a target that ends at 300: shares no base, not a panel site.
    /// - C, `2`:500-600 here and `chr2`:590-700 in the targets: a panel site, whatever the
    ///   contig is called.
    /// - D, chr1:160-170, beside A's target: not a panel site.
    /// - E, chr3:100-200, on a contig no target names: not a panel site.
    const SITES: &str = "chr1\t100\t200\tA\nchr1\t300\t400\tB\n2\t500\t600\tC\n\
                         chr1\t160\t170\tD\nchr3\t100\t200\tE\n";
    const TARGETS: &str = "chr1\t150\t160\nchr1\t290\t300\nchr2\t590\t700\n";

    fn sites(dir: &Path, panel: bool, chrom_map: &mut ChromosomeMap) -> Sites {
        let path = dir.join("sites.bed");
        std::fs::write(&path, SITES).unwrap();
        let targets = panel.then(|| {
            let bed = dir.join("targets.bed");
            std::fs::write(&bed, TARGETS).unwrap();
            Targets::read(&bed).unwrap()
        });
        read_sites(&path, chrom_map, targets.as_ref()).unwrap()
    }

    fn labels(sites: &Sites, trees: &Trees) -> BTreeSet<String> {
        trees.values().flat_map(|t| t.iter().map(|n| sites.labels[*n.metadata].clone())).collect()
    }

    /// Off target: chr1:110-140, length 30, at A only.
    /// On target: chr1:140-175, length 35, over A's target, at A and at D.
    fn tables(panel: bool) -> PopulationEntropy {
        let dir = tempfile::tempdir().unwrap();
        let mut chrom_map = ChromosomeMap::new();
        let mut p = PopulationEntropy::new(sites(dir.path(), panel, &mut chrom_map), None, None);
        let chrom_id = chrom_map.get_id("1");
        for (start, end) in [(110, 140), (140, 175)] {
            p.consume(&Fragment { chrom_id, start, end, length: end - start, gc: 0.5, weight: 1.0 });
        }
        p
    }

    /// Each label with a fragment, and the lengths counted there.
    fn rows(table: &RegionEntropyConsumer) -> BTreeMap<String, Vec<usize>> {
        table.labels.iter().zip(&table.stats)
            .filter(|(_, s)| s.total_count > 0.0)
            .map(|(label, s)| {
                let lengths = (0..=MAX_LEN).filter(|&i| s.len_counts[i] > 0.0).collect();
                (label.clone(), lengths)
            })
            .collect()
    }

    fn expect(pairs: &[(&str, &[usize])]) -> BTreeMap<String, Vec<usize>> {
        pairs.iter().map(|(label, lengths)| (label.to_string(), lengths.to_vec())).collect()
    }

    /// Spec done check 8: the panel's sites are derived from its targets by the rule the
    /// bundled subsets were cut with, a site sharing at least one base with a target.
    #[test]
    fn panel_sites_are_the_sites_a_target_overlaps() {
        let dir = tempfile::tempdir().unwrap();
        let s = sites(dir.path(), true, &mut ChromosomeMap::new());
        let (panel, _) = s.panel.as_ref().expect("a panel run has panel sites");
        assert_eq!(labels(&s, panel), BTreeSet::from(["A".into(), "C".into()]));
        assert_eq!(labels(&s, &s.every).len(), 5, "the main table keeps every site");
    }

    #[test]
    fn main_counts_only_off_target_fragments() {
        assert_eq!(rows(&tables(true).main), expect(&[("A", &[30])]));
    }

    /// At the panel's sites only: not at D, which the on-target fragment also covers.
    #[test]
    fn ontarget_counts_only_on_target_fragments() {
        let p = tables(true);
        let (ontarget, _) = p.ontarget.as_ref().expect("a panel run has an on-target table");
        assert_eq!(rows(ontarget), expect(&[("A", &[35])]));
    }

    #[test]
    fn wgs_counts_every_fragment_in_main() {
        let p = tables(false);
        assert_eq!(rows(&p.main), expect(&[("A", &[30, 35]), ("D", &[35])]));
        assert!(p.ontarget.is_none(), "WGS has no on-target table");
    }

    /// A population with no fragment at any of its sites writes no table: the run says so
    /// rather than ship a header. A file an earlier run left at that name goes, or it would be
    /// read as this run's (#143).
    #[test]
    fn a_table_with_no_row_is_not_written_and_an_earlier_one_is_removed() {
        let dir = tempfile::tempdir().unwrap();
        let mut chrom_map = ChromosomeMap::new();
        let mut p = PopulationEntropy::new(sites(dir.path(), true, &mut chrom_map), None, None);
        let chrom_id = chrom_map.get_id("1");
        p.consume(&Fragment { chrom_id, start: 110, end: 140, length: 30, gc: 0.5, weight: 1.0 });
        let names = ["s.TFBS.tsv", "s.TFBS.sync.tsv", "s.TFBS.ontarget.tsv", "s.TFBS.ontarget.sync.tsv"];
        for name in names {
            std::fs::write(dir.path().join(name), "earlier run\n").unwrap();
        }
        let output = dir.path().join("s.TFBS.tsv");
        assert_eq!(p.write_tables(output.to_str().unwrap()).unwrap(), (1, 0));
        let present: Vec<&str> = names.into_iter().filter(|n| dir.path().join(n).exists()).collect();
        assert_eq!(present, ["s.TFBS.tsv", "s.TFBS.sync.tsv"]);
        assert_ne!(std::fs::read_to_string(&output).unwrap(), "earlier run\n");
    }
}
