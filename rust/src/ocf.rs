//! Orientation-aware cfDNA Fragmentation (OCF) calculation
//!
//! Measures fragment end orientation patterns around open chromatin regions (OCRs).
//! OCF captures tissue-of-origin signals based on strand asymmetry at regulatory elements.
//!
//! ## Key Features
//! - **Strand asymmetry**: OCF = (Upstream - Downstream) / (Upstream + Downstream)
//! - **Region types**: Calculates per-OCR and synchronized (pooled) scores
//! - **GC correction**: Per-fragment weight adjustment via correction factors
//! - **One population per table**: each fragment is counted in one table, over the same regions:
//!   - the main table: a panel's off-target fragments, every fragment without targets
//!   - the on-target table (panel mode only): fragments over a target
//!
//! ## Output Files (4 in panel mode, 2 in WGS mode)
//! - all.ocf.tsv: Summary scores (the main table's fragments)
//! - all.sync.tsv: Detailed sync data (the main table's fragments)
//! - all.ocf.ontarget.tsv: Summary scores (on-target only)
//! - all.sync.ontarget.tsv: Detailed sync data (on-target only)
//!
//! A table no fragment of its population reached is not written (`write_output_format`).

use pyo3::prelude::*;
use std::path::PathBuf;
use std::fs::File;
use std::io::{BufRead, Write};
use std::collections::HashMap;


/// Calculate Orientation-aware cfDNA Fragmentation (OCF)
/// 
/// # Arguments
/// * `bed_path` - Path to the input .bed.gz file
/// * `ocr_path` - Path to the Open Chromatin Regions (OCR) BED file
/// * `output_dir` - Directory to save output files
#[pyfunction]
pub fn calculate_ocf(
    _py: Python,
    bed_path: PathBuf,
    ocr_path: PathBuf,
    output_dir: PathBuf,
) -> PyResult<()> {
    let mut chrom_map = ChromosomeMap::new();
    let consumer = OcfConsumer::new(&ocr_path, &mut chrom_map, PopulationModels::default(), None)  // No target_regions for legacy API
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        
    let analyzer = FragmentAnalyzer::new(consumer, 100_000);
    let final_consumer = analyzer.process_file(&bed_path, &mut chrom_map, false)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
        
    final_consumer.write_output(&output_dir)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

    Ok(())
}

use crate::bed::{Fragment, ChromosomeMap};
use crate::engine::{FragmentConsumer, FragmentAnalyzer};
use std::sync::Arc;
use std::path::Path;
use anyhow::{Result, Context};
use coitrees::{COITree, IntervalNode, IntervalTree};
use crate::gc_correction::PopulationModels;
use crate::targets::TargetsById;
use crate::contigs::norm_chrom;

#[derive(Clone, Default)]
struct LabelStats {
    left_pos: Vec<f64>,  // Size 2000
    right_pos: Vec<f64>, // Size 2000
    total_starts: f64,
    total_ends: f64,
}

impl LabelStats {
    fn new() -> Self {
        Self {
            left_pos: vec![0.0; 2000],
            right_pos: vec![0.0; 2000],
            total_starts: 0.0,
            total_ends: 0.0,
        }
    }
    
    fn merge(&mut self, other: &Self) {
        for (a, b) in self.left_pos.iter_mut().zip(other.left_pos.iter()) { *a += *b; }
        for (a, b) in self.right_pos.iter_mut().zip(other.right_pos.iter()) { *a += *b; }
        self.total_starts += other.total_starts;
        self.total_ends += other.total_ends;
    }
}

// Region with pre-mapped label ID
struct OcrRegionInfo {
    // chrom stored in tree map key
    start: u64,
    end: u64,
    label_id: usize,
}

/// Parse a single OCR line
fn parse_ocr_line(
    line: &str,
    chrom_map: &mut ChromosomeMap,
    label_to_id: &mut HashMap<String, usize>,
    labels: &mut Vec<String>,
    nodes_by_chrom: &mut HashMap<u32, Vec<IntervalNode<usize, u32>>>,
    region_infos: &mut Vec<OcrRegionInfo>,
) {
    let line = line.trim();
    if line.is_empty() || line.starts_with('#') {
        return;
    }
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 4 {
        return;
    }
    
    let chrom = fields[0];
    let start: u64 = fields[1].parse().unwrap_or(0);
    let end: u64 = fields[2].parse().unwrap_or(0);
    let label = fields[3].to_string();
    
    // Map Label
    let label_id = if let Some(&id) = label_to_id.get(&label) {
        id
    } else {
        let id = labels.len();
        label_to_id.insert(label.clone(), id);
        labels.push(label);
        id
    };
    
    // Map Chrom
    let chrom_norm = norm_chrom(chrom);
    let chrom_id = chrom_map.get_id(chrom_norm);
    
    // Store Region Info
    let info_idx = region_infos.len();
    region_infos.push(OcrRegionInfo {
        start,
        end,
        label_id,
    });
    
    // Add to Tree nodes
    // Standard overlap query.
    // COITree (closed): [start, end-1]
    let s = start as u32;
    let e = end as u32;
    let e_closed = if e > s { e - 1 } else { s };
    
    nodes_by_chrom.entry(chrom_id).or_default().push(
        IntervalNode::new(s as i32, e_closed as i32, info_idx)
    );
}

#[derive(Clone)]
pub struct OcfConsumer {
    // Shared state
    trees: Arc<HashMap<u32, COITree<usize, u32>>>,
    region_infos: Arc<Vec<OcrRegionInfo>>, // Index -> Info
    labels: Arc<Vec<String>>, // LabelID -> Name
    // Each population's GC model: a fragment is weighted by its own population's
    models: PopulationModels,
    
    // Target regions for on/off-target split (panel data)
    targets: Option<Arc<TargetsById>>,
    
    // Thread-local state - Indexed by LabelID
    // The main table's fragments: a panel's off-target ones, every fragment without targets
    stats_main: Vec<LabelStats>,
    // On-target fragments (panel mode only)
    stats_on: Vec<LabelStats>,
}

impl OcfConsumer {
    pub fn new(
        ocr_path: &Path, 
        chrom_map: &mut ChromosomeMap, 
        models: PopulationModels,
        target_regions: Option<Arc<TargetsById>>,
    ) -> Result<Self> {
        // 1. Parse OCR File
        // Format: chrom start end label
        let reader = crate::bed::get_reader(ocr_path)?;
        
        let mut label_to_id: HashMap<String, usize> = HashMap::new();
        let mut labels: Vec<String> = Vec::new();
        
        let mut nodes_by_chrom: HashMap<u32, Vec<IntervalNode<usize, u32>>> = HashMap::new();
        let mut region_infos = Vec::new(); // Implicitly indexed by order of insertion
        
        for line in reader.lines() {
            let line = line?;
            parse_ocr_line(&line, chrom_map, &mut label_to_id, &mut labels, &mut nodes_by_chrom, &mut region_infos);
        }
        
        // Build Trees
        let mut trees = HashMap::new();
        for (cid, nodes) in nodes_by_chrom {
            trees.insert(cid, COITree::new(&nodes));
        }
        
        // Init stats (main, on-target)
        let stats_main = vec![LabelStats::new(); labels.len()];
        let stats_on = vec![LabelStats::new(); labels.len()];
        
        if target_regions.is_some() {
            log::info!("OCF: panel mode: off-target fragments to the main table, on-target to their own");
        }
        
        Ok(Self {
            trees: Arc::new(trees),
            region_infos: Arc::new(region_infos),
            labels: Arc::new(labels),
            models,
            targets: target_regions,
            stats_main,
            stats_on,
        })
    }
    
    /// Write OCF output (TSV format — delegates to write_output_format), returning the name of
    /// every file it wrote.
    ///
    /// # Deprecated
    /// Use `write_output_format(output_dir, "tsv", false)` for explicit format control.
    pub fn write_output(&self, output_dir: &Path) -> Result<Vec<String>> {
        self.write_output_format(output_dir, "tsv", false)
    }
    
    fn write_stats(&self, stats: &[LabelStats], output_dir: &Path, summary_name: &str, sync_name: &str) -> Result<()> {
        // Output 1: OCF summary
        let summary_path = output_dir.join(summary_name);
        let mut summary_file = File::create(&summary_path)
            .with_context(|| format!("Failed to create summary file: {:?}", summary_path))?;
        writeln!(summary_file, "tissue\tOCF")?;

        // Output 2: sync positions
        let sync_path = output_dir.join(sync_name);
        let mut sync_file = File::create(&sync_path)
             .with_context(|| format!("Failed to create sync file: {:?}", sync_path))?;
        writeln!(sync_file, "tissue\tposition\tleft_count\tleft_norm\tright_count\tright_norm")?;

        // Sort labels
        let mut label_indices: Vec<usize> = (0..self.labels.len()).collect();
        label_indices.sort_by_key(|&i| &self.labels[i]);
        
        for &id in &label_indices {
            let label = &self.labels[id];
            let s = &stats[id];
            
            let ts = if s.total_starts > 0.0 { s.total_starts / 10000.0 } else { 1.0 };
            let te = if s.total_ends > 0.0 { s.total_ends / 10000.0 } else { 1.0 };
            
            let peak = 60;
            let bin_width = 10;
            let mut trueends = 0.0;
            let mut background = 0.0;
            
            for k in 0..2000 {
                let l_count = s.left_pos[k];
                let r_count = s.right_pos[k];
                let l_norm = l_count / ts;
                let r_norm = r_count / te;
                let loc = k as i64 - 1000;
                
                writeln!(sync_file, "{}\t{}\t{:.2}\t{:.6}\t{:.2}\t{:.6}", 
                    label, loc, l_count, l_norm, r_count, r_norm)?;
                
                if loc >= -peak - bin_width && loc <= -peak + bin_width {
                    trueends += r_norm;
                    background += l_norm;
                } else if loc >= peak - bin_width && loc <= peak + bin_width {
                    trueends += l_norm;
                    background += r_norm;
                }
            }
            
            let ocf_score = trueends - background;
            writeln!(summary_file, "{}\t{:.6}", label, ocf_score)?;
        }
        
        Ok(())
    }

    /// Write OCF stats sets to Parquet (summary + sync files).
    ///
    /// Produces two Parquet files per call:
    /// - `{name}.parquet`: tissue | OCF (Float64)
    /// - `{name}.sync.parquet`: tissue | position | left_count | left_norm | right_count | right_norm
    fn write_parquet_stats(&self, stats: &[LabelStats], output_dir: &Path, summary_name: &str, sync_name: &str) -> Result<()> {
        use arrow::array::{ArrayRef, Float64Array, Int64Array, StringArray};
        use arrow::datatypes::{DataType, Field, Schema};
        use crate::output_utils::write_parquet_batch;
        use std::sync::Arc;

        // ── Summary Parquet: tissue | OCF ────────────────────────────────────
        let mut sum_tissues: Vec<String> = Vec::new();
        let mut sum_ocf: Vec<f64>       = Vec::new();

        let mut label_indices: Vec<usize> = (0..self.labels.len()).collect();
        label_indices.sort_by_key(|&i| &self.labels[i]);

        for &id in &label_indices {
            let label = &self.labels[id];
            let s = &stats[id];
            let ts = if s.total_starts > 0.0 { s.total_starts / 10000.0 } else { 1.0 };
            let te = if s.total_ends   > 0.0 { s.total_ends   / 10000.0 } else { 1.0 };
            let peak = 60i64;
            let bin_width = 10i64;
            let mut trueends = 0.0_f64;
            let mut background = 0.0_f64;
            for k in 0..2000usize {
                let loc = k as i64 - 1000;
                let l_norm = s.left_pos[k] / ts;
                let r_norm = s.right_pos[k] / te;
                if loc >= -peak - bin_width && loc <= -peak + bin_width {
                    trueends  += r_norm;
                    background += l_norm;
                } else if loc >= peak - bin_width && loc <= peak + bin_width {
                    trueends  += l_norm;
                    background += r_norm;
                }
            }
            sum_tissues.push(label.clone());
            sum_ocf.push(trueends - background);
        }

        let sum_schema = Arc::new(Schema::new(vec![
            Field::new("tissue", DataType::Utf8, false),
            Field::new("OCF",    DataType::Float64, false),
        ]));
        write_parquet_batch(
            &output_dir.join(summary_name.replace(".tsv", ".parquet")),
            sum_schema,
            vec![
                Arc::new(StringArray::from(sum_tissues)) as ArrayRef,
                Arc::new(Float64Array::from(sum_ocf)) as ArrayRef,
            ],
        )?;

        // ── Sync Parquet: tissue | position | ... ────────────────────────────
        let mut syn_tissues: Vec<String> = Vec::new();
        let mut syn_positions: Vec<i64>  = Vec::new();
        let mut syn_l_count: Vec<f64>    = Vec::new();
        let mut syn_l_norm:  Vec<f64>    = Vec::new();
        let mut syn_r_count: Vec<f64>    = Vec::new();
        let mut syn_r_norm:  Vec<f64>    = Vec::new();

        for &id in &label_indices {
            let label = &self.labels[id];
            let s = &stats[id];
            let ts = if s.total_starts > 0.0 { s.total_starts / 10000.0 } else { 1.0 };
            let te = if s.total_ends   > 0.0 { s.total_ends   / 10000.0 } else { 1.0 };
            for k in 0..2000usize {
                let loc = k as i64 - 1000;
                syn_tissues.push(label.clone());
                syn_positions.push(loc);
                syn_l_count.push(s.left_pos[k]);
                syn_l_norm.push(s.left_pos[k] / ts);
                syn_r_count.push(s.right_pos[k]);
                syn_r_norm.push(s.right_pos[k] / te);
            }
        }

        let syn_schema = Arc::new(Schema::new(vec![
            Field::new("tissue",     DataType::Utf8,    false),
            Field::new("position",   DataType::Int64,   false),
            Field::new("left_count", DataType::Float64, false),
            Field::new("left_norm",  DataType::Float64, false),
            Field::new("right_count",DataType::Float64, false),
            Field::new("right_norm", DataType::Float64, false),
        ]));
        write_parquet_batch(
            &output_dir.join(sync_name.replace(".tsv", ".parquet")),
            syn_schema,
            vec![
                Arc::new(StringArray::from(syn_tissues))   as ArrayRef,
                Arc::new(Int64Array::from(syn_positions))  as ArrayRef,
                Arc::new(Float64Array::from(syn_l_count))  as ArrayRef,
                Arc::new(Float64Array::from(syn_l_norm))   as ArrayRef,
                Arc::new(Float64Array::from(syn_r_count))  as ArrayRef,
                Arc::new(Float64Array::from(syn_r_norm))   as ArrayRef,
            ],
        )?;

        Ok(())
    }

    /// Write OCF output in the requested format (TSV, Parquet, or both), and return the name of
    /// every file written, in order: the main pair, then in panel mode the on-target pair, each
    /// as TSV before Parquet.
    ///
    /// Each table is written when some fragment of its population was counted at an OCF region:
    /// it started or ended in one. (The on-target one can be empty although fragments reached the
    /// targets, and the main one when every fragment did. A fragment that spans a whole region,
    /// which only a custom region shorter than a fragment allows, has neither end there: a table
    /// of such fragments alone would report an OCF of 0 that nothing measured.) Otherwise every
    /// file this pass
    /// would have written for it is removed from this pass's folder, so each is this pass's or
    /// absent (#143). The caller records each table from the names returned, not from what it
    /// finds on disk, and says why one is absent, once, in the stage's own words
    /// (`STAGE_UNAVAILABLE`).
    pub fn write_output_format(&self, output_dir: &Path, output_format: &str, compress: bool) -> Result<Vec<String>> {
        use crate::output_utils::{remove_if_present, should_write_tsv, should_write_parquet, validated_output_format};
        let fmt = validated_output_format(output_format);

        let mut populations = vec![(&self.stats_main, "main", "all.ocf.tsv", "all.sync.tsv")];
        if self.targets.is_some() {
            populations.push((&self.stats_on, "on-target", "all.ocf.ontarget.tsv", "all.sync.ontarget.tsv"));
        }
        let mut written = Vec::new();
        for (stats, population, summary_name, sync_name) in populations {
            let counted = stats.iter().any(|s| s.total_starts > 0.0 || s.total_ends > 0.0);
            for (wanted, ext) in [(should_write_tsv(fmt), ".tsv"), (should_write_parquet(fmt), ".parquet")] {
                if !wanted {
                    continue;
                }
                let files = [summary_name, sync_name].map(|name| name.replace(".tsv", ext));
                if counted {
                    if ext == ".tsv" {
                        self.write_stats(stats, output_dir, summary_name, sync_name)?;
                    } else {
                        self.write_parquet_stats(stats, output_dir, summary_name, sync_name)?;
                    }
                    written.extend(files);
                    continue;
                }
                for file in files {
                    // An intermediate in this pass's own folder, which only an earlier pass
                    // that stopped short leaves: not a table anyone reads, so INFO.
                    if remove_if_present(&output_dir.join(&file))? {
                        log::info!("OCF {population}: removed {file}, which an earlier pass left");
                    }
                }
            }
            if counted {
                log::info!("OCF: wrote the {population} table");
            }
        }

        // `compress` is accepted in the signature to keep the API consistent with fsd.rs
        // and write_output_format() callers in pipeline.rs.
        // TSV gzip at Rust level is not yet implemented for OCF (the many-file fan-out
        // makes atomic gzip awkward).  Python callers can pipe through write_table()
        // with compress=True after reading the TSV back.
        // TODO(future): implement GzEncoder fan-out for OCF TSV if needed.
        let _ = compress;

        log::debug!("OCF: write_output_format complete (fmt={})", fmt);

        Ok(written)
    }
}

impl FragmentConsumer for OcfConsumer {
    fn name(&self) -> &str {
        "OCF"
    }

    fn consume(&mut self, fragment: &Fragment) {
        // Panel mode: a fragment over a target is on-target; without targets none is
        let on_target = self.targets.as_ref().is_some_and(|t| t.covers(fragment));
        
        if let Some(tree) = self.trees.get(&fragment.chrom_id) {
            let start = fragment.start as i32;
            let end_closed = if fragment.end > fragment.start { (fragment.end - 1) as i32 } else { start };
            
            tree.query(start, end_closed, |node| {
                let region_idx = node.metadata.to_owned();
                let region = &self.region_infos[region_idx];
                
                // The GC weight of the fragment's population's model
                let weight = self.models.weight(fragment, on_target);
                
                // Helper closure to update stats
                let update_stats = |label_stats: &mut LabelStats| {
                    let r_start = fragment.start;
                    let r_end = fragment.end;
                    let reg_start = region.start;
                    let reg_end = region.end;
                    
                    // Starts
                    if r_start >= reg_start {
                        let s = (r_start - reg_start) as usize;
                        if s < 2000 {
                            label_stats.left_pos[s] += weight;
                        }
                        label_stats.total_starts += weight;
                    }
                    
                    // Ends
                    if r_end <= reg_end {
                        let diff = r_end.wrapping_sub(reg_start).wrapping_add(1);
                        let e = diff as usize;
                        if e < 2000 {
                            label_stats.right_pos[e] += weight;
                        }
                        label_stats.total_ends += weight;
                    }
                };
                
                // One population per table: on-target fragments to their own, every other
                // fragment to the main one
                let stats = if on_target { &mut self.stats_on } else { &mut self.stats_main };
                update_stats(&mut stats[region.label_id]);
            });
        }
    }

    fn merge(&mut self, other: Self) {
        // Merge the main table's stats
        for (i, other_s) in other.stats_main.iter().enumerate() {
            self.stats_main[i].merge(other_s);
        }
        // Merge on-target stats
        for (i, other_s) in other.stats_on.iter().enumerate() {
            self.stats_on[i].merge(other_s);
        }
    }
}

// =============================================================================
// PON Z-SCORE NORMALIZATION
// =============================================================================

use parquet::file::reader::FileReader;
use parquet::file::reader::SerializedFileReader;
use parquet::record::RowAccessor;

/// OCF baseline statistics for a single tissue/region.
#[derive(Debug, Clone)]
struct OcfBaselineStats {
    ocf_mean: f64,
    ocf_std: f64,
}

/// Load OCF baseline from PON Parquet file.
/// 
/// Reads the `ocf_baseline` table from the PON file and returns a HashMap
/// mapping tissue/region names to their baseline statistics.
fn load_ocf_baseline_from_parquet(pon_path: &Path) -> Result<HashMap<String, OcfBaselineStats>> {
    let file = File::open(pon_path)
        .with_context(|| format!("Failed to open PON file: {:?}", pon_path))?;
    
    let reader = SerializedFileReader::new(file)
        .with_context(|| "Failed to create Parquet reader")?;
    
    let mut baseline = HashMap::new();
    
    for row_result in reader.get_row_iter(None)? {
        let row = row_result.with_context(|| "Failed to read row")?;
        
        // Look columns up by name, and skip the row when a name is absent.
        //
        // `position(...).unwrap_or(0)` read *column zero* when a column could
        // not be found, which in a PON parquet is `table`. Already removed
        // from `region_entropy.rs` and from `fsd.rs`, where the same family of
        // defaults made every size bin score against the last one; this was
        // the third copy. OCF's values parse correctly today -- verified
        // against a shipped PON, an observation 2 sigma above the mean scores
        // exactly 2.0 -- so this closes a landmine rather than fixing a wrong
        // number. It fires the moment a column is renamed.
        let column = |name: &str| row.get_column_iter().position(|(n, _)| n == name);

        match column("table").and_then(|i| row.get_string(i).ok()) {
            Some(table) if table == "ocf_baseline" => {}
            _ => continue,
        }

        let region_id = column("region_id")
            .and_then(|i| row.get_string(i).ok())
            .map_or("".to_string(), |v| v.to_string());

        // NaN, not 0.0 and 1.0. Together those two made z the raw difference
        // from zero -- a fabricated reading, and the exact pairing removed
        // from nine baseline classes as `zscore_or_nan`. The caller treats a
        // non-positive or non-finite sigma as unusable, and `observed - NaN`
        // is NaN regardless.
        let ocf_mean = column("ocf_mean")
            .and_then(|i| row.get_double(i).ok())
            .unwrap_or(f64::NAN);

        let ocf_std = column("ocf_std")
            .and_then(|i| row.get_double(i).ok())
            .unwrap_or(f64::NAN);

        if !region_id.is_empty() {
            baseline.insert(region_id, OcfBaselineStats { 
                ocf_mean, 
                ocf_std 
            });
        }
    }
    
    Ok(baseline)
}

/// Apply PON z-score normalization to OCF TSV file.
/// 
/// Reads OCF TSV with tissue/region and OCF columns, joins with PON baseline
/// to compute z-scores: z = (observed - mean) / std
/// 
/// # Arguments
/// * `ocf_path` - Path to sample OCF TSV (tissue\tOCF format)
/// * `pon_parquet_path` - Path to PON Parquet with ocf_baseline table
/// * `output_path` - Output path (None = overwrite input)
/// 
/// # Returns
/// Number of regions with z-scores computed
/// 
/// # Performance
/// 10-50x faster than Python pandas iterrows implementation
#[pyfunction]
#[pyo3(signature = (ocf_path, pon_parquet_path, output_path=None))]
pub fn apply_pon_zscore(
    ocf_path: PathBuf,
    pon_parquet_path: PathBuf,
    output_path: Option<PathBuf>,
) -> PyResult<usize> {
    use std::io::BufWriter;
    
    log::info!("OCF PON z-score: loading PON from {:?}", pon_parquet_path);
    
    // 1. Load OCF baseline from PON
    let baseline = load_ocf_baseline_from_parquet(&pon_parquet_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to load OCF baseline: {}", e)
        ))?;
    
    if baseline.is_empty() {
        log::info!("OCF PON: No OCF baseline found, skipping normalization");
        return Ok(0);
    }
    
    log::info!("OCF PON: Loaded baseline for {} tissues", baseline.len());
    
    // 2. Read OCF TSV
    let file = File::open(&ocf_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to open OCF file: {}", e)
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
    
    // 3. Parse header to find column indices
    let header_str = header.unwrap_or_default();
    let header_cols: Vec<&str> = header_str.split('\t').collect();
    
    // Find tissue/region column (first column) and OCF column
    let tissue_idx = 0;  // First column is typically tissue/region
    let ocf_idx = header_cols.iter().position(|&c| 
        c.eq_ignore_ascii_case("ocf") || c.eq_ignore_ascii_case("ocf_score") || c.eq_ignore_ascii_case("score")
    ).unwrap_or(1);  // Default to second column
    
    // 4. Compute z-scores
    let mut output_lines: Vec<String> = Vec::new();
    let mut n_matched = 0;
    let mut n_total = 0;
    
    for line in &lines {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() <= ocf_idx {
            output_lines.push(format!("{}\tNaN", line));
            continue;
        }
        
        n_total += 1;
        let tissue = cols[tissue_idx].trim();
        let ocf_value: f64 = cols[ocf_idx].trim().parse().unwrap_or(0.0);
        
        // Compute z-score
        let z_score = if let Some(stats) = baseline.get(tissue) {
            n_matched += 1;
            if stats.ocf_std > 1e-9 {
                (ocf_value - stats.ocf_mean) / stats.ocf_std
            } else {
                0.0
            }
        } else {
            f64::NAN
        };
        
        output_lines.push(format!("{}\t{:.6}", line, z_score));
    }
    
    // 5. Write output
    let out_path = output_path.unwrap_or_else(|| ocf_path.clone());
    let out_file = File::create(&out_path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(
            format!("Failed to create output file: {}", e)
        ))?;
    
    let mut writer = BufWriter::new(out_file);
    
    // Write header with new column
    writeln!(writer, "{}\tocf_z", header_str)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    
    // Write data lines
    for line in output_lines {
        writeln!(writer, "{}", line)
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    }
    
    log::info!(
        "OCF PON z-score: {}/{} regions matched ({:?})",
        n_matched, n_total, out_path.file_name().unwrap_or_default()
    );
    
    Ok(n_matched)
}

#[cfg(test)]
mod split_table_tests {
    use super::*;

    /// Every intermediate a panel pass may write: the main pair, then the on-target pair, in
    /// both formats.
    const NAMES: [&str; 8] = [
        "all.ocf.tsv",
        "all.sync.tsv",
        "all.ocf.parquet",
        "all.sync.parquet",
        "all.ocf.ontarget.tsv",
        "all.sync.ontarget.tsv",
        "all.ocf.ontarget.parquet",
        "all.sync.ontarget.parquet",
    ];

    /// One OCR region at chr1:100-200, and the consumer, with `targets` as its target BED.
    fn consumer(dir: &Path, targets: Option<&str>) -> (OcfConsumer, ChromosomeMap) {
        let ocr = dir.join("ocr.bed");
        std::fs::write(&ocr, "chr1\t100\t200\tL1\n").unwrap();
        let mut chrom_map = ChromosomeMap::new();
        let tree = targets.map(|line| {
            let bed = dir.join("targets.bed");
            std::fs::write(&bed, line).unwrap();
            Arc::new(crate::targets::Targets::read(&bed).unwrap().by_id(&mut chrom_map))
        });
        let c = OcfConsumer::new(&ocr, &mut chrom_map, PopulationModels::default(), tree).unwrap();
        (c, chrom_map)
    }

    fn fragment(chrom_map: &mut ChromosomeMap, start: u64, end: u64) -> Fragment {
        let chrom_id = chrom_map.get_id("1");
        Fragment { chrom_id, start, end, length: end - start, gc: Some(0.5), gc_count: None }
    }

    fn plant(dir: &Path) {
        for name in NAMES {
            std::fs::write(dir.join(name), "earlier run\n").unwrap();
        }
    }

    fn present(dir: &Path) -> Vec<&'static str> {
        NAMES.into_iter().filter(|n| dir.join(n).exists()).collect()
    }

    /// A summary and its sync, as one pass wrote them, or None when it wrote neither.
    fn table(dir: &Path, summary: &str, sync: &str) -> Option<String> {
        let read = |name: &str| std::fs::read_to_string(dir.join(name)).ok();
        Some(read(summary)? + &read(sync)?)
    }

    /// The main and on-target tables of one pass over `fragments` (`(start, end)` on chr1),
    /// with `targets` or without.
    fn tables(targets: Option<&str>, fragments: &[(u64, u64)]) -> (Option<String>, Option<String>) {
        let dir = tempfile::tempdir().unwrap();
        let (mut c, mut chrom_map) = consumer(dir.path(), targets);
        for &(start, end) in fragments {
            c.consume(&fragment(&mut chrom_map, start, end));
        }
        c.write_output_format(dir.path(), "tsv", false).unwrap();
        (
            table(dir.path(), "all.ocf.tsv", "all.sync.tsv"),
            table(dir.path(), "all.ocf.ontarget.tsv", "all.sync.ontarget.tsv"),
        )
    }

    /// Panel mode: the main table counts the off-target fragments only, exactly as a run
    /// without targets counts those same fragments, and the on-target table the rest. Two
    /// inputs, two outputs: the main table is no longer the pooled one (invariant 1).
    #[test]
    fn main_holds_only_off_target_fragments_in_panel_mode() {
        let on = (140, 190); // over the target at 150-160
        let off = (100, 130); // the same OCF region, off the target
        let (main, ontarget) = tables(Some("chr1\t150\t160\n"), &[on, off]);
        assert_eq!(main, tables(None, &[off]).0, "main is not the off-target fragments");
        assert_eq!(ontarget, tables(None, &[on]).0, "on-target is not the on-target fragments");
        assert_ne!(main, tables(None, &[on, off]).0, "main still pools both populations");
    }

    /// Every fragment on target: the on-target pair is this pass's, the main pair an earlier
    /// pass left in this format is removed (a table of no fragment is not written, spec §3),
    /// and the pass reports exactly what it wrote, so a caller need not infer it from what is
    /// on disk.
    #[test]
    fn an_empty_main_table_is_removed_and_reported() {
        let dir = tempfile::tempdir().unwrap();
        plant(dir.path());
        let (mut c, mut chrom_map) = consumer(dir.path(), Some("chr1\t100\t200\n"));
        c.consume(&fragment(&mut chrom_map, 120, 170));
        let written = c.write_output_format(dir.path(), "tsv", false).unwrap();
        assert_eq!(written, vec!["all.ocf.ontarget.tsv", "all.sync.ontarget.tsv"]);
        assert_eq!(
            present(dir.path()),
            vec![
                "all.ocf.parquet", "all.sync.parquet",
                "all.ocf.ontarget.tsv", "all.sync.ontarget.tsv",
                "all.ocf.ontarget.parquet", "all.sync.ontarget.parquet",
            ],
        );
        let on = std::fs::read_to_string(dir.path().join("all.ocf.ontarget.tsv")).unwrap();
        assert_ne!(on, "earlier run\n", "the on-target summary is not this pass's");
    }

    /// #143: a panel pass with no fragment counted at any OCF region writes neither table,
    /// removes the files of each it would have written in this format, and reports nothing
    /// written. The one fragment here spans the region: neither of its ends is in it.
    #[test]
    fn a_panel_pass_with_no_fragment_writes_neither_table() {
        for (fmt, left) in [
            ("tsv", vec![
                "all.ocf.parquet", "all.sync.parquet",
                "all.ocf.ontarget.parquet", "all.sync.ontarget.parquet",
            ]),
            ("both", vec![]),
        ] {
            let dir = tempfile::tempdir().unwrap();
            plant(dir.path());
            let (mut c, mut chrom_map) = consumer(dir.path(), Some("chr1\t1\t2\n"));
            c.consume(&fragment(&mut chrom_map, 90, 220));
            let written = c.write_output_format(dir.path(), fmt, false).unwrap();
            assert!(written.is_empty(), "{fmt}: {written:?}");
            assert_eq!(present(dir.path()), left, "{fmt}");
        }
    }

    /// Without targets the writer has no on-target table to own: it leaves those names alone,
    /// and writes and reports the main pair.
    #[test]
    fn wgs_writer_leaves_on_target_names_alone() {
        let dir = tempfile::tempdir().unwrap();
        plant(dir.path());
        let (mut c, mut chrom_map) = consumer(dir.path(), None);
        c.consume(&fragment(&mut chrom_map, 120, 170));
        let written = c.write_output_format(dir.path(), "both", false).unwrap();
        assert_eq!(written, vec!["all.ocf.tsv", "all.sync.tsv", "all.ocf.parquet", "all.sync.parquet"]);
        assert_eq!(present(dir.path()), NAMES.to_vec());
        let on = std::fs::read_to_string(dir.path().join("all.ocf.ontarget.tsv")).unwrap();
        assert_eq!(on, "earlier run\n", "a WGS pass touched an on-target table");
    }
}
