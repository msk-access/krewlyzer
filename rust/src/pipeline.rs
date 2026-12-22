//! Unified Feature Pipeline Orchestration
//!
//! Single-pass feature extraction from BED.gz fragments.
//! Coordinates multiple consumers (FSC, WPS, FSD, OCF) in a single read.
//!
//! Entry point: `run_unified_pipeline()` - exposed to Python via PyO3.
//!
//! Features:
//! - GC correction (compute or load factors)
//! - On/off-target splitting for panel data
//! - The WPS anchor split and the panel table's reach masks

use pyo3::prelude::*;
use std::path::PathBuf;
use anyhow::{Result, Context};
use log::info;
use crate::bed::{Fragment, ChromosomeMap};
use crate::engine::{FragmentConsumer, FragmentAnalyzer};
use crate::fsc::FscConsumer;
use crate::wps::{WpsConsumer, WpsBackgroundConsumer};
use crate::fsd::FsdConsumer;
use crate::ocf::OcfConsumer;

/// A consumer that delegates to multiple other consumers
#[derive(Clone)]
pub struct MultiConsumer {
    fsc: Option<FscConsumer>,
    wps: Option<WpsConsumer>,
    wps_panel: Option<WpsConsumer>,
    wps_background: Option<WpsBackgroundConsumer>,
    fsd: Option<FsdConsumer>,
    ocf: Option<OcfConsumer>,
}

impl MultiConsumer {
    pub fn new(
        fsc: Option<FscConsumer>,
        wps: Option<WpsConsumer>,
        wps_panel: Option<WpsConsumer>,
        wps_background: Option<WpsBackgroundConsumer>,
        fsd: Option<FsdConsumer>,
        ocf: Option<OcfConsumer>,
    ) -> Self {
        Self { fsc, wps, wps_panel, wps_background, fsd, ocf }
    }
    
    pub fn write_outputs(
        &self,
        fsc_path: Option<PathBuf>,
        wps_parquet_path: Option<PathBuf>,   // Foreground Parquet (TSS/CTCF) — always Parquet
        wps_panel_path: Option<PathBuf>,     // The anchors within reach of a target — always Parquet
        wps_background_path: Option<PathBuf>, // Background Parquet (Alu stacking) — always Parquet
        fsd_path: Option<PathBuf>,
        ocf_dir: Option<PathBuf>,
        _empty: bool,     // for WPS (unused with Parquet)
        output_format: &str,
        compress: bool,
        targets: Option<&crate::targets::Targets>, // for the panel WPS table's reach masks
    ) -> Result<Vec<String>> {
        if let Some(c) = &self.fsc {
            if let Some(p) = fsc_path {
                // FSC counts are an internal intermediate; keep as TSV for now.
                // Parquet for fsc_counts would require a write_output_format() on FscConsumer.
                c.write_output(&p).context("Writing FSC output")?;
            }
        }
        
        // WPS is always written as Parquet (ML-ready vectors — no TSV variant in pipeline)
        for (consumer, path, targets) in [
            (&self.wps, wps_parquet_path, None),
            (&self.wps_panel, wps_panel_path, targets),
        ] {
            if let (Some(c), Some(p)) = (consumer, path) {
                c.write_parquet(&p, targets).context("WPS Parquet write failed")?;
            }
        }
        
        if let Some(c) = &self.wps_background {
            // WPS background is always Parquet
            if let Some(p) = wps_background_path {
                c.write_parquet(&p).context("Writing WPS Background Parquet output")?;
            }
        }
        
        if let Some(c) = &self.fsd {
            if let Some(p) = fsd_path {
                // Dispatch through format-aware method (TSV / Parquet / both)
                c.write_output_format(&p, output_format, compress)
                    .context("Writing FSD output")?;
            }
        }
        
        // The OCF intermediates this pass wrote, by name: the caller records each OCF table from
        // these, not from what it finds on disk. Empty without OCF.
        let mut ocf_written = Vec::new();
        if let Some(c) = &self.ocf {
            if let Some(p) = ocf_dir {
                // OCF writes into a *temp* directory that Python then moves and
                // converts, so like the FSC counts above it is an internal
                // intermediate and stays TSV. Python owns OCF's format
                // conversion end to end: `_core.ocf.apply_pon_zscore` reads
                // these files line by line and `_write_ocf_output` produces the
                // requested format from the result.
                //
                // Dispatching on `output_format` here silently destroyed every
                // OCF output under `--output-format parquet`: this wrote
                // `all.ocf.parquet`, `unified_processor.py` looked for
                // `all.ocf.tsv`, found nothing, moved nothing, and deleted the
                // temp directory. Six tables gone, no warning -- an absent file
                // is indistinguishable from "OCF was not requested". Under
                // `both` it wrote a Parquet that was discarded unread.
                ocf_written = c.write_output_format(&p, "tsv", false)
                    .context("Writing OCF intermediate output")?;
            }
        }
        
        Ok(ocf_written)
    }
}

impl FragmentConsumer for MultiConsumer {
    fn name(&self) -> &str {
        "MultiConsumer"
    }

    fn consume(&mut self, fragment: &Fragment) {
        if let Some(c) = &mut self.fsc { c.consume(fragment); }
        if let Some(c) = &mut self.wps { c.consume(fragment); }
        if let Some(c) = &mut self.wps_panel { c.consume(fragment); }
        if let Some(c) = &mut self.wps_background { c.consume(fragment); }
        if let Some(c) = &mut self.fsd { c.consume(fragment); }
        if let Some(c) = &mut self.ocf { c.consume(fragment); }
    }

    fn merge(&mut self, other: Self) {
        if let (Some(a), Some(b)) = (&mut self.fsc, other.fsc) { a.merge(b); }
        if let (Some(a), Some(b)) = (&mut self.wps, other.wps) { a.merge(b); }
        if let (Some(a), Some(b)) = (&mut self.wps_panel, other.wps_panel) { a.merge(b); }
        if let (Some(a), Some(b)) = (&mut self.wps_background, other.wps_background) { a.merge(b); }
        if let (Some(a), Some(b)) = (&mut self.fsd, other.fsd) { a.merge(b); }
        if let (Some(a), Some(b)) = (&mut self.ocf, other.ocf) { a.merge(b); }
    }
}

/// One pass over the fragment BED for FSC, WPS, FSD and OCF. Returns the name of every OCF
/// intermediate written into `ocf_output` (`OcfConsumer::write_output_format`): empty without
/// OCF, and without the table of a population no fragment reached.
#[pyfunction]
#[pyo3(signature = (
    bed_path,
    // GC models: the off-target (WGS: genome-wide) and on-target factor tables extraction fitted
    // beside the BED; a population without one runs uncorrected
    correction_input_path=None,
    correction_ontarget_path=None,
    // FSC Args
    fsc_bins=None, fsc_output=None,
    // WPS Args (Foreground Parquet)
    wps_regions=None, wps_output=None, wps_panel_output=None,
    // WPS Background Args (Alu stacking)
    wps_background_regions=None, wps_background_output=None,
    wps_empty=false,
    // FSD Args
    fsd_arms=None, fsd_output=None,
    // OCF Args
    ocf_regions=None, ocf_output=None,
    // Target regions for on/off-target split (panel data)
    target_regions_path=None,
    // Output format control
    output_format="tsv",
    compress=false,
    // Progress control
    silent=false
))]
pub fn run_unified_pipeline(
    _py: Python,
    bed_path: PathBuf,
    // GC models: the factor tables extraction fitted beside the BED, off-target (WGS: genome-wide)
    // and on-target. This pipeline fits none; each fragment is weighted by its own population's
    // model, and a population without one runs uncorrected.
    correction_input_path: Option<PathBuf>,
    correction_ontarget_path: Option<PathBuf>,
    // FSC
    fsc_bins: Option<PathBuf>, fsc_output: Option<PathBuf>,
    // WPS Foreground (TSS/CTCF Parquet). With targets, `wps_output` holds the off-target fragments
    // over the anchors no target is within reach of, and `wps_panel_output` the on-target ones over
    // the rest (not written when none reached them); without targets, every fragment over every
    // anchor goes to `wps_output`.
    wps_regions: Option<PathBuf>, wps_output: Option<PathBuf>, wps_panel_output: Option<PathBuf>,
    // WPS Background (Alu stacking)
    wps_background_regions: Option<PathBuf>, wps_background_output: Option<PathBuf>,
    wps_empty: bool,
    // FSD
    fsd_arms: Option<PathBuf>, fsd_output: Option<PathBuf>,
    // OCF
    ocf_regions: Option<PathBuf>, ocf_output: Option<PathBuf>,
    // Target regions for on/off-target split (panel data like MSK-ACCESS)
    target_regions_path: Option<PathBuf>,
    // Output format: "tsv", "parquet", or "both"
    output_format: &str,
    // Gzip TSV outputs when true (only for tsv/both format)
    compress: bool,
    // Progress control
    silent: bool,
) -> PyResult<Vec<String>> {
    use crate::gc_correction::PopulationModels;
    use std::sync::Arc;
    
    // ═══════════════════════════════════════════════════════════════════
    // Phase 1: GC models (extraction's tables, one per population, or none)
    // ═══════════════════════════════════════════════════════════════════
    // Exactly the tables the caller resolved beside the BED. One that cannot be read must not
    // become "no correction": that silently uncorrected run is what PON donors and samples were
    // then compared on.
    let models = PopulationModels::load(correction_input_path.as_deref(), correction_ontarget_path.as_deref())
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("pipeline: {:#}", e)))?;


    // ═══════════════════════════════════════════════════════════════════
    // Phase 2: Feature Extraction (with Correction)
    // ═══════════════════════════════════════════════════════════════════
    
    // 1. Initialize Chromosome Map (Shared)
    let mut chrom_map = ChromosomeMap::new();
    
    // 2. Initialize Consumers (with GC correction)
    // The targets, read once: every consumer that splits on/off-target, and the WPS anchor split and
    // reach masks, reads these intervals by one rule.
    let targets = target_regions_path
        .as_deref()
        .map(crate::targets::Targets::read)
        .transpose()
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    let targets_by_id = targets.as_ref().map(|t| Arc::new(t.by_id(&mut chrom_map)));
    if let Some(t) = &targets {
        info!("pipeline: {} target intervals; fragments are split on/off-target", t.len());
    }
    // Only extraction fits a table; the caller has warned why one is missing.
    if correction_input_path.is_none() {
        info!("pipeline: no off-target GC model; off-target fragments run uncorrected");
    }
    if targets.is_some() && correction_ontarget_path.is_none() {
        info!("pipeline: no on-target GC model; on-target fragments run uncorrected");
    }
    
    let mut fsc_consumer = None;
    if let Some(bins) = fsc_bins {
        // Need to load regions. Reuse verify code?
        // fsc::parse_bin_file is public.
        let regions = crate::fsc::parse_bin_file(&bins).map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        
        fsc_consumer = Some(FscConsumer::new(&regions, &mut chrom_map, models.clone(), targets_by_id.clone()));
    }
    
    let mut wps_consumer = None;
    let mut wps_panel_consumer = None;
    if let Some(regs) = wps_regions {
        // Parse regions using exposed helper
        let regions = crate::wps::parse_regions(&regs)
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("Failed to parse WPS regions: {}", e)))?;
        
        let config = crate::wps::WpsConfig::default();
        let (main, panel) = crate::wps::partition_anchors(regions, targets.as_ref(), &config);
        if targets.is_some() {
            info!(
                "WPS: {} anchors in the main table, {} with a target within {} bp of their window in the panel table",
                main.len(), panel.len(), config.reach_nuc()
            );
        }
        // A panel's own anchors in place of the genome-wide ones: the main table would be written
        // with no row, and read downstream as columns the sample lacks.
        if main.is_empty() && !panel.is_empty() {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "{}: all {} WPS anchors have a target within reach, which leaves the main WPS table \
                 none; leave --wps-anchors out for the bundled genome-wide ones, which the run splits \
                 between the two tables, or give a genome-wide file",
                crate::bed::shown(&regs), panel.len()
            )));
        }
        let mut consumer = |regions, on_target| {
            WpsConsumer::new(regions, &mut chrom_map, models.clone(), targets_by_id.clone(), on_target, config.clone())
        };
        wps_consumer = Some(consumer(main, false));
        if targets.is_some() {
            wps_panel_consumer = Some(consumer(panel, true));
        }
    }
    
    let mut fsd_consumer = None;
    if let Some(arms) = fsd_arms {
        // Parse arms
        let regions = crate::fsd::parse_regions_file(&arms)
             .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        
        fsd_consumer = Some(FsdConsumer::new(regions, &mut chrom_map, models.clone(), targets_by_id.clone()));
    }
    
    let mut ocf_consumer = None;
    if let Some(regs) = ocf_regions {
        // OcfConsumer parses internally from path
        let consumer = OcfConsumer::new(&regs, &mut chrom_map, models.clone(), targets_by_id.clone())
              .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        ocf_consumer = Some(consumer);
    }
    
    // WPS Background Consumer (Alu stacking with hierarchical groups)
    let mut wps_background_consumer = None;
    if let Some(bg_regions_path) = wps_background_regions {
        let regions = crate::wps::parse_alu_regions(&bg_regions_path)
             .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        let consumer = crate::wps::WpsBackgroundConsumer::new(
            regions, &mut chrom_map, targets.as_ref(), crate::wps::WpsConfig::default(),
        );
        wps_background_consumer = Some(consumer);
        info!("WPS Background: Enabled hierarchical Alu stacking");
    }
    
    // 3. Create MultiConsumer
    let consumer = MultiConsumer::new(
        fsc_consumer, wps_consumer, wps_panel_consumer, wps_background_consumer, fsd_consumer, ocf_consumer,
    );
    
    // 4. Run Analysis
    let analyzer = FragmentAnalyzer::new(consumer, 100_000);
    let final_consumer = analyzer.process_file(&bed_path, &mut chrom_map, silent)
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
        
    // 5. Write Outputs (format-aware: TSV / Parquet / both, with optional gzip)
    let ocf_written = final_consumer.write_outputs(
        fsc_output,
        wps_output,
        wps_panel_output,
        wps_background_output,
        fsd_output,
        ocf_output,
        wps_empty,
        output_format,
        compress,
        targets.as_ref(),
    )
    // `{:#}`: the whole context chain. `to_string()` kept only the outermost context ("Writing
    // FSD output") and dropped the path a writer named in its own error.
    .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{e:#}")))?;
    
    Ok(ocf_written)
}
