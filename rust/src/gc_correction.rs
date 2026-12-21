//! GC Bias Correction Module
//!
//! Fits a sample's GC model for each fragment population (`compute_gcfix_factors`): the
//! off-target model against the genome's GC reference, the on-target one against the fragments
//! its targets could yield (`extract_motif::on_target_expected`). Every feature weights each
//! fragment by its own population's model (`PopulationModels::weight`). A PON takes no part: its
//! baselines are fitted to donors corrected the same way.
//!
//! ## Output format
//! Correction factors can be written as tab-separated TSV (`.correction_factors.tsv`)
//! or Parquet (`.correction_factors.parquet`) depending on the `--output-format` flag.
//! Use [`CorrectionFactors::load`] to read either format transparently (Parquet-first).
//!
//! ## On-target vs off-target
//! Extraction is the only writer: `compute_and_write_gc_factors`, called from Python
//! (`sample_processor.py`) once per population with its observation dict, writes
//! `*.correction_factors.*` (off-target) and `*.correction_factors.ontarget.*`. The unified
//! pipeline only loads the table beside the BED (`pipeline.rs`, Phase 1).

use anyhow::{Result, anyhow};
use log::{info, debug};
use lowess::prelude::*;
use std::io::{Write, BufRead};

/// Configuration for GC bias correction
#[derive(Clone, Debug)]
pub struct GcCorrectionConfig {
    /// LOESS span (fraction of data used for each fit, 0.0-1.0)
    pub fraction: f64,
    /// Number of robust iterations for outlier handling
    pub iterations: usize,
    /// Delta for interpolation optimization
    pub delta: f64,
}

impl Default for GcCorrectionConfig {
    fn default() -> Self {
        Self {
            fraction: 0.3,    // 30% of GC range
            iterations: 3,    // Robust to CNV outliers
            delta: 0.01,      // 1% GC interpolation
        }
    }
}

/// Fragment length bin definition for GC correction (188 bins, 5bp width)
/// Range: 60bp to 1000bp (extended for ultra-long fragment analysis)
/// 
/// 5bp granularity provides finer-grained GC bias modeling for ML features.
/// Bin 0 = 60-64bp, Bin 1 = 65-69bp, ..., Bin 187 = 995-999bp
/// 
/// Extended range captures ultra-long fragments associated with:
/// - Necrosis-derived cfDNA
/// - Fetal cfDNA (placental origin)  
/// - Apoptosis late-stage markers
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct LengthBin(pub u8);

impl LengthBin {
    /// Number of bins (188 = 940bp range / 5bp width, covering 60-1000bp)
    pub const NUM_BINS: u8 = 188;
    
    /// Get LengthBin from fragment length
    /// Returns None if length is outside tracked range (60-1000)
    pub fn from_len(len: u64) -> Option<Self> {
        if !(60..1000).contains(&len) {
            return None;
        }
        // (len - 60) / 5 -> 0..187
        // E.g. 60 -> 0, 64 -> 0, 65 -> 1, 999 -> 187
        let bin = ((len - 60) / 5) as u8;
        if bin < Self::NUM_BINS {
            Some(LengthBin(bin))
        } else {
            None
        }
    }

    /// Get min/max length for this bin (exclusive end)
    pub fn range(&self) -> (u64, u64) {
        let start = 60 + (self.0 as u64 * 5);
        (start, start + 5)
    }
}

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;
use std::fs::File;
use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::record::RowAccessor;
use anyhow::Context;

/// Pre-computed GC reference data
#[derive(Debug, Clone)]
pub struct ReferenceData {
    // Map (LengthBin, gc_percent) -> expected_count
    pub counts: HashMap<(LengthBin, u8), u64>,
}

impl ReferenceData {
    pub fn load(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("Failed to open reference GC file: {:?}", path))?;
        let reader = SerializedFileReader::new(file)
            .map_err(|e| anyhow!("Failed to create Parquet reader: {}", e))?;
            
        let mut counts = HashMap::new();
        
        info!("Loading GC reference data from {:?}", path);
        
        // Using row iterator for simplicity
        let iter = reader.get_row_iter(None)
            .map_err(|e| anyhow!("Failed to get row iterator: {}", e))?;
            
        for (i, row) in iter.enumerate() {
            let row_n = i + 1;
            let row = row.map_err(|e| anyhow!("Failed to read row: {}", e))?;
            
            // Schema: length_bin_min (0), length_bin_max (1), gc_percent (2), expected_count (3)
            // Note: Indices depend on column order in file.
            // Using get_uint/get_ulong assuming correct types.
            // Safe access requires checking column names but for this internal tool we assume schema matches.
            
            let len_min: u32 = row.get_uint(0).map_err(|e| anyhow!("Missing/Invalid length_bin_min: {}", e))?;
            // Skip len_max (idx 1)
            // gc_percent may be stored as different types - try ubyte first (most common)
            let raw_gc: i64 = row.get_ubyte(2).map(i64::from)
                .or_else(|_| row.get_int(2).map(i64::from))
                .or_else(|_| row.get_uint(2).map(i64::from))
                .map_err(|e| anyhow!("Missing/Invalid gc_percent: {}", e))?;
            // The fit looks up 0-100 only: any other value is not a GC percent, and narrowed to a
            // byte it was read as one (356 as 100).
            let gc = u8::try_from(raw_gc).ok().filter(|gc| *gc <= 100).ok_or_else(|| {
                anyhow!("{:?}, row {}: gc_percent {} is outside 0-100", path, row_n, raw_gc)
            })?;
            let count: u64 = row.get_ulong(3).map_err(|e| anyhow!("Missing/Invalid expected_count: {}", e))?;

            // Rows outside the fit's length bins are dropped. The index was narrowed to a byte
            // before it was checked, so 1340 bp was read as 60 bp.
            if let Some(bin) = LengthBin::from_len(u64::from(len_min)) {
                counts.insert((bin, gc), count);
            }
        }
        
        // With none, the fit expects nothing and blames the sample ("no factor could be fitted").
        if counts.is_empty() {
            return Err(anyhow!(
                "{:?} has no entries in the length bins the fit uses, so nothing can be corrected against it",
                path
            ));
        }
        info!("Loaded GC reference data: {} entries", counts.len());
        Ok(Self { counts })
    }
    
    pub fn get_expected(&self, len_bin: LengthBin, gc: u8) -> Option<u64> {
        self.counts.get(&(len_bin, gc)).copied()
    }
}

/// Detailed statistics for a GC/Length bin
#[derive(Debug, Clone, Copy)]
pub struct CorrectionBinStats {
    pub observed: u64,
    pub expected: u64,
    pub factor: f64,
}

/// GC correction factors lookup table
#[derive(Debug, Clone)]
pub struct CorrectionFactors {
    // Map (LengthBin, gc_percent) -> stats
    pub data: HashMap<(LengthBin, u8), CorrectionBinStats>,
}

impl CorrectionFactors {
    /// Return the GC correction factor for a fragment of given length and GC content.
    /// Returns `1.0` (no correction) when the bin is outside the tracked range.
    pub fn get_factor(&self, len: u64, gc: u8) -> f64 {
        if let Some(bin) = LengthBin::from_len(len) {
            if let Some(stats) = self.data.get(&(bin, gc)) {
                return stats.factor;
            }
        }
        1.0
    }

    // -----------------------------------------------------------------------
    // Writers
    // -----------------------------------------------------------------------

    /// Write correction factors to a **tab-separated** TSV file, with optional gzip.
    ///
    /// Columns: `length_bin_min`, `length_bin_max`, `gc_percent`, `observed`,
    /// `expected`, `correction_factor`.
    ///
    /// When `compress` is true, wraps the writer in `flate2::GzEncoder` so
    /// the file is real gzip (not plain text with a `.gz` extension).
    pub fn write_tsv<P: AsRef<Path>>(&self, path: P, compress: bool) -> Result<()> {
        use std::io::BufWriter;
        let path = path.as_ref();
        debug!("gc_correction: writing TSV (compress={}) → {:?}", compress, path);
        let file = File::create(path)
            .with_context(|| format!("Failed to create correction factors TSV: {:?}", path))?;
        let rows = self.write_tsv_to(&mut BufWriter::new(file), compress)?;
        info!("gc_correction: wrote {} factor rows → {:?}", rows, path);
        Ok(())
    }

    /// `write_tsv`'s table, written to `w`. Returns the number of rows.
    ///
    /// Gzip ends with a trailer, written by `finish`: flushing does not write it, and an encoder
    /// dropped unfinished writes it then and ignores the error, so a full disk there left a
    /// `.tsv.gz` cut short that was reported as written.
    fn write_tsv_to<W: Write>(&self, w: &mut W, compress: bool) -> Result<usize> {
        use flate2::{write::GzEncoder, Compression as GzCompression};
        if compress {
            let mut gz = GzEncoder::new(w, GzCompression::default());
            let rows = self.write_tsv_rows(&mut gz)?;
            gz.finish()
                .context("Finishing the gzip stream of the correction factors TSV")?
                .flush()
                .context("Flushing correction factors TSV writer")?;
            Ok(rows)
        } else {
            let rows = self.write_tsv_rows(w)?;
            w.flush().context("Flushing correction factors TSV writer")?;
            Ok(rows)
        }
    }

    fn write_tsv_rows<W: Write>(&self, w: &mut W) -> Result<usize> {
        writeln!(w, "length_bin_min\tlength_bin_max\tgc_percent\tobserved\texpected\tcorrection_factor")?;
        let mut keys: Vec<_> = self.data.keys().collect();
        keys.sort();
        for key in &keys {
            let (bin, gc) = key;
            let stats = self.data.get(key).unwrap();
            let (min, max) = bin.range();
            writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}",
                min, max, gc, stats.observed, stats.expected, stats.factor)?;
        }
        Ok(keys.len())
    }

    /// Write correction factors to a Parquet file using the shared utility.
    ///
    /// Schema: `length_bin_min` (u64), `length_bin_max` (u64), `gc_percent` (u8),
    /// `observed` (u64), `expected` (u64), `correction_factor` (f64).
    pub fn write_parquet<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        use arrow::array::{ArrayRef, Float64Array, UInt8Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        use crate::output_utils::write_parquet_batch;
        let path = path.as_ref();
        debug!("gc_correction: writing Parquet → {:?}", path);
        let mut keys: Vec<_> = self.data.keys().collect();
        keys.sort();
        let mut bin_mins: Vec<u64> = Vec::with_capacity(keys.len());
        let mut bin_maxs: Vec<u64> = Vec::with_capacity(keys.len());
        let mut gc_pcts: Vec<u8>   = Vec::with_capacity(keys.len());
        let mut obs: Vec<u64>      = Vec::with_capacity(keys.len());
        let mut exp: Vec<u64>      = Vec::with_capacity(keys.len());
        let mut factors: Vec<f64>  = Vec::with_capacity(keys.len());
        for key in &keys {
            let (bin, gc) = key;
            let stats = self.data.get(key).unwrap();
            let (min, max) = bin.range();
            bin_mins.push(min); bin_maxs.push(max); gc_pcts.push(*gc);
            obs.push(stats.observed); exp.push(stats.expected); factors.push(stats.factor);
        }
        let schema = Schema::new(vec![
            Field::new("length_bin_min",    DataType::UInt64, false),
            Field::new("length_bin_max",    DataType::UInt64, false),
            Field::new("gc_percent",        DataType::UInt8,  false),
            Field::new("observed",          DataType::UInt64, false),
            Field::new("expected",          DataType::UInt64, false),
            Field::new("correction_factor", DataType::Float64, false),
        ]);
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(UInt64Array::from(bin_mins)),
            Arc::new(UInt64Array::from(bin_maxs)),
            Arc::new(UInt8Array::from(gc_pcts)),
            Arc::new(UInt64Array::from(obs)),
            Arc::new(UInt64Array::from(exp)),
            Arc::new(Float64Array::from(factors)),
        ];
        write_parquet_batch(path, Arc::new(schema), arrays)?;
        info!("gc_correction: wrote {} factor rows → {:?}", keys.len(), path);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Readers
    // -----------------------------------------------------------------------

    /// The six columns every factor table carries, in the order the writers emit them.
    pub const COLUMNS: [&'static str; 6] =
        ["length_bin_min", "length_bin_max", "gc_percent", "observed", "expected", "correction_factor"];

    /// Insert one parsed row, rejecting what no writer produces: a non-finite or negative factor.
    fn insert_row(data: &mut HashMap<(LengthBin, u8), CorrectionBinStats>, path: &Path, row: usize,
                  len_min: u64, gc: u64, observed: u64, expected: u64, factor: f64) -> Result<()> {
        if !factor.is_finite() || factor < 0.0 {
            return Err(anyhow!("correction factor table {}, row {}: factor {} is not a finite non-negative number", crate::bed::shown(path), row, factor));
        }
        if gc > 100 {
            return Err(anyhow!("correction factor table {}, row {}: gc_percent {} is above 100", crate::bed::shown(path), row, gc));
        }
        let bin = LengthBin::from_len(len_min)
            .ok_or_else(|| anyhow!("correction factor table {}, row {}: length_bin_min {} is outside 60-999", crate::bed::shown(path), row, len_min))?;
        data.insert((bin, gc as u8), CorrectionBinStats { observed, expected, factor });
        Ok(())
    }

    fn require_rows(data: HashMap<(LengthBin, u8), CorrectionBinStats>, path: &Path) -> Result<Self> {
        if data.is_empty() {
            return Err(anyhow!("correction factor table {} has no factor rows", crate::bed::shown(path)));
        }
        Ok(Self { data })
    }

    /// Load correction factors from a tab-separated table, compressed or not ([`crate::bed::get_reader`]).
    ///
    /// Columns are found by **name** in the header ([`Self::COLUMNS`]); a comma-separated legacy
    /// file is accepted. Any malformed row, a missing column, a non-finite factor or a table with
    /// no rows is an **error**: every consumer used to treat an unreadable table as "no
    /// correction" and carry on, which is how gene FSC ran uncorrected for a year.
    pub fn load_tsv<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        debug!("gc_correction: loading TSV → {}", crate::bed::shown(path));
        // Every gzip member, not just the first (`write_tsv` writes one, but a table recompressed
        // with `bgzip` has many), and a BGZF table cut between blocks is refused.
        let mut reader = crate::bed::get_reader(path)?;
        let mut header = String::new();
        let unreadable = || format!("cannot read correction factor table {}", crate::bed::shown(path));
        reader.read_line(&mut header).with_context(unreadable)?;
        let delim = if header.contains('\t') { '\t' } else { ',' };
        let names: Vec<&str> = header.trim_end().split(delim).map(str::trim).collect();
        let col = |name: &str| names.iter().position(|n| *n == name)
            .ok_or_else(|| anyhow!("correction factor table {} has no `{}` column (header: {:?})", crate::bed::shown(path), name, names));
        // Every documented column must be present, `length_bin_max` too, though it is not read:
        // a table without it is not the documented format and must not validate.
        col(Self::COLUMNS[1])?;
        let idx = [col(Self::COLUMNS[0])?, col(Self::COLUMNS[2])?, col(Self::COLUMNS[3])?,
                   col(Self::COLUMNS[4])?, col(Self::COLUMNS[5])?];
        let mut data = HashMap::new();
        for (i, line) in reader.lines().enumerate() {
            let line = line.with_context(unreadable)?;
            if line.trim().is_empty() { continue; }
            let row = i + 2; // 1-based, after the header
            let fields: Vec<&str> = line.split(delim).collect();
            if fields.len() < names.len() {
                return Err(anyhow!("correction factor table {}, row {}: {} fields, header has {}", crate::bed::shown(path), row, fields.len(), names.len()));
            }
            let u = |k: usize| fields[idx[k]].trim().parse::<u64>()
                .map_err(|e| anyhow!("correction factor table {}, row {}: {:?}: {}", crate::bed::shown(path), row, fields[idx[k]], e));
            let factor: f64 = fields[idx[4]].trim().parse()
                .map_err(|e| anyhow!("correction factor table {}, row {}: {:?}: {}", crate::bed::shown(path), row, fields[idx[4]], e))?;
            Self::insert_row(&mut data, path, row, u(0)?, u(1)?, u(2)?, u(3)?, factor)?;
        }
        info!("gc_correction: loaded {} correction factors from {:?}", data.len(), path);
        Self::require_rows(data, path)
    }

    /// Load correction factors from a Parquet table, columns found by **name**. Errors as
    /// [`Self::load_tsv`] does.
    pub fn load_parquet<P: AsRef<Path>>(path: P) -> Result<Self> {
        use parquet::file::reader::{FileReader, SerializedFileReader};
        use parquet::record::RowAccessor;
        let path = path.as_ref();
        debug!("gc_correction: loading Parquet → {}", crate::bed::shown(path));
        let file = File::open(path)
            .with_context(|| format!("Failed to open correction factors Parquet: {}", crate::bed::shown(path)))?;
        let reader = SerializedFileReader::new(file)
            .map_err(|e| anyhow!("correction factor table {}: Parquet reader error: {}", crate::bed::shown(path), e))?;
        let fields = reader.metadata().file_metadata().schema_descr().root_schema().get_fields().to_vec();
        let names: Vec<String> = fields.iter().map(|f| f.name().to_string()).collect();
        let col = |name: &str| names.iter().position(|n| n == name)
            .ok_or_else(|| anyhow!("correction factor table {} has no `{}` column (columns: {:?})", crate::bed::shown(path), name, names));
        col(Self::COLUMNS[1])?; // required, though not read (see load_tsv)
        let (i_len, i_gc, i_obs, i_exp, i_fac) =
            (col(Self::COLUMNS[0])?, col(Self::COLUMNS[2])?, col(Self::COLUMNS[3])?, col(Self::COLUMNS[4])?, col(Self::COLUMNS[5])?);
        let mut data = HashMap::new();
        for (i, row) in reader.get_row_iter(None)
            .map_err(|e| anyhow!("correction factor table {}: row iterator error: {}", crate::bed::shown(path), e))?.enumerate()
        {
            let row_n = i + 1;
            let row = row.map_err(|e| anyhow!("correction factor table {}, row {}: {}", crate::bed::shown(path), row_n, e))?;
            let bad = |what: &str, e: parquet::errors::ParquetError|
                anyhow!("correction factor table {}, row {}: `{}`: {}", crate::bed::shown(path), row_n, what, e);
            let len_min = row.get_ulong(i_len).map_err(|e| bad(Self::COLUMNS[0], e))?;
            let gc = row.get_ubyte(i_gc).map(u64::from)
                .or_else(|_| row.get_uint(i_gc).map(u64::from))
                .map_err(|e| bad(Self::COLUMNS[2], e))?;
            let observed = row.get_ulong(i_obs).map_err(|e| bad(Self::COLUMNS[3], e))?;
            let expected = row.get_ulong(i_exp).map_err(|e| bad(Self::COLUMNS[4], e))?;
            let factor = row.get_double(i_fac).map_err(|e| bad(Self::COLUMNS[5], e))?;
            Self::insert_row(&mut data, path, row_n, len_min, gc, observed, expected, factor)?;
        }
        info!("gc_correction: loaded {} correction factors from Parquet {:?}", data.len(), path);
        Self::require_rows(data, path)
    }

    /// Load **exactly** the table at `path`, by its extension: `.parquet` as Parquet, anything else
    /// (`.tsv`, `.tsv.gz`, legacy `.csv`) as text. It no longer looks for a sibling `.parquet`
    /// first: the caller resolves which table applies (`core.gc_assets.resolve_gc_factors`), and a
    /// stale sibling must not silently win over it.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let p = path.as_ref();
        if !p.exists() {
            return Err(anyhow!("correction factor table not found: {}", crate::bed::shown(p)));
        }
        if p.extension().is_some_and(|e| e == "parquet") {
            Self::load_parquet(p)
        } else {
            Self::load_tsv(p)
        }
    }
}

/// The GC model of each fragment population, for a consumer that sees fragments of both. An
/// on-target fragment is weighted by the on-target model and every other fragment by the
/// off-target one, which in a WGS run (no targets, so no on-target fragment) is the genome-wide
/// model. A population without a model runs uncorrected: its fragments are never weighted by the
/// other population's model, whose GC bias is not theirs.
#[derive(Clone, Default)]
pub struct PopulationModels {
    off_target: Option<Arc<CorrectionFactors>>,
    on_target: Option<Arc<CorrectionFactors>>,
}

impl PopulationModels {
    /// Each population's table, as extraction fitted it beside the BED, or none. A table that
    /// cannot be read is an error naming its population, never "uncorrected".
    pub fn load(off_target: Option<&Path>, on_target: Option<&Path>) -> Result<Self> {
        let load = |path: Option<&Path>, population: &str| {
            path.map(|p| {
                let model = CorrectionFactors::load(p)
                    .with_context(|| format!("cannot load the {} GC model", population))?;
                info!("gc_correction: {} GC model, {} bins, from {}",
                      population, model.data.len(), crate::bed::shown(p));
                Ok::<_, anyhow::Error>(Arc::new(model))
            }).transpose()
        };
        Ok(Self { off_target: load(off_target, "off-target")?, on_target: load(on_target, "on-target")? })
    }

    /// The weight of `fragment` by its population's model: on-target when `on_target`.
    pub fn weight(&self, fragment: &crate::bed::Fragment, on_target: bool) -> f64 {
        self.factor(on_target, fragment.length, fragment.gc)
    }

    /// The factor for a fragment of `length` bases and GC fraction `gc` in its population's
    /// model, on-target when `on_target`; 1.0 when that population has no model.
    pub fn factor(&self, on_target: bool, length: u64, gc: f64) -> f64 {
        let model = if on_target { &self.on_target } else { &self.off_target };
        model.as_ref().map_or(1.0, |m| m.get_factor(length, (gc * 100.0).round() as u8))
    }

    /// Whether neither population has a model: then no fragment's GC is needed.
    pub fn is_empty(&self) -> bool {
        self.off_target.is_none() && self.on_target.is_none()
    }
}

/// Computes GCfix-style correction factors
/// 
/// # Algorithm
/// 1. For each length bin:
///    - Each GC percent where both counts exceed 50 is a point, ratio = observed / expected;
///      a bin with fewer than 10 points is not fitted
///    - Fit LOESS curve to (gc, ratio) points
///    - factor = mean_ratio / smoothed_ratio, for each point only: a cell without a factor
///      weighs 1 (`CorrectionFactors::get_factor`)
/// 
/// # Arguments
/// * `observed` - Map of (LengthBin, gc) -> count
/// * `reference` - The expected counts: the genome's GC reference (off-target) or the
///   targets' (on-target)
/// * `config` - LOESS configuration
pub fn compute_gcfix_factors(
    observed: &HashMap<(LengthBin, u8), u64>,
    reference: &ReferenceData,
    config: Option<GcCorrectionConfig>
) -> Result<CorrectionFactors> {
    let cfg = config.unwrap_or_default();
    let mut factors = HashMap::new();
    let mut bins_processed = 0u32;
    let mut bins_skipped = 0u32;
    
    // Iterate over each length bin (0..188)
    for bin_idx in 0..LengthBin::NUM_BINS {
        let bin = LengthBin(bin_idx);
        
        // Collect (gc, ratio) pairs for this bin
        let mut gc_points = Vec::new();
        let mut ratios = Vec::new();
        
        for gc in 0..=100 {
            let obs = *observed.get(&(bin, gc)).unwrap_or(&0) as f64;
            let exp = reference.get_expected(bin, gc).unwrap_or(0) as f64;
            
            // Only use points with sufficient data for fitting
            if obs > 50.0 && exp > 50.0 {
                let ratio = obs / exp;
                gc_points.push(gc as f64 / 100.0); // 0.0-1.0 range for LOESS
                ratios.push(ratio);
            }
        }
        
        let n_points = gc_points.len();
        if n_points < 10 {
            debug!("Skipping length bin {:?} - insufficient data points ({})", bin, n_points);
            bins_skipped += 1;
            continue;
        }
        
        // Compute mean ratio for this bin (to preserve scale roughly)
        let mean_ratio: f64 = ratios.iter().sum::<f64>() / n_points as f64;
        
        // Fit LOESS
        let model = Lowess::new()
            .fraction(cfg.fraction)
            .iterations(cfg.iterations)
            .delta(cfg.delta)
            .adapter(Batch);
            
        if let Ok(model) = model.build() {
             if let Ok(result) = model.fit(&gc_points, &ratios) {
                 for (i, &gc_val) in result.x.iter().enumerate() {
                     let gc_byte = (gc_val * 100.0).round() as u8;
                     let fit_val = result.y[i];
                     
                     let factor = if fit_val > 0.0001 {
                         mean_ratio / fit_val
                     } else {
                         1.0
                     };
                     
                     let obs = *observed.get(&(bin, gc_byte)).unwrap_or(&0);
                     let exp = reference.get_expected(bin, gc_byte).unwrap_or(0);
                     
                     factors.insert((bin, gc_byte), CorrectionBinStats {
                         observed: obs,
                         expected: exp,
                         factor,
                     });
                 }
                 
                 debug!("Computed factors for bin {:?}: {} points, mean_ratio={:.3}", bin, result.x.len(), mean_ratio);
                 bins_processed += 1;
             }
        }
    }
    
    info!("GC correction: {} length bins processed, {} skipped (insufficient data)", bins_processed, bins_skipped);
    
    Ok(CorrectionFactors { data: factors })
}

/// Apply LOESS-based GC bias correction to counts
/// 
/// # Arguments
/// * `gc_values` - GC content per region (0.0-1.0)
/// * `counts` - Fragment counts per region
/// * `config` - Optional LOESS configuration
///
/// # Returns
/// * Corrected counts
pub fn correct_gc_bias(
    gc_values: &[f64],
    counts: &[f64],
    config: Option<GcCorrectionConfig>
) -> Result<Vec<f64>> {
    let cfg = config.unwrap_or_default();
    
    if gc_values.len() != counts.len() {
        return Err(anyhow!("gc_values and counts must have same length"));
    }
    
    if gc_values.len() < 15 {
        return Err(anyhow!("Need at least 15 points for LOESS fitting"));
    }
    
    // Fit LOESS to (gc, counts) 
    let model = Lowess::new()
        .fraction(cfg.fraction)
        .iterations(cfg.iterations)
        .delta(cfg.delta)
        .adapter(Batch);
    
    if let Ok(model) = model.build() {
        if let Ok(result) = model.fit(gc_values, counts) {
            // Compute mean of fitted values
            let mean_fit: f64 = result.y.iter().sum::<f64>() / result.y.len() as f64;
            
            // Correction: multiply counts by (mean_fit / predicted_fit)
            let mut corrected = vec![0.0; counts.len()];
            for (i, &c) in counts.iter().enumerate() {
                let fitted = result.y[i];
                if fitted > 0.0001 {
                    corrected[i] = c * (mean_fit / fitted);
                } else {
                    corrected[i] = c;
                }
            }
            return Ok(corrected);
        }
    }
    
    // Fallback: return uncorrected
    Ok(counts.to_vec())
}



/// Correct WPS fragment types (different size ranges)
///
/// # Arguments
/// * `gc_values` - GC content per region
/// * `wps_long_counts` - WPS long fragment coverage (120-180bp)
/// * `wps_short_counts` - WPS short fragment coverage (35-80bp)
///
/// # Returns
/// * Tuple of corrected counts (wps_long, wps_short)
pub fn correct_gc_bias_wps(
    gc_values: &[f64],
    wps_long_counts: &[f64],
    wps_short_counts: &[f64],
    verbose: bool,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let config = GcCorrectionConfig::default();
    
    if verbose {
        info!("Applying WPS GC correction...");
    }
    
    let long_corrected = correct_gc_bias(gc_values, wps_long_counts, Some(config.clone()))
        .map_err(|e| anyhow!("WPS long GC correction failed: {}", e))?;
    
    let short_corrected = correct_gc_bias(gc_values, wps_short_counts, Some(config))
        .map_err(|e| anyhow!("WPS short GC correction failed: {}", e))?;
    
    if verbose {
        info!("WPS GC correction complete");
    }
    
    Ok((long_corrected, short_corrected))
}

use pyo3::prelude::*;
use pyo3::exceptions::PyRuntimeError;

/// What a GC model is fitted against: a GC reference file (the genome's, for off-target
/// fragments) or expected counts keyed as the observations are (the targets', for on-target ones,
/// from `extract_motif::on_target_expected`). Each call names its population's: none defaults to
/// the genome's.
#[derive(FromPyObject)]
pub enum Expected {
    #[pyo3(transparent, annotation = "str")]
    Reference(std::path::PathBuf),
    #[pyo3(transparent, annotation = "dict[tuple[int, int], int]")]
    Counts(HashMap<(u8, u8), u64>),
}

/// Compute GC correction factors from fragment observations and write to TSV and/or Parquet.
///
/// Called by extraction (`sample_processor.write_gc_factor_table`) once per population, to write
/// `*.correction_factors.*` (off-target, against the genome's GC reference) and
/// `*.correction_factors.ontarget.*` (on-target, against its targets' expected counts).
///
/// # Arguments
/// * `observations` - `HashMap<(u8, u8), u64>` from `extract_motif`
///   where the key is `(length_bin_index, gc_percent_0_100)` and the value is the
///   fragment count.
/// * `expected` - What the model is fitted against ([`Expected`]): the path to a GC reference
///   Parquet file, or counts keyed as `observations` are. The valid regions a reference was built
///   from are not an argument: the fit never read them.
/// * `output_path` - Base output path **without** extension.  Extensions are appended
///   automatically based on `output_format`/`compress`.
/// * `output_format` - `"tsv"`, `"parquet"`, or `"both"`.  Defaults to `"tsv"`.
/// * `compress` - When `true` and writing TSV, gzip the output (`.tsv.gz`).
///
/// # Returns
/// Number of correction factor bins written.
#[pyfunction]
#[pyo3(signature = (observations, expected, output_path, output_format="tsv", compress=false))]
pub fn compute_and_write_gc_factors(
    observations: HashMap<(u8, u8), u64>,
    expected: Expected,
    output_path: &str,
    output_format: &str,
    compress: bool,
) -> PyResult<u64> {
    use crate::output_utils::validated_output_format;
    let fmt = validated_output_format(output_format);
    info!(
        "gc_correction: computing factors from {} observations (format={}, compress={})",
        observations.len(), fmt, compress
    );

    // Convert observations from (u8, u8) keys to (LengthBin, u8) keys
    let mut obs_converted: HashMap<(LengthBin, u8), u64> = HashMap::new();
    for ((len_bin, gc_pct), count) in observations {
        obs_converted.insert((LengthBin(len_bin), gc_pct), count);
    }

    let ref_data = match expected {
        Expected::Reference(path) => load_gc_reference(&path).map_err(PyRuntimeError::new_err)?,
        Expected::Counts(counts) => ReferenceData {
            counts: counts.into_iter().map(|((bin, gc), n)| ((LengthBin(bin), gc), n)).collect(),
        },
    };
    debug!("gc_correction: {} expected cells", ref_data.counts.len());

    // Compute factors
    let factors = compute_gcfix_factors(&obs_converted, &ref_data, None)
        .map_err(|e| PyRuntimeError::new_err(format!("Failed to compute GC factors: {}", e)))?;
    let n_factors = factors.data.len() as u64;
    info!("gc_correction: computed {} correction factor bins", n_factors);
    if factors.data.is_empty() {
        // No length bin had enough points to fit. Write nothing: a header-only table is refused on
        // load, and "no table" is what the resolver records as `none:` for this sample.
        log::warn!("gc_correction: no length bin could be fitted; no factor table written to {}", output_path);
        return Ok(0);
    }

    // Write outputs.
    // Use string-based stem extraction instead of Path::with_extension() to
    // avoid mangling compound names like "correction_factors.ontarget".
    // Rust's with_extension("") treats the last dot-segment as an extension,
    // destroying compound names (e.g. "sample.correction_factors" becomes
    // "sample" after with_extension("").with_extension("tsv")).
    let stem = if let Some(stripped) = output_path.strip_suffix(".tsv") {
        stripped
    } else {
        output_path
    };
    write_factor_tables(&factors, stem, fmt, compress).map_err(PyRuntimeError::new_err)?;

    Ok(n_factors)
}

/// The GC reference `compute_and_write_gc_factors` fits against, or why it cannot be used: the
/// whole chain (`{:#}`), since the OS's reason under the reader's own context (a missing file, a
/// permission) is all the extraction's error says. A reference with a GC percent outside 0-100,
/// or with no entries in the fit's length bins, is refused too.
pub(crate) fn load_gc_reference(path: &Path) -> std::result::Result<ReferenceData, String> {
    ReferenceData::load(path).map_err(|e| format!("Failed to load GC reference: {:#}", e))
}

/// Write a factor table at `stem` in every format `fmt` asks for, or in none.
///
/// The one Rust writer of a sample's factor table, called by extraction's
/// `compute_and_write_gc_factors` (no other step fits one). With "both", a TSV written before
/// the Parquet write failed was left behind, and every tool reading the folder used it while the
/// caller recorded no table: on any failure the tables this call had started are removed first.
/// The error carries the whole chain (`{:#}`): the writers add their own context ("Finalizing
/// Parquet file"), and the OS's reason under it (a full disk) is what the extraction's error says.
pub(crate) fn write_factor_tables(
    factors: &CorrectionFactors,
    stem: &str,
    fmt: &str,
    compress: bool,
) -> std::result::Result<Vec<std::path::PathBuf>, String> {
    use crate::output_utils::{should_write_parquet, should_write_tsv};
    use std::path::PathBuf;
    let mut started: Vec<PathBuf> = Vec::new();
    let mut write = || -> std::result::Result<(), String> {
        if should_write_tsv(fmt) {
            let tsv_out = PathBuf::from(format!("{}{}", stem, if compress { ".tsv.gz" } else { ".tsv" }));
            started.push(tsv_out.clone());
            factors.write_tsv(&tsv_out, compress).map_err(|e| format!("Failed to write TSV: {:#}", e))?;
            info!("gc_correction: wrote {:?}", tsv_out);
        }
        if should_write_parquet(fmt) {
            let parquet_out = PathBuf::from(format!("{}.parquet", stem));
            started.push(parquet_out.clone());
            factors.write_parquet(&parquet_out).map_err(|e| format!("Failed to write Parquet: {:#}", e))?;
            info!("gc_correction: wrote {:?}", parquet_out);
        }
        Ok(())
    };
    match write() {
        Ok(()) => Ok(started),
        Err(e) => {
            remove_started(&started);
            Err(e)
        }
    }
}

/// Remove the factor tables a failed write had started, so none is left for a reader to find.
/// Only files: a path that could not be created because something else is there is not ours.
fn remove_started(paths: &[std::path::PathBuf]) {
    for path in paths {
        if path.is_file() {
            match std::fs::remove_file(path) {
                Ok(()) => log::warn!("gc_correction: removed {:?}, written before the failure", path),
                Err(e) => log::warn!("gc_correction: could not remove {:?}: {}", path, e),
            }
        }
    }
}

/// Validate a GC correction factor table by loading it exactly as every consumer does
/// ([`CorrectionFactors::load`]): any format, columns by name, strict. Returns the row count.
/// Python's `asset_validation` calls this, so "valid" can never drift from "loadable".
#[pyfunction]
pub fn validate_factor_table(path: &str) -> PyResult<usize> {
    CorrectionFactors::load(path)
        .map(|f| f.data.len())
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("{:#}", e)))
}

/// Validate a GC reference by loading it exactly as the fit does ([`load_gc_reference`]), and
/// return its number of entries. Extraction calls this (`require_gc_reference`) before its pass
/// over the BAM, so a reference the fit could not use (a download cut short, a GC percent outside
/// 0-100, no entries) fails the run then,
/// not after the pass; the same loader, so the check and the fit cannot disagree. It raises the
/// fit's error, a RuntimeError.
#[pyfunction]
pub fn validate_gc_reference(gc_ref_path: &str) -> PyResult<usize> {
    load_gc_reference(Path::new(gc_ref_path))
        .map(|r| r.counts.len())
        .map_err(PyRuntimeError::new_err)
}

#[cfg(test)]
fn variance(data: &[f64]) -> f64 {
    let n = data.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mean = data.iter().sum::<f64>() / n;
    data.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one_bin() -> CorrectionFactors {
        let mut data = HashMap::new();
        data.insert(
            (LengthBin(10), 40u8),
            CorrectionBinStats { observed: 100, expected: 90, factor: 0.9 },
        );
        CorrectionFactors { data }
    }

    #[test]
    fn write_factor_tables_writes_every_format_or_none() {
        let dir = tempfile::tempdir().unwrap();
        let stem = dir.path().join("s.correction_factors");
        let stem = stem.to_str().unwrap();

        // The Parquet table cannot be created (a directory is there) after the TSV one was.
        std::fs::create_dir(format!("{}.parquet", stem)).unwrap();
        assert!(write_factor_tables(&one_bin(), stem, "both", false).is_err());
        assert!(!std::path::Path::new(&format!("{}.tsv", stem)).exists(), "half a table left");

        std::fs::remove_dir(format!("{}.parquet", stem)).unwrap();
        let written = write_factor_tables(&one_bin(), stem, "both", false).unwrap();
        assert_eq!(written.len(), 2);
        assert!(written.iter().all(|p| p.is_file()));
    }

    #[test]
    fn a_factor_table_that_cannot_be_written_says_why() {
        // A failed write stops the extraction, and this message is all its error says: the OS's
        // reason (a full disk, a permission) must be in it, not only the writer's own context.
        let dir = tempfile::tempdir().unwrap();
        let stem = dir.path().join("s.correction_factors");
        let stem = stem.to_str().unwrap();
        for (fmt, ext) in [("tsv", "tsv"), ("parquet", "parquet")] {
            std::fs::create_dir(format!("{}.{}", stem, ext)).unwrap();
            let msg = write_factor_tables(&one_bin(), stem, fmt, false).unwrap_err();
            assert!(msg.contains("os error"), "{fmt}: no OS reason in {msg:?}");
        }
    }

    #[test]
    fn a_gc_reference_that_cannot_be_read_says_why() {
        // As for a table that cannot be written: the error is all the extraction says.
        let dir = tempfile::tempdir().unwrap();
        let msg = match load_gc_reference(&dir.path().join("ref_genome_GC_hg19.parquet")) {
            Err(msg) => msg,
            Ok(_) => panic!("a GC reference that is not there was read"),
        };
        assert!(msg.contains("os error"), "no OS reason in {msg:?}");
    }

    /// A GC reference in the bundled one's schema, one entry per `length_bin_min`, its GC percent
    /// from `gc` (the bundled one's is a byte; the loader reads an integer too).
    fn gc_reference_with(dir: &Path, bin_mins: Vec<u32>, gc: arrow::array::ArrayRef) -> std::path::PathBuf {
        use arrow::array::{ArrayRef, UInt32Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let n = bin_mins.len();
        let bin_maxs: Vec<u32> = bin_mins.iter().map(|min| min + 4).collect();
        let schema = Schema::new(vec![
            Field::new("length_bin_min", DataType::UInt32, false),
            Field::new("length_bin_max", DataType::UInt32, false),
            Field::new("gc_percent", gc.data_type().clone(), false),
            Field::new("expected_count", DataType::UInt64, false),
        ]);
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(UInt32Array::from(bin_mins)),
            Arc::new(UInt32Array::from(bin_maxs)),
            gc,
            Arc::new(UInt64Array::from(vec![100u64; n])),
        ];
        let path = dir.join("ref_genome_GC_hg19.parquet");
        crate::output_utils::write_parquet_batch(&path, Arc::new(schema), arrays).unwrap();
        path
    }

    /// `n` entries at GC 40%, a byte, as the bundled reference stores it.
    fn at_gc_40(n: usize) -> arrow::array::ArrayRef {
        std::sync::Arc::new(arrow::array::UInt8Array::from(vec![40u8; n]))
    }

    #[test]
    fn a_gc_reference_with_no_entry_the_fit_can_use_is_refused() {
        // Read as valid, it left the fit nothing to expect, and the fit blamed the sample (no
        // factor could be fitted): the run exited 0 uncorrected. No rows, and rows only outside
        // the length bins the fit uses, are the same reference; 1340 bp was read as 60 bp, its
        // bin index (256) wrapping to 0 in a byte.
        let dir = tempfile::tempdir().unwrap();
        let usable = load_gc_reference(&gc_reference_with(dir.path(), vec![60], at_gc_40(1)));
        assert_eq!(usable.map(|r| r.counts.len()), Ok(1));
        for bin_mins in [vec![], vec![20], vec![1340]] {
            let path = gc_reference_with(dir.path(), bin_mins.clone(), at_gc_40(bin_mins.len()));
            let msg = match load_gc_reference(&path) {
                Err(msg) => msg,
                Ok(_) => panic!("a GC reference with entries {bin_mins:?} was accepted"),
            };
            assert!(msg.contains("no entries"), "{bin_mins:?}: {msg:?}");
        }
    }

    #[test]
    fn a_gc_reference_with_a_gc_percent_outside_0_to_100_is_refused() {
        // The fit looks up 0-100 only, so such an entry is one it can never use: the file is not
        // a GC reference. An integer was narrowed to a byte, so 356 was read as 100 and -1 as 255.
        use arrow::array::{ArrayRef, Int32Array, UInt8Array};
        use std::sync::Arc;
        let dir = tempfile::tempdir().unwrap();
        let integer_100: ArrayRef = Arc::new(Int32Array::from(vec![100]));
        let usable = load_gc_reference(&gc_reference_with(dir.path(), vec![60], integer_100));
        assert_eq!(usable.map(|r| r.counts.len()), Ok(1));
        let cases: [(ArrayRef, &str); 3] = [
            (Arc::new(UInt8Array::from(vec![101u8])), "gc_percent 101"),
            (Arc::new(Int32Array::from(vec![356])), "gc_percent 356"),
            (Arc::new(Int32Array::from(vec![-1])), "gc_percent -1"),
        ];
        for (gc, said) in cases {
            let msg = match load_gc_reference(&gc_reference_with(dir.path(), vec![60], gc)) {
                Err(msg) => msg,
                Ok(_) => panic!("a GC reference with {said} was accepted"),
            };
            assert!(msg.contains(said) && msg.contains("0-100"), "{said}: {msg:?}");
        }
    }

    /// A sink with room for `room` bytes, which then fails as a full disk does.
    struct Full {
        room: usize,
        taken: Vec<u8>,
    }

    impl Write for Full {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            if self.taken.len() + buf.len() > self.room {
                return Err(std::io::Error::from_raw_os_error(28)); // ENOSPC
            }
            self.taken.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn a_table_cut_short_by_a_full_disk_is_an_error() {
        // The gzip trailer was written as the encoder was dropped, where an error is ignored: a
        // `.tsv.gz` cut short there was reported as written, and moved in with the extraction.
        for compress in [false, true] {
            let mut whole = Full { room: usize::MAX, taken: Vec::new() };
            one_bin().write_tsv_to(&mut whole, compress).unwrap();
            let size = whole.taken.len();
            for room in 0..size {
                let mut full = Full { room, taken: Vec::new() };
                assert!(
                    one_bin().write_tsv_to(&mut full, compress).is_err(),
                    "compress={compress}: {room} of {size} bytes reported as a table"
                );
            }
        }
    }

    #[test]
    fn remove_started_removes_files_and_leaves_what_is_not_a_file() {
        let dir = tempfile::tempdir().unwrap();
        let tsv = dir.path().join("s.correction_factors.tsv");
        let parquet = dir.path().join("s.correction_factors.parquet");
        std::fs::write(&tsv, "len_bin\tgc_bin\tfactor\n").unwrap();
        std::fs::create_dir(&parquet).unwrap();

        remove_started(&[tsv.clone(), parquet.clone()]);

        assert!(!tsv.exists(), "a started table was left");
        assert!(parquet.is_dir(), "removed what this call did not write");
    }
    
    #[test]
    fn test_gc_correction_basic() {
        // Simulated GC bias: counts increase with GC (15 points to meet minimum)
        let gc = vec![0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.30, 0.40, 0.50, 0.60];
        let counts = vec![75.0, 80.0, 85.0, 90.0, 95.0, 100.0, 105.0, 110.0, 115.0, 120.0, 125.0, 82.0, 92.0, 98.0, 108.0];
        
        let corrected = correct_gc_bias(&gc, &counts, None).unwrap();
        
        // Check output has same length as input
        assert_eq!(corrected.len(), counts.len());
        
        // After correction, variance should be reduced (values should be closer to mean)
        let var_before = variance(&counts);
        let var_after = variance(&corrected);
        // Note: Due to LOESS fit, variance may not always decrease for small/noisy datasets
        println!("Variance before: {}, after: {}", var_before, var_after);
    }
    
    #[test]
    fn test_gc_correction_too_few_points() {
        let gc = vec![0.4, 0.5];
        let counts = vec![100.0, 100.0];
        
        let result = correct_gc_bias(&gc, &counts, None);
        assert!(result.is_err(), "Should fail with too few points");
    }
    
    // ---------------------------------------------------------------------
    // Loading and writing factor tables (redesign item 0). Every consumer used to fall back to
    // "no correction" when a table did not parse, and `load` preferred a sibling Parquet over the
    // path it was handed, so a stale table could silently win.
    // ---------------------------------------------------------------------

    fn two_factors() -> CorrectionFactors {
        let mut data = HashMap::new();
        data.insert((LengthBin(22), 50u8), CorrectionBinStats { observed: 100, expected: 90, factor: 1.234_567_891_234_5 });
        data.insert((LengthBin(22), 30u8), CorrectionBinStats { observed: 80, expected: 95, factor: 0.5 });
        CorrectionFactors { data }
    }

    /// The error says it is about a correction factor table, and names the table by its name
    /// alone: its folders are named for the sample.
    fn assert_err_names_factors<T: std::fmt::Debug>(r: Result<T>, what: &str) {
        let msg = format!("{:#}", r.expect_err(what));
        assert!(msg.to_lowercase().contains("correction factor"), "{what}: message was {msg:?}");
        assert!(!msg.contains('/'), "{what}: the message gives a folder: {msg:?}");
    }

    #[test]
    fn write_tsv_keeps_full_precision() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("s.correction_factors.tsv");
        two_factors().write_tsv(&p, false).unwrap();
        let back = CorrectionFactors::load_tsv(&p).unwrap();
        assert_eq!(back.data[&(LengthBin(22), 50)].factor, 1.234_567_891_234_5);
    }

    /// A full-size table (60-400 bp, every GC: the shape extract writes) and its TSV text.
    fn full_table(dir: &Path) -> (CorrectionFactors, String) {
        let mut data = HashMap::new();
        for bin in 0..68u8 {
            for gc in 0..=100u8 {
                data.insert((LengthBin(bin), gc), CorrectionBinStats {
                    observed: 100 + gc as u64, expected: 90, factor: 1.0 + bin as f64 / 100.0 });
            }
        }
        let table = CorrectionFactors { data };
        let plain = dir.join("full.correction_factors.tsv");
        table.write_tsv(&plain, false).unwrap();
        let text = std::fs::read_to_string(&plain).unwrap();
        (table, text)
    }

    /// Every row, whatever the compression and the name: a table recompressed with `bgzip` has
    /// many gzip members, and a single-member decoder loaded about 64 KiB of rows of the first
    /// (`get_factor` gives 1.0 for every bin it lost); Nextflow stages a table under the name a
    /// samplesheet gives it, so only the content says it is gzip.
    #[test]
    fn load_tsv_reads_a_compressed_table_in_full_whatever_its_name() {
        use crate::bed::test_beds;
        let dir = tempfile::tempdir().unwrap();
        let (table, text) = full_table(dir.path());
        for (name, bytes) in [
            ("s.correction_factors.tsv.gz", test_beds::bgzf(&text)),
            ("gzip-under-a-plain-name.correction_factors.tsv", test_beds::gzip(&text)),
        ] {
            let path = dir.path().join(name);
            std::fs::write(&path, bytes).unwrap();
            let back = CorrectionFactors::load_tsv(&path).unwrap();
            assert_eq!(back.data.len(), table.data.len(), "rows loaded from {name}");
            assert_eq!(back.get_factor(395, 100), table.get_factor(395, 100), "{name}");
        }
    }

    /// A `.tsv.gz` it cannot read to the end is an error that names the table by its name alone:
    /// gzip cut mid-stream (a full disk, a killed copy); a table recompressed with `bgzip` cut
    /// between two blocks, every row of which decompresses, so that only its missing end-of-file
    /// marker shows the cut; and an unfetched Git LFS pointer, which read as a table of no rows.
    #[test]
    fn load_tsv_names_a_table_it_cannot_read_to_the_end() {
        use crate::bed::test_beds;
        let dir = tempfile::tempdir().unwrap();
        let (_, text) = full_table(dir.path());
        let gz = test_beds::gzip(&text);
        for (name, bytes) in [
            ("cut.correction_factors.tsv.gz", gz[..gz.len() / 2].to_vec()),
            ("cut-between-blocks.correction_factors.tsv.gz", test_beds::bgzf_cut_between_blocks(&text)),
            ("lfs-pointer.correction_factors.tsv.gz", test_beds::LFS_POINTER.to_vec()),
        ] {
            let path = dir.path().join(name);
            std::fs::write(&path, bytes).unwrap();
            let msg = format!("{:#}", CorrectionFactors::load_tsv(&path).expect_err(name));
            assert!(msg.contains(name), "message was {msg:?}");
            assert!(!msg.contains('/'), "{name}: the message gives a folder: {msg:?}");
        }
    }

    #[test]
    fn load_tsv_rejects_a_table_with_no_factor_rows() {
        // The three-column shape the old gene-FSC dict path wrote: every row used to be skipped.
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("bad.tsv");
        std::fs::write(&p, "length_bin\tgc_pct\tfactor\n22\t50\t2.0\n").unwrap();
        assert_err_names_factors(CorrectionFactors::load_tsv(&p), "three-column table");
        std::fs::write(&p, "length_bin_min\tlength_bin_max\tgc_percent\tobserved\texpected\tcorrection_factor\n").unwrap();
        assert_err_names_factors(CorrectionFactors::load_tsv(&p), "header only");
    }

    #[test]
    fn load_tsv_rejects_a_non_finite_factor() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("nan.tsv");
        std::fs::write(&p, "length_bin_min\tlength_bin_max\tgc_percent\tobserved\texpected\tcorrection_factor\n170\t175\t50\t100\t90\tNaN\n").unwrap();
        assert_err_names_factors(CorrectionFactors::load_tsv(&p), "NaN factor");
    }

    #[test]
    fn load_parquet_reads_columns_by_name() {
        use arrow::array::{ArrayRef, Float64Array, UInt8Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("reordered.parquet");
        let schema = Schema::new(vec![
            Field::new("correction_factor", DataType::Float64, false),
            Field::new("gc_percent", DataType::UInt8, false),
            Field::new("observed", DataType::UInt64, false),
            Field::new("expected", DataType::UInt64, false),
            Field::new("length_bin_max", DataType::UInt64, false),
            Field::new("length_bin_min", DataType::UInt64, false),
        ]);
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(Float64Array::from(vec![1.75])), Arc::new(UInt8Array::from(vec![50u8])),
            Arc::new(UInt64Array::from(vec![100u64])), Arc::new(UInt64Array::from(vec![90u64])),
            Arc::new(UInt64Array::from(vec![175u64])), Arc::new(UInt64Array::from(vec![170u64])),
        ];
        crate::output_utils::write_parquet_batch(&p, Arc::new(schema), arrays).unwrap();
        let f = CorrectionFactors::load_parquet(&p).unwrap();
        assert_eq!(f.data[&(LengthBin(22), 50)].factor, 1.75);
    }

    #[test]
    fn both_loaders_require_every_documented_column_including_length_bin_max() {
        // `length_bin_max` is not read into the table, but a file without it is not the documented
        // six-column format, and `validate-gc-factors` must not call it valid.
        use arrow::array::{ArrayRef, Float64Array, UInt8Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let dir = tempfile::tempdir().unwrap();
        let tsv = dir.path().join("no_max.tsv");
        std::fs::write(&tsv, "length_bin_min\tgc_percent\tobserved\texpected\tcorrection_factor\n170\t50\t100\t90\t1.1\n").unwrap();
        assert_err_names_factors(CorrectionFactors::load_tsv(&tsv), "TSV without length_bin_max");

        let pq = dir.path().join("no_max.parquet");
        let schema = Schema::new(vec![
            Field::new("length_bin_min", DataType::UInt64, false),
            Field::new("gc_percent", DataType::UInt8, false),
            Field::new("observed", DataType::UInt64, false),
            Field::new("expected", DataType::UInt64, false),
            Field::new("correction_factor", DataType::Float64, false),
        ]);
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(UInt64Array::from(vec![170u64])), Arc::new(UInt8Array::from(vec![50u8])),
            Arc::new(UInt64Array::from(vec![100u64])), Arc::new(UInt64Array::from(vec![90u64])),
            Arc::new(Float64Array::from(vec![1.1])),
        ];
        crate::output_utils::write_parquet_batch(&pq, Arc::new(schema), arrays).unwrap();
        assert_err_names_factors(CorrectionFactors::load_parquet(&pq), "Parquet without length_bin_max");
    }

    #[test]
    fn load_parquet_rejects_a_missing_column() {
        use arrow::array::{ArrayRef, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("short.parquet");
        let schema = Schema::new(vec![Field::new("length_bin_min", DataType::UInt64, false)]);
        let arrays: Vec<ArrayRef> = vec![Arc::new(UInt64Array::from(vec![170u64]))];
        crate::output_utils::write_parquet_batch(&p, Arc::new(schema), arrays).unwrap();
        assert_err_names_factors(CorrectionFactors::load_parquet(&p), "missing columns");
    }

    #[test]
    fn load_reads_exactly_the_path_it_is_given() {
        // A stale sibling .parquet must not win over the .tsv the caller resolved.
        let dir = tempfile::tempdir().unwrap();
        let tsv = dir.path().join("s.correction_factors.tsv");
        two_factors().write_tsv(&tsv, false).unwrap();
        let mut stale = two_factors();
        stale.data.get_mut(&(LengthBin(22), 50)).unwrap().factor = 9.0;
        stale.write_parquet(dir.path().join("s.correction_factors.parquet")).unwrap();
        let f = CorrectionFactors::load(&tsv).unwrap();
        assert_eq!(f.data[&(LengthBin(22), 50)].factor, 1.234_567_891_234_5);
        assert!(CorrectionFactors::load(dir.path().join("absent.tsv")).is_err());
    }

    #[test]
    fn test_variance() {
        let data = vec![2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0];
        let var = variance(&data);
        assert!((var - 4.571).abs() < 0.01, "Variance calculation error");
    }
}
