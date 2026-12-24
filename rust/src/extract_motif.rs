//! BAM/CRAM Fragment Extraction with Motif Counting
//!
//! Extracts cfDNA fragments from BAM/CRAM files in a single pass:
//! - Fragment coordinates → BED.gz output
//! - End motif (EM) k-mer counts
//! - Breakpoint motif (BPM) k-mer counts
//! - GC content observations for bias correction
//!
//! For panel data, separates on-target and off-target counts.
//! Off-target is used for unbiased GC model training.

use pyo3::prelude::*;
use std::fs::File;
use std::io::Write;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;
use rust_htslib::bam::Read;
use std::path::Path;
use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;
use log::{info, debug};
use noodles::bgzf;

// Use shared utilities to avoid code duplication
use crate::motif_utils::{reverse_complement, calculate_gc};
use crate::contigs::{norm_chrom, ContigNames};
use crate::targets::Targets;
use crate::inputs::{open_bam, open_reference, undecodable_read, Reference};

struct Chunk {
    tid: u32,
    chrom: String,
    /// The reference FASTA's name for `chrom`, used by every sequence fetch; `None` when the
    /// reference lacks the contig (a decoy or alt), so its fragments get no GC.
    fasta_name: Option<String>,
    start: u64,
    end: u64,
}

// Result from a single chunk
struct ChunkResult {
    /// (fragment start, BED line). The start is kept alongside so the
    /// writer can restore coordinate order: a reverse-oriented fragment
    /// begins before the read that produced it, so read order is no longer
    /// fragment order and tabix would reject the output.
    fragments: Vec<(u64, String)>,
    // Off-target motifs (primary - unbiased)
    end_motifs: HashMap<String, u64>,
    bp_motifs: HashMap<String, u64>,
    // On-target motifs (for comparison - PCR biased)
    end_motifs_on: HashMap<String, u64>,
    bp_motifs_on: HashMap<String, u64>,
    count: u64,
    // GC observations for correction factor computation
    // Key: (length_bin, gc_percent), Value: count
    gc_observations: HashMap<(u8, u8), u64>,         // Off-target (unbiased)
    gc_observations_ontarget: HashMap<(u8, u8), u64>, // On-target (for panel mode)
    // Fragments whose contig the reference lacks (their GC cannot be computed), and fragments
    // whose GC fetch failed on a contig it has. Neither enters the GC observations.
    n_missing_contig: u64,
    n_gc_fetch_failed: u64,
}

impl ChunkResult {
    fn new() -> Self {
        Self {
            fragments: Vec::new(),
            end_motifs: HashMap::new(),
            bp_motifs: HashMap::new(),
            end_motifs_on: HashMap::new(),
            bp_motifs_on: HashMap::new(),
            count: 0,
            gc_observations: HashMap::new(),
            gc_observations_ontarget: HashMap::new(),
            n_missing_contig: 0,
            n_gc_fetch_failed: 0,
        }
    }
}

/// The blacklist's regions (chrom, start, end), contig names without a leading `chr`, so `chr1` and
/// `1` match; queries go through [`overlaps_region`], which normalises the same way. The bundled
/// hg19 blacklist names `chr1` while MSK-ACCESS BAMs name `1`: with exact matching it matched
/// nothing and was never applied. The targets are read by [`Targets`], as on every other route.
///
/// A BED that cannot be opened, or read to its end, is an error naming it. This used to skip the
/// first and stop quietly at the second, keeping the regions before the damage: a truncated
/// blacklist left in fragments it should remove.
fn load_regions(path: &str) -> anyhow::Result<HashSet<(String, u64, u64)>> {
    use anyhow::Context as _;
    let mut regions = HashSet::new();
    let path_buf = std::path::PathBuf::from(path);
    let reader = crate::bed::get_reader(&path_buf)?;
    for line in reader.lines() {
        let line = line.with_context(|| format!("Failed to read region BED: {:?}", path_buf))?;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() >= 3 {
            if let (Ok(start), Ok(end)) = (fields[1].parse(), fields[2].parse()) {
                regions.insert((norm_chrom(fields[0]).to_string(), start, end));
            }
        }
    }
    Ok(regions)
}

fn overlaps_region(chrom: &str, start: u64, end: u64, exclude: &HashSet<(String, u64, u64)>) -> bool {
    let chrom = norm_chrom(chrom);
    for (ex_chrom, ex_start, ex_end) in exclude {
        if chrom == ex_chrom && start < *ex_end && end > *ex_start {
            return true;
        }
    }
    false
}

// NOTE: reverse_complement and calculate_gc moved to motif_utils.rs

/// The reference interval `[start, end)` of a fragment `length` bases long, from either of its
/// reads: extraction's definition, which mFSD shares.
///
/// The fragment spans the outermost bases of the pair, which is not `pos() + length` when this
/// read is the rightmost one: there `pos()` is near the fragment's 3' end and the interval lands
/// ~(length - read_length) too far right. Consensus BAMs normalise R1 to forward so this is rare
/// there (<1%), but uncollapsed and WGS input run ~50%.
///
/// Branch on the TLEN sign, not on is_reverse(). htslib gives the rightmost segment of a pair a
/// negative TLEN, and "am I the rightmost read" is exactly the question here. The two agree for
/// well-formed FR pairs and diverge for malformed ones -- data contains records flagged forward
/// whose mate lies to their left. A read with TLEN 0 is its own fragment, from its start.
pub(crate) fn fragment_span(record: &rust_htslib::bam::Record, length: u64) -> (u64, u64) {
    if record.insert_size() >= 0 {
        let start = record.pos() as u64;
        (start, start + length)
    } else {
        let end = record.cigar().end_pos() as u64;
        (end.saturating_sub(length), end)
    }
}

/// The GC fraction of `[start, end)` on the reference's contig `name`, as extraction computes the
/// GC its factor tables are fitted on: N bases are not counted. None when the fetch fails.
pub(crate) fn fragment_gc(fasta: &Reference, name: &str, start: u64, end: u64) -> Option<f64> {
    fasta.fetch_seq(name, start as usize, (end - 1) as usize).ok().map(|seq| calculate_gc(&seq))
}

/// The length bins extraction observes: 5 bp bins from 60 bp, every length from 395 bp in the last.
pub(crate) const GC_LENGTH_BINS: u8 = 68;

/// The GC percent extraction files a fragment of GC fraction `gc` under.
pub(crate) fn gc_percent(gc: f64) -> u8 {
    (gc * 100.0).round() as u8
}

/// The fragment length the expected counts use for length bin `bin`: its midpoint, as the genome
/// reference's do.
pub(crate) fn bin_midpoint(bin: u8) -> u64 {
    let (lo, hi) = crate::gc_reference::LENGTH_BINS[bin as usize];
    u64::from((lo + hi) / 2)
}

/// The expected counts the on-target GC model is fitted against: for each length bin extraction
/// observes, at the bin's midpoint length, every fragment that overlaps a target, lies inside its
/// contig and misses the blacklist, at extraction's GC percent ([`fragment_gc`], [`gc_percent`]),
/// each counted once however many targets it overlaps.
///
/// The genome-wide reference is the wrong expected for these fragments: fitted against it, the
/// model removed the targets' own GC composition along with the bias, and on the PON donors'
/// panels it inverted the bias. The off-target model keeps the genome's. A target on a contig the
/// reference lacks adds nothing, as fragments there enter no model.
pub(crate) fn on_target_expected(
    fasta: &Reference,
    contigs: &ContigNames,
    targets: &Targets,
    exclude: &HashSet<(String, u64, u64)>,
) -> Result<HashMap<(u8, u8), u64>, String> {
    let longest = bin_midpoint(GC_LENGTH_BINS - 1);
    // Targets in clusters no fragment can span the gap between (`longest` or more apart), so
    // each cluster is one fetch and no fragment is counted in two. `intervals` runs by contig,
    // then start.
    let mut clusters: Vec<(&str, u64, Vec<(u64, u64)>)> = Vec::new();
    for (contig, start, end) in targets.intervals() {
        match clusters.last_mut() {
            Some((c, reach, blocks)) if *c == contig && start < *reach + longest => {
                blocks.push((start, end));
                *reach = (*reach).max(end);
            }
            _ => clusters.push((contig, end, vec![(start, end)])),
        }
    }
    let mut table = vec![[0u64; 101]; usize::from(GC_LENGTH_BINS)];
    let mut absent = 0usize;
    for (contig, reach, blocks) in &clusters {
        let Some(name) = contigs.resolve(contig, 0).name().map(str::to_string) else {
            absent += blocks.len();
            continue;
        };
        let contig_len = fasta.fetch_seq_len(&name);
        let w0 = blocks[0].0.saturating_sub(longest);
        let w1 = (reach + longest).min(contig_len);
        if w0 >= w1 {
            continue; // targets past the contig's end: no fragment there
        }
        let seq = fasta.fetch_seq(&name, w0 as usize, (w1 - 1) as usize).map_err(|e| {
            format!("cannot fetch {name}:{w0}-{w1} for the on-target GC model's expected counts: {e}")
        })?;
        // Running GC and ACGT counts, as `calculate_gc` counts them: an N is neither.
        let (mut gc, mut acgt) = (vec![0u32; seq.len() + 1], vec![0u32; seq.len() + 1]);
        for (i, b) in seq.iter().enumerate() {
            let (g, v) = match b {
                b'G' | b'g' | b'C' | b'c' => (1, 1),
                b'A' | b'a' | b'T' | b't' => (0, 1),
                _ => (0, 0),
            };
            gc[i + 1] = gc[i] + g;
            acgt[i + 1] = acgt[i] + v;
        }
        // The blacklist entries this window can reach, under extraction's overlap rule.
        let blacklisted: Vec<(u64, u64)> = exclude
            .iter()
            .filter(|(c, s, e)| c == contig && *s < w1 && *e > w0)
            .map(|&(_, s, e)| (s, e))
            .collect();
        for bin in 0..GC_LENGTH_BINS {
            let len = bin_midpoint(bin);
            if len > contig_len {
                continue;
            }
            let mut next = 0; // the first start not yet counted
            for &(a, b) in blocks {
                let first = a.saturating_sub(len - 1).max(next);
                let last = (b - 1).min(contig_len - len);
                if first > last {
                    continue;
                }
                for start in first..=last {
                    let end = start + len;
                    if blacklisted.iter().any(|&(s, e)| start < e && end > s) {
                        continue;
                    }
                    let (i, j) = ((start - w0) as usize, (end - w0) as usize);
                    let valid = acgt[j] - acgt[i];
                    let fraction = if valid == 0 { 0.0 } else { f64::from(gc[j] - gc[i]) / f64::from(valid) };
                    table[usize::from(bin)][usize::from(gc_percent(fraction))] += 1;
                }
                next = last + 1;
            }
        }
    }
    let counts: HashMap<(u8, u8), u64> = table
        .iter()
        .enumerate()
        .flat_map(|(bin, row)| {
            row.iter().enumerate().filter(|(_, n)| **n > 0).map(move |(pct, n)| ((bin as u8, pct as u8), *n))
        })
        .collect();
    info!(
        "On-target GC model: its expected counts are the {} fragments its targets could yield{}",
        counts.values().sum::<u64>(),
        if absent > 0 { format!(" ({absent} target intervals on contigs the reference lacks add none)") } else { String::new() }
    );
    Ok(counts)
}

#[derive(Clone)]
pub struct UnifiedConfig {
    pub mapq: u8,
    pub min_len: u32,
    pub max_len: u32,
    pub kmer: usize,
    pub count_motifs: bool,
    pub output_bed: bool,
    pub skip_duplicates: bool,
    pub require_proper_pair: bool,
}

/// Unified Parallel Engine
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (bam_path, fasta_path, mapq=20, min_len=65, max_len=400, kmer=4, threads=0, output_bed_path=None, output_motif_prefix=None, exclude_path=None, target_regions_path=None, skip_duplicates=true, require_proper_pair=true, silent=false, gc_correct=true))]
pub fn process_bam_parallel(
    py: Python<'_>,
    bam_path: String,
    fasta_path: String,
    mapq: u8,
    min_len: u32,
    max_len: u32,
    kmer: usize,
    threads: usize,
    output_bed_path: Option<String>,
    output_motif_prefix: Option<String>,
    exclude_path: Option<String>,
    target_regions_path: Option<String>,
    skip_duplicates: bool,
    require_proper_pair: bool,
    silent: bool,
    gc_correct: bool,
) -> PyResult<(
    u64,                      // fragment count
    HashMap<String, u64>,     // end_motifs (off-target)
    HashMap<String, u64>,     // bp_motifs (off-target)
    HashMap<(u8, u8), u64>,   // gc_observations (off-target)
    HashMap<String, u64>,     // end_motifs_on (on-target)
    HashMap<String, u64>,     // bp_motifs_on (on-target)
    HashMap<(u8, u8), u64>,   // gc_observations_ontarget (on-target)
    HashMap<String, u64>,     // contig counts: fragments_on_missing_contig, gc_fetch_failed
    HashMap<(u8, u8), u64>,   // gc_expected_ontarget: what the on-target model is fitted against
)> {
    
    // 1. Configure Global Thread Pool if needed
    if threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    }
    
    // A region BED that cannot be read to the end is an error (`{:#}` keeps the cause and the
    // file's name), not the regions before the damage.
    let load = |p: &str| load_regions(p)
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{:#}", e)));

    // Load blacklist (Main thread)
    let exclude_regions = match exclude_path {
        Some(p) => load(&p)?,
        None => HashSet::new(),
    };
    // To share with Rayon, we wrap in Arc
    let exclude_arc = std::sync::Arc::new(exclude_regions);

    // The targets, for the off-target GC model (panel data like MSK-ACCESS)
    let targets = match target_regions_path {
        Some(ref p) => {
            let targets = Targets::read(Path::new(p))
                .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))?;
            info!("Panel mode: fragments split on- and off-target by {} target intervals", targets.len());
            Some(targets)
        },
        None => None,
    };
    let targets = std::sync::Arc::new(targets);

    // The reference's contigs (names and lengths), for the one BAM-to-FASTA rule in contigs.rs.
    // A reference that cannot be opened is an error: it used to leave every fragment at GC 0.
    let contig_names = open_reference(Path::new(&fasta_path))
        .map(|fa| ContigNames::from_faidx(&fa))
        .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;

    // The fragments these targets could yield, under this extraction's blacklist and GC: what the
    // on-target model is fitted against. Only with the BED, the one way GC is observed, and only
    // when the model is to be fitted (`gc_correct`).
    let gc_expected_ontarget = match targets.as_ref() {
        Some(t) if gc_correct && output_bed_path.is_some() => {
            let fa = open_reference(Path::new(&fasta_path)).map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;
            on_target_expected(&fa, &contig_names, t, &exclude_arc).map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?
        }
        _ => HashMap::new(),
    };

    let config = UnifiedConfig {
        mapq,
        min_len,
        max_len,
        kmer,
        count_motifs: output_motif_prefix.is_some(),
        output_bed: output_bed_path.is_some(),
        skip_duplicates,
        require_proper_pair,
    };
    
    // 2. Scan Header for Chunks
    // We need to read the BAM header once to define chunks
    let bam_reader = open_bam(Path::new(&bam_path))
        .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;
    
    let header = bam_reader.header();
    let bam_contigs: Vec<(String, u64)> = header.target_names().iter().enumerate()
        .map(|(tid, name)| (String::from_utf8_lossy(name).to_string(),
                            header.target_len(tid as u32).unwrap_or(0)))
        .collect();

    // Resolve every BAM contig before any read is processed. A primary contig the reference lacks,
    // or any contig whose length differs (another assembly), is an error; other absent contigs
    // (decoys, alts) are counted per fragment and reported by the caller.
    let fasta_names = contig_names.resolve_header(&bam_contigs)
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(
            format!("{} against reference {}: {}", bam_path, fasta_path, e)))?;
    let absent: Vec<&str> = bam_contigs.iter().zip(&fasta_names)
        .filter(|(_, f)| f.is_none()).map(|((n, _), _)| n.as_str()).collect();
    if !absent.is_empty() {
        info!("{} BAM contigs are not in the reference (decoys, alts, unplaced); their fragments get no GC: {}{}",
              absent.len(), absent[..absent.len().min(5)].join(", "), if absent.len() > 5 { ", ..." } else { "" });
    }

    let mut chunks = Vec::new();
    let chunk_size = 10_000_000; // 10Mb chunks

    for (tid, ((name, len), fasta_name)) in bam_contigs.iter().zip(fasta_names).enumerate() {
        let mut start = 0;
        while start < *len {
            let end = (start + chunk_size).min(*len);
            chunks.push(Chunk {
                tid: tid as u32,
                chrom: name.clone(),
                fasta_name: fasta_name.clone(),
                start,
                end,
            });
            start = end;
        }
    }
    
    info!("Split genome into {} chunks. Processing...", chunks.len());
    
    // Progress Bar (hidden when called from wrapper)
    let pb = if silent {
        ProgressBar::hidden()
    } else {
        let pb = ProgressBar::new(chunks.len() as u64);
        pb.set_style(ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
            .unwrap()
            .progress_chars("#>-"));
        pb.enable_steady_tick(Duration::from_millis(100));
        pb
    };

    // Release GIL before par_iter to prevent pyo3-log deadlock
    let results: Vec<ChunkResult> = py.allow_threads(|| {
        chunks.par_iter().map(|chunk| -> Result<ChunkResult, String> {
        let mut result = ChunkResult::new();

        // Thread-local readers. Both opened on the main thread, so a failure here is the file
        // failing under the run: an error, not a chunk of the sample quietly left out.
        let mut local_bam = open_bam(Path::new(&bam_path))?;

        // Only open FASTA if needed (for GC or Breakpoint Motif)
        let local_fasta = if config.output_bed || (config.count_motifs && kmer > 0) {
            Some(open_reference(Path::new(&fasta_path))?)
        } else { None };

        // Fetch Region
        local_bam.fetch((chunk.tid, chunk.start, chunk.end)).map_err(|e| {
            format!("BAM {bam_path}: {}:{}-{} cannot be fetched: {e}", chunk.chrom, chunk.start, chunk.end)
        })?;

        // The reference's name for this contig, for every fetch below; `None` when it lacks it.
        let fasta_name = chunk.fasta_name.as_deref();

        let context_len = (config.kmer as f64 / 2.0).ceil() as usize;

        for record_res in local_bam.records() {
            let record = record_res.map_err(|e| {
                undecodable_read(Path::new(&bam_path), &chunk.chrom, chunk.start, chunk.end, e)
            })?;

            // Standard Filters
            if record.is_unmapped() || record.is_secondary() || record.is_supplementary() 
               || record.is_quality_check_failed() { continue; }
            
            if config.skip_duplicates && record.is_duplicate() { continue; }
            if record.mapq() < config.mapq { continue; }
            
            if config.require_proper_pair
                 && (!record.is_paired() || !record.is_proper_pair()) { continue; }
            
            // Note: We iterate ALL reads in the chunk.
            // But chunks overlap (boundary issues).
            // Logic: process read only if its start position is within [chunk.start, chunk.end)
            if (record.pos() as u64) < chunk.start || (record.pos() as u64) >= chunk.end {
                continue;
            }

            // --- The fragment, from either mate ---
            let tlen_signed = record.insert_size();
            let tlen = tlen_signed.unsigned_abs();
            if tlen < config.min_len as u64 || tlen > config.max_len as u64 { continue; }

            let (start, end) = fragment_span(&record, tlen);

            if !exclude_arc.is_empty() && overlaps_region(&chunk.chrom, start, end, &exclude_arc) {
                continue;
            }
            let is_on_target = targets.as_ref().as_ref().is_some_and(|t| t.overlaps(&chunk.chrom, start, end));

            // --- Fragment count, contig counts, BED and GC: R1 only, so each pair counts once ---
            if record.is_first_in_template() {
                result.count += 1;
                if fasta_name.is_none() { result.n_missing_contig += 1; }

                if config.output_bed {
                    // None when the reference lacks the contig or the fetch fails. Such a fragment
                    // is still written (GC 0.0 in the BED, as before) but enters no GC observation:
                    // counted at 0% it would bias the model's lowest bin.
                    let gc = match (fasta_name, &local_fasta) {
                        (Some(name), Some(fa)) => {
                            let gc = fragment_gc(fa, name, start, end);
                            if gc.is_none() { result.n_gc_fetch_failed += 1; }
                            gc
                        }
                        // Not reached: the reference opens above whenever the BED is written.
                        (Some(_), None) => { result.n_gc_fetch_failed += 1; None }
                        (None, _) => None,
                    };

                    result
                        .fragments
                        .push((start, format!("{}\t{}\t{}\t{:.4}", chunk.chrom, start, end, gc.unwrap_or(0.0))));

                    // GC observation for correction factor computation, in the bins and at the GC
                    // percent `on_target_expected` counts its fragments in. Panel mode: separate
                    // on-target and off-target for dual GC models.
                    if let Some(gc) = gc {
                        let length_bin = ((tlen.saturating_sub(60)) / 5).min(u64::from(GC_LENGTH_BINS - 1)) as u8;
                        let gc_pct = gc_percent(gc);
                        let observations = if is_on_target {
                            &mut result.gc_observations_ontarget
                        } else {
                            &mut result.gc_observations
                        };
                        *observations.entry((length_bin, gc_pct)).or_insert(0) += 1;
                    }
                }
            }
            
            // --- Motif Logic: every fragment end, so both mates ---
            if config.count_motifs {
                let seq = record.seq();
                if seq.len() < config.kmer { continue; }
                
                let mut motif_seq: Vec<u8> = Vec::new();
                let genomic_coords; 
                
                if !record.is_reverse() {
                     for i in 0..config.kmer { motif_seq.push(seq[i]); }
                     genomic_coords = (record.pos(), record.pos());
                } else {
                     let len = seq.len();
                     let raw_end = &seq.as_bytes()[len-config.kmer..];
                     motif_seq = reverse_complement(raw_end); 
                     genomic_coords = (record.cigar().end_pos(), record.cigar().end_pos());
                }
                
                // Store End Motif (route to on-target or off-target)
                let motif_str = String::from_utf8_lossy(&motif_seq).to_string();
                if is_on_target {
                    *result.end_motifs_on.entry(motif_str.clone()).or_default() += 1;
                } else {
                    *result.end_motifs.entry(motif_str.clone()).or_default() += 1;
                }
                
                // Breakpoint motif: reference context + fragment end, so it needs the FASTA.
                // If FWD: Ref[pos-p..pos] + Frag[0..p]
                // If REV: Frag[end-p..end] (RC) + Ref[end..end+p]
                if let (Some(name), Some(fa)) = (fasta_name, &local_fasta) {
                    let p = context_len;
                    let bp_str = if !record.is_reverse() {
                        let pos = genomic_coords.0 as usize;
                        let ctx_start = pos.saturating_sub(p);
                        let ref_seq = fa.fetch_seq(name, ctx_start, pos.saturating_sub(1)).unwrap_or_default();
                        let frag_part = &motif_seq[0..p.min(motif_seq.len())];
                        let full = [ref_seq, frag_part.to_vec()].concat();
                        String::from_utf8_lossy(&full).to_string()
                    } else {
                        // Reverse
                        let pos = genomic_coords.0 as usize; // end of mapping
                        let ref_seq = fa.fetch_seq(name, pos, pos + p - 1).unwrap_or_default();
                        let frag_part = &motif_seq[0..p.min(motif_seq.len())]; // acts as RC of end
                        let full = [frag_part.to_vec(), ref_seq].concat();
                        String::from_utf8_lossy(&full).to_string()
                    };
                    
                    // Route BP motif to on-target or off-target
                    if is_on_target {
                        *result.bp_motifs_on.entry(bp_str).or_default() += 1;
                    } else {
                        *result.bp_motifs.entry(bp_str).or_default() += 1;
                    }
                }
            }
        }
        
        pb.inc(1);
        Ok(result)
    }).collect::<Result<Vec<_>, String>>()
    }) // end py.allow_threads
    .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;

    pb.finish_with_message("Done processing chunks.");
    
    // 4. Merge Results
    info!("Merging results...");
    let mut total_count = 0;
    let (mut n_missing_contig, mut n_gc_fetch_failed) = (0u64, 0u64);
    let mut final_end_motifs = HashMap::new();
    let mut final_bp_motifs = HashMap::new();
    let mut final_gc_observations: HashMap<(u8, u8), u64> = HashMap::new();
    let mut final_gc_observations_ontarget: HashMap<(u8, u8), u64> = HashMap::new();

    for res in &results {
        total_count += res.count;
        n_missing_contig += res.n_missing_contig;
        n_gc_fetch_failed += res.n_gc_fetch_failed;
        for ((len_bin, gc_pct), count) in &res.gc_observations {
            *final_gc_observations.entry((*len_bin, *gc_pct)).or_insert(0) += count;
        }
        for ((len_bin, gc_pct), count) in &res.gc_observations_ontarget {
            *final_gc_observations_ontarget.entry((*len_bin, *gc_pct)).or_insert(0) += count;
        }
    }

    // Write BED if requested
    if let Some(path) = output_bed_path {
        info!("Writing BED to {}...", path);
        let file = File::create(path)?;
        let mut writer = bgzf::io::Writer::new(file);

        // Emit each chromosome's fragments in coordinate order.
        //
        // Chunks arrive in header order, and every chunk of a chromosome is
        // contiguous, so buffering one chromosome at a time is enough -- no
        // need to hold the genome. Sorting is required because a fragment whose
        // R1 is the rightmost mate starts before the read that produced it, by
        // up to (max_len - read_length). That is small next to a 10Mb chunk but
        // it does cross chunk boundaries, so a per-chunk sort would not be
        // enough. Unsorted output makes tabix indexing fail outright, which
        // takes every downstream feature with it.
        let mut pending: Vec<(u64, &String)> = Vec::new();
        let mut pending_chrom: Option<&str> = None;

        let flush = |buf: &mut Vec<(u64, &String)>,
                         w: &mut bgzf::io::Writer<File>|
         -> std::io::Result<()> {
            buf.sort_by_key(|(start, _)| *start);
            for (_, line) in buf.iter() {
                writeln!(w, "{}", line)?;
            }
            buf.clear();
            Ok(())
        };

        for (chunk, res) in chunks.iter().zip(results.iter()) {
            if pending_chrom != Some(chunk.chrom.as_str()) {
                flush(&mut pending, &mut writer)?;
                pending_chrom = Some(chunk.chrom.as_str());
            }
            pending.extend(res.fragments.iter().map(|(s, line)| (*s, line)));
        }
        flush(&mut pending, &mut writer)?;
        writer.finish()?;  // Ensure proper EOF marker
    }
    
    debug!("Total GC observation bins: {} off-target, {} on-target", 
           final_gc_observations.len(), final_gc_observations_ontarget.len());
    info!("Extracted {} fragments", total_count);
    
    // Merge Motifs (off-target and on-target separately)
    let mut final_end_motifs_on = HashMap::new();
    let mut final_bp_motifs_on = HashMap::new();
    
    if config.count_motifs {
        for res in results {
            // Off-target motifs
            for (k, v) in res.end_motifs {
                *final_end_motifs.entry(k).or_default() += v;
            }
            for (k, v) in res.bp_motifs {
                *final_bp_motifs.entry(k).or_default() += v;
            }
            // On-target motifs
            for (k, v) in res.end_motifs_on {
                *final_end_motifs_on.entry(k).or_default() += v;
            }
            for (k, v) in res.bp_motifs_on {
                *final_bp_motifs_on.entry(k).or_default() += v;
            }
        }
        
        // Log on-target counts if present
        let on_count: u64 = final_end_motifs_on.values().sum();
        let off_count: u64 = final_end_motifs.values().sum();
        if on_count > 0 {
            info!("Motif: {} off-target, {} on-target fragment ends", off_count, on_count);
        }
    }
    
    // Reported here; the policy (when to warn) is check_reference_contigs in core/gc_assets.py.
    info!("Contigs: {} fragments on contigs the reference lacks, {} failed GC fetches; neither enters a GC model",
          n_missing_contig, n_gc_fetch_failed);
    let guard: HashMap<String, u64> = [
        ("fragments_on_missing_contig".to_string(), n_missing_contig),
        ("gc_fetch_failed".to_string(), n_gc_fetch_failed),
    ].into_iter().collect();
    Ok((total_count, final_end_motifs, final_bp_motifs, final_gc_observations, final_end_motifs_on, final_bp_motifs_on, final_gc_observations_ontarget, guard, gc_expected_ontarget))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bed::test_beds::{self, N_REGIONS};

    /// A one-contig FASTA (`name`, `len` bases) whose GC swings from 20% to 80% every 250 bases,
    /// with a run of Ns, so the expected counts span many GC percentages.
    fn write_varied_fasta(path: &Path, name: &str, len: usize) {
        let mut x: u32 = 2_463_534_242;
        let mut seq = Vec::with_capacity(len);
        for i in 0..len {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            let gc_pct = [20, 35, 50, 65, 80][(i / 250) % 5];
            let pick = (x >> 8) & 1 == 0;
            seq.push(match (x % 100 < gc_pct, pick) {
                _ if (1_200..1_210).contains(&i) => b'N',
                (true, true) => b'G',
                (true, false) => b'C',
                (false, true) => b'A',
                (false, false) => b'T',
            });
        }
        let mut text = format!(">{name}\n");
        for line in seq.chunks(60) {
            text.push_str(std::str::from_utf8(line).unwrap());
            text.push('\n');
        }
        std::fs::write(path, text).unwrap();
    }

    /// Every fragment extraction could count on-target on `contig`, counted the slow way: each
    /// start of each bin's midpoint length, tested with extraction's own overlap, blacklist and GC.
    fn brute_force_expected(
        fa: &Reference,
        contig: &str,
        targets: &Targets,
        exclude: &HashSet<(String, u64, u64)>,
    ) -> HashMap<(u8, u8), u64> {
        let len = fa.fetch_seq_len(contig);
        let mut counts = HashMap::new();
        for bin in 0..GC_LENGTH_BINS {
            let l = bin_midpoint(bin);
            for start in 0..=len - l {
                let end = start + l;
                if targets.overlaps(contig, start, end) && !overlaps_region(contig, start, end, exclude) {
                    let gc = fragment_gc(fa, contig, start, end).unwrap();
                    *counts.entry((bin, gc_percent(gc))).or_insert(0) += 1;
                }
            }
        }
        counts
    }

    /// The on-target model's expected counts are the fragments extraction could have counted
    /// on-target: fitted against the genome instead, the model removed the targets' own GC
    /// composition and inverted the bias. Each layout is a way to count wrong: a fragment over two
    /// targets counted twice, one past the contig's end, one under the blacklist, a target on a
    /// contig the reference lacks, a target inside another or given twice and then one that reaches
    /// back over them. Each runs against a reference whose contig has the targets' `chr` and one
    /// whose contig lacks it.
    #[test]
    fn on_target_expected_counts_each_fragment_extraction_could_count_on_target() {
        let dir = tempfile::tempdir().unwrap();
        let blacklist: HashSet<(String, u64, u64)> = [("1".to_string(), 1_250, 1_600)].into_iter().collect();
        let layouts = [
            ("one block", "chr1\t1000\t1200\n"),
            ("two blocks closer than a fragment", "chr1\t800\t900\nchr1\t950\t1100\n"),
            ("blocks at the contig's start and end", "chr1\t0\t100\nchr1\t2400\t2500\n"),
            ("a block under the blacklist", "chr1\t1100\t1400\n"),
            ("a target on a contig the reference lacks", "chr9\t0\t100\nchr1\t500\t700\n"),
            (
                "a target inside another, one given twice, and one reaching back over them",
                "chr1\t1000\t1300\nchr1\t1050\t1100\nchr1\t1000\t1300\nchr1\t1200\t1500\n",
            ),
            ("targets without chr", "1\t1000\t1200\n"),
        ];
        let mut wrong = Vec::new();
        for contig in ["chr1", "1"] {
            let fasta = dir.path().join(format!("{contig}.fa"));
            write_varied_fasta(&fasta, contig, 2_500);
            let fa = open_reference(&fasta).unwrap();
            let names = ContigNames::from_faidx(&fa);
            for (layout, bed) in layouts {
                let path = dir.path().join("targets.bed");
                std::fs::write(&path, bed).unwrap();
                let targets = Targets::read(&path).unwrap();
                let want = brute_force_expected(&fa, contig, &targets, &blacklist);
                assert!(!want.is_empty(), "{layout}, reference {contig}: the brute force counts nothing");
                match on_target_expected(&fa, &names, &targets, &blacklist) {
                    Ok(got) if got == want => {}
                    Ok(got) => wrong.push(format!(
                        "{layout}, reference {contig}: {} fragments in {} cells, want {} in {}",
                        got.values().sum::<u64>(), got.len(), want.values().sum::<u64>(), want.len()
                    )),
                    Err(e) => wrong.push(format!("{layout}, reference {contig}: {e}")),
                }
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    #[test]
    fn load_regions_reads_every_line_of_a_valid_bed() {
        let dir = tempfile::tempdir().unwrap();
        for path in test_beds::valid(dir.path()) {
            let regions = load_regions(path.to_str().unwrap()).unwrap();
            assert_eq!(regions.len(), N_REGIONS, "{}", test_beds::name(&path));
            // Contig names lose their `chr`, so a `1`-named BAM matches a `chr1` BED.
            assert!(regions.contains(&("1".to_string(), 0, 150)));
            assert!(regions.contains(&("2".to_string(), 1000, 1151)));
        }
    }

    /// A target BED read short makes off-target fragments of on-target ones (and an empty one
    /// turns panel mode off); a blacklist read short leaves fragments in that it should remove.
    /// Both used to happen without a message.
    #[test]
    fn load_regions_refuses_a_bed_it_cannot_read_to_the_end() {
        let dir = tempfile::tempdir().unwrap();
        let wrong: Vec<String> = test_beds::damaged(dir.path()).iter().filter_map(|path| {
            let name = test_beds::name(path);
            match load_regions(path.to_str().unwrap()) {
                Ok(regions) => Some(format!("{}: read as {} of {} regions, without an error",
                                            name, regions.len(), N_REGIONS)),
                Err(e) if !format!("{:#}", e).contains(name) =>
                    Some(format!("{}: the error does not name the file: {:#}", name, e)),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }
}
