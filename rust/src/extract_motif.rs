//! BAM/CRAM Fragment Extraction with Motif Counting
//!
//! Extracts cfDNA fragments from BAM/CRAM files in a single pass, each from both its reads
//! ([`crate::fragment`]):
//! - Fragment coordinates → BED.gz output
//! - End motif (EM) k-mer counts
//! - Breakpoint motif (BPM) k-mer counts
//! - GC content observations for bias correction
//!
//! For panel data, separates on-target and off-target counts.
//! Off-target is used for unbiased GC model training.

use pyo3::prelude::*;
use std::fs::File;
use std::io::{self, Write};
use std::collections::HashMap;
use std::io::BufRead;
use rust_htslib::bam::{Read, Record};
use std::path::Path;
use std::sync::mpsc::sync_channel;
use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;
use log::{info, debug, warn};
use noodles::bgzf;

// Use shared utilities to avoid code duplication
use crate::motif_utils::{calculate_gc, is_acgt, reverse_complement};
use crate::contigs::ContigNames;
use crate::filters::FilterPolicy;
use crate::fragment::{owner_position, FragmentRecord, Joined, Mate, MatePairer, OwnEnd, Placement, MARIANAS_TRIM};
use crate::intervals::Intervals;
use crate::targets::Targets;
use crate::inputs::{open_bam, open_reference, undecodable_read, Reference};

/// How many bases of a contig one chunk covers. Python tests put fragments on the boundary of two.
pub const CHUNK_BP: u64 = 10_000_000;

/// A stretch of a contig, read by one thread, and the fragments whose reads it owns
/// ([`owner_position`]).
struct Chunk {
    tid: u32,
    chrom: String,
    /// The reference FASTA's name for `chrom`, used by every sequence fetch; `None` when the
    /// reference lacks the contig (a decoy or alt), so its fragments get no GC.
    fasta_name: Option<String>,
    start: u64,
    end: u64,
    /// Past `end` by the longest fragment, where the last of its fragments' reads can start.
    fetch_end: u64,
    contig_len: u64,
}

/// One line of the fragment BED. Its contig is the chunk's.
struct Row {
    start: u64,
    end: u64,
    gc: f64,
    /// The place of its read 1 in the BAM: position, and number among the reads that start there.
    read: (i64, u32),
}

/// What is counted apart on and off target. Off-target is the main one: capture has not biased it.
#[derive(Default)]
struct Tallies {
    end_motifs: HashMap<String, u64>,
    bp_motifs: HashMap<String, u64>,
    /// By (length bin, GC percent), for the correction factors.
    gc_observations: HashMap<(u8, u8), u64>,
}

#[derive(Default)]
struct ChunkResult {
    rows: Vec<Row>,
    off_target: Tallies,
    on_target: Tallies,
    /// Every fragment the blacklist leaves in and at least one read passes for, by how its reads joined.
    joined: HashMap<Joined, u64>,
    // Fragments whose contig the reference lacks (their GC cannot be computed), and fragments
    // whose GC fetch failed on a contig it has. Neither enters the GC observations.
    n_missing_contig: u64,
    n_gc_fetch_failed: u64,
    // Fragments written whose ends their reads were trimmed of, and the ends of such fragments that
    // have no motif, because the contig or the reference does not reach them.
    n_restored: u64,
    n_restored_without_motif: u64,
    /// End motifs of A, C, G and T alone, which are those the tables hold, whose letters are the
    /// reference's, for a trimmed read lacks them.
    n_motifs_from_reference: u64,
}

fn add_counts<K: std::hash::Hash + Eq>(into: &mut HashMap<K, u64>, from: HashMap<K, u64>) {
    for (key, n) in from {
        *into.entry(key).or_default() += n;
    }
}

impl Tallies {
    fn merge(&mut self, other: Self) {
        add_counts(&mut self.end_motifs, other.end_motifs);
        add_counts(&mut self.bp_motifs, other.bp_motifs);
        add_counts(&mut self.gc_observations, other.gc_observations);
    }
}

impl ChunkResult {
    /// Add another chunk's counts, not its rows.
    fn merge_counts(&mut self, other: Self) {
        self.off_target.merge(other.off_target);
        self.on_target.merge(other.on_target);
        add_counts(&mut self.joined, other.joined);
        self.n_missing_contig += other.n_missing_contig;
        self.n_gc_fetch_failed += other.n_gc_fetch_failed;
        self.n_restored += other.n_restored;
        self.n_restored_without_motif += other.n_restored_without_motif;
        self.n_motifs_from_reference += other.n_motifs_from_reference;
    }
}

/// The blacklist's regions. [`Intervals`] matches `chr1` and `1`: the bundled hg19 blacklist names
/// `chr1` while MSK-ACCESS BAMs name `1`, and with exact matching it matched nothing and was never
/// applied. The targets are read by [`Targets`], as on every other route.
///
/// A BED that cannot be opened, or read to its end, is an error naming it. This used to skip the
/// first and stop quietly at the second, keeping the regions before the damage: a truncated
/// blacklist left in fragments it should remove.
fn load_regions(path: &str) -> anyhow::Result<Intervals> {
    use anyhow::Context as _;
    let mut regions: Vec<(String, u64, u64)> = Vec::new();
    let path_buf = std::path::PathBuf::from(path);
    let reader = crate::bed::get_reader(&path_buf)?;
    for line in reader.lines() {
        let line = line.with_context(|| format!("Failed to read region BED: {:?}", path_buf))?;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() >= 3 {
            if let (Ok(start), Ok(end)) = (fields[1].parse(), fields[2].parse()) {
                regions.push((fields[0].to_string(), start, end));
            }
        }
    }
    Ok(regions.into_iter().collect())
}

// NOTE: reverse_complement and calculate_gc moved to motif_utils.rs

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
    exclude: &Intervals,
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
        // The few blacklist entries this window can reach, scanned for each fragment below.
        let blacklisted = exclude.overlapping(contig, w0, w1);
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

/// The motif of the fragment end `read` was read from: the first `k` bases of the fragment there, 5'
/// to 3'. They are the read's own or, where they were deleted from it, those of the `reference`,
/// given with its name for the contig. `None` when neither holds them all.
pub(crate) fn own_end_motif(read: &Record, at: &Placement, reference: Option<(&Reference, &str)>, k: usize)
    -> Option<Vec<u8>> {
    match at.own_end {
        OwnEnd::AsRead => end_motif(read, k),
        OwnEnd::Restored(own_end) => {
            reference.and_then(|(fasta, name)| reference_motif(fasta, name, own_end, read.is_reverse(), k))
        }
        OwnEnd::OffContig => None,
    }
}

/// The first `k` bases of `read`, 5' to 3'. `None` when it is shorter.
fn end_motif(read: &Record, k: usize) -> Option<Vec<u8>> {
    let bases = read.seq();
    let len = bases.len();
    if len < k {
        return None;
    }
    let take = |range: std::ops::Range<usize>| range.map(|i| bases[i]).collect::<Vec<u8>>();
    Some(if read.is_reverse() { reverse_complement(&take(len - k..len)) } else { take(0..k) })
}

/// The first `k` reference bases inside a fragment whose end is `own_end`, 5' to 3'. `None` when the
/// reference has fewer there.
fn reference_motif(fasta: &Reference, name: &str, own_end: u64, reverse: bool, k: usize)
    -> Option<Vec<u8>> {
    let from = if reverse { (own_end as usize).checked_sub(k)? } else { own_end as usize };
    let bases = fasta.fetch_seq(name, from, from + k - 1).ok().filter(|bases| bases.len() == k)?;
    Some(if reverse { reverse_complement(&bases) } else { bases })
}

/// The breakpoint motif of the fragment end `mate` was read from: the `p` reference bases outside
/// the fragment and the first `p` bases of its end motif. The reference's come first at a
/// forward read, last at a reverse one.
fn breakpoint_motif(fasta: &Reference, fasta_name: &str, mate: &Mate, motif: &[u8], p: usize) -> String {
    let inside = &motif[..p.min(motif.len())];
    let full = if mate.reverse {
        let end = mate.at.end as usize;
        [inside, &fasta.fetch_seq(fasta_name, end, end + p - 1).unwrap_or_default()].concat()
    } else {
        // `fetch_seq` takes its last base inclusive: at a contig's first base this fetches that base.
        let pos = mate.at.pos as usize;
        [&fasta.fetch_seq(fasta_name, pos.saturating_sub(p), pos.saturating_sub(1)).unwrap_or_default(), inside]
            .concat()
    };
    String::from_utf8_lossy(&full).into_owned()
}

/// What a run extracts and by which rules: the same for every chunk.
struct Extraction<'a> {
    bam: &'a Path,
    reference: &'a Path,
    filter: FilterPolicy,
    exclude: Intervals,
    /// For the off-target GC model and motifs (panel data like MSK-ACCESS).
    targets: Option<Targets>,
    kmer: usize,
    count_motifs: bool,
    output_bed: bool,
}

impl Extraction<'_> {
    fn chunk(&self, chunk: &Chunk) -> Result<ChunkResult, String> {
        // Both opened on the main thread, so a failure here is the file failing under the run: an
        // error, not a chunk of the sample quietly left out.
        let mut bam = open_bam(self.bam)?;
        // Only open FASTA if needed (for GC or Breakpoint Motif)
        let fasta = if self.output_bed || (self.count_motifs && self.kmer > 0) {
            Some(open_reference(self.reference)?)
        } else {
            None
        };
        bam.fetch((chunk.tid, chunk.start, chunk.fetch_end)).map_err(|e| {
            format!(
                "BAM {}: {}:{}-{} cannot be fetched: {e}",
                self.bam.display(), chunk.chrom, chunk.start, chunk.fetch_end
            )
        })?;

        let mut result = ChunkResult::default();
        let mut pairer = MatePairer::new(self.filter.max_len);
        let mut complete = Vec::new();
        let (mut last_pos, mut nth_at_pos) = (-1, 0);
        for read in bam.records() {
            let read = read
                .map_err(|e| undecodable_read(self.bam, &chunk.chrom, chunk.start, chunk.fetch_end, e))?;
            nth_at_pos = if read.pos() == last_pos { nth_at_pos + 1 } else { 0 };
            last_pos = read.pos();

            let owned = (chunk.start..chunk.end).contains(&(owner_position(&read, self.filter.max_len) as u64));
            if !owned {
                continue;
            }
            let at = Placement::of(&read, chunk.contig_len);
            if !self.filter.takes(&read, at.length()) {
                continue;
            }
            let end_motif = if self.count_motifs {
                own_end_motif(&read, &at, fasta.as_ref().zip(chunk.fasta_name.as_deref()), self.kmer)
            } else {
                None
            };
            let mate = Mate {
                pos: read.pos(),
                at,
                reverse: read.is_reverse(),
                passes: self.filter.passes(&read),
                nth_at_pos,
                end_motif,
            };
            pairer.push(read.qname(), read.is_first_in_template(), mate, &mut complete);
            for record in complete.drain(..) {
                self.count(&record, chunk, fasta.as_ref(), &mut result);
            }
        }
        pairer.finish(&mut complete);
        for record in &complete {
            self.count(record, chunk, fasta.as_ref(), &mut result);
        }
        Ok(result)
    }

    /// Whether the fragment, where `mate` places it, is on-target; `None` when the blacklist
    /// excludes it.
    fn on_target(&self, chrom: &str, mate: &Mate) -> Option<bool> {
        let (start, end) = mate.at.span();
        if self.exclude.overlaps(chrom, start, end) {
            return None;
        }
        Some(self.targets.as_ref().is_some_and(|t| t.overlaps(chrom, start, end)))
    }

    /// Count one fragment. Its row, GC and contig are read 1's alone, so that each pair counts
    /// once; its motifs are every end's, so both reads'.
    fn count(&self, record: &FragmentRecord, chunk: &Chunk, fasta: Option<&Reference>, result: &mut ChunkResult) {
        if let Some((mate, joined)) = record.joined() {
            if let Some(on_target) = self.on_target(&chunk.chrom, mate) {
                *result.joined.entry(joined).or_default() += 1;
                if joined.has_row() {
                    result.n_restored += u64::from(mate.at.is_restored());
                    self.count_row(mate, on_target, chunk, fasta, result);
                }
            }
        }

        if !self.count_motifs { return; }
        for mate in record.mates().filter(|m| m.passes) {
            let Some(on_target) = self.on_target(&chunk.chrom, mate) else { continue };
            let Some(motif) = &mate.end_motif else {
                result.n_restored_without_motif += u64::from(mate.at.is_restored());
                continue;
            };
            result.n_motifs_from_reference += u64::from(mate.at.is_restored() && is_acgt(motif));
            let tallies = if on_target { &mut result.on_target } else { &mut result.off_target };
            *tallies.end_motifs.entry(String::from_utf8_lossy(motif).into_owned()).or_default() += 1;
            if let (Some(name), Some(fa)) = (chunk.fasta_name.as_deref(), fasta) {
                let motif = breakpoint_motif(fa, name, mate, motif, self.kmer.div_ceil(2));
                *tallies.bp_motifs.entry(motif).or_default() += 1;
            }
        }
    }

    fn count_row(
        &self, first: &Mate, on_target: bool, chunk: &Chunk, fasta: Option<&Reference>, result: &mut ChunkResult,
    ) {
        if chunk.fasta_name.is_none() { result.n_missing_contig += 1; }
        if !self.output_bed { return; }

        // None when the reference lacks the contig or the fetch fails. Such a fragment is still
        // written (GC 0.0 in the BED, as before) but enters no GC observation: counted at 0% it
        // would bias the model's lowest bin.
        let (start, end) = first.at.span();
        let gc = match (chunk.fasta_name.as_deref(), fasta) {
            (Some(name), Some(fa)) => {
                let gc = fragment_gc(fa, name, start, end);
                if gc.is_none() { result.n_gc_fetch_failed += 1; }
                gc
            }
            // Not reached: the reference opens above whenever the BED is written.
            (Some(_), None) => { result.n_gc_fetch_failed += 1; None }
            (None, _) => None,
        };
        result.rows.push(Row { start, end, gc: gc.unwrap_or(0.0), read: (first.pos, first.nth_at_pos) });

        // GC observation for correction factor computation, in the bins and at the GC percent
        // `on_target_expected` counts its fragments in.
        if let Some(gc) = gc {
            let length = first.at.length();
            let length_bin = (length.saturating_sub(60) / 5).min(u64::from(GC_LENGTH_BINS - 1)) as u8;
            let tallies = if on_target { &mut result.on_target } else { &mut result.off_target };
            *tallies.gc_observations.entry((length_bin, gc_percent(gc))).or_default() += 1;
        }
    }
}

/// The fragment BED, written one contig at a time.
///
/// A contig's rows are sorted once its last chunk is in. They must be sorted because a fragment
/// whose read 1 is the rightmost starts before that read, by up to the longest fragment, and so
/// before the chunk its row comes from: sorting each chunk alone is not enough. Unsorted output
/// makes tabix indexing fail outright, which takes every downstream feature with it. Fragments of
/// one start stay in the order of their read 1 in the BAM.
struct FragmentBed<'a> {
    writer: bgzf::io::Writer<File>,
    /// Every chunk, in the BAM's order, which is the order the contigs are written in.
    chunks: &'a [Chunk],
    /// The first chunk not taken yet, and its contig's rows from the chunks before it.
    next: usize,
    contig: Vec<Row>,
    /// Rows of the chunks after `next` that are in already, by chunk.
    early: HashMap<usize, Vec<Row>>,
}

impl<'a> FragmentBed<'a> {
    fn create(path: &Path, chunks: &'a [Chunk]) -> io::Result<Self> {
        let writer = bgzf::io::Writer::new(File::create(path)?);
        Ok(Self { writer, chunks, next: 0, contig: Vec::new(), early: HashMap::new() })
    }

    /// Take the rows of chunk number `chunk`, and write every contig that is complete with them.
    fn add(&mut self, chunk: usize, rows: Vec<Row>) -> io::Result<()> {
        self.early.insert(chunk, rows);
        while let Some(rows) = self.early.remove(&self.next) {
            let Chunk { tid, chrom, .. } = &self.chunks[self.next];
            self.next += 1;
            self.contig.extend(rows);
            if self.chunks.get(self.next).is_none_or(|next| next.tid != *tid) {
                self.contig.sort_unstable_by_key(|row| (row.start, row.read));
                for row in self.contig.drain(..) {
                    writeln!(self.writer, "{chrom}\t{}\t{}\t{:.4}", row.start, row.end, row.gc)?;
                }
            }
        }
        Ok(())
    }

    /// Write the end-of-file marker.
    fn finish(self) -> io::Result<()> {
        self.writer.finish().map(drop)
    }
}

/// Read every chunk on rayon's threads, add up their counts, and write the BED as they come in.
fn extract(extraction: &Extraction, chunks: &[Chunk], bed_path: Option<&Path>, pb: &ProgressBar)
    -> Result<ChunkResult, String> {
    // Named by its name alone: its folders are named for the sample.
    let name = bed_path.and_then(Path::file_name).unwrap_or_default().to_string_lossy();
    let unwritable = |e: io::Error| format!("{name} cannot be written: {e}");
    let mut bed = bed_path.map(|path| FragmentBed::create(path, chunks)).transpose().map_err(unwritable)?;

    let total = std::thread::scope(|scope| {
        // While a contig is written, each thread can finish one chunk and go on with the next.
        let (sender, results) = sync_channel(rayon::current_num_threads());
        scope.spawn(move || {
            // Handed out one by one in the BAM's order, so that few wait for one before them. A
            // send fails once the loop below has ended on an error, and that ends the pass.
            let _ = chunks.iter().enumerate().par_bridge()
                .try_for_each_with(sender, |sender, (i, chunk)| sender.send((i, extraction.chunk(chunk))).ok());
        });

        let mut total = ChunkResult::default();
        for (i, result) in results {
            let mut result = result?;
            if let Some(bed) = &mut bed {
                bed.add(i, std::mem::take(&mut result.rows)).map_err(unwritable)?;
            }
            total.merge_counts(result);
            pb.inc(1);
        }
        bed.map_or(Ok(()), FragmentBed::finish).map_err(unwritable)?;
        Ok(total)
    });
    // The BED of a pass that failed holds part of the sample, and bgzf ends it as a whole one.
    total.map_err(|cause: String| match bed_path.map(std::fs::remove_file) {
        Some(Err(e)) => format!("{cause}; {name} holds part of the sample and cannot be removed: {e}"),
        _ => cause,
    })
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
    HashMap<String, u64>,     // counts: fragments_on_missing_contig, gc_fetch_failed, ends_restored, end_motifs_from_reference, and Joined's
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
        None => Intervals::default(),
    };
    let targets = match target_regions_path {
        Some(ref p) => {
            let targets = Targets::read(Path::new(p))
                .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))?;
            info!("Panel mode: fragments split on- and off-target by {} target intervals", targets.len());
            Some(targets)
        },
        None => None,
    };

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
            on_target_expected(&fa, &contig_names, t, &exclude_regions).map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?
        }
        _ => HashMap::new(),
    };

    let extraction = Extraction {
        bam: Path::new(&bam_path),
        reference: Path::new(&fasta_path),
        filter: FilterPolicy { mapq, min_len, max_len, skip_duplicates, require_proper_pair },
        exclude: exclude_regions,
        targets,
        kmer,
        count_motifs: output_motif_prefix.is_some(),
        output_bed: output_bed_path.is_some(),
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
    for (tid, ((name, len), fasta_name)) in bam_contigs.iter().zip(fasta_names).enumerate() {
        let mut start = 0;
        while start < *len {
            let end = (start + CHUNK_BP).min(*len);
            chunks.push(Chunk {
                tid: tid as u32,
                chrom: name.clone(),
                fasta_name: fasta_name.clone(),
                start,
                end,
                fetch_end: (end + u64::from(max_len)).min(*len),
                contig_len: *len,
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

    if let Some(path) = &output_bed_path {
        info!("Writing BED to {}...", path);
    }
    // Release the GIL first: the threads log through pyo3-log, which takes it
    let total = py.allow_threads(|| extract(&extraction, &chunks, output_bed_path.as_deref().map(Path::new), &pb))
        .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;

    pb.finish_with_message("Done processing chunks.");

    let joined = |how: Joined| total.joined.get(&how).copied().unwrap_or(0);
    let count = Joined::ALL.iter().filter(|(how, _)| how.has_row()).map(|&(how, _)| joined(how)).sum();

    debug!("Total GC observation bins: {} off-target, {} on-target",
           total.off_target.gc_observations.len(), total.on_target.gc_observations.len());
    info!("Extracted {count} fragments");
    info!("Their two reads: {} pairs agree on the fragment and {} do not; {} have no read 2 joined to \
           them and {} one that the filter refuses. Not extracted, for a fragment is written from its \
           read 1: {} with no read 1 joined to them and {} with one that the filter refuses",
          joined(Joined::PairsAgree), joined(Joined::PairsDisagree), joined(Joined::MateAbsent),
          joined(Joined::MateRejected), joined(Joined::FirstAbsent), joined(Joined::FirstRejected));
    if total.n_restored > 0 {
        info!("Marianas consensus reads: {MARIANAS_TRIM} bases put back at each end of {} fragments. The motifs of \
               their ends are the reference's", total.n_restored);
    }
    if total.n_restored_without_motif > 0 {
        warn!("{} fragment ends have no motif: Marianas trimmed them off the reads, and the contig or the \
               reference stops short of them", total.n_restored_without_motif);
    }
    let on_count: u64 = total.on_target.end_motifs.values().sum();
    if on_count > 0 {
        info!("Motif: {} off-target, {} on-target fragment ends",
              total.off_target.end_motifs.values().sum::<u64>(), on_count);
    }

    // Reported here; the policy (when to warn) is check_reference_contigs in core/gc_assets.py.
    info!("Contigs: {} fragments on contigs the reference lacks, {} failed GC fetches; neither enters a GC model",
          total.n_missing_contig, total.n_gc_fetch_failed);
    let counts: HashMap<String, u64> = Joined::ALL.iter()
        .map(|&(how, name)| (name, joined(how)))
        .chain([
            ("fragments_on_missing_contig", total.n_missing_contig),
            ("gc_fetch_failed", total.n_gc_fetch_failed),
            ("ends_restored", total.n_restored),
            ("end_motifs_from_reference", total.n_motifs_from_reference),
        ])
        .map(|(name, n)| (name.to_string(), n))
        .collect();
    let (off, on) = (total.off_target, total.on_target);
    Ok((count, off.end_motifs, off.bp_motifs, off.gc_observations, on.end_motifs, on.bp_motifs, on.gc_observations,
        counts, gc_expected_ontarget))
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
        exclude: &Intervals,
    ) -> HashMap<(u8, u8), u64> {
        let len = fa.fetch_seq_len(contig);
        let mut counts = HashMap::new();
        for bin in 0..GC_LENGTH_BINS {
            let l = bin_midpoint(bin);
            for start in 0..=len - l {
                let end = start + l;
                if targets.overlaps(contig, start, end) && !exclude.overlaps(contig, start, end) {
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
        let blacklist: Intervals = [("1", 1_250, 1_600)].into_iter().collect();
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
            assert_eq!(regions.iter().count(), N_REGIONS, "{}", test_beds::name(&path));
            // Contig names lose their `chr`, so a `1`-named BAM matches a `chr1` BED.
            assert_eq!(regions.overlapping("1", 0, 150), [(0, 150)]);
            assert!(regions.overlapping("2", 1000, 1151).contains(&(1000, 1151)));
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
                                            name, regions.iter().count(), N_REGIONS)),
                Err(e) if !format!("{:#}", e).contains(name) =>
                    Some(format!("{}: the error does not name the file: {:#}", name, e)),
                Err(_) => None,
            }
        }).collect();
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }
}
