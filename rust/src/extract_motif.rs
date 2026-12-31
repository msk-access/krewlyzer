//! BAM/CRAM Fragment Extraction with Motif Counting
//!
//! Extracts cfDNA fragments from BAM/CRAM files in a single pass, each from both its reads
//! ([`crate::fragment`]):
//! - Fragment coordinates → BED.gz output, and on demand the rest of each record → Parquet
//!   ([`crate::fragments`])
//! - End motif (EM) k-mer counts
//! - Breakpoint motif (BPM) k-mer counts
//! - GC content observations for bias correction
//!
//! For panel data, separates on-target and off-target counts.
//! Off-target is used for unbiased GC model training.

use pyo3::prelude::*;
use std::fs::File;
use std::io::{self, Write};
use std::collections::{BTreeMap, HashMap};
use rust_htslib::bam::{Read, Record};
use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;
use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;
use log::{info, debug, warn};
use noodles::bgzf;

// Use shared utilities to avoid code duplication
use crate::motif_utils::{calculate_gc, is_acgt, reverse_complement};
use crate::bed::{NO_GC, NO_GC_COUNT};
use crate::blacklist::Blacklist;
use crate::contigs::ContigNames;
use crate::filters::FilterPolicy;
use crate::fragment::{
    owner_position, FragmentRecord, Joined, Mate, MatePairer, OwnEnd, Placement, ReadDetail, MARIANAS_TRIM, READ_KMER,
};
use crate::fragments::{FragmentRow, FragmentWriter, Side, ROW_GROUP_ROWS};
use crate::gc_model::{gc_key, DEFAULT_TRIM_K};
use crate::gc_models::{Counted, Fitting, GcFit};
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
    /// `None` when the reference has no A, C, G or T there.
    gc: Option<f64>,
    /// By [`gc_key`]: `None` when the reference does not know each base it counts.
    gc_count: Option<u16>,
    on_target: bool,
    /// Whether the GC model of its population is fitted on it.
    fitted: bool,
    /// The place of its read 1 in the BAM: position, and number among the reads that start there.
    read: (i64, u32),
    /// Where in [`Rows::exports`] its row of the fragments file is, when the run writes one.
    export: usize,
}

/// Rows of the BED, and those of the fragments file that they name: none when the run writes no such
/// file. Those lie in one block. Of a block for each, made by the threads that read and freed by the
/// one that writes, the allocator gives the system little back, and `run-all` holds it to its end.
#[derive(Default)]
struct Rows {
    bed: Vec<Row>,
    exports: Vec<FragmentRow>,
}

impl Row {
    /// This row's line of the BED, for `crate::engine` to read.
    fn write(&self, bed: &mut impl Write, chrom: &str) -> io::Result<()> {
        write!(bed, "{chrom}\t{}\t{}\t", self.start, self.end)?;
        match self.gc {
            Some(gc) => write!(bed, "{gc:.4}\t"),
            None => write!(bed, "{NO_GC}\t"),
        }?;
        match self.gc_count {
            Some(n) => writeln!(bed, "{n}"),
            None => writeln!(bed, "{NO_GC_COUNT}"),
        }
    }
}

impl Rows {
    fn extend(&mut self, other: Rows) {
        let before = self.exports.len();
        self.exports.extend(other.exports);
        self.bed.extend(other.bed.into_iter().map(|row| Row { export: before + row.export, ..row }));
    }

    /// Take out all but the first `n`.
    fn split_off(&mut self, n: usize) -> Rows {
        let mut bed = self.bed.split_off(n);
        if self.exports.is_empty() {
            return Rows { bed, exports: Vec::new() };
        }
        let exports = bed.iter().map(|row| self.exports[row.export]).collect();
        for (i, row) in bed.iter_mut().enumerate() {
            row.export = i;
        }
        Rows { bed, exports }
    }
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
    rows: Rows,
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
    // Rows of the fragments file whose family counts come from a Marianas name, and from fgbio's tags.
    n_families_by_name: u64,
    n_families_by_tag: u64,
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
        self.n_families_by_name += other.n_families_by_name;
        self.n_families_by_tag += other.n_families_by_tag;
    }
}

// NOTE: reverse_complement and calculate_gc moved to motif_utils.rs

/// The bases `[start, end)` of the reference's contig `name`. None when the fetch fails.
fn reference_bases((fasta, name): (&Reference, &str), start: u64, end: u64) -> Option<Vec<u8>> {
    fasta.fetch_seq(name, start as usize, (end - 1) as usize).ok()
}

/// The GC fraction of `[start, end)` on the reference's contig `name`, as extraction computes the
/// GC its factor tables are fitted on: N bases are not counted, and a stretch of N alone is at 0.
/// None when the fetch fails.
pub(crate) fn fragment_gc(fasta: &Reference, name: &str, start: u64, end: u64) -> Option<f64> {
    reference_bases((fasta, name), start, end).map(|bases| calculate_gc(&bases).unwrap_or(0.0))
}

/// How many of the first [`READ_KMER`] bases `mate` aligns are not the reference's; `None` where the
/// reference has another letter than A, C, G and T, or ends. `insert` is the reference from `start`
/// on, which holds them unless the read reaches past its fragment.
fn end_mismatch(mate: &Mate, detail: &ReadDetail, insert: Option<(u64, &[u8])>, reference: Option<(&Reference, &str)>)
    -> Option<u8> {
    let (kmer, at) = detail.end_kmer?;
    let end = at + READ_KMER as u64;
    let inside = insert.and_then(|(start, bases)| {
        bases.get(at.checked_sub(start)? as usize..(end - start) as usize).map(<[u8]>::to_vec)
    });
    let mut bases = inside.or_else(|| reference_bases(reference?, at, end))?;
    if bases.len() < READ_KMER || !is_acgt(&bases) {
        return None;
    }
    if mate.reverse {
        bases = reverse_complement(&bases);
    }
    let read = (0..READ_KMER).rev().map(|i| b"ACGT"[usize::from(kmer >> (2 * i) & 3)]);
    Some(read.zip(bases).filter(|(own, base)| own != base).count() as u8)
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
    blacklist: Option<&Blacklist>,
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
        let blacklisted = blacklist.map_or_else(Vec::new, |b| b.overlapping(contig, w0, w1));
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
    blacklist: Option<&'a Blacklist>,
    /// For the off-target GC model and motifs (panel data like MSK-ACCESS).
    targets: Option<&'a Targets>,
    kmer: usize,
    count_motifs: bool,
    output_bed: bool,
    /// Whether the fragments file is written beside the BED.
    export: bool,
    /// What the GC models are fitted against, when the run fits them.
    fitting: Option<&'a Fitting>,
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
                detail: self.export.then(|| Box::new(ReadDetail::of(&read))),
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
        if self.blacklist.is_some_and(|b| b.overlaps(chrom, start, end)) {
            return None;
        }
        Some(self.targets.is_some_and(|t| t.overlaps(chrom, start, end)))
    }

    /// Count one fragment. Its row, GC and contig are read 1's alone, so that each pair counts
    /// once; its motifs are every end's, so both reads'.
    fn count(&self, record: &FragmentRecord, chunk: &Chunk, fasta: Option<&Reference>, result: &mut ChunkResult) {
        if let Some((mate, joined)) = record.joined() {
            if let Some(on_target) = self.on_target(&chunk.chrom, mate) {
                *result.joined.entry(joined).or_default() += 1;
                if joined.has_row() {
                    result.n_restored += u64::from(mate.at.is_restored());
                    self.count_row(record, mate, joined, on_target, chunk, fasta, result);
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
        &self, record: &FragmentRecord, first: &Mate, joined: Joined, on_target: bool, chunk: &Chunk,
        fasta: Option<&Reference>, result: &mut ChunkResult,
    ) {
        if chunk.fasta_name.is_none() { result.n_missing_contig += 1; }
        if !self.output_bed { return; }

        // None when the reference lacks the contig or the fetch fails. Such a fragment is still
        // written, without a GC, but enters no GC observation: counted at 0% it would bias the
        // model's lowest bin.
        let (start, end) = first.at.span();
        let reference = fasta.zip(chunk.fasta_name.as_deref());
        let insert = reference.and_then(|reference| reference_bases(reference, start, end)).map(|mut bases| {
            bases.resize((end - start) as usize, b'N'); // unknown past the contig's end
            bases
        });
        if insert.is_none() && chunk.fasta_name.is_some() { result.n_gc_fetch_failed += 1; }
        let gc = insert.as_deref().and_then(calculate_gc);
        let gc_count = insert.as_deref().and_then(|insert| gc_key(insert, DEFAULT_TRIM_K)).map(|key| key.gc);

        let export =
            self.fragment_row(record, first, joined, insert.as_deref(), (gc, gc_count), &chunk.chrom, reference);
        if let Some(row) = export {
            let has_family = |read: &Side| read.detail.family.is_some();
            if has_family(&row.first) || row.second.as_ref().is_some_and(has_family) {
                let from_name = first.at.is_restored(); // Marianas wrote it, and trimmed it
                *(if from_name { &mut result.n_families_by_name } else { &mut result.n_families_by_tag }) += 1;
            }
            result.rows.exports.push(row);
        }
        let export = result.rows.bed.len();
        let fitted = self.fitting.is_some_and(|fitting| fitting.takes(on_target, &chunk.chrom, start, end));
        let read = (first.pos, first.nth_at_pos);
        result.rows.bed.push(Row { start, end, gc, gc_count, on_target, fitted, read, export });

        // GC observation for correction factor computation, in the bins and at the GC percent
        // `on_target_expected` counts its fragments in. An insert of N alone counts at 0%.
        if insert.is_some() {
            let length = first.at.length();
            let length_bin = (length.saturating_sub(60) / 5).min(u64::from(GC_LENGTH_BINS - 1)) as u8;
            let tallies = if on_target { &mut result.on_target } else { &mut result.off_target };
            *tallies.gc_observations.entry((length_bin, gc_percent(gc.unwrap_or(0.0)))).or_default() += 1;
        }
    }

    /// The fragments file's row for a fragment written from `first`. `None` when the run writes no
    /// such file, and so keeps no read's detail.
    fn fragment_row(
        &self, record: &FragmentRecord, first: &Mate, joined: Joined, insert: Option<&[u8]>,
        (gc, gc_count): (Option<f64>, Option<u16>), chrom: &str, reference: Option<(&Reference, &str)>,
    ) -> Option<FragmentRow> {
        let (start, end) = first.at.span();
        let side = |mate: &Mate| {
            let detail = *mate.detail.as_deref()?;
            let end_mismatch = end_mismatch(mate, &detail, insert.map(|bases| (start, bases)), reference);
            Some(Side { reverse: mate.reverse, detail, end_mismatch })
        };
        Some(FragmentRow {
            start: start as u32,
            end: end as u32,
            first: side(first)?,
            second: record.second.as_ref().and_then(side),
            joined,
            first_is_left: first.at.tlen >= 0,
            outer_shift: record.second.is_some().then(|| {
                let outermost = record.outermost();
                ((outermost.0 - start as i64) as i32, (outermost.1 - end as i64) as i32)
            }),
            gc: gc.and_then(|gc| format!("{gc:.4}").parse().ok()), // the BED's digits
            gc_count,
            target_overlap: self.targets.map(|t| t.overlap_bp(chrom, start, end) as u32),
            target_distance: self.targets.and_then(|t| t.distance(chrom, start, end)).map(|gap| gap as u32),
        })
    }

    /// What the fragments file says of itself, besides what the caller gave.
    fn metadata(&self, total: &ChunkResult) -> Vec<(&'static str, String)> {
        let filter = &self.filter;
        // What a value that `held` of `n` rows have makes of the file.
        let of_all = |held: u64, n: u64, all: &str, none: &str| {
            (if held == 0 { none } else if held == n { all } else { "mixed" }).to_string()
        };
        let n_rows = total.joined.iter().filter(|(how, _)| how.has_row()).map(|(_, n)| n).sum();
        let families = total.n_families_by_name + total.n_families_by_tag;
        vec![
            ("targets_name", self.targets.map(Targets::name).unwrap_or_default()),
            ("targets_sha256", self.targets.map(Targets::digest).unwrap_or_default()),
            ("blacklist_sha256", self.blacklist.map(Blacklist::digest).unwrap_or_default()),
            ("mapq", filter.mapq.to_string()),
            ("min_len", filter.min_len.to_string()),
            ("max_len", filter.max_len.to_string()),
            ("skip_duplicates", filter.skip_duplicates.to_string()),
            ("require_proper_pair", filter.require_proper_pair.to_string()),
            ("read_kmer_len", READ_KMER.to_string()),
            ("bases_trimmed", of_all(total.n_restored, n_rows, &MARIANAS_TRIM.to_string(), "0")),
            ("family_source", of_all(
                total.n_families_by_name, families, "marianas_name", if families == 0 { "none" } else { "fgbio_tags" },
            )),
            ("gc_count_trim", DEFAULT_TRIM_K.to_string()),
            ("row_group_rows", ROW_GROUP_ROWS.to_string()),
            ("sort_key", "contigs in the BAM's order; start; read 1's place in the BAM".to_string()),
        ]
    }
}

/// That the file at `path` cannot be written. Named by its name alone: its folders are named for the
/// sample.
fn unwritable(path: &Path) -> impl Fn(io::Error) -> String + '_ {
    move |e| format!("{} cannot be written: {e}", crate::bed::shown(path))
}

/// Where a run writes its fragments: the BED, and beside it the fragments file with what the caller
/// says of it.
struct OutputPaths<'a> {
    bed: &'a Path,
    export: Option<(&'a Path, BTreeMap<String, String>)>,
}

/// The fragment BED and, when the run exports, the fragments file beside it: row *i* of the one is
/// line *i* of the other, for both are written from here.
///
/// Rows are sorted by their start as the chunks come in. They must be sorted because a fragment
/// whose read 1 is the rightmost starts before that read, by up to the longest fragment, and so
/// before the chunk its row comes from: sorting each chunk alone is not enough. Unsorted output
/// makes tabix indexing fail outright, which takes every downstream feature with it. Fragments of
/// one start stay in the order of their read 1 in the BAM.
struct FragmentFiles<'a> {
    paths: &'a OutputPaths<'a>,
    bed: bgzf::io::Writer<File>,
    export: Option<FragmentWriter>,
    /// The BED's lines, counted for the GC models as they are written, when the run fits them.
    counted: Option<Counted>,
    /// Every chunk, in the BAM's order, which is the order the contigs are written in.
    chunks: &'a [Chunk],
    /// The longest fragment: how far before a chunk its rows can start.
    longest: u64,
    /// The first chunk not taken yet, and the rows of its contig that are not written yet.
    next: usize,
    waiting: Rows,
    /// Rows of the chunks after `next` that are in already, by chunk.
    early: HashMap<usize, Rows>,
}

impl<'a> FragmentFiles<'a> {
    /// `created` gets the path of each file as it comes to be, for whoever removes them on an error.
    fn create(
        paths: &'a OutputPaths, chunks: &'a [Chunk], longest: u32, counted: Option<Counted>,
        created: &mut Vec<&'a Path>,
    ) -> Result<Self, String> {
        let mut create = |path: &'a Path| {
            let file = File::create(path).map_err(unwritable(path))?;
            created.push(path);
            Ok::<_, String>(file)
        };
        let bed = bgzf::io::Writer::new(create(paths.bed)?);
        let export = match paths.export {
            Some((path, _)) => Some(FragmentWriter::new(create(path)?, ROW_GROUP_ROWS).map_err(unwritable(path))?),
            None => None,
        };
        let longest = u64::from(longest);
        Ok(Self {
            paths, bed, export, counted, chunks, longest, next: 0, waiting: Rows::default(), early: HashMap::new(),
        })
    }

    /// Take the rows of chunk number `chunk`, and write those that no later chunk can precede.
    fn add(&mut self, chunk: usize, rows: Rows) -> Result<(), String> {
        self.early.insert(chunk, rows);
        while let Some(mut rows) = self.early.remove(&self.next) {
            let Chunk { tid, chrom, .. } = &self.chunks[self.next];
            self.next += 1;
            rows.extend(std::mem::take(&mut self.waiting)); // the few of them, to the many of the chunk
            rows.bed.sort_unstable_by_key(|row| (row.start, row.read));
            let settled = match self.chunks.get(self.next) {
                Some(next) if next.tid == *tid => {
                    let first_to_come = next.start.saturating_sub(self.longest);
                    rows.bed.partition_point(|row| row.start < first_to_come)
                }
                _ => rows.bed.len(), // the contig is complete
            };
            self.waiting = rows.split_off(settled);
            for row in &rows.bed {
                row.write(&mut self.bed, chrom).map_err(unwritable(self.paths.bed))?;
                if let Some(counted) = &mut self.counted {
                    counted.add(row.on_target, row.end - row.start, row.gc_count, row.fitted)
                        .map_err(|e| format!("{e:#}"))?;
                }
            }
            if let (Some(writer), Some((path, _))) = (&mut self.export, &self.paths.export) {
                writer.write(chrom, rows.bed.iter().map(|row| &rows.exports[row.export])).map_err(unwritable(path))?;
            }
        }
        Ok(())
    }

    /// Write the ends of the files. `metadata` is what the pass says of itself in the fragments
    /// file, beside what the caller gave.
    fn finish(self, metadata: Vec<(&str, String)>) -> Result<Option<Counted>, String> {
        self.bed.finish().map_err(unwritable(self.paths.bed))?;
        if let (Some(writer), Some((path, settings))) = (self.export, &self.paths.export) {
            let mut all = settings.clone();
            all.extend(metadata.into_iter().map(|(key, value)| (key.to_string(), value)));
            writer.finish(all).map_err(unwritable(path))?;
        }
        Ok(self.counted)
    }
}

/// Read every chunk on rayon's threads, add up their counts, and write the fragments as they come in.
/// The second value is the BED's lines counted for the GC models, when the run fits them.
fn extract(extraction: &Extraction, chunks: &[Chunk], paths: Option<&OutputPaths>, pb: &ProgressBar)
    -> Result<(ChunkResult, Option<Counted>), String> {
    let mut created = Vec::new();
    let counted = extraction.fitting.map(Fitting::none_counted);
    let files =
        paths.map(|paths| FragmentFiles::create(paths, chunks, extraction.filter.max_len, counted, &mut created));
    let total = files.transpose().and_then(|mut files| std::thread::scope(|scope| {
        // While rows are written, each thread can finish one chunk and go on with the next. Not when
        // the run exports: writing is then the slowest part, and what waits for it only takes memory.
        let (sender, results) = sync_channel(if extraction.export { 1 } else { rayon::current_num_threads() });
        scope.spawn(move || {
            // Handed out one by one in the BAM's order, so that few wait for one before them. A
            // send fails once the loop below has ended on an error, and that ends the pass.
            let _ = chunks.iter().enumerate().par_bridge()
                .try_for_each_with(sender, |sender, (i, chunk)| sender.send((i, extraction.chunk(chunk))).ok());
        });

        let mut total = ChunkResult::default();
        for (i, result) in results {
            let mut result = result?;
            if let Some(files) = &mut files {
                files.add(i, std::mem::take(&mut result.rows))?;
            }
            total.merge_counts(result);
            pb.inc(1);
        }
        let counted = match files {
            Some(files) => files.finish(extraction.metadata(&total))?,
            None => None,
        };
        Ok((total, counted))
    }));
    // What a pass that failed wrote holds part of the sample, and bgzf ends a BED as a whole one.
    total.map_err(|mut cause: String| {
        for path in created {
            if let Err(e) = std::fs::remove_file(path) {
                cause += &format!("; {} holds part of the sample and cannot be removed: {e}", crate::bed::shown(path));
            }
        }
        cause
    })
}

/// Unified Parallel Engine
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (bam_path, fasta_path, mapq=20, min_len=65, max_len=400, kmer=4, threads=0, output_bed_path=None, output_motif_prefix=None, blacklist=None, targets=None, skip_duplicates=true, require_proper_pair=true, silent=false, gc_correct=true, output_fragments_path=None, fragments_settings=None, gc_genome=None, gc_mask=None, gc_expected=None))]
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
    blacklist: Option<Py<Blacklist>>,
    targets: Option<Py<Targets>>,
    skip_duplicates: bool,
    require_proper_pair: bool,
    silent: bool,
    gc_correct: bool,
    output_fragments_path: Option<String>,
    fragments_settings: Option<BTreeMap<String, String>>,
    gc_genome: Option<String>,
    gc_mask: Option<Py<Blacklist>>,
    gc_expected: Option<PathBuf>,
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
    HashMap<&'static str, GcFit>, // the GC models, by population; none when the run fits none
)> {
    
    let paths = match (&output_bed_path, &output_fragments_path) {
        (None, Some(_)) => {
            return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>("the fragments file is written with the BED"));
        }
        (None, None) => None,
        (Some(bed), export) => Some(OutputPaths {
            bed: Path::new(bed),
            export: export.as_deref().map(|path| (Path::new(path), fragments_settings.unwrap_or_default())),
        }),
    };

    // 1. Configure Global Thread Pool if needed
    if threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    }
    
    let blacklist = blacklist.as_ref().map(Py::get);
    if let Some(b) = blacklist {
        info!("Blacklist: fragments that overlap one of its {} regions are left out", b.len());
    }
    let targets = targets.as_ref().map(Py::get);
    if let Some(t) = targets {
        info!("Panel mode: fragments split on- and off-target by {} target intervals", t.len());
    }

    // The reference's contigs (names and lengths), for the one BAM-to-FASTA rule in contigs.rs.
    // A reference that cannot be opened is an error: it used to leave every fragment at GC 0.
    let contig_names = open_reference(Path::new(&fasta_path))
        .map(|fa| ContigNames::from_faidx(&fa))
        .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;

    // The fragments these targets could yield, under this extraction's blacklist and GC: what the
    // on-target model is fitted against. Only with the BED, the one way GC is observed, and only
    // when the model is to be fitted (`gc_correct`).
    let gc_expected_ontarget = match targets {
        Some(t) if gc_correct && output_bed_path.is_some() => {
            let fa = open_reference(Path::new(&fasta_path)).map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;
            on_target_expected(&fa, &contig_names, t, blacklist).map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?
        }
        _ => HashMap::new(),
    };

    // The GC models of the assembly `gc_genome`, which are fitted on the BED's lines. A reference whose
    // chromosomes cannot be told has none, and says why; one that cannot be read is an error, before
    // the BAM is read.
    let fitting = match (&gc_genome, &output_bed_path) {
        (Some(_), None) => return Err(pyo3::exceptions::PyValueError::new_err(
            "the GC models are fitted on the BED's lines: gc_genome needs output_bed_path")),
        (Some(genome), Some(_)) => Some(match contig_names.autosomes() {
            Err(why) => Err(why),
            Ok(_) => Ok(py.allow_threads(|| {
                let mask = gc_mask.as_ref().map(Py::get);
                Fitting::new(Path::new(&fasta_path), genome, targets, blacklist, mask, gc_expected.as_deref())
            }).map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))?),
        }),
        (None, _) => None,
    };

    let extraction = Extraction {
        bam: Path::new(&bam_path),
        reference: Path::new(&fasta_path),
        filter: FilterPolicy { mapq, min_len, max_len, skip_duplicates, require_proper_pair },
        blacklist,
        targets,
        kmer,
        count_motifs: output_motif_prefix.is_some(),
        output_bed: output_bed_path.is_some(),
        export: output_fragments_path.is_some(),
        fitting: fitting.as_ref().and_then(|fitting| fitting.as_ref().ok()),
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
    let (total, counted) = py.allow_threads(|| extract(&extraction, &chunks, paths.as_ref(), &pb))
        .map_err(PyErr::new::<pyo3::exceptions::PyIOError, _>)?;

    pb.finish_with_message("Done processing chunks.");

    let gc_fits = match (fitting, counted) {
        (Some(Ok(fitting)), Some(counted)) => py.allow_threads(|| fitting.fit(counted))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))?,
        (Some(Err(why)), _) => GcFit::none(&why, targets.is_some()),
        _ => HashMap::new(),
    };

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
    if total.n_families_by_name > 0 && total.n_families_by_tag > 0 {
        warn!("The fragments file holds the family counts of two consensus callers: {} fragments by Marianas's read \
               names and {} by fgbio's tags", total.n_families_by_name, total.n_families_by_tag);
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
        counts, gc_expected_ontarget, gc_fits))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gc_model::fit_tests::{share_recovered, Rng, TRUTH_SHARE};
    use crate::gc_model::truth_tests::genome;
    use crate::gc_model::{fit, CellSet, FitConfig, GcGrid, GcKey, GcModel, Tally, SUPPORT_SHARE};
    use crate::gc_models::{Fitting, GcFit};
    use crate::gc_reference::expected_tests::write_fasta;
    use crate::gc_reference::{off_target_territory, ExpectedTable, ModelReference, Territory};

    /// A run over one contig, from the BAM on: a panel with one GC bias off target and another on
    /// target, and a repeat list that covers half the targets. The reference does not know four of
    /// its bases, one of them in each kind of region, and some fragments are longer than any the
    /// models cover.
    struct Panel {
        dir: tempfile::TempDir,
        targets: Targets,
        blacklist: Blacklist,
        mask: Blacklist,
        models: HashMap<&'static str, GcFit>,
    }

    /// Relative to a window of half G and C, how much likelier one of GC fraction `x` is sequenced.
    fn injected(on_target: bool, x: f64) -> f64 {
        ((if on_target { 3.0 } else { -4.0 }) * (x - 0.5)).exp()
    }

    /// Extracted once, for the tests below: it takes the most of their time.
    fn panel() -> &'static Panel {
        use rust_htslib::bam::{self, header::HeaderRecord, record::{Cigar, CigarString}, Header};
        static PANEL: std::sync::OnceLock<Panel> = std::sync::OnceLock::new();
        PANEL.get_or_init(|| {
            let dir = tempfile::tempdir().unwrap();
            let at = |name: &str| dir.path().join(name);
            let write = |name: &str, text: &str| {
                std::fs::write(at(name), text).unwrap();
                at(name)
            };
            let seq = &genome()[..300_000];
            let mut known = seq.to_vec();
            for unknown in [31_500, 75_000, 135_000, 165_000] {
                known[unknown] = b'N';
            }
            write_fasta(&at("ref.fa"), &[("1", &known)]);
            let targets = Targets::read(&write("targets.bed", "1\t120000\t180000\n")).unwrap();
            let blacklist = Blacklist::read(&write("blacklist.bed", "1\t50000\t51000\n1\t150000\t151000\n")).unwrap();
            let mask = Blacklist::read(&write("mask.bed", "1\t30000\t33000\n1\t120000\t150000\n")).unwrap();

            // Fragments of 150-180 bp, 300,000 of each population, drawn with their bias.
            let mut rng = Rng::new(3);
            let mut fragments = Vec::new();
            let mut left = [300_000, 300_000];
            while left != [0, 0] {
                let on = rng.uniform() < 0.5;
                let length = 150 + (rng.uniform() * 31.0) as usize;
                let (lo, hi) = if on { (119_000, 181_000) } else { (0, seq.len()) };
                let start = lo + (rng.uniform() * (hi - lo - length) as f64) as usize;
                let on = targets.overlaps("1", start as u64, (start + length) as u64);
                let gc = gc_key(&seq[start..start + length], DEFAULT_TRIM_K).unwrap().gc;
                let x = f64::from(gc) / (length - 20) as f64;
                let most = injected(on, if on { 0.95 } else { 0.05 });
                if left[usize::from(on)] > 0 && rng.uniform() < injected(on, x) / most {
                    left[usize::from(on)] -= 1;
                    fragments.push((start, length));
                }
            }
            fragments.extend((0..seq.len() - 1_100).step_by(10_000).map(|start| (start, 1_050)));
            let mut reads: Vec<(usize, usize, usize)> = fragments.iter().enumerate()
                .flat_map(|(i, &(start, length))| [(start, i, length), (start + length - 30, i, length)]).collect();
            reads.sort_unstable();
            let mut header = Header::new();
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", "1").push_tag(b"LN", seq.len());
            header.push_record(&sq);
            {
                let mut bam = bam::Writer::from_path(at("S.bam"), &header, bam::Format::Bam).unwrap();
                let cigar = CigarString(vec![Cigar::Match(30)]);
                for (pos, i, length) in reads {
                    let (start, _) = fragments[i];
                    let left = pos == start;
                    let mut read = Record::new();
                    read.set(format!("{i}").as_bytes(), Some(&cigar), &seq[pos..pos + 30], &[30; 30]);
                    read.set_tid(0);
                    read.set_mtid(0);
                    read.set_pos(pos as i64);
                    read.set_mpos(if left { start + length - 30 } else { start } as i64);
                    read.set_insert_size(if left { length as i64 } else { -(length as i64) });
                    read.set_mapq(60);
                    read.set_flags(if left { 99 } else { 147 });
                    bam.write(&read).unwrap();
                }
            }
            bam::index::build(at("S.bam"), None, bam::index::Type::Bai, 1).unwrap();

            let fitting = Fitting::new(&at("ref.fa"), "synthetic", Some(&targets), Some(&blacklist), Some(&mask), None)
                .unwrap();
            let extraction = Extraction {
                bam: &at("S.bam"),
                reference: &at("ref.fa"),
                filter: FilterPolicy {
                    mapq: 20, min_len: 65, max_len: 1_100, skip_duplicates: true, require_proper_pair: true,
                },
                blacklist: Some(&blacklist),
                targets: Some(&targets),
                kmer: 4,
                count_motifs: false,
                output_bed: true,
                export: false,
                fitting: Some(&fitting),
            };
            let contig_len = seq.len() as u64;
            let chunks: Vec<Chunk> = (0..contig_len).step_by(75_000).map(|start| Chunk {
                tid: 0,
                chrom: "1".to_string(),
                fasta_name: Some("1".to_string()),
                start,
                end: start + 75_000,
                fetch_end: (start + 76_100).min(contig_len),
                contig_len,
            }).collect();
            let paths = OutputPaths { bed: &at("S.bed.gz"), export: None };
            let (_, counted) = extract(&extraction, &chunks, Some(&paths), &ProgressBar::hidden()).unwrap();
            let models = fitting.fit(counted.unwrap()).unwrap();
            Panel { targets, blacklist, mask, models, dir }
        })
    }

    /// The fragments of the panel's BED that a model of `territory` is fitted on, and how many of
    /// their population no model has a weight for.
    fn tally_of_the_bed(panel: &Panel, reference: &ModelReference, territory: &Territory) -> (Tally, u64) {
        let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
        let mut tally = Tally::new(min_len, max_len, DEFAULT_TRIM_K, reference.sha256(), &territory.digest()).unwrap();
        let mut unplaced = 0;
        let bed = crate::bed::get_reader(&panel.dir.path().join("S.bed.gz")).unwrap();
        for line in std::io::BufRead::lines(bed) {
            let line = line.unwrap();
            let field: Vec<&str> = line.split('\t').collect();
            let (start, end): (u64, u64) = (field[1].parse().unwrap(), field[2].parse().unwrap());
            let gc: Option<u16> = field[4].parse().ok();
            let on_target = panel.targets.overlaps(field[0], start, end);
            if on_target == (territory.population() == "on-target") && (gc.is_none() || end - start > 1_000) {
                unplaced += 1;
            }
            match gc {
                _ if !territory.contains(field[0], start, end) => {}
                Some(gc) => {
                    tally.add(GcKey { length: (end - start) as u16, gc }, 1).unwrap();
                }
                None => tally.add_without_key(1),
            }
        }
        (tally, unplaced)
    }

    /// The two territories of the panel, each written out by its rule.
    fn territories(panel: &Panel, reference: &ModelReference) -> [(&'static str, Territory); 2] {
        let lists = |lists: &[&Blacklist]| lists.iter().flat_map(|list| list.intervals()).collect();
        [
            ("off_target", off_target_territory(reference.names(), Some(&panel.targets),
                                                &[&panel.blacklist, &panel.mask]).unwrap()),
            ("on_target", Territory::on_target(reference.names(), &panel.targets.intervals().collect(),
                                               &lists(&[&panel.blacklist])).unwrap()),
        ]
    }

    /// Each model is the one its own BED gives, bit for bit: fitted on the lines that lie in its
    /// territory and on nothing else. Those it has no weight for are counted wherever they lie.
    #[test]
    fn the_model_is_the_one_the_bed_gives() {
        let panel = panel();
        let reference = ModelReference::open(&panel.dir.path().join("ref.fa")).unwrap();
        let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
        for (population, territory) in territories(panel, &reference) {
            let (tally, unplaced) = tally_of_the_bed(panel, &reference, &territory);
            assert!(tally.without_key() > 0 && tally.outside_lengths() > 0, "{population}: nothing it cannot fit");
            // Every on-target line of the BED lies in the on-target territory.
            assert_eq!(unplaced > tally.without_key() + tally.outside_lengths(), population == "off_target");
            assert_eq!(panel.models[population].unweighted_fragments(), unplaced, "{population}");
            let expected =
                ExpectedTable::count(&reference, "synthetic", &territory, min_len, max_len, DEFAULT_TRIM_K).unwrap();
            let support = CellSet::from_expected(&expected, SUPPORT_SHARE).unwrap();
            let files = [panel.dir.path().join("extracted.parquet"), panel.dir.path().join("again.parquet")];
            panel.models[population].write_parquet(&files[0]).unwrap();
            fit(&tally, &expected, &support, &FitConfig::default()).unwrap().write_parquet(&files[1]).unwrap();
            let [extracted, again] = files.map(|path| std::fs::read(path).unwrap());
            assert!(extracted == again, "{population}: {} fragments in the BED's tally, {} in the run's",
                    tally.total(), panel.models[population].fit_fragments());
        }
    }

    /// Each population's own bias is taken out by its own model, though the other's is opposite.
    #[test]
    fn an_injected_bias_is_removed_in_each_population() {
        let panel = panel();
        let reference = ModelReference::open(&panel.dir.path().join("ref.fa")).unwrap();
        let file = panel.dir.path().join("model.parquet");
        for (population, territory) in territories(panel, &reference) {
            let (tally, _) = tally_of_the_bed(panel, &reference, &territory);
            panel.models[population].write_parquet(&file).unwrap();
            let model = GcModel::load_parquet(&file).unwrap();
            let recovered = |on: bool| share_recovered(&model, &tally, &|_, x| injected(on, x), 0.05);
            let (own, other) = (recovered(population == "on_target"), recovered(population != "on_target"));
            assert!(own >= TRUTH_SHARE, "{population}: its own bias in cells of {own:.4} of the fragments");
            assert!(other < 0.5, "{population}: the other population's bias in {other:.4}");
        }
    }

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
        blacklist: &Blacklist,
    ) -> HashMap<(u8, u8), u64> {
        let len = fa.fetch_seq_len(contig);
        let mut counts = HashMap::new();
        for bin in 0..GC_LENGTH_BINS {
            let l = bin_midpoint(bin);
            for start in 0..=len - l {
                let end = start + l;
                if targets.overlaps(contig, start, end) && !blacklist.overlaps(contig, start, end) {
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
        let path = dir.path().join("blacklist.bed");
        std::fs::write(&path, "1\t1250\t1600\n").unwrap();
        let blacklist = Blacklist::read(&path).unwrap();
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
                match on_target_expected(&fa, &names, &targets, Some(&blacklist)) {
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
}
