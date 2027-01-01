//! What a GC model is fitted against: the exhaustive expected counts ([`ExpectedTable`]) per exact
//! (length, GC count) over a [`Territory`], for the models of `gc_model.rs`.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::Result;
use log::info;
use pyo3::prelude::*;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::blacklist::Blacklist;
use crate::contigs::{norm_chrom, ContigNames};
use crate::gc_model::{base_class, hex, sha256_hex, GcGrid, DEFAULT_TRIM_K, GC_DEFINITION_VERSION};
use crate::inputs::open_reference;
use crate::intervals::Intervals;
use crate::targets::Targets;

/// Which windows of a genome, and which fragments, a GC model is fitted on: those that lie on an
/// autosome, touch no excluded interval and, on target, touch a target. To touch is to share at
/// least one base. [`Self::contains`] is the rule for a fragment, and [`ExpectedTable::count`]
/// counts exactly the windows it accepts.
///
/// Autosomes only: a sample has one or two copies of X and none or one of Y, so there depth and
/// GC cannot be told apart.
#[derive(Debug, Clone, PartialEq)]
pub struct Territory {
    /// Of which population: a model of one is never one of the other, even over the same windows.
    population: &'static str,
    /// The autosomes the reference holds, keyed without `chr`.
    autosomes: BTreeMap<String, Autosome>,
}

#[derive(Debug, Clone, PartialEq)]
struct Autosome {
    /// The reference FASTA's name for it.
    name: String,
    length: u64,
    /// The stretches between the excluded intervals, in order: a window lies inside one of them.
    open: Vec<(u64, u64)>,
    /// What a window must touch, in order and apart from each other: the targets, or everything.
    wanted: Vec<(u64, u64)>,
}

impl Autosome {
    /// The stretches of `[0, length)` that `intervals` cover on this contig, in order.
    fn covered(intervals: &Intervals, contig: &str, length: u64) -> Vec<(u64, u64)> {
        let merged = intervals.contig(contig).map_or_else(Vec::new, |c| c.merged());
        merged.into_iter().map(|(s, e)| (s, e.min(length))).filter(|(s, e)| s < e).collect()
    }
}

impl Territory {
    /// The windows that touch no `excluded` interval.
    pub fn off_target(names: &ContigNames, excluded: &Intervals) -> Result<Self> {
        Self::new("off-target", names, None, excluded)
    }

    /// The windows that touch a target and no `excluded` interval.
    pub fn on_target(names: &ContigNames, targets: &Intervals, excluded: &Intervals) -> Result<Self> {
        Self::new("on-target", names, Some(targets), excluded)
    }

    fn new(population: &'static str, names: &ContigNames, targets: Option<&Intervals>, excluded: &Intervals)
           -> Result<Self> {
        let mut autosomes = BTreeMap::new();
        for (contig, name, length) in names.autosomes().map_err(anyhow::Error::msg)? {
            let mut open = Vec::new();
            let mut from = 0;
            for (start, end) in Autosome::covered(excluded, &contig, length) {
                if from < start {
                    open.push((from, start));
                }
                from = end;
            }
            if from < length {
                open.push((from, length));
            }
            let wanted = targets.map_or_else(|| vec![(0, length)], |t| Autosome::covered(t, &contig, length));
            autosomes.insert(contig, Autosome { name, length, open, wanted });
        }
        Ok(Self { population, autosomes })
    }

    /// Of which fragments: `off-target` or `on-target`.
    pub fn population(&self) -> &'static str {
        self.population
    }

    /// Whether a fragment at `[start, end)` on `contig` (with or without `chr`) is one the model is
    /// fitted on.
    pub fn contains(&self, contig: &str, start: u64, end: u64) -> bool {
        let Some(on) = self.autosomes.get(norm_chrom(contig)) else { return false };
        // Neither list's intervals overlap or touch, so one interval of each can hold the answer:
        // the last to start by `start`, and the first to end after it.
        let open = on.open.partition_point(|&(s, _)| s <= start);
        let wanted = on.wanted.partition_point(|&(_, e)| e <= start);
        start < end
            && open > 0 && end <= on.open[open - 1].1
            && on.wanted.get(wanted).is_some_and(|&(s, _)| s < end)
    }

    /// SHA-256 over the population and, for each autosome, its name without `chr` and its open and
    /// wanted stretches: the same windows give one digest however the intervals were written.
    pub fn digest(&self) -> String {
        let mut text = format!("{}\n", self.population);
        for (contig, on) in &self.autosomes {
            text.push_str(&format!("{contig}\n"));
            for (what, stretches) in [("open", &on.open), ("wanted", &on.wanted)] {
                for (start, end) in stretches {
                    text.push_str(&format!("{what}\t{start}\t{end}\n"));
                }
            }
        }
        sha256_hex(text.as_bytes())
    }
}

/// Within so many bases of a target a fragment is not off-target to the model: capture reaches past
/// the target's end, and is over by about 1,000 bases from it (decision record `gc-model.md`).
pub const TARGET_FLANK: u64 = 1_000;

/// The windows the off-target model is fitted on: those that lie [`TARGET_FLANK`] or more from every
/// target (a whole genome has none) and touch no region of the `excluded` lists.
pub fn off_target_territory(names: &ContigNames, targets: Option<&Targets>, excluded: &[&Blacklist])
                            -> Result<Territory> {
    let near = targets.into_iter().flat_map(Targets::intervals)
        .map(|(contig, start, end)| (contig, start.saturating_sub(TARGET_FLANK), end.saturating_add(TARGET_FLANK)));
    Territory::off_target(names, &near.chain(excluded.iter().flat_map(|list| list.intervals())).collect())
}

/// The windows the on-target model is fitted on: those that touch a target and no region of the
/// `blacklist`. The repeats the probes also capture off target stay in: they hold over half of a
/// panel's target bases.
pub fn on_target_territory(names: &ContigNames, targets: &Targets, blacklist: Option<&Blacklist>) -> Result<Territory> {
    let excluded = blacklist.into_iter().flat_map(|list| list.intervals()).collect();
    Territory::on_target(names, &targets.intervals().collect(), &excluded)
}

/// How many bases one read of the reference covers, and how many window starts one thread counts at
/// a time: a whole chromosome would take 9 bytes a base, over 2 GB for chromosome 1.
const READ_BLOCK_BP: u64 = 4_000_000;

/// The reference a GC model is fitted against: a FASTA (with its `.fai`), its contigs, and the
/// checksum of its autosomes.
pub struct ModelReference {
    fasta: PathBuf,
    names: ContigNames,
    sha256: String,
}

impl ModelReference {
    /// Open `fasta` and hash its autosomes, one in each thread: SHA-256 over each one's name
    /// without `chr`, length and the SHA-256 of its bases. The bases are hashed as the model reads
    /// them, in upper case and with every letter but A, C, G and T as N, so copies of one assembly
    /// that differ only in how they write an unknown base are one reference.
    pub fn open(fasta: &Path) -> Result<Self> {
        let started = std::time::Instant::now();
        let names = ContigNames::from_faidx(&open_reference(fasta).map_err(anyhow::Error::msg)?);
        let autosomes = names.autosomes().map_err(anyhow::Error::msg)?;
        let lines = autosomes.par_iter()
            .map_init(|| open_reference(fasta), |reader, (contig, name, length)| {
                let reader = reader.as_ref().map_err(|e| anyhow::anyhow!("{e}"))?;
                let mut hasher = Sha256::new();
                for from in (0..*length).step_by(READ_BLOCK_BP as usize) {
                    let to = (from + READ_BLOCK_BP).min(*length);
                    let mut bases = reader.fetch_seq(name, from as usize, to as usize - 1).map_err(anyhow::Error::msg)?;
                    bases.iter_mut().filter(|b| !base_class(**b).0).for_each(|b| *b = b'N');
                    hasher.update(&bases);
                }
                Ok(format!("{contig}\t{length}\t{}\n", hex(&hasher.finalize())))
            })
            .collect::<Result<Vec<String>>>()?;
        info!("gc_reference: hashed {} autosomes of the reference in {:.1} s", lines.len(),
              started.elapsed().as_secs_f64());
        Ok(Self { fasta: fasta.to_path_buf(), names, sha256: sha256_hex(lines.concat().as_bytes()) })
    }

    pub fn names(&self) -> &ContigNames {
        &self.names
    }

    pub fn sha256(&self) -> &str {
        &self.sha256
    }
}

/// The window starts `[from, to)` of one autosome.
struct Block<'a> {
    on: &'a Autosome,
    from: u64,
    to: u64,
}

impl Block<'_> {
    /// Add every window that starts in this block and that [`Territory::contains`] accepts to
    /// `counts`, each under its key ([`crate::gc_model::gc_key`]). One without a key, for a base
    /// that is not A/C/G/T in its trimmed window, is not counted.
    fn count(&self, fasta: &crate::inputs::Reference, counts: &mut GcGrid<u64>) -> Result<()> {
        let Autosome { name, length, open, wanted } = self.on;
        let reach = (self.to + counts.max_len() as u64 - 1).min(*length);
        let first = open.partition_point(|&(_, e)| e <= self.from);
        let open: Vec<(u64, u64)> = open[first..].iter().copied().take_while(|&(s, _)| s < self.to).collect();
        // A window that starts in the block touches only what ends after the block's start.
        let first = wanted.partition_point(|&(_, e)| e <= self.from);
        let wanted: Vec<(u64, u64)> = wanted[first..].iter().copied().take_while(|&(s, _)| s < reach).collect();
        if open.is_empty() || wanted.is_empty() {
            return Ok(());
        }
        let seq = fasta.fetch_seq(name, self.from as usize, reach as usize - 1).map_err(anyhow::Error::msg)?;
        if seq.len() as u64 != reach - self.from {
            return Err(anyhow::anyhow!(
                "the reference FASTA holds {} of the {} bases of {name}:{}-{reach}: it is not the one the \
                 territory was made for", seq.len(), reach - self.from, self.from));
        }
        // gc[i] and bad[i]: how many G/C, and how many bases that are not A/C/G/T, before base i.
        let (mut gc, mut bad) = (vec![0u32; seq.len() + 1], vec![0u32; seq.len() + 1]);
        for (i, &base) in seq.iter().enumerate() {
            let (counts_base, is_gc) = base_class(base);
            gc[i + 1] = gc[i] + is_gc as u32;
            bad[i + 1] = bad[i] + !counts_base as u32;
        }
        let trim = counts.trim_k() as usize;
        for len in counts.min_len()..=counts.max_len() {
            let row = counts.row_mut(len);
            let len = len as u64;
            for &(open_start, open_end) in &open {
                let Some(last) = open_end.checked_sub(len) else { continue };
                // Past the last start already counted: a window can touch two targets.
                let mut next = open_start.max(self.from);
                let last = last.min(self.to - 1);
                let near = wanted.partition_point(|&(_, e)| e <= open_start);
                for &(start, end) in wanted[near..].iter().take_while(|&&(s, _)| s < open_end) {
                    let from = next.max((start + 1).saturating_sub(len));
                    let to = (last + 1).min(end);
                    for p in from..to {
                        let a = (p - self.from) as usize + trim;
                        let b = (p + len - self.from) as usize - trim;
                        if bad[b] == bad[a] {
                            row[(gc[b] - gc[a]) as usize] += 1;
                        }
                    }
                    next = next.max(to);
                }
            }
        }
        Ok(())
    }
}

/// Provenance of an expected table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExpectedProvenance {
    pub genome: String,
    /// The reference counted ([`ModelReference::sha256`]).
    pub reference_sha256: String,
    pub territory_sha256: String,
    pub trim_k: u16,
    pub gc_definition_version: u32,
    pub krewlyzer_version: String,
}

/// Expected counts: for each exact (length, GC count), the number of windows of that length in the
/// territory with that key.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpectedTable {
    counts: GcGrid<u64>,
    provenance: ExpectedProvenance,
}

impl ExpectedTable {
    /// Count every window of `territory`, at every length in `min_len..=max_len`, in `reference`, a
    /// block of it in each thread.
    pub fn count(reference: &ModelReference, genome: &str, territory: &Territory, min_len: u16, max_len: u16,
                 trim_k: u16) -> Result<Self> {
        let started = std::time::Instant::now();
        let empty = GcGrid::new(min_len, max_len, trim_k, 0u64)?;
        let blocks: Vec<Block> = territory.autosomes.values().flat_map(|on| {
            (0..on.length).step_by(READ_BLOCK_BP as usize)
                .map(move |from| Block { on, from, to: (from + READ_BLOCK_BP).min(on.length) })
        }).collect();
        let counts = blocks.par_iter()
            .map_init(|| open_reference(&reference.fasta), |reader, block| {
                let mut counts = empty.clone();
                let reader = reader.as_ref().map_err(|e| anyhow::anyhow!("{e}"))?;
                block.count(reader, &mut counts).map(|()| counts)
            })
            .try_reduce(|| empty.clone(), |mut sum, block| {
                sum.cells_mut().iter_mut().zip(block.cells()).for_each(|(a, b)| *a += b);
                Ok(sum)
            })?;
        info!("gc_reference: counted {} {} windows on {} autosomes, lengths {min_len}..={max_len} at trim \
               {trim_k}, in {:.1} s", counts.cells().iter().sum::<u64>(), territory.population,
              territory.autosomes.len(), started.elapsed().as_secs_f64());
        Ok(Self {
            counts,
            provenance: ExpectedProvenance {
                genome: genome.to_string(),
                reference_sha256: reference.sha256.clone(),
                territory_sha256: territory.digest(),
                trim_k,
                gc_definition_version: GC_DEFINITION_VERSION,
                krewlyzer_version: env!("CARGO_PKG_VERSION").to_string(),
            },
        })
    }

    /// The table saved at `path`, if it was counted over this territory, reference and trim, and at
    /// every length the model covers.
    pub fn saved_for(path: &Path, reference: &ModelReference, territory: &Territory, trim_k: u16)
                     -> Result<Option<Self>> {
        let table = Self::load_parquet(path)?;
        let (p, c) = (&table.provenance, &table.counts);
        let others: Vec<&str> = [
            (p.reference_sha256 != reference.sha256, "reference"),
            (p.territory_sha256 != territory.digest(), "set of regions"),
            (p.trim_k != trim_k, "trim"),
            ((c.min_len(), c.max_len()) != GcGrid::<u64>::lengths_for(trim_k), "range of lengths"),
        ].into_iter().filter_map(|(differs, what)| differs.then_some(what)).collect();
        if others.is_empty() {
            return Ok(Some(table));
        }
        info!("gc_reference: {} was counted for another {}, and is not used", crate::bed::shown(path),
              others.join(" and "));
        Ok(None)
    }

    pub fn counts(&self) -> &GcGrid<u64> {
        &self.counts
    }

    /// A table from counts made by hand, for tests of the fit (which needs no sequence).
    #[cfg(test)]
    pub(crate) fn from_counts(counts: GcGrid<u64>, genome: &str, reference_sha256: &str, territory_sha256: &str)
                              -> Self {
        let provenance = ExpectedProvenance {
            genome: genome.to_string(),
            reference_sha256: reference_sha256.to_string(),
            territory_sha256: territory_sha256.to_string(),
            trim_k: counts.trim_k(),
            gc_definition_version: GC_DEFINITION_VERSION,
            krewlyzer_version: env!("CARGO_PKG_VERSION").to_string(),
        };
        Self { counts, provenance }
    }

    pub fn provenance(&self) -> &ExpectedProvenance {
        &self.provenance
    }

    /// SHA-256 of the table: its genome, reference and territory digests, trim, GC definition version, length
    /// range and every count in index order (not the krewlyzer version that built it). A support
    /// records it, so a fit can refuse a support built from another table.
    pub fn digest(&self) -> String {
        let p = &self.provenance;
        let mut bytes = format!(
            "genome={}\nreference_sha256={}\nterritory_sha256={}\ntrim_k={}\ngc_definition_version={}\n\
             lengths={}..={}\n",
            p.genome, p.reference_sha256, p.territory_sha256, p.trim_k, p.gc_definition_version,
            self.counts.min_len(), self.counts.max_len()).into_bytes();
        for c in self.counts.cells() {
            bytes.extend_from_slice(&c.to_le_bytes());
        }
        sha256_hex(&bytes)
    }

    /// One row per cell: `length`, `gc` (UInt16), `expected` (UInt64); the provenance and the
    /// length range in the file's key-value metadata.
    pub fn write_parquet<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        use arrow::array::{ArrayRef, UInt16Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let keys: Vec<_> = self.counts.keys().collect();
        let schema = Arc::new(Schema::new(vec![
            Field::new("length", DataType::UInt16, false),
            Field::new("gc", DataType::UInt16, false),
            Field::new("expected", DataType::UInt64, false),
        ]));
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(UInt16Array::from_iter_values(keys.iter().map(|k| k.length))),
            Arc::new(UInt16Array::from_iter_values(keys.iter().map(|k| k.gc))),
            Arc::new(UInt64Array::from(self.counts.cells().to_vec())),
        ];
        let range = (self.counts.min_len(), self.counts.max_len());
        let meta = vec![
            (EXPECTED_META_PROVENANCE, serde_json::to_string(&self.provenance)?),
            (EXPECTED_META_LENGTHS, serde_json::to_string(&range)?),
        ];
        crate::output_utils::write_parquet_with_metadata(path.as_ref(), schema, arrays, meta)
    }

    /// Load a table written by [`Self::write_parquet`]; refuses one with no provenance, another
    /// GC definition version, or a missing, repeated or foreign cell.
    pub fn load_parquet<P: AsRef<Path>>(path: P) -> Result<Self> {
        use arrow::array::{UInt16Array, UInt64Array};
        use crate::gc_model::{claim_cell, column, parse_meta, read_parquet_with_metadata, require_every_cell};
        let path = path.as_ref();
        let (meta, batches) = read_parquet_with_metadata(path)?;
        let provenance: ExpectedProvenance = parse_meta(&meta, EXPECTED_META_PROVENANCE, path)?;
        if provenance.gc_definition_version != GC_DEFINITION_VERSION {
            return Err(anyhow::anyhow!(
                "expected table {} was written under GC definition version {}; this krewlyzer \
                 reads version {} only. Rebuild it; it is not reinterpreted.",
                crate::bed::shown(path), provenance.gc_definition_version, GC_DEFINITION_VERSION));
        }
        let (min_len, max_len): (u16, u16) = parse_meta(&meta, EXPECTED_META_LENGTHS, path)?;
        let mut counts = GcGrid::new(min_len, max_len, provenance.trim_k, 0u64)?;
        let mut seen = vec![false; counts.len()];
        for batch in &batches {
            let length = column::<UInt16Array>(batch, "length", path)?;
            let gc = column::<UInt16Array>(batch, "gc", path)?;
            let expected = column::<UInt64Array>(batch, "expected", path)?;
            for r in 0..batch.num_rows() {
                let i = claim_cell(&counts, &mut seen, length.value(r), gc.value(r), path)?;
                counts.cells_mut()[i] = expected.value(r);
            }
        }
        require_every_cell(&seen, path)?;
        Ok(Self { counts, provenance })
    }
}

/// Count the windows the off-target model is fitted on and save them in `output_path`, for
/// [`ExpectedTable::saved_for`]. Returns how many there are, over every length.
#[pyfunction]
#[pyo3(signature = (reference_path, genome, targets, excluded, output_path))]
pub fn write_expected_counts(py: Python<'_>, reference_path: PathBuf, genome: &str, targets: Option<Py<Targets>>,
                             excluded: Vec<Py<Blacklist>>, output_path: PathBuf) -> PyResult<u64> {
    py.allow_threads(|| -> Result<u64> {
        let reference = ModelReference::open(&reference_path)?;
        let excluded: Vec<&Blacklist> = excluded.iter().map(Py::get).collect();
        let territory = off_target_territory(reference.names(), targets.as_ref().map(Py::get), &excluded)?;
        let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
        let table = ExpectedTable::count(&reference, genome, &territory, min_len, max_len, DEFAULT_TRIM_K)?;
        table.write_parquet(&output_path)?;
        Ok(table.counts.cells().iter().sum())
    }).map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{e:#}")))
}

const EXPECTED_META_PROVENANCE: &str = "krewlyzer.gc_expected.provenance";
const EXPECTED_META_LENGTHS: &str = "krewlyzer.gc_expected.lengths";

#[cfg(test)]
pub(crate) mod expected_tests {
    use super::*;
    use crate::gc_model::gc_key;

    /// The next value of a SplitMix64 sequence: every case here is the same on every run.
    fn next(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    /// `n` pseudo-random bases, some lower case, some G/C-rich, a few not A/C/G/T.
    fn synthetic(n: usize, seed: u64) -> Vec<u8> {
        let mut state = seed;
        (0..n).map(|_| match next(&mut state) % 1000 {
            0 => b'N', 1 => b'n', 2 => b'R', 3..=150 => b'g', r => b"ACGTacgt"[(r % 8) as usize],
        }).collect()
    }

    /// Write `contigs` as a FASTA of 60 bases a line.
    pub(crate) fn write_fasta(path: &Path, contigs: &[(&str, &[u8])]) {
        let mut text = Vec::new();
        for (name, seq) in contigs {
            text.extend_from_slice(format!(">{name}\n").as_bytes());
            for line in seq.chunks(60) {
                text.extend_from_slice(line);
                text.push(b'\n');
            }
        }
        std::fs::write(path, text).unwrap();
    }

    /// A reference on disk, and the sequences in it.
    struct Genome {
        _dir: tempfile::TempDir,
        reference: ModelReference,
        contigs: Vec<(String, Vec<u8>)>,
    }

    impl Genome {
        fn new(contigs: Vec<(&str, Vec<u8>)>) -> Self {
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join("ref.fa");
            write_fasta(&fasta, &contigs.iter().map(|(n, s)| (*n, s.as_slice())).collect::<Vec<_>>());
            let reference = ModelReference::open(&fasta).unwrap();
            let contigs = contigs.into_iter().map(|(n, s)| (n.to_string(), s)).collect();
            Self { _dir: dir, reference, contigs }
        }

        /// Every window counted in `territory`, at lengths `min_len..=max_len` and trim `k`.
        fn count(&self, territory: &Territory, min_len: u16, max_len: u16, k: u16) -> ExpectedTable {
            ExpectedTable::count(&self.reference, "synthetic", territory, min_len, max_len, k).unwrap()
        }
    }

    fn total(table: &ExpectedTable) -> u64 {
        table.counts().cells().iter().sum()
    }

    fn intervals(records: &[(&str, u64, u64)]) -> Intervals {
        records.iter().copied().collect()
    }

    /// The table of contig 1 or 2 of a small genome, for the tests of the file it is kept in.
    fn table(contig: &str, min_len: u16, max_len: u16, k: u16) -> ExpectedTable {
        let g = Genome::new(vec![("1", synthetic(1_000, 1)), ("2", synthetic(1_000, 2))]);
        let other = if contig == "1" { "2" } else { "1" };
        let territory = Territory::off_target(g.reference.names(), &intervals(&[(other, 0, 1_000)])).unwrap();
        g.count(&territory, min_len, max_len, k)
    }

    /// The rule itself, read off the intervals as given: a window counts when it lies on its
    /// contig, touches no excluded interval and, on target, touches a target.
    /// [`Territory::contains`] must say the same for a fragment and [`ExpectedTable::count`] must
    /// count exactly these windows, whatever the intervals: overlapping, nested, touching each
    /// other or running past the contig's end.
    #[test]
    fn counted_windows_are_those_contains_accepts() {
        const LEN: u64 = 200;
        let (lo, hi, k) = (30u16, 60u16, 5u16);
        let (mut on_windows, mut off_windows) = (0, 0);
        for seed in 0..50 {
            let mut state = 1_000 + seed;
            let mut contigs: Vec<(&str, Vec<u8>)> =
                [("1", 1), ("chr2", 2), ("22", 3)].map(|(name, i)| (name, synthetic(LEN as usize, 10 * seed + i))).into();
            let n_run = (next(&mut state) % 150) as usize;
            contigs[0].1[n_run..n_run + 12].fill(b'N');
            let g = Genome::new(contigs);
            let mut random = |most: u64| -> Vec<(&str, u64, u64)> {
                (0..next(&mut state) % (most + 1)).map(|_| {
                    let contig = ["1", "chr1", "2", "chr2", "22", "chr22"][(next(&mut state) % 6) as usize];
                    let start = next(&mut state) % (LEN + 10);
                    (contig, start, start + 1 + next(&mut state) % 40)
                }).collect()
            };
            let (targets, excluded) = (random(6), random(8));
            let on = Territory::on_target(g.reference.names(), &intervals(&targets), &intervals(&excluded)).unwrap();
            let off = Territory::off_target(g.reference.names(), &intervals(&excluded)).unwrap();
            let empty = GcGrid::new(lo, hi, k, 0u64).unwrap();
            let (mut want_on, mut want_off) = (empty.clone(), empty);
            for (name, seq) in &g.contigs {
                let touches = |records: &[(&str, u64, u64)], start: u64, end: u64| {
                    records.iter().any(|&(c, s, e)| norm_chrom(c) == norm_chrom(name) && s < end && start < e)
                };
                for length in lo..=hi {
                    for start in 0..=LEN + 5 {
                        let end = start + length as u64;
                        let in_off = end <= LEN && !touches(&excluded, start, end);
                        let in_on = in_off && touches(&targets, start, end);
                        let at = format!("{name}:{start}-{end}, seed {seed}");
                        assert_eq!(off.contains(name, start, end), in_off, "off target, {at}");
                        assert_eq!(on.contains(name, start, end), in_on, "on target, {at}");
                        if !in_off {
                            continue;
                        }
                        let Some(key) = gc_key(&seq[start as usize..end as usize], k) else { continue };
                        let i = want_off.index(key.length, key.gc).unwrap();
                        want_off.cells_mut()[i] += 1;
                        want_on.cells_mut()[i] += in_on as u64;
                    }
                }
            }
            let (got_on, got_off) = (g.count(&on, lo, hi, k), g.count(&off, lo, hi, k));
            assert_eq!(got_off.counts(), &want_off, "off target, seed {seed}");
            assert_eq!(got_on.counts(), &want_on, "on target, seed {seed}");
            on_windows += total(&got_on);
            off_windows += total(&got_off);
        }
        assert!(on_windows > 50_000 && off_windows > 2 * on_windows,
                "the cases must exercise both rules: {on_windows} on target, {off_windows} off");
    }

    /// The reference is read a block at a time: a window that begins in one and ends in the next
    /// is counted once.
    #[test]
    fn windows_across_two_blocks_are_counted_once() {
        let edge = READ_BLOCK_BP;
        let g = Genome::new(vec![("1", vec![b'A'; edge as usize + 1_000])]);
        let around = |reach: u64| Territory::off_target(
            g.reference.names(), &intervals(&[("1", 0, edge - reach), ("1", edge + reach, edge + 1_000)])).unwrap();
        for (reach, windows) in [(20, 1), (100, 161), (500, 961)] {
            assert_eq!(total(&g.count(&around(reach), 40, 40, 0)), windows, "{reach} bp on each side");
        }
    }

    #[test]
    fn sex_and_other_contigs_are_not_counted() {
        let others = ["chrX", "Y", "MT", "GL000191.1", "23", "0"];
        let mut contigs = vec![("chr1", vec![b'A'; 100])];
        contigs.extend(others.map(|name| (name, vec![b'A'; 100])));
        let g = Genome::new(contigs);
        let everywhere: Intervals = g.contigs.iter().map(|(name, _)| (name, 0, 100)).collect();
        for t in [Territory::off_target(g.reference.names(), &intervals(&[])).unwrap(),
                  Territory::on_target(g.reference.names(), &everywhere, &intervals(&[])).unwrap()] {
            assert_eq!(total(&g.count(&t, 40, 40, 0)), 61, "the windows of chr1 alone");
            assert!(t.contains("chr1", 0, 40) && t.contains("1", 0, 40), "either spelling");
            for name in others {
                assert!(!t.contains(name, 0, 40), "{name}");
            }
        }
    }

    /// The digest says which windows are counted, so a table and a tally are compared by it: two
    /// territories have one digest exactly when they hold the same windows of the same population.
    #[test]
    fn a_territory_has_one_digest_however_it_is_written() {
        let names = |contigs: &[(&str, u64)]| ContigNames::new(contigs.iter().map(|&(n, l)| (n.to_string(), l)));
        let hg = names(&[("1", 5_000), ("2", 3_000), ("X", 900)]);
        let off = |n: &ContigNames, excluded: &[(&str, u64, u64)]| {
            Territory::off_target(n, &intervals(excluded)).unwrap().digest()
        };
        let digest = off(&hg, &[("1", 100, 300), ("2", 2_000, 3_000)]);
        // The shipped tables name their territory by it: with another text no run would use one.
        assert_eq!(digest, "a99e37e405525dd229a4786acfacfda2c8c345385d95d7c1cf18f12a670ec000");
        for same in [
            off(&hg, &[("chr2", 2_000, 3_000), ("chr1", 100, 300)]),
            off(&hg, &[("1", 100, 200), ("1", 150, 180), ("1", 200, 300), ("2", 2_000, 9_000)]),
            off(&hg, &[("1", 100, 300), ("2", 2_000, 3_000), ("X", 5, 10), ("GL000191.1", 5, 10)]),
            off(&names(&[("chr1", 5_000), ("chr2", 3_000)]), &[("1", 100, 300), ("2", 2_000, 3_000)]),
        ] {
            assert_eq!(same, digest);
        }
        let targets = intervals(&[("1", 0, 5_000), ("2", 0, 3_000)]);
        let on = Territory::on_target(&hg, &targets, &intervals(&[("1", 100, 300), ("2", 2_000, 3_000)])).unwrap();
        for different in [
            off(&hg, &[("1", 100, 301), ("2", 2_000, 3_000)]),
            off(&names(&[("1", 5_001), ("2", 3_000)]), &[("1", 100, 300), ("2", 2_000, 3_000)]),
            off(&names(&[("1", 5_000)]), &[("1", 100, 300), ("2", 2_000, 3_000)]),
            on.digest(),
        ] {
            assert_ne!(different, digest);
        }
    }

    /// With both spellings of an autosome in the FASTA, a fragment's contig does not say which of
    /// the two sequences it lies on.
    #[test]
    fn a_reference_with_both_spellings_of_an_autosome_is_refused() {
        let with = |extra: &str| ContigNames::new(["1", "chr1", "2", extra].map(|n| (n.to_string(), 5_000)));
        let refused = Territory::off_target(&with("3"), &intervals(&[])).unwrap_err().to_string();
        assert!(refused.contains("holds both"), "{refused}");
        let sex_only = ContigNames::new(["1", "X", "chrX"].map(|n| (n.to_string(), 5_000)));
        assert!(Territory::off_target(&sex_only, &intervals(&[])).is_ok(), "contigs that are not counted do not matter");
    }

    /// A table says what it was counted over, and its digest differs with it: also when only an A
    /// became a T, which changes no count.
    #[test]
    fn a_table_is_bound_to_its_territory_and_its_reference() {
        let (a, b) = (table("1", 40, 120, 2), table("2", 40, 120, 2));
        assert_ne!(a.counts(), b.counts());
        assert_ne!(a.provenance().territory_sha256, b.provenance().territory_sha256);
        assert_ne!(a.digest(), b.digest());
        let [with_a, with_t] = b"AT".map(|base| {
            let mut seq = vec![b'A'; 200];
            seq[100] = base;
            let g = Genome::new(vec![("1", seq)]);
            let everywhere = Territory::off_target(g.reference.names(), &intervals(&[])).unwrap();
            let counted = g.count(&everywhere, 40, 60, 2);
            assert_eq!(counted.provenance().reference_sha256, g.reference.sha256());
            counted
        });
        assert_eq!(with_a.counts(), with_t.counts());
        assert_ne!(with_a.digest(), with_t.digest());
    }

    /// Another copy of the same autosomes is the same reference; one base more, less or other is
    /// not, though the contigs keep their names and lengths.
    #[test]
    fn the_reference_checksum_is_of_the_autosomes_bases() {
        let dir = tempfile::tempdir().unwrap();
        let checksum = |name: &str, fasta: &str| {
            let path = dir.path().join(format!("{name}.fa"));
            std::fs::write(&path, fasta).unwrap();
            ModelReference::open(&path).unwrap().sha256().to_string()
        };
        let reference = checksum("reference", ">1\nACGTNACGTA\nCC\n>22\nGGGTTTAAAC\n>X\nACGT\n");
        for (same, fasta) in [
            ("lower case", ">1\nacgtnacgta\ncc\n>22\nGGGTTTAAAC\n>X\nACGT\n"),
            ("other spelling", ">chr1\nACGTNACGTA\nCC\n>chr22\nGGGTTTAAAC\n>chrX\nACGT\n"),
            ("other line width", ">1\nACGT\nNACG\nTACC\n>22\nGGGTTTAAAC\n>X\nACGT\n"),
            ("other order and decoys", ">22\nGGGTTTAAAC\n>hs37d5\nAAAA\n>1\nACGTNACGTA\nCC\n>X\nACGA\n"),
            ("another letter for an unknown base", ">1\nACGTRACGTA\nCC\n>22\nGGGTTTAAAC\n"),
        ] {
            assert_eq!(checksum(same, fasta), reference, "{same}");
        }
        for (different, fasta) in [
            ("one base changed", ">1\nACGTNACGTA\nCC\n>22\nGGGTTTAAAG\n>X\nACGT\n"),
            ("one base masked", ">1\nACGTNACGTA\nCC\n>22\nGGGTTTAAAN\n>X\nACGT\n"),
            ("one base more", ">1\nACGTNACGTA\nCC\n>22\nGGGTTTAAACA\n>X\nACGT\n"),
            ("an autosome less", ">1\nACGTNACGTA\nCC\n>X\nACGT\n"),
            ("names exchanged", ">22\nACGTNACGTA\nCC\n>1\nGGGTTTAAAC\n>X\nACGT\n"),
        ] {
            assert_ne!(checksum(different, fasta), reference, "{different}");
        }
        // Longer than one block of the read: every base is hashed once, and in order.
        let long = synthetic(READ_BLOCK_BP as usize + 1_000, 3);
        let path = dir.path().join("long.fa");
        write_fasta(&path, &[("1", &long)]);
        let read_as: Vec<u8> = long.iter().map(|b| b.to_ascii_uppercase())
            .map(|b| if b"ACGT".contains(&b) { b } else { b'N' }).collect();
        let whole = sha256_hex(format!("1\t{}\t{}\n", long.len(), sha256_hex(&read_as)).as_bytes());
        assert_eq!(ModelReference::open(&path).unwrap().sha256(), whole);
    }

    /// A targets file or a blacklist with these lines, as a run reads it.
    fn read<T>(from: impl Fn(&Path) -> std::result::Result<T, crate::region_file::RegionFileError>, body: &str) -> T {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("regions.bed");
        std::fs::write(&path, body).unwrap();
        from(&path).unwrap()
    }

    #[test]
    fn off_target_starts_1_kb_from_a_target_and_leaves_out_every_list() {
        let names = ContigNames::new([("1", 100_000), ("2", 100_000)].map(|(n, l)| (n.to_string(), l)));
        let targets = read(Targets::read, "chr1\t50000\t50100\n1\t100\t200\n");
        let lists = [read(Blacklist::read, "1\t80000\t80010\n"), read(Blacklist::read, "chr2\t500\t600\n")];
        let panel = off_target_territory(&names, Some(&targets), &[&lists[0], &lists[1]]).unwrap();
        for (contig, start, end, inside) in [
            ("1", 1_199, 1_300, false), ("1", 1_200, 1_300, true), // 1,000 bases after the target at 100-200
            ("1", 48_900, 49_000, true), ("1", 48_900, 49_001, false), // and before the one at 50,000-50,100
            ("1", 79_900, 80_001, false), ("2", 550, 700, false), ("2", 600, 700, true),
        ] {
            assert_eq!(panel.contains(contig, start, end), inside, "{contig}:{start}-{end}");
        }
        // A whole genome has no targets: only the lists are left out.
        let genome = off_target_territory(&names, None, &[&lists[1]]).unwrap();
        assert!(genome.contains("1", 100, 200) && !genome.contains("2", 550, 700));
    }

    /// The on-target model is fitted on what touches a target, the repeats its probes also capture
    /// included: they hold over half of a panel's target bases.
    #[test]
    fn on_target_leaves_out_the_blacklist_alone() {
        let names = ContigNames::new([("1", 100_000)].map(|(n, l)| (n.to_string(), l)));
        let targets = read(Targets::read, "chr1\t50000\t50100\n");
        let blacklist = read(Blacklist::read, "1\t50090\t50095\n");
        let on = on_target_territory(&names, &targets, Some(&blacklist)).unwrap();
        for (start, end, inside) in [
            (49_900, 50_000, false), (49_901, 50_001, true), (50_000, 50_090, true), (50_000, 50_091, false),
            (50_095, 50_200, true), (50_100, 50_200, false),
        ] {
            assert_eq!(on.contains("1", start, end), inside, "{start}-{end}");
        }
        let everything = on_target_territory(&names, &targets, None).unwrap();
        assert!(everything.contains("1", 50_000, 50_200));
    }

    /// A saved table is used for the territory, reference and trim it was counted over, and for no
    /// other. One that cannot be read is an error, not a reason to count.
    #[test]
    fn a_saved_table_is_used_only_for_its_own_territory() {
        let mut seq = synthetic(30_000, 5);
        let g = Genome::new(vec![("1", seq.clone())]);
        seq[25_000] = if seq[25_000].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
        let one_base_changed = Genome::new(vec![("1", seq)]);
        let targets = ["1\t0\t100\n", "1\t0\t150\n"].map(|b| read(Targets::read, b));
        let blacklists = ["1\t28000\t28500\n", "1\t28000\t28501\n"].map(|b| read(Blacklist::read, b));
        let masks = ["1\t22000\t22100\n", "1\t22001\t22100\n"].map(|b| read(Blacklist::read, b));
        let over = |g: &Genome, t: usize, b: usize, m: usize| {
            off_target_territory(g.reference.names(), Some(&targets[t]), &[&blacklists[b], &masks[m]]).unwrap()
        };
        let own = over(&g, 0, 0, 0);
        let (min_len, max_len) = GcGrid::<u64>::lengths_for(DEFAULT_TRIM_K);
        let saved = g.count(&own, min_len, max_len, DEFAULT_TRIM_K);
        let path = g._dir.path().join("saved.parquet");
        saved.write_parquet(&path).unwrap();
        let get = |g: &Genome, territory: &Territory, k: u16| {
            ExpectedTable::saved_for(&path, &g.reference, territory, k).unwrap()
        };
        assert_eq!(get(&g, &own, DEFAULT_TRIM_K), Some(saved));
        for (what, g, territory, k) in [
            ("other targets", &g, over(&g, 1, 0, 0), DEFAULT_TRIM_K),
            ("another blacklist", &g, over(&g, 0, 1, 0), DEFAULT_TRIM_K),
            ("another mask", &g, over(&g, 0, 0, 1), DEFAULT_TRIM_K),
            ("one base of the reference", &one_base_changed, over(&one_base_changed, 0, 0, 0), DEFAULT_TRIM_K),
            ("another trim", &g, own.clone(), DEFAULT_TRIM_K + 1),
        ] {
            assert_eq!(get(g, &territory, k), None, "{what}");
        }
        // A table of other lengths, and one of the lengths asked for but of another trim.
        g.count(&own, min_len, 600, DEFAULT_TRIM_K).write_parquet(&path).unwrap();
        assert_eq!(get(&g, &own, DEFAULT_TRIM_K), None, "other lengths");
        g.count(&own, min_len + 2, max_len, DEFAULT_TRIM_K).write_parquet(&path).unwrap();
        assert_eq!(get(&g, &own, DEFAULT_TRIM_K + 1), None, "another trim over the lengths asked for");
        std::fs::write(&path, b"cut short").unwrap();
        let error = ExpectedTable::saved_for(&path, &g.reference, &own, DEFAULT_TRIM_K).unwrap_err();
        assert!(format!("{error:#}").contains("saved.parquet"));
    }

    #[test]
    fn a_reference_that_cannot_be_read_is_named() {
        let g = Genome::new(vec![("1", synthetic(200, 1))]);
        let territory = Territory::off_target(g.reference.names(), &intervals(&[])).unwrap();
        let absent = g._dir.path().join("absent.fa");
        let error = ModelReference::open(&absent).map(|_| ()).unwrap_err();
        assert!(format!("{error:#}").contains("absent.fa"), "{error:#}");
        let refseq = g._dir.path().join("refseq.fa");
        write_fasta(&refseq, &[("NC_000001.10", &synthetic(200, 1))]);
        let error = ModelReference::open(&refseq).map(|_| ()).expect_err("no autosome under a name krewlyzer knows");
        assert!(format!("{error:#}").contains("NC_000001.10"), "{error:#}");
        let shorter = Genome::new(vec![("1", synthetic(150, 1))]);
        let error = ExpectedTable::count(&shorter.reference, "synthetic", &territory, 40, 60, 5).unwrap_err();
        assert!(format!("{error:#}").contains("1:0-200"), "another reference than the territory's: {error:#}");
    }

    #[test]
    fn the_expected_table_round_trips_and_refuses_another_version() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("e.parquet");
        let t = table("1", 30, 60, 2);
        t.write_parquet(&p).unwrap();
        assert_eq!(ExpectedTable::load_parquet(&p).unwrap(), t);
        let mut v = t.clone();
        v.provenance.gc_definition_version += 1;
        v.write_parquet(&p).unwrap();
        let err = format!("{:#}", ExpectedTable::load_parquet(&p).unwrap_err());
        assert!(err.contains("definition version"), "{err}");
        // The same rows with no metadata: refused.
        use arrow::array::{ArrayRef, UInt16Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let keys: Vec<_> = t.counts().keys().collect();
        let schema = Arc::new(Schema::new(vec![
            Field::new("length", DataType::UInt16, false),
            Field::new("gc", DataType::UInt16, false),
            Field::new("expected", DataType::UInt64, false),
        ]));
        let arrays: Vec<ArrayRef> = vec![
            Arc::new(UInt16Array::from_iter_values(keys.iter().map(|k| k.length))),
            Arc::new(UInt16Array::from_iter_values(keys.iter().map(|k| k.gc))),
            Arc::new(UInt64Array::from(t.counts().cells().to_vec())),
        ];
        crate::output_utils::write_parquet_batch(&p, schema, arrays).unwrap();
        let err = format!("{:#}", ExpectedTable::load_parquet(&p).unwrap_err());
        assert!(err.contains(EXPECTED_META_PROVENANCE), "{err}");
    }

    /// A count that is null, or a cell that is not there, would read as "no window has this GC".
    #[test]
    fn an_expected_table_without_every_count_is_refused() {
        use arrow::array::{ArrayRef, UInt16Array, UInt64Array};
        use arrow::datatypes::{DataType, Field, Schema};
        use std::sync::Arc;
        let dir = tempfile::tempdir().unwrap();
        let good = dir.path().join("e.parquet");
        let t = table("1", 30, 60, 2);
        t.write_parquet(&good).unwrap();
        let (meta, _) = crate::gc_model::read_parquet_with_metadata(&good).unwrap();
        let meta: Vec<(&str, String)> = meta.iter().map(|(k, v)| (k.as_str(), v.clone())).collect();
        let load = |rows: Vec<(u16, u16, Option<u64>)>| {
            let schema = Arc::new(Schema::new(vec![
                Field::new("length", DataType::UInt16, false),
                Field::new("gc", DataType::UInt16, false),
                Field::new("expected", DataType::UInt64, true),
            ]));
            let arrays: Vec<ArrayRef> = vec![
                Arc::new(UInt16Array::from_iter_values(rows.iter().map(|r| r.0))),
                Arc::new(UInt16Array::from_iter_values(rows.iter().map(|r| r.1))),
                Arc::new(rows.iter().map(|r| r.2).collect::<UInt64Array>()),
            ];
            let path = dir.path().join("edited.parquet");
            crate::output_utils::write_parquet_with_metadata(&path, schema, arrays, meta.clone()).unwrap();
            ExpectedTable::load_parquet(&path)
        };
        let rows: Vec<_> = t.counts().keys().zip(t.counts().cells()).map(|(k, &c)| (k.length, k.gc, Some(c))).collect();
        assert_eq!(load(rows.clone()).unwrap(), t, "the unedited rows load");
        let (mut null, mut short) = (rows.clone(), rows);
        null[5].2 = None;
        short.remove(5);
        for (rows, needles) in [(null, ["`expected`", "null"]), (short, ["1 cells", "missing"])] {
            let err = format!("{:#}", load(rows).unwrap_err());
            assert!(needles.iter().all(|n| err.contains(n)), "{err}");
            assert!(err.contains("edited.parquet") && !err.contains("/edited.parquet"), "{err}");
        }
    }
}
