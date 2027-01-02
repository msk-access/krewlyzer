---
description: Krewlyzer architecture reference — Rust/Python boundary, module table, PON patterns, parallelization
alwaysApply: true
---

# Krewlyzer Architecture Reference

## Rust/Python Boundary Rules

| Rust ✓ | Python ✓ |
|--------|----------|
| File I/O (BAM, BED, BED.gz, TSV, Parquet) | CLI / Typer commands |
| Row-level computation | Asset path resolution |
| Loops over >1000 rows | PON model building (metadata) |
| GC model fit and weights | Workflow orchestration |
| PON z-score / log-ratio | High-level coordination |
| Interval tree lookups | |
| Fragment counting/aggregation | |

## Rust Modules

| Module | Purpose |
|--------|---------|
| `lib.rs` | PyO3 module exports and thread config |
| `pipeline.rs` | Single-pass FSC/FSD/WPS/OCF |
| `engine.rs` | Core engine utilities |
| `bed.rs` | BGZF/gzip BED reader |
| `inputs.rs` | The one way to open a BAM or reference FASTA: refuses one htslib cannot read |
| `fragment.rs` | One fragment, joined from both its reads, and where a read places it: the span rule, and the 3 bases Marianas trims, which extraction, region MDS and mFSD share |
| `molecule.rs` | The raw reads behind a consensus read, from its Marianas name or its fgbio tags |
| `intervals.rs` | The one overlap rule, a sorted search, for the targets and the blacklist |
| `region_file.rs` | The one reader of a targets file and a blacklist, and what one read of it gave: path, bytes and intervals |
| `targets.rs` | `Targets`: the one on-target check every route uses, how far a fragment lies from them, and a digest of the intervals |
| `blacklist.rs` | `Blacklist`: the regions a run leaves out, and the digest of the file |
| `extract_motif.rs` | BAM parsing, fragment extraction from `fragment.rs`'s records, and the BED and fragments file it writes row for row |
| `fragments.rs` | The fragments file's columns and its Parquet writer |
| `motif_utils.rs` | Shared 4-mer encoding, MDS calculation, GC content |
| `fsc.rs` | Fragment size coverage + gene aggregation |
| `fsd.rs` | Size distribution + PON log-ratio |
| `wps.rs` | Windowed protection score + PON z-score |
| `ocf.rs` | Orientation-aware fragmentation + PON z-score |
| `mfsd.rs` | Mutant fragment size distribution |
| `region_mds.rs` | Per-region MDS at exon/gene level |
| `region_entropy.rs` | TFBS/ATAC entropy + PON z-score |
| `uxm.rs` | Fragment-level methylation |
| `gc_reference.rs` | The territory a GC model is fitted against, and the windows expected there |
| `gc_model.rs` | The GC model: the fit, its file and its hash (`memory/decisions/gc-model.md`) |
| `gc_models.rs` | A run's GC models: `GcModels::weight` is the one lookup, for every feature |
| `pon_builder.rs` | PON model construction |
| `filters.rs` | Which reads extraction uses |

## PON Z-Score Pattern

Every PON z-score reads its baseline directly from the Parquet, taking the
*path* rather than a loaded model -- the Python side never materialises a PON
just to hand it over. The exact signatures differ per module; read the one you
are calling. `wps.rs::apply_pon_zscore` is the current shape:

```rust
pub fn apply_pon_zscore(
    wps_path: PathBuf,
    pon_parquet_path: PathBuf,
    output_path: PathBuf,
    baseline_table: &str,  // "wps_baseline", "wps_baseline_panel"
    column: &str,          // "wps_nuc", "wps_tf"
) -> PyResult<usize>       // anchors scored; 0 means nothing was written
```

**Returning 0 must mean writing nothing.** The Python caller degrades to the
raw table on a zero, so a scorer that half-writes on a missing baseline
destroys the product it could not improve (invariant #2).

### Three traps when reading a PON parquet

**String width.** The builder writes `large_string`, not `string`; a bare
`downcast_ref::<StringArray>()` returns `None` on every shipped PON and yields
an empty baseline -- which is a legitimate state, so it degrades silently
rather than raising. `pon_model.rs` did this and was deleted in 0.9.0: its
`PonModel::load` had no callers, so the blindness and the deadness hid each
other, and `pub` items are exempt from dead-code warnings. Handle both widths, or use the row API
(`SerializedFileReader::get_row_iter`), which is logical-typed and sees both.
The row API reads *every* column of every row, so it is only viable for the
small blocks; `wps.rs` projects by root index instead, because the wide PON
table is ~120 columns across ~130k rows.

**Vector element type.** The Python builder writes `list<double>`; the Rust
builder's own fixtures write `list<float>`. A reader that accepts one silently
finds no anchors in the other. `wps.rs` accepts both and logs the type it
could not read rather than returning nothing.

**Numeric width -- the one that actually shipped wrong.** A PON is a *single*
long-format table, so every row belonging to another block carries a null in
your column, and the union comes out `float64` even for values that are
conceptually integers. `size_bin` is a double in every PON. The parquet row
API does **not** coerce: `row.get_int()` on a Double returns `Err`.

`fsd.rs` fell through that `Err` to `unwrap_or(0)`, so every `size_bin` became
0, `size >= *size_bins.last()` held for every query, and all 67 bins were
scored against the last one. Measured: 41/41 arms of a real sample matched the
last-bin baseline exactly. The log-ratios still varied across bins -- the
sample numerator varies -- so they were present, finite and non-degenerate.
Invariant #1 is not enough on its own here: the metric *did* vary with the
data, just against the wrong comparator.

Read numerics by trying the widths in turn, and **skip the row** when none
parse rather than defaulting:

```rust
let numeric = |name: &str| -> Option<f64> {
    let i = column(name)?;
    row.get_double(i)
        .or_else(|_| row.get_float(i).map(|v| v as f64))
        .or_else(|_| row.get_int(i).map(|v| v as f64))
        .or_else(|_| row.get_long(i).map(|v| v as f64))
        .ok()
};
```

And look columns up **by name, skipping when absent**. `position(...)
.unwrap_or(0)` reads column zero, which in a PON parquet is `table`. That copy
existed three times -- `region_entropy.rs`, `fsd.rs`, `ocf.rs` -- and was
fixed once, twice, then finally everywhere. A rule applied N times is wrong
N times until something fails when it is.

### Which language

Scoring belongs in Rust, but the *design* of a statistic may not start there.
The WPS scoring shipped in Python through 0.8.x on purpose: three of its
decisions -- the `log1p` amplitude, the Fisher transform, and the absent phase
baseline -- were settled by measurement on a real cohort and changed several
times. It moved to `wps.rs` in 0.9.0 once settled, measured at 9.5 s against
~17 min for the Python, on the same 76,595-anchor output. The Python survives
as a frozen equivalence oracle in
`tests/unit/test_rust_python_equivalence.py`; the port is bug-for-bug, so a
divergence there is a finding rather than a sync.

## Chromosome Normalization

Always strip `chr` prefix before `chrom_map.get_id()`:

```rust
let chrom_norm = chrom_str.trim_start_matches("chr");
let chrom_id = chrom_map.get_id(chrom_norm);
```

## Opening a BAM or FASTA

Through `inputs::open_bam` and `inputs::open_reference`, never rust-htslib's
`from_path`, and never its `faidx` at all (a test in `inputs.rs` fails on either).
rust-htslib wraps a NULL from htslib in three places: `faidx::Reader::from_path`
for a FASTA htslib cannot index (a zero-byte reference segfaulted extract, motif
and run-all), its `fetch_seq` for a name the index lacks or a read that fails (a
FASTA cut short beside its index crashed at the first fetch past the cut), and
`bam::IndexedReader` for a header it cannot read. `open_reference` returns
`inputs::Reference`, whose fetch returns that NULL as `Err`, and refuses a FASTA
whose last indexed base cannot be read. htslib only warns about a BAM with no
end-of-file marker; extract, motif, run-all, mfsd and region-mds read one to its
cut and exited 0. extract, motif, run-all, mfsd, uxm, region-mds and
`extract_sample` (and so build-pon, per donor) call `_core.check_bam` before
they write their outputs. A read that cannot be decoded in a BAM that passed is
an error through `inputs::undecodable_read`, never a skipped read.

## Gzip Support

Open every text file the Rust core reads from a user or an asset (BED, fragment file,
variant file) through `bed::get_reader()`,
never a decoder of your own: four readers once had one each, and none checked the
marker below. (The feature tables a run has just written, read back for PON scoring,
are opened directly. The targets and the blacklist are read once, whole, by
`region_file.rs`, which decodes the bytes with `bed::reader_over()`, the same rules.) Pass its errors on unwrapped, or format them with `{:#}`: a
context such as "Failed to open X: <path>" shown with `{}` hides the reason under it
and prints the sample's folders, which `get_reader` keeps out by naming the file
alone. It
reads compression from the content, not the name (Nextflow stages an input under
the name a samplesheet gives it): noodles for BGZF, flate2's `MultiGzDecoder` for
other gzip. It refuses a `.gz` that is not gzip (empty, or an unfetched Git LFS
pointer, which would read as a file of no lines), and a BGZF file without its
end-of-file marker: one cut between two blocks decompresses
without an error (`bgzip -t` only warns), so the marker is the only sign that the
rest is missing. Damage further in (a block that cannot be decoded, a gzip stream
cut short, a line that is not UTF-8) is an error from the reader, and every caller
passes it on, never takes it for the end of the file: `FragmentAnalyzer::process_file`
did, so the fragment commands counted part of a sample and exited 0. A new reader is
tested against `bed::test_beds::damaged`.

---

## Parallel Processing Architecture

### Tier-1: Sample-Level Parallelization (`build-pon -P`)

For PON building, samples are processed in parallel using Python `ProcessPoolExecutor`:

```python
# build.py
with ProcessPoolExecutor(max_workers=parallel_samples) as executor:
    futures = {executor.submit(process_sample, ...): sample for sample in samples}
```

### Tier-2: Region-Level Parallelization (Rust)

Within each sample, regions are processed in parallel using Rayon:

| Module | Pattern |
|--------|---------|
| `wps.rs` | `.par_iter()` over anchor regions |
| `region_entropy.rs` | `.par_iter()` over TFBS/ATAC labels |
| `fsc.rs` | `.par_iter()` for gene aggregation |
| `region_mds.rs` | `.par_iter()` over gene regions |

```rust
// Example: WPS region parallelization
regions.par_iter().for_each(|region| {
    // Process each region independently
});
```

### Fragment-Level Parallelization (`engine.rs`)

FSC, FSR, FSD, WPS and its Alu background, OCF, gene and exon FSC, and TFBS/ATAC entropy are
counted by `FragmentAnalyzer::process_file`, which reads the fragment BED in chunks. Each chunk is cut
into pieces of a fixed size (`PIECE_LEN`); each piece is counted into its own clone of the
consumer on one thread, and the pieces are merged in order. A GC-weighted count is a
floating-point sum, so its value depends on how it was grouped: grouped by the input alone, a
table is the same bits on any number of threads.

Never count fragments with rayon's `fold`/`reduce`, or derive the chunk or the piece size from
the thread count:
rayon splits work as its threads steal it, so each sum was grouped differently in every run,
and two extractions of one BAM wrote different tables. The guard is
`engine::tests::the_result_is_the_same_bits_on_any_number_of_threads`.

### Thread Configuration

```python
_core.configure_threads(num_threads)  # Sets Rayon thread pool size
```

---

## PON Baseline Requirements

| Baseline | MIN_SAMPLES | Notes |
|----------|:-----------:|-------|
| **fsc_gene_baseline** | 3 | Per-gene normalized depth |
| **fsc_region_baseline** | 3 | Per-exon normalized depth |
| **region_mds_baseline** | 3 | Per-gene MDS |
| Other baselines | 1+ | No minimum |

---

## FSC Gene Aggregation (`fsc.rs`)

| Function | Purpose |
|----------|---------|
| `aggregate_by_gene()` | Counts fragments per gene/region with GC correction |
| Output | `FSC.gene.tsv`, `FSC.regions.tsv` |
| Uses | The on-target GC model for a panel, the genome-wide one otherwise |

---

## Gene BED assets (`scripts/build_gene_bed.py`)

Build-time, not runtime. The GTF is parsed once when the asset is regenerated;
nothing in `src/` or `rust/` reads a GTF, and no GENCODE dependency exists at
run time.

**Canonical transcript policy**, decided here and nowhere else:

1. MANE Select
2. Ensembl canonical
3. Longest CDS

The build **fails** if the GTF carries no MANE tags. Ensembl's GRCh37 line is
frozen at release 87 (2016) and predates MANE, so it would silently fall
through to longest-CDS for every gene. GRCh37 assets must come from GENCODE's
`lift37`.

**Anything derived from strand or exon order belongs in the asset, not the
runtime.** `is_e1` is precomputed for exactly this reason: deriving "first
exon" from coordinates at run time gets every minus-strand gene wrong, and did
— in two separate implementations that disagreed with each other. The runtime
should read the column, not re-derive the answer.

Panel gene symbols are matched through an explicit alias table
(`LEGACY_GENE_ALIASES`); three MSK-ACCESS symbols were renamed by HGNC and
match nothing in a current GTF. An unmatched gene is an error, not a warning,
because the failure mode is silent loss of annotation.
