# Output Files Reference

Complete reference for every file Krewlyzer produces — what it contains, what each column means, when to use it, and how to apply it in ML models.

---

## Quick Reference

| File | Feature | Resolution | ML Signal |
|------|---------|-----------|-----------|
| [`{s}.FSD.tsv`](#fsd-fragment-size-distribution) | FSD | Per chr arm | Arm-level fragmentation shift |
| [`{s}.FSR.tsv`](#fsr-fragment-size-ratio) | FSR | 5 Mb / 100kb | PON-normalized short/long ratio |
| [`{s}.FSC.tsv`](#fsc-fragment-size-coverage) | FSC | 5 Mb window | Multi-channel size coverage |
| [`{s}.FSC.gene.tsv`](#fsc-gene-level) | FSC | Per gene | Gene fragmentation composition |
| [`{s}.FSC.regions.tsv`](#fsc-region-level) | FSC | Per exon/target | Exon fragmentation composition |
| [`{s}.FSC.regions.e1only.tsv`](#fsc-e1-only) | FSC-E1 | Per gene (E1) | Promoter-proximal signal |
| [`{s}.fsc_counts.tsv`](#fsc-counts) | FSC-raw | Per 100 kb bin | Fragment counts behind FSC and FSR |
| [`{s}.WPS.parquet`](#wps-windowed-protection-score) | WPS | Per anchor | Nucleosome positioning |
| [`{s}.WPS.panel.parquet`](#wps-panel) | WPS | Per anchor near a target | On-target nucleosome |
| [`{s}.WPS_background.parquet`](#wps-background) | WPS-bg | Alu stacks | Global chromatin state |
| [`{s}.EndMotif.tsv`](#endmotif) | Motif | Global (1 row) | 256 4-mer end frequencies |
| [`{s}.EndMotif1mer.tsv`](#endmotif-1-mer) | Motif | Global (4 rows) | Base composition at ends |
| [`{s}.BreakPointMotif.tsv`](#breakpointmotif) | Motif | Global (1 row) | 256 4-mer break frequencies |
| [`{s}.MDS.tsv`](#mds-motif-diversity-score) | MDS | Global (1 row) | Motif diversity scalar |
| [`{s}.MDS.exon.tsv`](#mds-exon-level) | Region-MDS | Per exon | Per-exon motif diversity |
| [`{s}.MDS.gene.tsv`](#mds-gene-level) | Region-MDS | Per gene | Per-gene MDS + E1 |
| [`{s}.OCF.tsv`](#ocf-orientation-aware-cfdna-fragmentation) | OCF | Per tissue | Tissue-of-origin score |
| [`{s}.OCF.sync.tsv`](#ocf-sync) | OCF | Positional | Strand-phased profiles |
| [`{s}.TFBS.tsv`](#tfbs-transcription-factor-binding-site-entropy) | TFBS | Per TF | TF footprint entropy |
| [`{s}.TFBS.sync.tsv`](#tfbs-sync) | TFBS | Per TF × size | Size-resolved TF profiles |
| [`{s}.ATAC.tsv`](#atac-chromatin-accessibility-entropy) | ATAC | Per tissue | ATAC region entropy |
| [`{s}.ATAC.sync.tsv`](#atac-sync) | ATAC | Per tissue × size | Size-resolved ATAC profiles |
| [`{s}.mFSD.tsv`](#mfsd-mutant-fragment-size-distribution) | mFSD | Per variant | Variant fragment size metrics |
| [`{s}.mFSD.distributions.tsv`](#mfsd-distributions) | mFSD | Per variant × size | Raw size histograms |
| [`{s}.UXM.tsv`](#uxm-methylation) | UXM | Per region | U/X/M methylation fractions |
| [`{s}.fragments.parquet`](#fragments) | Extraction | Per fragment | None by itself: the raw material of single-fragment models |
| [`{s}.gc_model.parquet`](#gc-models) | GC | Per length and GC count | GC bias weights by exact length |
| [`{s}.correction_factors.tsv`](#gc-correction-factors) | GC | Per (len, GC) bin | GC bias weights |
| [`{s}.metadata.tsv`](#metadata-tsv) | Meta | Global | Run parameters + QC |
| [`{s}.features.json`](#features-json) | All | All | Unified ML feature export |

> `{s}` = sample name.

---

## Output Format Options

All tabular outputs support three formats controlled by `--output-format`:

| Flag | Files produced | How to read |
|------|---------------|-------------|
| `--output-format tsv` **(default)** | `{s}.FSD.tsv`, `{s}.FSC.tsv`, etc. | `pd.read_csv(path, sep="\t")` |
| `--output-format parquet` | `{s}.FSD.parquet`, `{s}.FSC.parquet`, etc. | `pd.read_parquet(path)` |
| `--output-format both` | Both `.tsv` **and** `.parquet` for every tabular file | Either reader |

The file **content** (columns, rows, values) is identical across formats — only the encoding changes.

!!! note "Name columns are text"
    Columns that name something — `chrom`, `gene`, `name`, `label`, `tissue`, `Sample`, and the
    rest of `LABEL_COLUMNS` in `krewlyzer/core/output_utils.py` — are strings in Parquet whatever
    their values look like: chromosome `1`, gene `01017`. A plain `pd.read_csv` types them by
    their contents, so `01017` comes back as `1017`, and a long table can come back with a mix of
    numbers and text in one column. Pass `dtype={"chrom": str, "gene": str}`, or read with
    `krewlyzer.core.output_utils.read_table`, which does this for every name column. A Parquet an
    earlier version wrote with names as numbers is refused, with a message to re-run run-all for
    that sample: its leading zeros are already gone.

### TSV Compression (`--compress`)

When `--compress` is set alongside `tsv` or `both` output format, every TSV file is
gzip-compressed and given a `.tsv.gz` extension:

```
{s}.FSD.tsv.gz    →  pd.read_csv(path, sep="\t", compression="gzip")
{s}.FSC.tsv.gz    →  pd.read_csv(path, sep="\t", compression="gzip")
```

### WPS — Always Parquet

`*.WPS.parquet`, `*.WPS_background.parquet`, and `*.WPS.panel.parquet` are **always Parquet**
regardless of `--output-format`. WPS stores thousands of 200-point per-anchor profiles — TSV
at that scale would be hundreds of MB and functionally unusable. Use `pd.read_parquet()` for
all WPS files.

So is [`*.fragments.parquet`](#fragments), which has a row a fragment.

### Unified JSON (`--generate-json`)

The `--generate-json` flag produces `{s}.features.json` **in addition to** the standard
TSV/Parquet outputs. It aggregates every feature above into a single file for ML pipelines.
JSON generation is independent of `--output-format` — you can use both together.

```bash
# Example: Parquet outputs + unified JSON
krewlyzer run-all sample.bam -r hg19.fa -o out/ \
    --output-format parquet \
    --generate-json
# Produces: *.FSD.parquet, *.FSC.parquet ... AND sample.features.json
```

See [JSON Export Reference](../features/output/json-output.md) for the complete JSON schema.

---

## On-Target vs Off-Target Files

Most fragmentomics features generate **two parallel outputs** in panel mode: a standard file (off-target reads) and an `.ontarget.tsv` variant (on-target reads). Understanding the difference is critical for choosing the right input to any ML model.

### What "On-Target" and "Off-Target" Mean

In panel sequencing (e.g. MSK-ACCESS), reads fall into two categories:

| Category | Reads | Depth | GC bias |
|----------|-------|-------|---------|
| **Off-target** | Do NOT overlap capture bait regions | Low (~1–5×) but genome-wide | Unbiased — not affected by probe GC |
| **On-target** | Overlap the capture bait regions | High (~500–2000×) but only at panel genes | Biased — capture efficiency varies by probe GC content |

### Why the Split Matters

```
          All cfDNA fragments in BAM
                    │
         ┌──────────┴──────────┐
    Off-target             On-target
  (genome-wide)         (panel genes only)
         │                    │
   FSC.tsv, FSR.tsv      FSC.ontarget.tsv
   MDS.tsv, OCF.tsv      FSR.ontarget.tsv
   FSD.tsv, ...          FSD.ontarget.tsv
```

**The off-target pool** is sampled uniformly across the genome, unaffected by probe GC, making it the **gold standard for fragmentation features** (FSR, FSC, FSD, MDS, OCF). The GC correction model is also trained exclusively on off-target fragments.

**The on-target pool** has high depth at panel loci but is confounded by capture efficiency — probes with higher GC content capture more efficiently, making fragment size distributions at those loci appear artificially different. On-target reads are primarily useful for gene-level copy number and region-specific analysis, not genome-wide fragmentation.

### Which to Use

| Task | Use | Reason |
|------|-----|--------|
| Pan-cancer ML features (FSR, FSC, FSD, MDS, OCF) | **Off-target** (`.tsv`) | Unbiased, genome-wide, GC-corrected with unbiased model |
| Gene-level copy number (FSC.gene.tsv) | **On-target** internally | Gene FSC counts the on-target fragments only, corrected with the on-target model |
| Gene fragmentation composition (FSC.regions, E1) | On-target reads, but captured in gene/region TSVs | Not the raw `.ontarget.tsv` — use FSC.gene / FSC.regions |
| Motif features for tissue-of-origin (MDS, EDM, BPM) | **Off-target** (`.tsv`) | On-target motifs are biased by probe sequence |
| MDS on-target (when off-target too sparse) | `.ontarget.tsv` | Lower depth but gene-anchored signal |
| Gene and exon motif diversity (MDS.gene, MDS.exon) | **On-target** internally | Region MDS counts the on-target fragments only |
| OCF tissue-of-origin | **`OCF.tsv`** | A panel's off-target fragments (every fragment for WGS), never mixed with the capture-biased on-target ones in `OCF.ontarget.tsv` |
| Building a PON | **Off-target** only | Must match what the sample uses |

!!! warning "Do not mix off-target and on-target in the same model"
    Features from `FSR.tsv` (off-target) and `FSR.ontarget.tsv` (on-target) are not on the same scale. The on-target pool has different GC bias, different fragment size distributions, and different effective depth. Always use the same variant consistently across all samples in a cohort.

### Complete On-Target / Off-Target File Inventory

| Base file | On-target variant | Off-target variant |
|-----------|------------------|-------------------|
| `{s}.FSD.tsv` | `{s}.FSD.ontarget.tsv` | — (base is off-target) |
| `{s}.FSR.tsv` | `{s}.FSR.ontarget.tsv` | — |
| `{s}.FSC.tsv` | `{s}.FSC.ontarget.tsv` | — |
| `{s}.EndMotif.tsv` | `{s}.EndMotif.ontarget.tsv` | — |
| `{s}.BreakPointMotif.tsv` | `{s}.BreakPointMotif.ontarget.tsv` | — |
| `{s}.MDS.tsv` | `{s}.MDS.ontarget.tsv` | — |
| `{s}.OCF.tsv` | `{s}.OCF.ontarget.tsv` | — |
| `{s}.OCF.sync.tsv` | `{s}.OCF.ontarget.sync.tsv` | — |
| `{s}.TFBS.tsv` | `{s}.TFBS.ontarget.tsv` | — |
| `{s}.TFBS.sync.tsv` | `{s}.TFBS.ontarget.sync.tsv` | — |
| `{s}.ATAC.tsv` | `{s}.ATAC.ontarget.tsv` | — |
| `{s}.ATAC.sync.tsv` | `{s}.ATAC.ontarget.sync.tsv` | — |
| `{s}.gc_model.parquet` | `{s}.gc_model.ontarget.parquet` | — |
| `{s}.correction_factors.tsv` | `{s}.correction_factors.ontarget.tsv` | — |

The tables of the panel's own regions have no variant: `FSC.gene`, `FSC.regions`,
`FSC.regions.e1only`, `MDS.gene`, `MDS.exon` and `WPS.panel` read the on-target fragments only.
`WPS` and `WPS_background` read the off-target ones.

**When a variant is absent.** A panel run writes the on-target variant of `fsc_counts`, FSC,
FSR, FSD, `EndMotif`, `BreakPointMotif` and `MDS` only when it counted some on-target fragment:
each counts only its own fragments (FSC and FSR in their bins, FSD within an arm and in
`[65, 400)` bp), so fragments can reach a target and still count for none. OCF
counts a fragment only at an OCF region it starts or ends in, so it writes `OCF.ontarget` only
when some on-target fragment did: fragments can reach the targets and still leave it
empty. When none did, the run writes none,
logs a WARNING saying why (`FSD.ontarget not written for S: no on-target fragment of this run
was counted`; `OCF.ontarget, OCF.ontarget.sync not written for S: its OCF regions file is
missing, or no on-target fragment of this run started or ended in an OCF region`) and naming each file it
removed, removes the copy an
earlier run left in the folder, in every format, and records the stage as `unavailable`
([Optional stages](#metadata-tsv)). Before, that copy stayed and was read as this run's. A table
that cannot be removed stops the run with exit status 1, naming it. This is what run-all and the
feature tools do; `build-pon --keep-sample-outputs` writes each donor into a new folder, so it
has no earlier copy to remove. It holds in the folder a run writes: under Nextflow, run-all
publishes into `--outdir` by copying and removes nothing there, so a rerun into a used `--outdir`
can leave an earlier run's copy beside the new record, where `validate-output` reports it
([Nextflow](../nextflow/index.md)).

### GC Correction and On-Target

Extraction fits one GC model per pool:

```
Off-target reads → correction_factors.tsv
On-target reads  → correction_factors.ontarget.tsv
```

The on-target model accounts for probe-specific capture bias. Each fragment is corrected with its
own pool's model in every table of the unified pipeline (FSC, FSR, FSD, OCF, WPS); `FSC.gene.tsv`,
`FSC.regions.tsv` and the panel TFBS and ATAC sites use the on-target model. You do not need to
apply either manually.

---

## Core Fragmentomics

### FSD (Fragment Size Distribution)

**File:** `{sample}.FSD.tsv` / `{sample}.FSD.ontarget.tsv`

FSD measures how many fragments of each size (65–400 bp, 5 bp bins) come from each chromosomal arm. Each row is one arm.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | Arm coordinate range, e.g. `chr1:10001-121535433`, `chr17:25263006-81195210` |
| `65-69`, `70-74`, … `395-399` | float | GC-corrected fragment count in that 5 bp size bin (67 bins) |
| `total` | float | Total GC-corrected fragment count for this arm |

!!! note "`total` is not the whole fragment set"
    The length *filter* admits 65–1000 bp, but FSD bins only `[65, 400)`. Fragments
    of 400 bp and above are counted in neither the bins nor `total`, so a
    long-fragment fraction computed against `total` has a denominator that excludes
    them. For the 401–1000 bp mass, use FSC's `ultra_long`.

**With `--pon-model`, one log-ratio per bin plus a stability score.**

| Column | Type | Description |
|--------|------|-------------|
| `{bin}_logR` | float | log₂ of the sample count over the healthy expectation **for that bin** — e.g. `65-69_logR`. NaN where the arm is absent from the PON or the baseline measured nothing. |
| `pon_stability` | float | How tightly the healthy cohort agreed across the arm's bins: `1 / (1 + mean(CV²))` with CV = σ/expected, so it runs in **(0, 1]**. 1.0 is exact agreement; lower means the baseline itself is uncertain there, so read that arm's log-ratios with less confidence. NaN when no σ was measurable at all. Identical for every sample scored against the same PON — it is a property of the model, not the sample. |

!!! warning "Fixed in 0.9.0 — re-run any sample normalised by an earlier build"
    Before 0.9.0 every `_logR` column was computed against the **last** size bin's
    expectation rather than its own, because `size_bin` is stored as a double and the
    reader called `get_int`, which errors on a Double. Measured on a shipped PON:
    41/41 arms matched the last-bin baseline exactly. The correction is large — a
    median log₂ shift of −1.05 and a maximum |Δ| of 5.10. `pon_stability` was
    separately computed from one bin's σ for the whole arm, wrong by a median of
    4709%, **and its scale changed in 0.9.0**: it was an unnormalised inverse
    variance that underflowed to `0.000000` on every arm once each bin got its
    own σ, and is now the bounded agreement score described above. Old and new
    values are not comparable. The PONs are unaffected; only samples need
    re-running.

#### Purpose & Use Cases

- **ARM-LEVEL fragmentation fingerprint**: Each arm's histogram reflects the chromatin state of that chromosomal region
- **Aneuploidy / CNV detection**: Arms with deletions or amplifications show altered absolute counts in `total`
- **Tumor-specific size shift**: Cancer plasma shows a systematic shift toward shorter fragments genome-wide

#### ML Use Case

```python
import pandas as pd
import numpy as np

df = pd.read_csv("sample.FSD.tsv", sep="\t", index_col="region")
size_cols = [c for c in df.columns if c != "total"]

# Feature vector: proportion of each size class per arm
props = df[size_cols].div(df["total"] + 1e-9, axis=0)

# Reduce to 3-class: short (65-149), mono (150-259), long (260-400)
props["short_frac"] = props[[c for c in size_cols if int(c.split("-")[0]) < 150]].sum(axis=1)
props["mono_frac"]  = props[[c for c in size_cols if 150 <= int(c.split("-")[0]) < 260]].sum(axis=1)
props["long_frac"]  = props[[c for c in size_cols if int(c.split("-")[0]) >= 260]].sum(axis=1)
```

**Best for**: Arm-level `short_frac` as 46-feature input (2 arms × 23 chromosomes) per sample for pan-cancer models.

!!! note "On-target variant"
    `FSD.ontarget.tsv` uses only reads overlapping target capture regions. Useful for panel-specific copy number analysis, but capture-biased — prefer off-target for fragmentation ML features.

---

### FSR (Fragment Size Ratio)

**File:** `{sample}.FSR.tsv` / `{sample}.FSR.ontarget.tsv`

FSR computes the **PON-normalized short-to-long ratio** per window (5 Mb in WGS mode, 100kb in panel mode). This is the primary genome-wide tumor fraction biomarker.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | Window region, e.g. `chr1:0-5000000` (WGS) or `chr1:0-100000` (panel) |
| `short_count` | int | Count of short frags: ultra_short + core_short (65–149 bp) |
| `long_count` | int | Count of long frags: di_nucl + long (221–400+ bp) |
| `total_count` | int | Total fragment count in window |
| `short_norm` | float | `short_count / PON_short_mean` — PON-normalized short |
| `long_norm` | float | `long_count / PON_long_mean` — PON-normalized long |
| `short_long_ratio` | float | `short_norm / long_norm` — primary biomarker |
| `short_long_log2` | float | `log2(short_long_ratio)` — ML-ready signed metric |
| `short_frac` | float | `short_count / total_count` — raw proportion |
| `long_frac` | float | `long_count / total_count` — raw proportion |

#### Purpose & Use Cases

- **Tumor fraction estimation**: `short_long_ratio` increases proportionally with ctDNA fraction
- **Genome-wide cancer screen**: Profile of 500+ windows per sample captures focal and arm-level alterations
- **PON comparison**: PON normalization (`short_norm`, `long_norm`) removes batch effects before ratio — critical for cross-batch comparison

!!! important "Why not just use `short_frac` from FSC?"
    `short_frac` is a raw proportion — it conflates true biology with library prep and GC bias. `short_long_ratio` divides PON-normalized values, canceling technical noise. Use FSR for any cross-sample comparison.

#### ML Use Case

```python
df = pd.read_csv("sample.FSR.tsv", sep="\t")

# Primary feature vector: ~500 windows × 1 scalar
feature_vec = df["short_long_log2"].values  # signed, mean ~0 in healthy

# Genome-wide statistics as compact features
features = {
    "fsr_mean":   df["short_long_log2"].mean(),
    "fsr_std":    df["short_long_log2"].std(),
    "fsr_q90":    df["short_long_log2"].quantile(0.9),
    "fsr_n_elevated": (df["short_long_log2"] > 0.3).sum(),
}
```

**Typical range**: healthy ~0.0 ± 0.15; high ctDNA > +0.4 (more short frags than PON)

---

### FSC (Fragment Size Coverage)

**File:** `{sample}.FSC.tsv` / `{sample}.FSC.ontarget.tsv`

> **Changed in 0.9.0.** `FSC.ontarget` normalises against the PON's
> `gc_bias_ontarget` curves; it previously used the genome-wide ones, so its
> `*_log2` and `*_reliability` values shift. Capture enrichment gives
> on-target fragments a different GC profile, which is why panel mode fits a
> separate block — one that was stored by every panel PON and read by nothing.
> A PON without that block falls back to the genome-wide curves.
>
> Also in 0.9.0: `*_log2` and `*_reliability` are **NaN** when the PON has no
> GC-bias block, where they were previously `0.0` and `1.0`. Zero is not a
> neutral log-ratio — it asserts the sample sits exactly at the healthy
> baseline.

FSC counts fragments in 6 non-overlapping size channels across 5 Mb windows — the foundational multi-channel coverage feature.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start` | int | Window start (0-based) |
| `end` | int | Window end |
| `ultra_short` | float | GC-corrected count, 65–100 bp |
| `core_short` | float | GC-corrected count, 101–149 bp |
| `mono_nucl` | float | GC-corrected count, 150–220 bp |
| `di_nucl` | float | GC-corrected count, 221–260 bp |
| `long` | float | GC-corrected count, 261–400 bp |
| `ultra_long` | float | GC-corrected count, 401–1000 bp |
| `total` | float | GC-corrected total, 65–1000 bp |
| `mean_gc` | float | Mean GC fraction of the window's fragments, without those of unknown GC; empty when none is known |
| `*_log2` | float | log₂(channel / PON_mean), with `--pon-model` |
| `*_reliability` | float | 1/(PON_variance + k) — weight for PON columns |

#### Purpose & Use Cases

- **Multi-channel fragmentation profile**: Each channel represents fragments sharing a biological origin (nucleosomal, sub-nucleosomal, apoptotic)
- **CNV proxy**: `total` counts per arm reflect coverage depth — useful for detecting large-scale copy number events
- **PON log2 ratios**: `core_short_log2`, `mono_nucl_log2` etc. are analogous to CNV log-ratio tracks

#### ML Use Case

```python
df = pd.read_csv("sample.FSC.tsv", sep="\t")

# 6-channel feature matrix: windows × channels
channels = ["ultra_short", "core_short", "mono_nucl", "di_nucl", "long", "ultra_long"]
X = df[channels].values  # shape: (n_windows, 6)

# Normalize to proportions (remove depth variation)
X_prop = X / (df["total"].values[:, None] + 1e-9)

# With PON: use log2 ratios directly (already depth-normalized)
log2_cols = [c + "_log2" for c in channels if c + "_log2" in df.columns]
X_pon = df[log2_cols].values  # shape: (n_windows, 6) — centered near 0 in healthy
```

**Best for**: Input to CNV callers, genome-wide fragmentation classifiers, and tumor fraction regression.

---

### FSC Gene-Level

**File:** `{sample}.FSC.gene.tsv`  
**Requires:** `--assay xs2` (or other assay code) / `run-all`

Aggregates FSC across all exons for each panel gene. Rows = genes.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `gene` | str | HGNC symbol (e.g. `ATM`, `TP53`) |
| `n_regions` | int | Number of exons/targets captured |
| `total_bp` | int | Total base pairs covered |
| `ultra_short` … `ultra_long` | float | GC-corrected count per size class, same six bands as [FSC genome bins](#fsc-fragment-size-coverage) |
| `total` | float | Total GC-corrected count |
| `ultra_short_ratio` … `ultra_long_ratio` | float | `channel / total` — size composition, sums to 1 |
| `normalized_depth` | float | RPKM-like: `(total × 10⁹) / (total_bp × total_frags)` |

!!! warning "Band boundaries changed in 0.9.0"
    Earlier releases used different size bands here than in the genome-bin
    table, and emitted five channels instead of six. Values are not comparable
    across the 0.9.0 boundary. See [FSC feature docs](../features/core/fsc.md)
    for the old bands.

#### Purpose & Use Cases

- **Gene-level copy number**: `normalized_depth` enables comparing coverage across genes in the same sample
- **Gene fragmentation composition**: `*_ratio` columns show whether a gene's reads are enriched for short (tumor) or long (normal) fragments
- **Panel-level feature matrix**: 146 genes × 6 channels = 876 features per sample

#### ML Use Case

```python
df = pd.read_csv("sample.FSC.gene.tsv", sep="\t").set_index("gene")

# Gene-level short enrichment
df["tumor_signal"] = df["ultra_short_ratio"] + df["core_short_ratio"]

# Full channel composition feature matrix: 146 genes × 6 ratios
ratio_cols = ["ultra_short_ratio", "core_short_ratio", "mono_nucl_ratio",
              "di_nucl_ratio", "long_ratio", "ultra_long_ratio"]
X = df[ratio_cols].values  # shape: (146, 6) per sample

# Normalized depth for CNV
cnv_proxy = df["normalized_depth"]  # pivot across samples → CNV log-ratio
```

**Best for**: Gene-specific models, tissue-of-origin (which genes show altered fragmentation), copy number inference.

---

### FSC Region-Level

**File:** `{sample}.FSC.regions.tsv`  
**Requires:** `--assay` or `run-all`

Per-exon/target fragment size coverage. Most granular FSC output.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start` / `end` | int | Exon/target coordinates |
| `gene` | str | Gene symbol |
| `region_name` | str | Unique exon/target identifier |
| `region_bp` | int | Region size in bp |
| `ultra_short` … `ultra_long` | float | GC-corrected counts, same six bands as the genome-bin table |
| `total` | float | Total count |
| `ultra_short_ratio` … `ultra_long_ratio` | float | `channel / total`, sums to 1 |
| `normalized_depth` | float | RPKM-like depth |

The same 0.9.0 band correction applies here.

#### Purpose & Use Cases

- **Exon-level resolution**: Useful when only specific exons (e.g., hotspot exons in `TP53`) show altered fragmentation
- **Fine-grained CNV**: Detect focal amplifications or deletions at single-exon scale
- **Input for PON building**: Use to compute exon-level expected depth profiles

#### ML Use Case

```python
df = pd.read_csv("sample.FSC.regions.tsv", sep="\t")

# Pivot: regions × channels, one row per region
pivot = df.pivot_table(index="region_name", values=["core_short_ratio", "mono_nucl_ratio"])

# Filter to well-covered regions
well_covered = df[df["total"] > 50]["region_name"]
df_filtered = df[df["region_name"].isin(well_covered)]
```

---

### FSC E1-Only

**File:** `{sample}.FSC.regions.e1only.tsv`  
**Requires:** `--assay` or `run-all` (disable with `--disable-e1-aggregation`)

First exon (E1) per gene only. Same columns as `FSC.regions.tsv`.

#### Purpose & Use Cases

- **Promoter-proximal fragmentation**: E1 = first exon = nucleosome-depleted region (NDR) near TSS. NDRs have the most cancer-specific fragmentation patterns (Helzer et al. 2025)
- **Highest cancer signal**: E1 consistently outperforms whole-gene FSC in early cancer detection tasks
- **Compact feature set**: 146 genes × 1 exon = compact, interpretable vector

#### ML Use Case

```python
df = pd.read_csv("sample.FSC.regions.e1only.tsv", sep="\t").set_index("gene")

# Primary cancer signal: promoter short enrichment
df["promoter_short"] = df["ultra_short_ratio"] + df["core_short_ratio"]

# 146-gene feature vector — best single FSC feature for early detection
X = df["promoter_short"].values
```

!!! tip "Use E1 over gene-level for early detection models"
    `e1only` routinely achieves lower AUC for early-stage cancer vs `FSC.gene.tsv` because E1 captures NDR-specific fragmentation that is washed out by whole-gene averaging.

---

### FSC Counts

**File:** `{sample}.fsc_counts.tsv` / `{sample}.fsc_counts.ontarget.tsv` (panel mode)

The fragment counts FSC and FSR are computed from: the six size channels, `total` and `mean_gc` for each 100 kb bin. With GC correction on, each fragment adds its GC correction factor rather than 1, so the counts are GC-weighted and not whole numbers. Each count is written as the shortest decimal that reads back to the same float, so a bin's channels add up to its `total` to float precision.

#### Purpose & Use Cases

- **Evidence behind a ratio**: `total` says how many (weighted) fragments each bin contributes to FSC and FSR
- **Not for ML features**: these are the per-bin inputs; the features are FSC (`FSC.tsv`) and FSR (`FSR.tsv`), built from them

---

## Nucleosome Positioning

### WPS (Windowed Protection Score)

**File:** `{sample}.WPS.parquet`

!!! note "WPS is always Parquet"
    WPS outputs (`*.WPS.parquet`, `*.WPS_background.parquet`, `*.WPS.panel.parquet`) are
    **always written as Parquet**, regardless of the `--output-format` flag. WPS vectors are
    thousands of 200-point profiles — TSV at that scale would be hundreds of MB and
    functionally unusable. Use `pd.read_parquet()` to load WPS files.

Per-anchor nucleosome protection profiles. Each row is one genomic anchor (gene TSS or CTCF site). WPS captures how protected (nucleosome-covered) a region is to fragments of two sizes.

#### Columns (Parquet)

!!! warning "The profile columns are 200-element lists, not scalars"
    `wps_nuc`, `wps_tf`, `prot_frac_nuc`, `prot_frac_tf` and `wps_nuc_z` each hold
    **one value per position** across the anchor window. This table documented them
    as `float` until 0.9.0, alongside four columns that were never written
    (`wps_nuc_smooth`, `wps_tf_smooth`, `wps_nuc_mean`, `wps_tf_mean`) — so the
    example below indexed columns that do not exist and raised `KeyError`.

| Column | Type | Description |
|--------|------|-------------|
| `region_id` | str | Anchor identifier (e.g. `ENSG00000142611_TSS`) |
| `chrom` | str | Chromosome |
| `center` | int32 | Anchor midpoint |
| `strand` | str | `+` / `-` |
| `region_type` | str | `TSS`, `CTCF`, etc. |
| `wps_nuc` | list[float] | Nucleosomal WPS per position (120–180 bp fragments) |
| `wps_tf` | list[float] | TF-footprint WPS per position (35–80 bp fragments) |
| `prot_frac_nuc` | list[float] | Per-bin protected fraction, nucleosomal: spanning / (spanning + endpoints), in [0, 1]; NaN where no fragment reaches the bin (0/0) |
| `prot_frac_tf` | list[float] | Per-bin protected fraction, TF; same definition and range. Mostly NaN on panel data (~99.5% of bins on an XS2 sample): few 35–80 bp fragments reach the anchors |
| `local_depth` | float | Weighted mean coverage over the anchor window |

On a panel the table holds the off-target fragments, over the anchors with no target within reach
([WPS Panel](#wps-panel) holds the rest). `capture_mask`, which earlier versions wrote, is gone.

**With `--pon-model`, seven more.** Absent from a `--skip-pon` run, and absent
per anchor when that anchor is not in the PON — `null` rather than `0.0`, since
a z of zero is a claim of perfect agreement.

| Column | Type | Description |
|--------|------|-------------|
| `wps_nuc_z` | list[double] | Per-position `(x − mean) / σ` against the baseline profile. NaN at positions where σ was not measurable. |
| `wps_log_amplitude` | double | `log1p` of the profile's peak-to-trough range. Logged because the raw range correlates +0.512 with sequencing depth. |
| `wps_log_amplitude_z` | double | Its z against the PON's `wps_shape_baseline`. |
| `wps_shape_corr` | double | Pearson *r* between the sample profile and the baseline mean profile. |
| `wps_shape_corr_z` | double | Its z, computed on the Fisher (`arctanh`) scale — a bounded *r* left 302 of 400 anchors unable to reach +2. |
| `wps_phase_shift_bp` | double | Displacement against the baseline, in positions. **Deliberately not z-scored**: per anchor its intraclass correlation is 0.479, so roughly half of any lag is noise. Only displacements with at least 60 bins measured in both are searched; NaN when none has. |
| `wps_phase_at_search_limit` | bool | The search ended on its own edge (±30, or the last displacement with enough bins), so `wps_phase_shift_bp` is a boundary, not a measurement (invariant #3). Check this before believing a large shift. |

!!! danger "Do not average `wps_nuc_z` across positions"
    Adjacent WPS positions have lag-1 autocorrelation **0.986** — a fragment spans
    ~167 bp and contributes to many positions at once. A mean of z over 200
    positions has nothing like `σ/√200` precision, and a max of |z| has an expected
    value of 2.97 under pure noise. Use the derived shape columns above, each of
    which is z-scored against a baseline of itself.

    `wps_tf` is not PON-scored: scoring runs once per table, over `wps_nuc`.

#### Purpose & Use Cases

- **Nucleosome positioning**: `wps_nuc` detects nucleosome phasing at TSS/CTCF anchors
- **TF accessibility**: `wps_tf` / `prot_frac_tf` reflects accessible chromatin at TF binding sites
- **Cancer signal**: Tumor DNA shows flattened/disrupted WPS profiles at TSS of active genes
- **NRL (Nucleosome Repeat Length)**: Computed in `WPS_background.parquet` from Alu stacking

#### ML Use Case

```python
import pandas as pd

df = pd.read_parquet("sample.WPS.parquet")

# Feature vector per sample: mean WPS across all anchors.
# The profile columns are 200-element lists, so stack before reducing.
import numpy as np

nuc = np.vstack(df["wps_nuc"].to_numpy())          # (n_anchors, 200)
features = {
    "wps_nuc_global_mean": float(np.nanmean(nuc)),
    "wps_nuc_global_std":  float(np.nanstd(nuc)),
    # NaN-aware: a bin no fragment reaches has a NaN protection fraction.
    "prot_frac_nuc_mean":  float(np.nanmean(np.vstack(df["prot_frac_nuc"].to_numpy()))),
    "prot_frac_tf_mean":   float(np.nanmean(np.vstack(df["prot_frac_tf"].to_numpy()))),
}

# Per-anchor feature matrix for gene-level models.
# The profile columns are lists, so reduce them explicitly rather than
# indexing scalar columns that do not exist.
import numpy as np

X = np.column_stack([
    np.vstack(df["wps_nuc"].to_numpy()).mean(axis=1),
    np.vstack(df["wps_tf"].to_numpy()).mean(axis=1),
    df["wps_log_amplitude"].to_numpy(),      # with --pon-model
    df["wps_shape_corr"].to_numpy(),
])
# shape: (n_anchors, 4) — one row per TSS/CTCF
```

**Best for**: Deep learning input (WPS profiles as 1D signals), nucleosome periodicity score, TSS accessibility classifier.

---

### WPS Panel

**File:** `{sample}.WPS.panel.parquet`  
**Requires:** targets, from `--assay` (`xs1` or `xs2` on GRCh37) or `--target-regions`

The anchors with a target within reach of their window, over the on-target fragments: the ones
`WPS.parquet` leaves out, so an anchor is in one of the two tables, never both. Same columns as
`WPS.parquet`, and two more:

| Column | Type | Description |
|--------|------|-------------|
| `reachable_nuc` | list[int8] | 1 where an on-target fragment can reach the bin in the nucleosome stream |
| `reachable_tf` | list[int8] | The same for the TF stream, whose reach is shorter |

A bin out of reach has no WPS (NaN). Which ones are follows from the targets alone, so they are the
same in every sample of a panel and in its PON
([how reach is worked out](../features/core/wps.md#on-a-panel-one-population-per-table)).

With `--pon-model` the reachable bins are scored against the PON's `wps_baseline_panel`, and the
amplitude and shape against the panel anchors' own rows of `wps_shape_baseline`.

A run without targets asks for no panel WPS, whatever the assay: there is no table, and run-all
records `panel_wps_status=not_requested`. A panel run in which no on-target fragment covered such
an anchor writes no table either, removes an earlier run's, and records `unavailable` with a
warning. `validate-output` reports the absent table as an error in both cases
(`WPS.panel.ABSENT`), so `run-all --strict-validation` exits 1.

#### ML Use Case

```python
df = pd.read_parquet("sample.WPS.panel.parquet")

# Compact panel feature: one row per anchor, reduced from the profiles.
import numpy as np

X = np.column_stack([
    np.nanmean(np.vstack(df["wps_nuc"].to_numpy()), axis=1),        # the reachable bins
    np.nanmean(np.vstack(df["wps_tf"].to_numpy()), axis=1),         # NaN for anchors with none
    np.nanmean(np.vstack(df["prot_frac_nuc"].to_numpy()), axis=1),
    np.nanmean(np.vstack(df["prot_frac_tf"].to_numpy()), axis=1),   # NaN for anchors with no TF fragment
])

# Gene-indexed lookup — the profile itself, not a scalar
df_gene = df.set_index("region_id")
tp53_profile = np.asarray(df_gene.loc["TP53_TSS", "wps_nuc"])   # 200 values
```

---

### WPS Background

**File:** `{sample}.WPS_background.parquet`

Hierarchical Alu element stacking analysis capturing **global chromatin state and nucleosome repeat length (NRL)**. On a panel it is off-target: an element with a target within reach of its window is left out.

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `group_id` | str | `Global_All`, `Family_AluY/S/J/Other`, `Chr{N}_All` |
| `stacked_wps_nuc` | float[] | Stacked WPS (nucleosomal), 200 bins of 10 bp |
| `stacked_wps_tf` | float[] | Stacked WPS (TF), 200 bins of 10 bp |
| `alu_count` | int | Fragment-element overlaps counted in this group |
| `mean_wps_nuc`, `mean_wps_tf` | float | Mean of each stack |
| `nrl_bp` | float | Estimated Nucleosome Repeat Length in bp (~190 in healthy) |
| `nrl_deviation_bp` | float | Deviation from expected 190 bp NRL |
| `periodicity_score` | float | Signal-to-noise ratio of periodicity (0–1) |
| `adjusted_score` | float | Periodicity score penalized by NRL deviation |
| `fragment_ratio` | float | Ratio of short/long fragments at Alu sites |

#### Purpose & Use Cases

- **Global chromatin compaction**: `nrl_bp` shortens in cancer (chromatin opens globally)
- **NRL as tumor biomarker**: Healthy plasma NRL ~190 bp; cancer < 185 bp
- **Background correction**: Used to compute "global_pon" baseline for WPS z-scores

#### ML Use Case

```python
df = pd.read_parquet("sample.WPS_background.parquet")
global_row = df[df["group_id"] == "Global_All"].iloc[0]

features = {
    "nrl_bp": global_row["nrl_bp"],
    "periodicity_score": global_row["periodicity_score"],
    "adjusted_score": global_row["adjusted_score"],
    "fragment_ratio_bg": global_row["fragment_ratio"],
}
```

**Best for**: Global chromatin state features, cancer screening, NRL as continuous tumor fraction predictor.

---

## Motif & Tissue-of-Origin

### EndMotif

**File:** `{sample}.EndMotif.tsv` / `{sample}.EndMotif.ontarget.tsv`

4-mer frequencies at fragment 5′ ends. One row per sample, 256 columns (one per AAAA→TTTT 4-mer).

#### Columns

| Column | Description |
|--------|-------------|
| `AAAA` … `TTTT` | Frequency of that 4-mer at fragment ends (sums to 1.0) |

#### Purpose & Use Cases

- **Tissue-of-origin**: Different tissues have distinct end-motif preferences based on DNASE1L3 activity
- **Cancer detection**: DNASE1L3 is suppressed in cancer, producing a flattened, less-specific motif profile
- **MDS input**: Raw material for Motif Diversity Score calculation

#### ML Use Case

```python
df = pd.read_csv("sample.EndMotif.tsv", sep="\t")
# Single row: 256 4-mer frequencies
X = df.iloc[0].values  # 256-dimensional feature vector

# Reduce by GC content group (64 → 5 groups)
gc_groups = {"AT-rich": [k for k in df.columns if k.count("A") + k.count("T") >= 3], ...}
```

---

### EndMotif 1-mer

**File:** `{sample}.EndMotif1mer.tsv`

Single-base (A/C/G/T) composition at fragment ends.

#### Columns: `base`, `fraction`

#### Purpose & Use Cases

- **GC bias QC**: Should be roughly balanced; extreme GC skew indicates library quality issues
- **DNASE1L3 proxy**: Healthy cfDNA has distinct strand-asymmetric base preferences

---

### BreakPointMotif

**File:** `{sample}.BreakPointMotif.tsv` / `{sample}.BreakPointMotif.ontarget.tsv`

4-mer frequencies at internal fragment **breakpoints** (rather than ends). Same 256-column format as EndMotif.

#### Purpose vs EndMotif

| | EndMotif | BreakPointMotif |
|---|---------|-----------------|
| **Measures** | DNASE1L3 cutting preference | Mechanical fragmentation patterns |
| **Cancer signal** | DNASE1L3 suppression | Chromatin compaction / MNase-like cleavage |
| **Correlation** | r ~ 0.6 with BPM | Complementary signal |

**Best for**: Combining both in multimodal ML models — they capture distinct biological processes.

---

### MDS (Motif Diversity Score)

**File:** `{sample}.MDS.tsv` / `{sample}.MDS.ontarget.tsv`

Single-number summary of end-motif randomness (Shannon entropy of 256 4-mers).

#### Columns

| Column | Type | Description |
|--------|------|-------------|
| `Sample` | str | Sample name |
| `MDS` | float | Motif Diversity Score (Shannon entropy of 256 4-mers) |
| `mds_z` | float | Z-score vs PON on-target baseline (`.ontarget` variant only, with `--pon-model`) |

**Range**: Healthy plasma ~0.80–0.85; cancer (DNASE1L3 suppressed) < 0.75

#### ML Use Case

```python
mds = float(pd.read_csv("sample.MDS.tsv", sep="\t")["MDS"].iloc[0])
# Single scalar — highly interpretable cancer feature
```

---

### MDS Exon-Level

**File:** `{sample}.MDS.exon.tsv`  
**Requires:** `region-mds` command or `run-all`

MDS calculated per exon/target from BAM reads overlapping that region.

#### Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `name` | Exon identifier (`gene:exonN` for WGS; target name for panel) |
| `chrom` | Chromosome |
| `start` / `end` | Exon coordinates |
| `strand` | Strand |
| `n_fragments` | Fragments overlapping this exon |
| `mds` | Motif Diversity Score for this exon |

#### ML Use Case

```python
df = pd.read_csv("sample.MDS.exon.tsv", sep="\t")

# Filter low-coverage exons
df_high = df[df["n_fragments"] >= 20]

# Per-exon MDS as feature matrix (rows = exons)
X = df_high[["mds"]].values  # or pivot into gene × exon matrix
```

---

### MDS Gene-Level

**File:** `{sample}.MDS.gene.tsv`  
**Requires:** `region-mds` command or `run-all`

Gene-level aggregation of per-exon MDS, plus E1 (first exon) MDS as the promoter-proximal signal.

#### Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `n_exons` | Number of exons with data |
| `n_fragments` | Total fragments across all exons |
| `mds_mean` | Mean MDS across all exons |
| `mds_e1` | MDS of E1 (first exon) only |
| `mds_std` | Standard deviation of per-exon MDS |
| `mds_z` | Z-score vs PON (with `--pon-model`) |
| `mds_e1_z` | E1 MDS z-score vs PON |

#### ML Use Case

```python
df = pd.read_csv("sample.MDS.gene.tsv", sep="\t").set_index("gene")

# E1 MDS is highest-signal feature (promoter-proximal NDR)
X_e1 = df["mds_e1"].values           # 146 features for panel
X_z  = df["mds_e1_z"].fillna(0).values  # PON-normalized — zero-centered in healthy
```

**Best for**: Gene-level cancer classifiers, promoter aberration detection, combining with FSC-E1.

---

### OCF (Orientation-aware cfDNA Fragmentation)

**File:** `{sample}.OCF.tsv` / `{sample}.OCF.ontarget.tsv`

!!! note "One population per table"
    - **`OCF.tsv`** — A panel's off-target fragments; every fragment for WGS. Preferred for ML
      features: capture does not bias it.
    - **`OCF.ontarget.tsv`** — On-target fragments (panel mode only). Useful for gene-anchored
      OCF but biased by capture efficiency at tissue-specific loci.

Tissue-of-origin scores based on strand asymmetry of fragment ends at tissue-specific open chromatin regions.

#### Columns

| Column | Description |
|--------|-------------|
| `tissue` | Tissue type (Liver, Lung, Colon, Placenta, etc.) |
| `OCF` | Raw score = `(U - D) / (U + D)` — upstream/downstream asymmetry |
| `ocf_z` | OCF z-score vs PON (with `--pon-model`) |

#### Purpose & Use Cases

- **Tissue-of-origin**: Which tissue contributed most cfDNA — useful for cancer site-of-origin
- **Multi-tissue mixture deconvolution**: Multiple elevated `ocf_z` values suggest multi-tissue contribution
- **ctDNA fraction proxy**: Overall OCF magnitude correlates with cfDNA purity

#### ML Use Case

```python
df = pd.read_csv("sample.OCF.tsv", sep="\t").set_index("tissue")

# OCF score vector across tissues (e.g. 10 tissues = 10 features)
X_ocf = df["OCF"].values
X_z   = df["ocf_z"].fillna(0).values  # zero-centered in healthy

# Tissue with max signal
top_tissue = df["ocf_z"].idxmax()
```

**Best for**: Primary tumor site-of-origin classification, multi-class tissue deconvolution.

---

### OCF Sync

**File:** `{sample}.OCF.sync.tsv`

Positional strand-specific protection profiles — detailed positional data underlying the OCF summary score.

#### Columns: `label`, `count`, `mean_size`, `entropy`

**Use**: Raw data for visualizing strand phasing; input to advanced nucleosome positioning models.

---

### TFBS (Transcription Factor Binding Site Entropy)

**File:** `{sample}.TFBS.tsv` / `{sample}.TFBS.ontarget.tsv`

Fragment size entropy at TFBS regions for 808 transcription factors. Reflects chromatin accessibility and TF binding.

#### Columns

| Column | Description |
|--------|-------------|
| `label` | TF name (e.g. `CTCF`, `SP1`, `E2F1`) |
| `count` | Fragment count |
| `mean_size` | Mean fragment size at this TF's sites |
| `entropy` | Shannon entropy of fragment size distribution |

#### Purpose & Use Cases

- **TF accessibility**: Low entropy = dominated by one size class (nucleosomal); high entropy = mixed, accessible
- **TF-specific cancer signal**: Some TFs (E2F family, SP1) show altered fragmentation in cancer
- **808-feature vector**: One entropy value per TF = large, rich feature set

#### ML Use Case

```python
df = pd.read_csv("sample.TFBS.tsv", sep="\t").set_index("label")

# 808 TF entropy values — high-dimensional feature vector
X_tfbs = df["entropy"].values

# Mean size as complementary feature
X_size = df["mean_size"].values

# Combine
X = np.stack([X_tfbs, X_size], axis=1)  # shape: (808, 2)
```

---

### TFBS Sync

**File:** `{sample}.TFBS.sync.tsv`

Per-TF × per-size distribution — the raw size histogram for each TF.

#### Columns: `label`, `size`, `count`, `proportion`

**Use**: Size-resolved TF footprinting; input for detecting nucleosome-footprint transitions.

---

### ATAC (Chromatin Accessibility Entropy)

**File:** `{sample}.ATAC.tsv` / `{sample}.ATAC.ontarget.tsv`

Fragment size entropy at ATAC-seq accessible regions for 23 cancer-relevant tissue types.

#### Columns

Same as TFBS: `label` (tissue type), `count`, `mean_size`, `entropy`

#### Purpose & Use Cases

- **Tissue-specific accessibility**: Which tissue's ATAC peaks show altered fragmentation
- **Cancer type inference**: Different cancer types show tissue-specific ATAC entropy patterns
- **Complementary to OCF**: OCF uses strand asymmetry; ATAC uses size entropy — different signal axis

#### ML Use Case

```python
df = pd.read_csv("sample.ATAC.tsv", sep="\t").set_index("label")

# 23 tissue entropy values — compact tissue-of-origin feature
X_atac = df["entropy"].values

# Combine OCF + ATAC tissue vectors for multimodal tissue classifier
X_combined = np.concatenate([ocf_scores, atac_entropy])
```

---

### ATAC Sync

**File:** `{sample}.ATAC.sync.tsv`

Per-tissue × per-size fragment distributions.

#### Columns: `label`, `size`, `count`, `proportion`

---

## Variant-Level

### mFSD (Mutant Fragment Size Distribution)

**File:** `{sample}.mFSD.tsv`  
**Format:** the run's `--output-format`: `.tsv`, `.tsv.gz` (`--compress`), `.parquet`, or both. Rust writes a `.tsv` first; it is removed once converted unless it is one of the run's formats.  
**Requires:** `--maf` / `run-all` with MAF input

Per-variant fragment size analysis. Compares ALT-bearing fragments vs REF, NonREF, and N (uncertain) allele classes.

#### Column Groups (46 total)

| Group | Columns | Description |
|-------|---------|-------------|
| **Variant** (5) | `Chrom`, `Pos`, `Ref`, `Alt`, `VarType` | Variant coordinates and type |
| **Raw Counts** (5) | `REF_Count`, `ALT_Count`, `NonREF_Count`, `N_Count`, `Total_Count` | Fragments per allele class |
| **GC-Weighted** (5) | `REF_Weighted`, `ALT_Weighted`, `NonREF_Weighted`, `N_Weighted`, `VAF_GC_Corrected` | GC-corrected counts and VAF |
| **Log-Likelihood** (2) | `ALT_LLR`, `REF_LLR` | For low-N variants (ALT_Count < 5) |
| **Mean Sizes** (4) | `REF_MeanSize`, `ALT_MeanSize`, `NonREF_MeanSize`, `N_MeanSize` | Mean fragment size per class |
| **KS Tests** (18) | `Delta_*/KS_*/KS_Pval_*` × 6 pairings | KS distance + p-value for each allele pair |
| **Derived** (5) | `VAF_Proxy`, `Error_Rate`, `N_Rate`, `Size_Ratio`, `Quality_Score` | Summary biomarkers |
| **Flags** (2) | `ALT_Confidence`, `KS_Valid` | Quality indicators |

#### Purpose & Use Cases

- **MRD detection**: `VAF_GC_Corrected` + `KS_Pval_ALT_REF` identify true somatic mutations vs noise
- **Fragment size as orthogonal evidence**: `Delta_ALT_REF` negative = ALT fragments shorter than REF = tumor-derived ctDNA
- **Duplex support**: `ALT_LLR` provides statistically valid evidence even at 1–2 fragment counts
- **Multi-variant aggregation**: Combine evidence across many variants to estimate ctDNA fraction

#### ML Use Case

```python
df = pd.read_csv("sample.mFSD.tsv", sep="\t")

# Filter to high-quality variants
df_hq = df[(df["ALT_Confidence"] == "HIGH") & (df["KS_Valid"] == True)]

# Per-variant feature vector
features = df_hq[["VAF_GC_Corrected", "Delta_ALT_REF", "KS_ALT_REF",
                   "Size_Ratio", "Quality_Score", "ALT_LLR"]].values

# Sample-level aggregation: weighted average across variants
sample_vaf = (df_hq["VAF_GC_Corrected"] * df_hq["Quality_Score"]).sum() / df_hq["Quality_Score"].sum()
```

**Best for**: MRD detection models, ctDNA fraction estimation from targeted panels, variant-level cancer classifiers.

---

### mFSD Distributions

**File:** `{sample}.mFSD.distributions.tsv`  
**Requires:** `--output-distributions` flag

Per-variant raw size histograms for manual inspection.

#### Columns: `Chrom`, `Pos`, `Ref`, `Alt`, `Category`, `Size`, `Count`

**Use**: Visualizing the ALT vs REF size shift for individual variants; QC and debugging.

---

## Methylation

### UXM (Methylation)

**File:** `{sample}.UXM.tsv`  
**Format:** the run's `--output-format`: `.tsv`, `.tsv.gz` (`--compress`), `.parquet`, or both. Rust writes a `.tsv` first; it is removed once converted unless it is one of the run's formats.  
**Requires:** Methylation-enabled BAM input

CpG methylation classification per marker region. Each read over the marker is classified as Unmethylated (U, at most 25% of its CpG calls methylated), Mixed (X, between), or Methylated (M, at least 75%); both mates of a pair count, and so do CpG calls outside the marker ([what UXM counts](../features/methylation/uxm.md#what-krewlyzer-counts)).

#### Columns

| Column | Description |
|--------|-------------|
| `region` | Genomic region identifier |
| `total` | Reads classified at the marker |
| `U` | Share of `total` that is U (at most 25% methylated); `NaN` when `total` is 0 |
| `X` | Share of `total` that is X (mixed); `NaN` when `total` is 0 |
| `M` | Share of `total` that is M (at least 75% methylated); `NaN` when `total` is 0 |

#### Purpose & Use Cases

- **Tumor DNA methylation**: Cancer shows global hypomethylation (↑U) and focal hypermethylation (↑M at TSGs)
- **Tissue-of-origin**: the method's use, cell-type deconvolution; krewlyzer's shares are per read
  and cannot be used for it yet ([#119](https://github.com/msk-access/krewlyzer/issues/119))
- **Multi-modal fusion**: Combine with FSR and MDS for maximum sensitivity in early detection

#### ML Use Case

```python
df = pd.read_csv("sample.UXM.tsv", sep="\t").set_index("region")
df = df[df["total"] > 0]  # a marker with no classified read has no U, X or M

# 3-class methylation state per region
X = df[["U", "X", "M"]].values  # shape: (n_regions, 3); rows sum to 1.0

# Sample-level statistics
features = {
    "global_U": df["U"].mean(),   # high = hypomethylation (cancer signal)
    "global_M": df["M"].mean(),   # varies by tissue
    "U_std": df["U"].std(),       # heterogeneity across regions
}
```

---

## Diagnostic / QC Outputs

### Fragments

**File:** `{sample}.fragments.parquet`, only with `--fragment-export`, and always Parquet

One row for each line of the fragment BED, in the same order: row *i* of the file is line *i* of the
BED. It holds what is lost of a fragment's two reads once the BAM has been read. No feature is
computed from it. It is as sensitive as the BAM.

"Left" and "right" are the reads at the fragment's `start` and `end`, not read 1 and read 2:
`r1_is_left` says which is which. As for the interval, the sign of read 1's template length decides:
read 1 is the left read unless it is negative. Where two reads run past each other, the right one can
begin before the left one. A read that was not found leaves its columns empty. A column is empty,
never 0, where there is nothing to measure.

#### Columns

| Column | Description |
|--------|-------------|
| `chrom`, `start`, `end` | The BED's fragment, `chrom` without `chr` |
| `joined` | How the two reads joined: `pairs_agree` (their outermost bases are the fragment), `pairs_disagree`, `mate_absent`, or `mate_rejected` (found, but the filters refuse it; its columns are filled) |
| `outer_start_shift`, `outer_end_shift` | How far the outermost bases of both reads lie from `start` and `end`: 0 and 0 for `pairs_agree`. The 3 bases Marianas trims from each end of a read are put back first, as in `start` and `end` |
| `r1_is_left` | Whether read 1 is the left read |
| `proper_pair`, `is_duplicate` | Read 1's flags |
| `has_supplementary` | Whether either read has a supplementary alignment (an `SA` tag) |
| `left_span`, `right_span` | Reference bases each read covers |
| `left_reverse`, `right_reverse` | Whether each read is on the reverse strand |
| `ins_bp_*`, `del_bp_*` | Inserted and deleted bases in each read (`_left`, `_right`) |
| `mapq_*`, `mean_bq_*` | Mapping quality, and the mean base quality to the nearest whole number |
| `nm_*`, `as_*` | The aligner's edit distance (`NM`) and alignment score (`AS`) |
| `soft_clip_end_*`, `hard_clip_end_*` | Clipped bases at the read's 5' end, which is the fragment's end: above 0, the molecule ends further out than the fragment |
| `soft_clip_inner_*`, `hard_clip_inner_*` | Clipped bases at the read's 3' end |
| `read_kmer_*` | The read's 8 bases from its first aligned one, 5' to 3', 2 bits each (A C G T = 0 1 2 3, the first base highest). Empty with an N, an insertion or a deletion among them |
| `end_mismatch_*` | How many of those 8 are not the reference's. Empty with `read_kmer_*`, and where the reference has an N, ends, or lacks the contig |
| `family_pos_*`, `family_neg_*` | Raw reads of each strand behind the consensus read, from its Marianas name or from fgbio's `aD` and `bD` |
| `consensus_depth_max`, `consensus_depth_min`, `consensus_error` | Read 1's fgbio `cD`, `cM` and `cE` |
| `gc`, `gc_count` | The BED's [GC fraction and GC count](../features/core/extract.md#the-fragment-bed), empty where the BED says `NA` and `.` |
| `target_overlap_bp` | Bases of the fragment inside a target, each counted once |
| `target_distance` | Bases between the fragment and the nearest target on its contig, 0 when they overlap or touch |

Counts and positions are unsigned integers, so a difference below 0 wraps to a large number: convert
to `int64` before subtracting.

The file's own metadata holds the run's settings, among them `max_len` and `targets_sha256`. `pandas`
does not show it: use `pyarrow.parquet.read_metadata`. Two entries say what the BAM was:

| Entry | Value | Meaning |
|-------|-------|---------|
| `bases_trimmed` | `3` | A Marianas BAM, whose reads lack 3 bases at each end. `start` and `end` have them back, and `read_kmer_*` begins 3 bases inside the fragment |
| | `0` | The reads are whole: `read_kmer_*` begins at the fragment's end |
| | `mixed` | Some fragments are of one kind and some of the other, and no column says which |
| `family_source` | `marianas_name`, `fgbio_tags` | Where `family_pos_*` and `family_neg_*` come from |
| | `none` | No read has such counts: the columns are empty |
| | `mixed` | Both kinds, with a warning in the log |

#### Reading a region

A row group holds one contig, sorted by `start`, so a region is read without the rest of the file. A
fragment that reaches into `[a, b)` can start up to `max_len` before `a`:

```python
import pyarrow.parquet as pq

path = "sample.fragments.parquet"
max_len = int(pq.read_metadata(path).metadata[b"max_len"])
rows = pq.read_table(
    path,
    filters=[("chrom", "==", "1"), ("start", ">=", max(0, a - max_len)), ("start", "<", b)],
).to_pandas()
rows = rows[rows["end"] > a]
```

---

### GC Models

**File:** `{sample}.gc_model.parquet` / `{sample}.gc_model.ontarget.parquet`

The [GC model](../guides/gc-correction.md) extraction fitted on each population of the BED's
fragments: those that overlap a target (`.ontarget`) and those that do not. A whole genome has the
first file only. Always Parquet, whatever `--output-format` says: the file's metadata names what
the model was fitted against, so that a tool can refuse one that does not fit its input. A population
with fewer than 100,000 fragments to fit it on has no file; the log and the record say why.

#### Columns

| Column | Description |
|--------|-------------|
| `length` | Fragment length (bp), 40 to 1,000 |
| `gc` | G and C bases between the fragment's outer 10 bases on each side, as the BED's `gc_count` |
| `weight` | What a fragment of this length and GC counts for. Held between 0.1 and 10, then divided by the length's mean weight, so that the weights do not change the length's total |
| `in_support` | Whether the cell is one the fit used. The rest take the weight of the nearest GC count that is |
| `capped` | Whether the weight was held at 0.1 or 10, before that division |
| `bandwidth_bp` | How far the length borrowed from its neighbours (bp, the kernel's SD) |
| `fragments_behind` | How many fragments the length's weights stand on |

---

### GC Correction Factors

**File:** `{sample}.correction_factors.tsv` / `{sample}.correction_factors.ontarget.tsv`

GC-bias correction weights per (fragment length bin, GC content) pair, one table per fragment
population: the off-target model fitted against the genome's GC reference, the `.ontarget` one
against the fragments its targets could yield ([GC correction](../guides/gc-correction.md#how-it-works)).

#### Columns

| Column | Description |
|--------|-------------|
| `length_bin_min` | Fragment length bin lower bound (bp) |
| `length_bin_max` | Fragment length bin upper bound (bp) |
| `gc_percent` | GC content percentage (0–100) |
| `observed` | Fragments extraction counted in the cell |
| `expected` | The cell's expected count: the genome's GC reference (off-target table) or the fragments the targets could yield (`.ontarget` table) |
| `correction_factor` | The fragment's weight: the bin's mean observed/expected ratio over the smoothed ratio at this GC |

#### Purpose & Use Cases

- **Library QC**: Values far from 1.0 indicate GC bias in sequencing/capture
- **Batch effect debugging**: Compare correction factors across runs to detect systematic issues
- **PON donors**: `build-pon` refuses a donor without them, since every baseline is fitted to corrected donors; it does not read the factors

!!! note "Not for ML features"
    GC correction is already applied to FSC, FSR, FSD, and WPS outputs. Use those corrected values. `correction_factors.tsv` is diagnostic data.

---

### Metadata TSV

**File:** `{sample}.metadata.tsv`

Run parameters, QC metrics, and processing provenance — written as a single-row tabular file
for easy ingestion into PON pipelines and pandas workflows.

!!! warning "This table is the completion marker"
    The downstream consumer treats `{sample}.metadata.parquet` as the signal that a
    sample finished. A sample without it is dropped from the cohort **silently** —
    no warning, no error. Never delete it to "clean up" a directory.

```python
import pandas as pd

meta = pd.read_parquet("sample.metadata.parquet").iloc[0].to_dict()
print(meta["total_fragments"], meta["krewlyzer_version"], meta["pon_applied"])
```

| Column | Type | Description |
|--------|------|-------------|
| `sample_id` | str | Sample identifier |
| `total_fragments` | int | Total fragments extracted |
| `genome` | str | Genome build used (`hg19`, `hg38`) |
| `assay` | str | Assay name (or empty for WGS) |
| `panel_mode` | bool | Whether target regions were supplied |
| `target_regions` | str | Path to the target BED, when in panel mode |
| `target_regions_sha256` | str | The SHA-256 of that target BED's intervals, as the one targets reader reads them (sorted, contig without `chr`): the same intervals at another path, gzipped, reordered, or with or without `chr` give the same value; other intervals under the same name another. A rerun into the folder is refused when it differs, as for `target_regions`. Empty without targets. New in this release: a record without it that names a target BED is compared by name, with a WARNING, and run-all extracts its BED again ([extract](../features/core/extract.md)) |
| `extraction_time_seconds` | float | Wall-clock extraction time |
| `mds_score` | float | Genome-wide motif diversity score |
| `filters_mapq` | int | The minimum MAPQ the extraction applied (`--mapq`). Before this release every record said 20, whatever the run used |
| `filters_min_length` / `filters_max_length` | int | The fragment length range the extraction applied (`--minlen` / `--maxlen`). Before this release every record said 65 and 1000, whatever the run used |
| `filters_skip_duplicates` / `filters_require_proper_pair` | bool | Whether the run skipped duplicate reads and required proper pairs (`--[no-]skip-duplicates` / `--[no-]require-proper-pair`), in extraction and in mFSD alike. New in this release, so a record holding them is one whose filters can be trusted |
| `filters_blacklist_sha256` | str | The SHA-256 of the blacklist file the extraction applied (`--exclude-regions`, else the genome's bundled one), by its bytes: the same file at another path gives the same value, an edited one another. Empty when none was applied. New in this release |
| `gc_correction_computed` | bool | Whether extraction wrote an off-target GC factor table for this sample. `False` also when GC correction ran but no length bin had enough fragments to fit, which writes no table (before this release that case recorded `True`). No feature step fits one, so the features then correct nothing with an off-target table (`gc_correction_applied_offtarget=False`) |
| `gc_factors_offtarget` / `gc_factors_ontarget` | str | Which factor table each population's features correct with, by kind: `parquet`, `tsv.gz`, `tsv` (the table extraction wrote beside the BED), or `none:<reason>`. Written by extraction; a later tool whose tables differ stops before writing ([GC correction](../guides/gc-correction.md)) |
| `gc_correction_applied_offtarget` / `gc_correction_applied_ontarget` | bool | Whether that population's GC-weighted features are corrected, with the three exceptions the [GC correction](../guides/gc-correction.md) guide names |
| `gc_model_offtarget` / `gc_model_ontarget` | str | The [GC model](#gc-models) of each population, by the SHA-256 of what it was fitted against and how: the reference, the regions, the trim and the fit. Two samples whose values differ were not corrected alike. `none:<reason>` for a population without one. New in this release, as are the rows on the GC model that follow |
| `gc_fit_fragments_offtarget` / `gc_fit_fragments_ontarget` | int | The fragments the model was fitted on, or that there were for one: those in the regions it is fitted against, with a GC count and a length from 40 to 1,000 bp |
| `gc_unweighted_fragments_offtarget` / `gc_unweighted_fragments_ontarget` | int | The population's fragments that the model has no weight for: the reference does not know all the bases that count, or the length is outside 40-1,000 bp. 0 without a model |
| `gc_capped_share_offtarget` / `gc_capped_share_ontarget` | float | The share of the fitted fragments' weight in cells held at 0.1 or 10. Empty without a model, as are the next two |
| `gc_clamped_share_offtarget` / `gc_clamped_share_ontarget` | float | The share of it in cells the fit did not use, which take the nearest GC count's weight |
| `gc_widened_share_offtarget` / `gc_widened_share_ontarget` | float | The share of the fitted fragments at lengths that borrowed from more neighbours than usual, for want of fragments |
| `gc_mask` | str | The list the off-target model leaves out beside the blacklist, by its SHA-256: for a whole genome the places a 100-base read cannot be placed in, for a panel the repeats its probes also capture. `none` for targets krewlyzer has no such list for, and with `--no-gc-correct` |
| `fragments_on_missing_contig` | int | Fragments on contigs the reference FASTA lacks under either `chr` spelling, such as decoys and alts; their GC is unresolved and they enter no GC model. A non-primary contig at another length counts here too. Warned about above 1% of fragments. A primary contig the reference lacks, or has at another length, is refused before extraction |
| `gc_fetch_failed` | int | Fragments whose reference sequence could not be fetched; they enter no GC model, and any is warned about |
| `ends_restored` | int | Fragments written whose reads Marianas (XS1) had trimmed by 3 bases at both ends, and which are placed as before the trim ([extract](../features/core/extract.md#reads-that-marianas-trimmed-xs1)): `total_fragments` for a Marianas BAM, 0 for any other. New in this release: an XS1 record without it has fragments 6 bases too short |
| `end_motif_source` | str | Where the letters of the motifs in the EndMotif tables come from: `reads`, or `reference` where the ends were restored, for the reads no longer hold those bases. `mixed` when the motif tables hold both, which takes a BAM with the reads of Marianas and of another caller, and `none` when they hold no motif. `validate-output` reports a record where some fragments were restored and others not, or where the two fields disagree. New in this release |
| `timestamp` | str | ISO timestamp of the run |
| `extraction_krewlyzer_version` | str | The release that extracted the sample: its BED, and the GC factor tables fitted with it. A run scored against a PON refuses tables whose extraction recorded no release, or one below the PON's floor ([Version compatibility](pon-models.md#version-compatibility)). Absent from a record written before it was recorded |

**Provenance, since 0.9.0.** Which build wrote this sample, and what it was
scored against. Absent from any directory produced by an earlier release — and
that absence is itself the answer, because 0.9.0 changed what several columns
mean.

| Column | Type | Description |
|--------|------|-------------|
| `krewlyzer_version` | str | The build that wrote this sample |
| `krewlyzer_commit` | str | The commit of the code that wrote this sample: from git when run from a checkout, or as an image or wheel's build was given it (`KREWLYZER_BUILD_COMMIT`). Empty when it cannot be named. Extraction records it too, so a folder extracted from a BED has it. Absent from directories written before this release |
| `krewlyzer_dirty` | bool | `True` when that code had uncommitted changes to tracked files, so the commit alone does not say what ran: from git when run from a checkout, or as an image or wheel's build was told (`KREWLYZER_BUILD_DIRTY`, which a build given a commit must set). A value neither true nor false says nothing, and is not read as clean: build-pon and the tools refuse the folder as another code's. Absent from directories written before this release |
| `pon_applied` | bool | Whether any feature was z-scored. `False` for `--skip-pon` and for no PON, both legitimately unscored. A PON that cannot be used (unreadable, storing names as numbers, refused by the version guard, or a `--pon-model` path that does not exist) stops the run, so it never appears here. Written by run-all; a single tool fills it in when it is absent and may otherwise only raise it, never lower it |
| `pon_model` | str | The PON, by **basename** — never the full path |
| `pon_cohort_digest` | str | The salted digest of the healthy cohort that PON was fitted to; answers "the same cohort?" without naming anyone |
| `pon_digest` | str | sha256 of the PON's baseline rows: answers "the same baselines?". A PON rebuilt from the same donors keeps its name and cohort digest; its `pon_digest` changes when its baseline rows do, so `--from-outputs` over one cache by one commit gives one `pon_digest` however often it runs. `stamp-pon` leaves it unchanged. run-all reuses cached motif tables only under the same `pon_digest`, and a single tool refuses a PON with another one. Absent from directories written before this release |
| `pon_krewlyzer_version` | str | The release the PON was stamped with |
| `fsc_e1_aggregation` | bool | run-all's E1 setting (`False` with `--disable-e1-aggregation`). Recorded so a rerun with the other setting is refused; absent from directories written before this release |
| `table_formats` | str | The extensions the folder's tables are written in: `.parquet`, `.tsv`, `.tsv.gz`, `.parquet,.tsv` or `.parquet,.tsv.gz` (from `--output-format` and `--compress`; compression changes no Parquet file). Recorded so a rerun in another format is refused; absent from directories written before this release |

**One folder, one configuration.** A rerun into a sample's folder must use the settings recorded
there: `genome` (`hg19` and `GRCh37` are one build), `assay`, the target regions (by file name),
the five read filters, the blacklist (by content) and, where gene FSC is written,
`fsc_e1_aggregation`. run-all, `extract` and every feature tool that takes these settings refuse a
run with others before writing anything, naming the setting; `motif` and `region-mds` compare the
filters they take (`motif` the blacklist too), since they read the BAM again rather than the BED,
`mfsd` its five read filters (run-all gives it the run's), and `uxm` compares the genome, which
picks its markers. Without that, a rerun that writes fewer tables (a panel folder rerun without its assay)
left the first run's extra tables -- `TFBS.ontarget`, `FSC.regions.e1only` -- reading as the second
run's, and a run-all after `extract --mapq 30` kept that BED and wrote its motif tables at mapq 20,
under one record. The filters are compared only when the record holds all six: one without them may
hold values its run did not use (every record a release wrote said 20/65/1000), so a rerun is not
refused for those values. run-all extracts that folder's BED again instead of reusing it (as it
does a BED with no record beside it), unless tables were made from it, whether or not it is still
there: then it refuses, like `extract`, since a run stopped after extracting would leave a new BED
and a fresh record over them. A run-all folder whose record lacks the filter columns, from any
earlier build, is therefore rerun into a fresh output folder. `motif`, `region-mds` and `mfsd`
cannot extract again, so over such a record they refuse when the folder holds the BED or tables
another step made, and otherwise warn that the filters could not be compared, and run. run-all also
refuses tables with no record beside them, since the record it writes would vouch for them; a
single tool writes no record into such a folder, and runs. A tool reading the BED from another
folder (`fsd -i a/S.bed.gz -o b`) compares the genome, assay, targets, read filters, blacklist and
the code that made it (`krewlyzer_commit`, `krewlyzer_dirty`) recorded beside that BED with the
output folder's record (the GC factor table beside the BED comes with it), and refuses other ones, a record on either side that cannot name the filters, or one
beside the BED that cannot be read. It refuses a BED not named for the sample
(`fsd -i b/T.bed.gz -s S`) whatever made it. A link to a BED is followed to its end, as the reader
follows it, and judged, with the GC factor table beside it, at the last file along it that an
extraction claims: one of the same name, or a renamed one with a record of its name beside the link
or any record (a file named `*.metadata.*`) in its own folder if that is another. A file of another
name no extraction claims (a versioned `S.v1.bed.gz` beside the link with no record of that name,
or a git-annex, DataLad or DVC object in a store that holds no record) holds the BED of the link's
own folder, read with the table beside the link; a renamed file in another folder holding any
record is refused as not named for the sample. Into a folder without a record the BED tool runs.
`extract` and run-all refuse a folder where a file extraction writes -- the BED, its index, the
record, a GC factor table -- is a link (as Nextflow stages inputs, or `ln -s`): every check would
read it as this folder's own, and the record is stamped in place, through a link into the file it
points to in another folder. Extraction itself moves its files in, replacing a link rather than
writing through it. A link to a feature table is not refused: a
tool that writes the table writes through it.

**`extract` rewrites this table only in a folder it wrote alone.** It refuses, before writing
anything, a folder holding any table the output contract declares (in any format) other than those
extraction writes itself (its record, its factor table and the fragments file) and UXM's, which never
reads the BED. It also refuses a record holding a provenance column or a stage status other than
`fragment_export`'s, which is extraction's own (see *Optional stages* below). Either means something
read this BED, and a new BED would leave that table under its recorded `ran`. The record alone is not
enough to tell: a
run-all killed before its final stamp, or a folder from before provenance was recorded, has feature
tables beside a record that looks like extraction's. The output format is one
of these settings for every tool, `mfsd` included: every CLI defaults to `-F tsv` and Nextflow
writes Parquet, so a tool run by hand without `-F` into a Nextflow folder rewrote its tables as
TSV and left the Parquet ones, which downstream reads, from the earlier run. The refusal names
the option to pass (`--output-format parquet`). A folder written before `table_formats` was
recorded is judged by its record files: `S.metadata.parquet` alone is Parquet, and a
`.parquet` with a `.tsv` is `both`. So is the code that made the folder (`krewlyzer_commit`,
`krewlyzer_dirty`), for every tool but `extract` and run-all, which write the record: a tool of
another commit, or with uncommitted changes on one side only, is refused, since its tables would
stand under a record naming other code, which build-pon admits as that code's. A record from
before they were recorded is another code's; run-all rerun into the folder extracts its BED again.
To change settings or code, use a fresh output folder. Nextflow cannot be checked
this way, since each task starts in an empty work folder; there, publish a different
configuration to a different `--outdir`.

**Optional stages.** run-all carries on when an optional stage fails, so that one
stage cannot cost a sample its other features. What each one did is recorded
here, so "not requested" and "requested and failed" no longer look the same.
A single tool (`fsc`, `wps`, `region-entropy` and the rest) asked for its stages alone, so a
stage of its that fails is its failure: it records the stage `failed` and exits 1, naming the
stage and the error's class (`gene_fsc failed (BadGzipFile) for S`).

| Column | Type | Description |
|--------|------|-------------|
| `{stage}_status` | str | `ran`; `not_requested` (nothing asked for it, e.g. no `--variants`); `no_variants` (mFSD: a variants file with no variant mFSD would score; one it cannot read to the end is `failed`); `unavailable` (asked for, but an input or asset it needs is missing, e.g. a `--bisulfite-bam` path that does not exist; for a target-split stage, no fragment on that side of the targets was counted, or for OCF none there overlapped an OCF region); `failed` (it raised, and the run carried on: run-all past an optional stage, and `build-pon` past a donor's motif tables, leaving that donor out of the motif baselines) |
| `{stage}_error` | str | For `failed`, the exception's **class name** (`FileNotFoundError`), never its message: messages carry input paths, and sample directories are named for the patient. The full message is in the log. Empty otherwise |

A stage run-all's record says did not run (`failed`, `unavailable`, `no_variants` or
`not_requested`) keeps no table an earlier run left: run-all notes the stage tables in the folder
before it writes anything and, once the record is written, removes, in every format, those still
unchanged, with a WARNING naming each (`mfsd: no_variants in this run, so removed S.mFSD.parquet,
which an earlier run left`). Before, they stayed and were read as this run's: by `features.json`,
and by downstream for a table it reads. What a stage wrote in this run before it failed stays,
and `validate-output` reports it (`STAGE.STALE_TABLE`). A table that cannot be removed stops the
run, naming it.

`{stage}` is one of `uxm`, `mfsd`, `region_mds`, `gene_fsc`, `panel_wps` (each writes its
own tables); `fragment_export` (the [fragments file](#fragments), which `extract` records too: `ran`
or `not_requested`, since one that cannot be written fails the extraction); `ocf`, `tfbs` and `atac` (the main OCF, TFBS and ATAC tables: `unavailable` when no
fragment was counted at an OCF region or site, or the regions or sites file is missing); `motif` (the genome-wide motif tables `EndMotif`,
`EndMotif1mer`, `BreakPointMotif` and `MDS`: `ran` when they are written, `unavailable` for a
`build-pon` donor given as a fragment BED, whose reads are gone, so no motif can be counted,
and `failed` for a `build-pon` donor whose motif tables could not be written);
`fsc_ontarget`, `fsr_ontarget`, `fsd_ontarget`,
`ocf_ontarget`, `tfbs_ontarget`, `atac_ontarget` and `motif_ontarget` (a panel
run's target-split tables: `ran` when some fragment on that side of the targets was counted --
for OCF, one that started or ended in an OCF region; for TFBS and ATAC, one at a site a target
overlaps --
`unavailable` when none did, and, from run-all, `not_requested` with no targets);
and `mds_z`, `mds_z_ontarget` and `region_mds_z` (the PON z-scores of `MDS`, `MDS.ontarget` and
`MDS.gene`). run-all writes every
status on every run, except that a rerun reusing cached motif tables leaves
`motif`, `mds_z*` and `motif_ontarget` as the run that wrote those tables recorded them -- in a panel
run: without targets, run-all records `motif_ontarget` and `mds_z_ontarget` as
`not_requested` every time. It reuses
them only when the record and the folder agree: where `motif_ontarget` is `unavailable`, an
on-target motif table in the folder is another run's, and the motif step runs again. A single tool records
only the stages whose outputs it rewrote, each as it ended -- `not_requested`
included, as `motif --skip-pon` records `mds_z` for the `MDS` it rewrote without
one -- and only into the copies of this table in the format(s) it wrote its own
tables in; it creates none. `extract` never clears them:
into a folder whose record holds a status (its own `fragment_export` aside) or a provenance column,
written by run-all or by a single tool, it stops before writing anything, because a new fragment BED
would leave every table made from the old one under its recorded `ran`. To re-extract, use a fresh
folder. All
are absent from directories written before this release, and Nextflow tool-level
mode writes no metadata table at all, so it records none. `validate-output`
reads them: see [`validate-output`](../cli/index.md#validate-output).

**Use**: Filter samples by QC before ML training (e.g. `total_fragments > 5e6`),
and by `krewlyzer_version` / `pon_digest` to be sure a cohort was
produced by one build against one baseline.

---

### Features JSON

**File:** `{sample}.features.json`  
**Requires:** `--generate-json`

Unified export of all features above in a single JSON file for ML pipelines. See [JSON Output Reference](../features/output/json-output.md) for the complete schema.

```python
import json
with open("sample.features.json") as f:
    features = json.load(f)

# Access any output without reading individual TSVs
fsr_windows = features["fsr"]["off_target"]
mds = features["motif"]["mds"]
region_mds = features["region_mds"]["gene"]
```

---

## Feature Selection Guide for ML Models

| Model type | Recommended features | File(s) |
|-----------|---------------------|---------|
| Pan-cancer screen (WGS) | FSR `short_long_log2`, MDS, WPS `prot_frac_nuc_mean`, FSD `short_frac` | FSR, MDS, WPS_background, FSD |
| Pan-cancer screen (panel) | FSC-E1 `promoter_short`, MDS-E1, OCF `ocf_z`, WPS panel | FSC.e1only, MDS.gene, OCF, WPS.panel |
| Tumor fraction regression | FSR `short_long_log2` genome-wide, WPS `nrl_bp` | FSR, WPS_background |
| Cancer type / site-of-origin | OCF tissue vector, ATAC tissue vector, TFBS vector | OCF, ATAC, TFBS |
| Gene-level amplification | FSC gene `normalized_depth`, FSD arm `total` | FSC.gene, FSD |
| MRD (residual disease) | mFSD `VAF_GC_Corrected`, `Quality_Score`, `Delta_ALT_REF` | mFSD |
| Promoter accessibility | WPS E1 `wps_shape_corr_z`, MDS E1, FSC-E1 ratios | WPS.panel, MDS.gene, FSC.e1only |
| Methylation-augmented | UXM `U`/`M` + FSR + MDS | UXM, FSR, MDS |

---

## See Also

- [JSON Output Reference](../features/output/json-output.md) — unified JSON schema for all features
- [FSR vs FSC ratios](../features/core/fsc.md#fsc-ratios-vs-fsr--not-redundant) — why they differ
- [PON Models](../reference/pon-models.md) — normalization baselines
- [GC Correction](../guides/gc-correction.md) — correction methodology
