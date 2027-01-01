# Panel Mode

Panel mode enables accurate cfDNA analysis for capture-based sequencing panels like MSK-ACCESS.

## Overview

When using targeted capture panels, two key issues affect cfDNA analysis:

1. **GC Bias**: Capture probes introduce additional GC bias on top of sequencing bias
2. **Coverage Splitting**: On-target fragments behave differently than off-target fragments

Panel mode addresses both by:
- Correcting each fragment with its own population's GC model: off-target fragments with one fitted against the genome away from the targets, on-target fragments with one fitted against the targets
- Computing **dual baselines** for on-target and off-target regions separately

## Enabling Panel Mode

### GC Assets

XS1 and XS2 on hg19 come with the list of repeats their probes also capture, and with the counts the
off-target GC model is fitted against. That model leaves those repeats out, and an off-target fragment
on one [counts as 1](gc-correction.md#how-it-works). Another panel needs only its
targets BED: its off-target model is then fitted without such a list, which the log says, and weighs
every off-target fragment. Each run makes the counts, which takes minutes, unless
[`build-gc-reference`](gc-correction.md#building-gc-reference-assets) has saved them.

### At PON Build Time

```bash
krewlyzer build-pon samples.txt \
    --assay msk-access-v2 \
    --reference hg19.fa \
    --target-regions msk_access_baits.bed \
    --output msk-access.pon.parquet
```

### At Sample Processing Time

The `--assay` flag enables panel-specific optimizations:

```bash
# MSK-ACCESS v2 with all panel features
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    --assay xs2 \
    --target-regions msk_access_baits.bed \
    --pon-model msk-access.pon.parquet
```

### What `--assay` Enables

| Feature | Without --assay | With --assay |
|---------|-----------------|--------------|
| **Gene FSC** | Window-based only | + Gene-level aggregation (`FSC.gene.tsv`) |
| **WPS Output** | Single `WPS.parquet` | `WPS.parquet` + `WPS.panel.parquet` (from the assay's targets) |
| **JSON Output** | Standard features | + `fsc_gene`, `wps_panel` |

### Two WPS Tables

With targets (`--assay`'s own, or `--target-regions`), Krewlyzer writes **two** WPS tables, one
fragment population each:

| File | Anchors | Fragments |
|------|---------|----------|
| `{sample}.WPS.parquet` | No target within reach | Off-target |
| `{sample}.WPS.panel.parquet` | A target within reach | On-target |

See [WPS on a panel](../features/core/wps.md#on-a-panel-one-population-per-table).

### Minimal Panel Mode (No PON)

For quick analysis without a custom PON:

```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    --assay xs2 \
    --target-regions targets.bed
```

### Auto-Loading Assets with `--assay`

When you specify `--assay`, krewlyzer automatically loads bundled assets:

```bash
# Auto-loads PON and target regions for xs2
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ --assay xs2
```

| Assay | PON Model | Target Regions |
|-------|-----------|----------------|
| `xs1` | `xs1.all_unique.pon.parquet` | `xs1.targets.bed.gz` |
| `xs2` | `xs2.all_unique.pon.parquet` | `xs2.targets.bed.gz` |
| `wgs` | None | None (WGS mode) |

This auto-loading applies to **all tools** including:
- `extract`, `run-all`, `fsc`, `fsd`, `fsr`, `wps`, `ocf`, `region-entropy`, `motif`, `region-mds`, `build-pon`

### Forcing WGS Mode with `--skip-target-regions`

To force WGS-like behavior even when using a panel assay (e.g., for comparison):

```bash
# Use xs2 PON but disable panel mode (process as WGS)
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    --assay xs2 \
    --skip-target-regions
```

This is useful when:
- Comparing panel samples to WGS baselines
- Running validation without on/off-target splitting
- Processing samples where target regions don't apply

!!! note
    `--skip-target-regions` only disables target region loading. The PON model is still loaded from `--assay` unless you also add `--skip-pon`.

### Flag Priority

Asset resolution follows this priority order:

1. **Explicit path** (`--target-regions path/to/file.bed`) - highest priority
2. **Skip flag** (`--skip-target-regions`) - forces WGS mode
3. **Bundled asset** (auto-loaded from `--assay`)
4. **None** - WGS mode (no targets): `--assay wgs`, or no `--assay`

A named assay other than `wgs` whose bundled targets are missing (a pip install
without the data clone, or a data folder that lacks them) is an error, not WGS:
it would otherwise measure a panel sample as WGS. The error says where it
looked; pass `--target-regions`, or `--skip-target-regions` if WGS is meant.
The genome's bundled blacklist is required the same way unless
`--exclude-regions` is given.

A run reads its targets file and its blacklist once, at its start, and every step uses what was
read: a file replaced or deleted while the run is going changes nothing in it, and the record names
the targets every table was split by and the blacklist that was applied. A PON build does the same
for all of its donors.


## How It Works

### GC Correction

```
WGS Mode:     All fragments → GC model → Single correction curve
Panel Mode:   Off-target fragments → GC model → Unbiased correction curve
              On-target fragments → GC model → Capture-aware correction curve
```

Each population has its own GC model because:
- On-target fragments carry the probes' capture GC bias, which off-target fragments do not
- The targets' GC composition is not the genome's, so the on-target model is fitted against the
  windows that overlap a target, and the off-target one against the genome 1,000 bases and more from
  one, without the repeats the probes also capture

### Two GC Models

In panel mode, `krewlyzer extract` writes two GC models:

| File | Fitted on | Weights |
|------|-----------|---------|
| `{sample}.gc_model.parquet` | Off-target fragments | Every fragment that touches no target |
| `{sample}.gc_model.ontarget.parquet` | On-target fragments | Every fragment that touches a target |

### Feature Splitting

In panel mode each table holds one population. Each feature writes its main table from the
off-target fragments and its `.ontarget` table from the on-target ones; a WGS run writes the main
table only, from every fragment:

| Feature | Main table (off-target fragments) | On-target table |
|---------|-----------------------------------|-----------------|
| FSC | `.FSC.tsv` | `.FSC.ontarget.tsv` |
| FSR | `.FSR.tsv` | `.FSR.ontarget.tsv` |
| FSD | `.FSD.tsv` | `.FSD.ontarget.tsv` |
| OCF | `.OCF.tsv` | `.OCF.ontarget.tsv` |
| TFBS | `.TFBS.tsv` (every site) | `.TFBS.ontarget.tsv` (sites a target overlaps) |
| ATAC | `.ATAC.tsv` (every peak) | `.ATAC.ontarget.tsv` (peaks a target overlaps) |
| Motif | `.EndMotif.tsv` | `.EndMotif.ontarget.tsv` |
| MDS | `.MDS.tsv` | `.MDS.ontarget.tsv` |

The panel's own regions are read from its on-target fragments: gene FSC (`.FSC.gene.tsv`,
`.FSC.regions.tsv`), region MDS (`.MDS.gene.tsv`, `.MDS.exon.tsv`) and panel WPS
(`.WPS.panel.parquet`: the anchors with a target within reach). The main WPS table and the Alu
background hold the off-target fragments, over the anchors and elements no captured one reaches.

!!! note
    Each fragment is corrected with its own population's GC model: on-target fragments with
    `.gc_model.ontarget.parquet`, every other fragment with
    `.gc_model.parquet`. See [GC correction](gc-correction.md#panel-data-target-regions).

**Note on OCF**: `.OCF.tsv` holds the off-target fragments and `.OCF.ontarget.tsv` the on-target ones, over the same OCF regions. See [OCF Feature](../features/regulatory/ocf.md#panel-mode) for details.

**Note on TFBS/ATAC**: 
- Primary files (`.TFBS.tsv`, `.ATAC.tsv`) use the **off-target fragments** at every site of
  the ~808 TFs / 23 cancer types
- On-target files use the **on-target fragments** at the sites the run's own targets overlap

See [Region Entropy](../features/regulatory/region-entropy.md#panel-mode-dual-output) for details.

**Primary files** are used for:
- Fragment-based biomarkers
- GC-corrected coverage analysis
- Comparison with WGS baselines

**On-target files** are used for:
- Copy number analysis
- Integration with variant calling
- Panel-specific tissue signals (OCF)

## Target Regions File

The `--target-regions` BED file should contain the capture probe coordinates:

```
chr1    11166102    11166202    MTOR_exon1
chr1    27022522    27022622    ARID1A_exon1
...
```

- Use the **bait coordinates** (not target intervals)
- Standard BED format (0-based, half-open)
- Optional 4th column for region names

Every route reads the file with one reader (`rust/src/region_file.rs`), before any work:

- A line needs at least 3 tab-separated fields, with non-negative integer coordinates and an end
  larger than its start: a zero-length entry (`start == end`) covers no base. Anything else is an
  error naming the file and the line, as is a file with no interval at all.
- Blank lines and `#`, `track` and `browser` lines are skipped.
- Contigs are compared with every leading `chr` removed, so `chr1` targets match a BAM whose
  contig is `1`, and every contig is kept.
- Plain and gzipped (bgzip included) files are read alike.

**A fragment is on-target when it shares at least one base with a target**, by this one rule in
every table: FSD, FSC, gene FSC, OCF, WPS, region entropy, region MDS and the GC models.

The run records the targets by name and by a digest of their parsed intervals
(`target_regions_sha256`): the same targets gzipped, `chr`-named or in another order give one
digest.


## Gene-Centric FSC (MSK-ACCESS)

For MSK-ACCESS panels (v1 and v2), krewlyzer provides **gene-level FSC aggregation**:

```bash
# FSC with gene-level output for MSK-ACCESS v2
krewlyzer fsc -i sample.bed.gz -o out/ --assay xs2
```

### Output Files

| File | Description |
|------|-------------|
| `{sample}.FSC.tsv` | Standard window-based FSC |
| `{sample}.FSC.gene.tsv` | Gene-level FSC (146 genes for xs2), from the on-target fragments only |

### Gene FSC Output Format

```
gene    n_regions  total_bp  ultra_short  core_short  mono_nucl  di_nucl  long  total  ultra_short_ratio  ...
ATM     62         8432      1234         5678        9012       3456     789   20169  0.0612             ...
BRCA2   42         5689      ...
```

### Supported Assays

| Assay | Flag | Genes |
|-------|------|:-----:|
| MSK-ACCESS v1 | `--assay xs1` | 128 |
| MSK-ACCESS v2 | `--assay xs2` | 146 |

The gene groupings are bundled with krewlyzer in `data/genes/GRCh37/`.


## PON Compatibility

The PON model stores whether it was built in panel mode, and on which targets:

```python
from krewlyzer.pon.model import PonModel

pon = PonModel.load("msk-access.pon.parquet")
print(f"Panel mode: {pon.panel_mode}")
print(f"Target file: {pon.target_regions_file}")
print(f"Targets digest: {pon.target_regions_sha256}")
```

**Scoring refuses a PON built on other targets than the run's**, before any work, with an error
naming both targets files. The digests are compared, so the same targets gzipped or `chr`-named
are accepted. A WGS PON matches only a WGS run, and a panel PON that records no digest is
refused on every run. That includes every PON built before the interval digest, the bundled ones
among them: rebuild it with `build-pon` on the run's targets, or pass `--skip-pon` to write the
features unscored. See [PON Models](../reference/pon-models.md#targets-compatibility).
