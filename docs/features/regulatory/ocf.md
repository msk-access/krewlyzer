# Orientation-aware Fragmentation (OCF)

**Command**: `krewlyzer ocf`

!!! info "Plain English"
    OCF detects where cfDNA fragments came from by looking at their "orientation" near regulatory regions.
    Different tissues cut DNA in different directions—OCF captures this signal for tissue-of-origin detection.

    **Use case**: Identify liver cancer vs. colon cancer based on cfDNA fragmentation patterns.

---

## Purpose
Computes orientation-aware cfDNA fragmentation (OCF) values in tissue-specific open chromatin regions. Enables tissue-of-origin analysis from cfDNA.

---

## Processing Flowchart

```mermaid
flowchart LR
    BED["sample.bed.gz"] --> RUST["Rust Pipeline"]
    OCR["Open Chromatin Regions"] --> RUST
    GC["GC Correction"] --> RUST
    
    RUST --> OCF["OCF.tsv"]
    RUST --> SYNC["OCF.sync.tsv"]
    
    subgraph "With --pon-model"
        OCF --> PON["z-score normalization"]
    end
    
    subgraph "With --target-regions"
        RUST --> OCF_ON["OCF.ontarget.tsv"]
    end
```

!!! warning
    OCF regions are **only available for GRCh37/hg19**. For hg38, you must provide a custom OCR file with `-r/--ocr-input`.

### Python/Rust Architecture

```mermaid
flowchart TB
    subgraph "Python (CLI)"
        CLI["ocf.py"] --> UP["unified_processor.py"]
        UP --> ASSETS["AssetManager"]
    end
    
    subgraph "Rust Backend"
        UP --> RUST["_core.run_unified_pipeline()"]
        RUST --> GC["GC correction"]
        GC --> OCF_CALC["OCF strand counting"]
    end
    
    subgraph "Python (Post-processing)"
        OCF_CALC --> PROC["Output cleanup"]
        PROC --> PON["PON z-scores"]
        PON --> OUT["OCF.tsv"]
    end
```

---

## Biological Context

OCF ([Sun et al., 2019](../../resources/citation.md#ocf)) measures the phasing of upstream (U) and downstream (D) fragment ends in open chromatin regions, informing tissue-of-origin of cfDNA.

---

## Usage
```bash
# Basic usage
krewlyzer ocf -i sample.bed.gz -o output_dir/ --genome hg19

# With PON for z-scores
krewlyzer ocf -i sample.bed.gz -o output/ -P tissue.pon.parquet

# Panel data with on/off-target split
krewlyzer ocf -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--ocr-input` | `-r` | PATH | | Open chromatin regions file |
| `--target-regions` | `-T` | PATH | | Target BED (for on/off-target split) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for bundled assets |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--pon-model` | `-P` | PATH | | PON model for z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--gc-correct` | | FLAG | True | Apply GC bias correction |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.OCF.tsv` | Summary OCF per tissue type |
| `{sample}.OCF.sync.tsv` | Detailed sync scores |

---

## Formulas

### OCF Score Calculation

$$
\text{OCF} = \sum \left( \text{Right}_{-60} + \text{Left}_{+60} \right) - \sum \left( \text{Left}_{-60} + \text{Right}_{+60} \right)
$$

Where:
- $\text{Right}_{-60}$ = Right fragment ends at -60bp from OCR center (phased)
- $\text{Left}_{+60}$ = Left fragment ends at +60bp from OCR center (phased)
- $\text{Left}_{-60}$, $\text{Right}_{+60}$ = Background (unphased)

**Calculation Details:**
1. Fragments are mapped relative to the **center** of the Open Chromatin Region (OCR)
2. Left/Right ends counted at **1bp resolution** across a ±1000bp window; the
   phased and background terms are summed over a ±10bp window (21 positions)
   centred on ∓60bp
3. Counts normalized **per 10,000** against per-tissue-label end totals
   accumulated over OCR overlaps — not against global sequencing depth

> [!NOTE]
> Positions are measured from the **start** of each OCR interval, so the
> "±1000bp around the centre" description holds only where OCR intervals are
> 2000bp wide.

---

## PON Normalization

When `--pon-model` is provided, OCF output includes z-score columns:

### Output Columns with PON

| Column | Formula | Description |
|--------|---------|-------------|
| `OCF` | Raw OCF score | Phased fragment orientation |
| `ocf_z` | `(OCF - PON_mean) / PON_std` | Z-score vs healthy baseline |

### Z-Score Interpretation

| ocf_z | Meaning |
|-------|---------|
| -2 to +2 | Normal tissue contribution |
| > +2 | **Elevated tissue signal** (possible tumor origin) |
| < -2 | Decreased tissue contribution |

---

## Panel Mode

For targeted sequencing panels (MSK-ACCESS):

```bash
krewlyzer ocf -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

### How Panel OCF Works

In panel mode OCF splits the fragments, not the regions. One pass reads every fragment once, and
each fragment that overlaps an OCF region is counted in exactly one table: the main table when it
overlaps no target, the on-target table when it does. Both tables score the same OCF regions, and
each population is GC-corrected with its own model.

```mermaid
flowchart LR
    FRAGS["Fragments at an OCF region"] --> SPLIT{"Overlaps a target?"}
    SPLIT -- no --> OCF["OCF.tsv (off-target)"]
    SPLIT -- yes --> OCFON["OCF.ontarget.tsv"]
```

A whole-genome run has no targets, so its `OCF.tsv` counts every fragment.

### Output Files

| File | Fragments | Use |
|------|-----------|-----|
| `{sample}.OCF.tsv` | A panel's off-target fragments; every fragment for WGS | Tissue-of-origin signal free of capture bias |
| `{sample}.OCF.sync.tsv` | As `OCF.tsv` | Per-position detail |
| `{sample}.OCF.ontarget.tsv` | On-target fragments (panel mode only) | A separate, capture-biased population |
| `{sample}.OCF.ontarget.sync.tsv` | As `OCF.ontarget.tsv` | Per-position detail |

Each table is absent when no fragment of its population started or ended in an OCF region, which
can happen although fragments reached the targets, and both are absent when the genome has no OCF
regions (they ship for GRCh37 only): the run says why in its log and in the sample's record
(`ocf_status`, `ocf_ontarget_status`), and an earlier run's copies are removed
([when a variant is absent](../../reference/output-files.md#complete-on-target-off-target-file-inventory)).

!!! tip
    Model `OCF.tsv`. In panel mode it holds the off-target fragments, which capture does not
    bias; `OCF.ontarget.tsv` is a separate population with its own PON baseline. Never mix the
    two in one model.

---

## Clinical Interpretation

### Healthy Plasma Baseline

| Tissue | OCF Value |
|--------|-----------|
| **T-cells (hematopoietic)** | Highest |
| **Liver** | Second highest |
| Other tissues | Near zero |

### Cancer-Specific Patterns

| Cancer Type | Expected OCF Change |
|-------------|---------------------|
| Hepatocellular carcinoma | ↑ Liver OCF |
| Colorectal cancer | ↑ Intestine OCF, ↓ T-cell OCF |
| Lung cancer | ↑ Lung OCF, ↓ T-cell OCF |

### Interpretation Guide

| Pattern | Interpretation |
|---------|----------------|
| ↑ Tissue-specific OCF | Tumor shedding from that tissue |
| ↓ T-cell OCF | Dilution by tumor DNA |
| OCF correlates with tumor fraction | Higher ctDNA → stronger signal |

---

## See Also

- [Input File Formats](../../reference/input-formats.md#region-bed) - Region BED format for `--ocr-input`
- [PON Models](../../reference/pon-models.md) – Tissue baseline models
- [Citation](../../resources/citation.md#ocf) – Sun et al. paper
- [Troubleshooting](../../resources/troubleshooting.md) – hg38 issues
