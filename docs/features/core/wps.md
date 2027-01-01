# Windowed Protection Score (WPS)

**Command**: `krewlyzer wps`

!!! info "Plain English"
    WPS measures how well nucleosomes protect DNA from cutting.
    Healthy cfDNA shows a regular ~190bp spacing pattern.
    Cancer disrupts this pattern - **lower `nrl_quality` = more tumor burden**.

    **Quick metric**: `nrl_quality > 0.7` = healthy, `< 0.5` = potentially abnormal

---

## Purpose
Computes ML-ready nucleosome and transcription factor protection profiles from cfDNA fragments around genomic anchors (TSS, CTCF sites) and global chromatin metrics from Alu elements.

---

## Biological Context

### What is WPS?

When DNA wraps around a nucleosome, the histone core **protects** ~147bp from enzymatic digestion. In cfDNA, fragments that span a nucleosome are "protected" (whole), while fragments that end at nucleosome boundaries are "fragmented" (cut).

**WPS Formula:**

$$
\text{WPS} = \text{Fragments}_{\text{spanning}} - \text{Fragments}_{\text{ending}}
$$

| WPS Value | Meaning | Biological Interpretation |
|-----------|---------|---------------------------|
| **Positive** | Protected | Nucleosome present (stable chromatin) |
| **Zero** | Balanced | Transition zone |
| **Negative** | Fragmented | Open chromatin (accessible DNA) |

### Dual-Stream Processing

Krewlyzer separates fragments into two biological signals:

| Stream | Window | Fragment Size | Weight | Biological Signal |
|--------|--------|---------------|--------|-------------------|
| **WPS-Nuc** | ±60 bp (121 bases) | [160-175bp] | 1.0 (primary) | **Nucleosome positioning** |
| | | [120-159] ∪ [176-180bp] | 0.5 (secondary) | Flanking nucleosomes |
| **WPS-TF** | ±8 bp (17 bases) | [35-80bp] | 1.0 | **Transcription factor footprints** |

The tiered weights for nucleosome fragments prioritize "perfect" mono-nucleosome sizes (~167bp) over edge cases.

**Coordinate convention.** The protection window at position *x* is the `2p + 1`
bases `[x − p, x + p]`, symmetric about *x* — 121 bases for WPS-Nuc, 17 for
WPS-TF. A fragment *spans* *x* when the whole window lies inside it, and *ends*
in it when its first or last base does. Fragments are read from the BED as
0-based half-open `[start, end)`, and a fragment of *L* bases contributes
exactly *L* bases of coverage.

Every term is symmetric about the fragment's own midpoint. That is what makes
plus- and minus-strand profiles comparable after minus-strand anchors are
reversed. Through 0.9.2 the fragment start was taken as 1-based against a
0-based window, so each fragment sat one base right, lost its first base of
coverage, and had endpoint windows one base narrow (#83).

### Python/Rust Architecture

```mermaid
flowchart TB
    subgraph "Python (CLI)"
        CLI["wps.py"] --> UP["unified_processor.py"]
        UP --> ASSETS["AssetManager"]
    end
    
    subgraph "Rust Backend (Parallel)"
        UP --> RUST["_core.run_unified_pipeline()"]
        RUST --> GC["GC correction"]
        GC --> WPS_NUC["WPS foreground<br/>(par_iter over regions)"]
        RUST --> WPS_BG["WPS background (Alu)"]
    end
    
    subgraph "Python (Post-processing)"
        WPS_NUC --> PROC["wps_processor.py"]
        WPS_BG --> PROC
        PROC --> SMOOTH["Savitzky-Golay smoothing"]
        SMOOTH --> FFT["FFT periodicity (Rust)"]
        FFT --> PON["PON z-scores"]
        PON --> OUT["WPS.parquet"]
    end
```

!!! tip "Performance"
    Region-level parallelization via Rayon `par_iter()` enables efficient multi-core processing of anchor regions.

---

## Foreground vs Background

WPS generates **two complementary outputs** that capture different biological scales:

### Foreground (`sample.WPS.parquet`)

**What it is**: High-resolution WPS profiles around specific genomic anchors (TSS, CTCF sites).

**Why it matters**: Gene promoters and CTCF sites have characteristic nucleosome patterns:
- **Active promoters**: Nucleosome-depleted region (NDR) upstream of TSS
- **Silent promoters**: Packed nucleosomes across TSS
- **CTCF sites**: Sharp nucleosome boundaries (insulator function)

**ML use**: These 200-bin vectors are gene-specific signatures. Comparing them across cancer types reveals tissue-of-origin and tumor-specific disruptions.

```
                          TSS
                           |
    ←───── -1kb ─────      ↓      ───── +1kb ─────→
    [bin 0] ... [bin 99] [100] [bin 101] ... [bin 199]
```

### Background (`sample.WPS_background.parquet`)

**What it is**: Stacked WPS profiles from ~770,000 Alu elements across the genome, of raw fragment
counts: no GC weight is applied.

Each Alu contributes a **2000bp** window — the ~300bp Alu body plus 850bp of
flank on each side. The flank matters: the nucleosome repeat length being
measured is ~190bp, so a profile covering only the Alu body spans ~1.5 repeats
and cannot resolve that period at all. The 2000bp window spans ~10 repeats.

**Why Alu elements?**

1. **Ubiquitous**: Alu elements are everywhere (~11% of human genome)
2. **Consistent size**: ~300bp (perfect for 2-nucleosome periodicity)
3. **No gene bias**: Not restricted to specific genes or pathways
4. **Robust signal**: Stacking 770K elements averages out noise

**What it measures**: When you stack all Alu WPS profiles, a **periodic wave** emerges at ~190bp (nucleosome repeat length). This periodicity reflects **global chromatin health**:

| Periodicity | Meaning | Cancer Implication |
|-------------|---------|-------------------|
| **Strong (~190bp)** | Regular nucleosome spacing | Healthy chromatin |
| **Weak/disrupted** | Irregular chromatin | Tumor burden, genomic instability |

**Hierarchical Groups**:
- `Global_All`: All Alu (highest SNR, best for QC)
- `Family_AluY/S/J`: Subfamily ages (~15M / ~35M / ~65M years)
- `Chr1_All` ... `ChrY_All`: Per-chromosome (CNV context)

---

## Post-Processing: Smoothing and FFT

### Savitzky-Golay Smoothing

**Purpose**: Reduce high-frequency noise while preserving peak shapes.

**How it works**: Fits a polynomial (order=3) to sliding windows (size=11) and uses the fitted value. Unlike moving average, it preserves peak heights and widths. A bin with no base -- in a window cut short by a chromosome start -- is NaN and is left out: each run of bins with a value is smoothed on its own, so no NaN spreads into a measured bin.

| Column | Description |
|--------|-------------|
| `wps_nuc_smooth` | Smoothed nucleosome profile |
| `wps_tf_smooth` | Smoothed TF profile |

**When to use**: Always use smoothed columns for visualization. Raw columns for debugging.

### FFT Periodicity Extraction

**Purpose**: Quantify the ~190bp nucleosome repeat length (NRL) from Alu stacking.

**How it works**:
1. **Detrend**: Remove linear trends from stacked profile
2. **Normalize**: Z-score to make amplitude comparable across samples
3. **Window**: Apply Hann window to reduce spectral leakage
4. **FFT**: Zero-pad (8x) and find the dominant frequency in the 140-250bp band
5. **SNR**: Compare peak amplitude to background

| Column | Description |
|--------|-------------|
| `nrl_period_bp` | Detected nucleosome repeat length |
| `nrl_amplitude` | FFT amplitude at dominant frequency |
| `nrl_snr` | Signal-to-noise ratio (peak vs background) |
| `nrl_quality` | 0-1 quality score (SNR/3, capped) |

**Expected values**:
- Healthy samples: NRL ~190bp, quality > 0.7
- Cancer samples: NRL shifted, quality < 0.5

---

## Usage

```bash
# Basic (auto-loads bundled assets)
krewlyzer wps -i sample.bed.gz -o output/ --genome hg38

# With explicit background override
krewlyzer wps -i sample.bed.gz -o output/ --background custom_alu.bed.gz

# Panel data (MSK-ACCESS): the assay's own targets, or any capture BED
krewlyzer wps -i sample.bed.gz -o output/ --assay xs2
krewlyzer wps -i sample.bed.gz -o output/ --target-regions panel_targets.bed
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file (output from extract) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--wps-anchors` | | PATH | | WPS anchors BED (TSS+CTCF), in place of the bundled genome-wide one. With targets, a file whose anchors all have one within reach is refused: the main table would be empty |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for bundled assets |
| `--target-regions` | `-T` | PATH | | Panel capture BED: splits the anchors and the fragments ([below](#on-a-panel-one-population-per-table)) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--background` | `-B` | PATH | | Background Alu BED for hierarchical stacking |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--pon-model` | `-P` | PATH | | PON model for z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--empty` | | FLAG | False | Include regions with no coverage |
| `--gc-correct` | | FLAG | True | Apply GC bias correction |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |


---

## On a Panel: One Population per Table

With targets (`--target-regions`, or the ones bundled for `--assay`), each anchor belongs to exactly
one table, and each table counts one population of fragments:

| File | Anchors | Fragments |
|------|---------|-----------|
| `{sample}.WPS.parquet` | No target within reach: nearly all of the genome-wide set | Off-target |
| `{sample}.WPS.panel.parquet` | A target within reach: a few hundred for MSK-ACCESS | On-target (at least one base on a target) |

The run logs how many anchors went to each. An anchor no fragment of its table covers has no row, as
in a WGS run: a panel anchor whose window ends 180 to 239 bp from the nearest target never has one,
since a fragment's protection window reaches it and the fragment itself does not. Without targets (WGS, or `--skip-target-regions`) every
anchor and every fragment is in `WPS.parquet`, and there is no panel table, whatever the assay.

**Reach** is how far past a target an on-target fragment can change the score: the longest
fragment a stream counts, sharing one base with the target, plus its last base's half-window.

| Stream | Longest fragment | Half-window | Reach |
|--------|:---:|:---:|:---:|
| Nucleosome | 180 bp | 60 bp | 239 bp |
| TF | 80 bp | 8 bp | 87 bp |

An anchor goes to the panel table when a target lies within its ±1,000 bp window plus the
nucleosome reach. In the main table its bins near the target would lose the fragments that also
touch the target, by construction.

**Only the reachable bins of a panel anchor are measured.** `reachable_nuc` and `reachable_tf` say
which: 1 where a target base lies within the stream's reach of the bin. The rest have no
WPS (NaN, not 0: a 0 there would be the capture design, alike in every sample), and the baselines,
z-scores, amplitude and shape read the others alone.

!!! tip
    Model `WPS.parquet` for the genome-wide signal, which capture does not shape. Compare
    `WPS.panel.parquet` only between samples of one panel: its reach follows from the targets.

## Output Files

### Foreground: `sample.WPS.parquet`

Per-region profiles centered on TSS/CTCF anchors (±1kb, 200 bins × 10bp).

| Column | Type | Description |
|--------|------|-------------|
| `region_id` | string | Anchor identifier |
| `chrom` | string | Chromosome |
| `center` | int64 | Anchor center position |
| `strand` | string | +/- strand |
| `region_type` | string | TSS/CTCF |
| `wps_nuc` | float32[200] | Nucleosome WPS profile, Savitzky-Golay smoothed |
| `wps_tf` | float32[200] | TF WPS profile, Savitzky-Golay smoothed |
| `prot_frac_nuc` | float32[200] | Protection fraction (nuc) |
| `prot_frac_tf` | float32[200] | Protection fraction (TF) |
| `local_depth` | float32 | Local fragment coverage |
| `reachable_nuc`, `reachable_tf` | int8[200] | `WPS.panel.parquet` only: 1 where an on-target fragment can reach the bin |

!!! note "Strand Correction"
    All profiles are strand-corrected.

    - Genes on `+` strand are stored 5' → 3'
    - Genes on `-` strand are **reversed** so they are also 5' → 3'
    - **Result**: Bin 100 is always the TSS, and Bin 110 is always "+100bp downstream", regardless of gene orientation.

#### PON-Normalized Columns

With `--pon-model`, each table gains the per-bin `wps_nuc_z`, and the amplitude, shape and phase
columns with their z-scores
([column reference](../../reference/output-files.md#wps-windowed-protection-score)). See
[PON Models](../../reference/pon-models.md#wps-baseline-wps_baseline) for the baselines.

### Background: `sample.WPS_background.parquet`

Hierarchical stacking of ~770K Alu elements into 29 groups. On a panel the stack is off-target: an
element with a target within reach of its window (its body and 850 bp a side) is left out, about
0.15% of them for MSK-ACCESS, and the run logs how many. The stack weighs every fragment alike, so
the captured ones at those few elements made up an estimated 59% (`xs1`) and 24% (`xs2`) of it.

| Column | Type | Description |
|--------|------|-------------|
| `group_id` | string | Group name (e.g., Global_All, Chr1_H, AluJb) |
| `stacked_wps_nuc` | float32[200] | Stacked nucleosome profile |
| `stacked_wps_tf` | float32[200] | Stacked TF profile |
| `alu_count` | int64 | Fragment-element overlaps counted in the group |
| `nrl_bp` | float32 | Nucleosome Repeat Length in bp (expected ~190bp) |
| `nrl_deviation_bp` | float32 | **NEW**: Absolute deviation from expected 190bp |
| `periodicity_score` | float32 | Raw SNR-based quality score (0-1) |
| `adjusted_score` | float32 | **NEW**: periodicity_score × deviation_penalty |

!!! note "NRL Deviation Scoring"
    The `adjusted_score` penalizes samples with abnormal NRL values.
    A sample with strong periodicity but wrong NRL (e.g., 170bp instead of 190bp) will have lower `adjusted_score`.

$$
\text{adjusted_score} = \text{periodicity_score} \times \max\left(0, 1 - \frac{|\text{nrl_bp} - 190|}{50}\right)
$$

---

## WGS vs Panel Data (MSK-ACCESS)

| Aspect | WGS | Panel (MSK-ACCESS) |
|--------|-----|-------------------|
| **Foreground coverage** | All regions | Sparse off-target |
| **Tables** | `WPS.parquet`, every fragment | `WPS.parquet` off-target, `WPS.panel.parquet` on-target |
| **Background Alu** | Full stacking | Off-target, without the elements near a target |
| **Best ML features** | Gene-specific vectors | Global periodicity metrics |

**Key insight**: Background Alu stacking works for panels because Alu elements are genome-wide, not restricted to capture regions.

---

## ML Feature Summary

### From Foreground
- Gene-specific nucleosome disruption patterns
- TF binding footprints at promoters
- Tissue-of-origin signatures

### From Background
- **Global tumor burden**: Loss of periodicity correlates with tumor fraction
- **Subfamily ratios**: `Family_AluY / Family_AluJ` → Tissue context
- **Per-chromosome**: Chromatin disruption → CNV context

---

## References

!!! quote "Reference"
    Snyder et al. (2016). Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell*, 164(1-2), 57-68.

## See Also

- [Input File Formats](../../reference/input-formats.md#wps-anchors) - WPS anchors BED6 format for `--wps-anchors`
- [PON Models](../../reference/pon-models.md) - Building and using PON
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues
