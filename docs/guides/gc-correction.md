# GC Bias Correction

GC content bias is a major source of variability in cfDNA sequencing. Krewlyzer implements LOESS-based correction in Rust for high performance.

## Why GC Correction?

DNA fragments with extreme GC content (very AT-rich or GC-rich) are under-represented due to:

1. **PCR amplification bias** - GC-rich regions amplify less efficiently
2. **Sequencing bias** - Certain GC ranges have lower quality scores
3. **Capture bias** - Hybridization efficiency varies with GC

Without correction, fragment counts are confounded by GC content, obscuring biological signal.

---

## How It Works

### LOESS Regression

Krewlyzer uses **Locally Estimated Scatterplot Smoothing (LOESS)** to model the relationship between GC content and fragment count:

```
For each fragment type (short, intermediate, long):
1. Bin fragments by GC content (0.00-1.00 in 0.01 steps)
2. Fit LOESS curve: count = f(gc)
3. Compute correction factor: factor[gc] = median(count) / loess_fit[gc]
4. Apply: corrected_count = raw_count × factor[gc]
```

### Configuration

| Parameter | Default | Description |
|-----------|---------|-------------|
| LOESS fraction | 0.3 | Fraction of data for local fitting |
| LOESS iterations | 3 | Robustness iterations |
| Delta | 0.01 | Smoothing delta |

---

## Fragment Length Bins

GC correction is applied per fragment length bin (17 bins, 20bp width):

| Bin | Range | Fragment Type |
|-----|-------|---------------|
| 0 | 60-79bp | Ultra-short |
| 1 | 80-99bp | Ultra-short |
| 2-4 | 100-159bp | Short |
| 5-7 | 160-219bp | Intermediate |
| 8-16 | 220-400bp | Long |

---

## Usage

### Automatic (Default)

GC correction is **enabled by default** for most tools:

```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/
# Generates: sample.correction_factors.tsv
```

### Disable GC Correction

```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o output/ --no-gc-correct
krewlyzer fsc -i sample.bed.gz --no-gc-correct -o output/
```

`run-all --no-gc-correct` fits no factor table and corrects no stage, mFSD included, which
takes the feature pass's tables. A BED it reuses keeps the tables an earlier run fitted beside
it, and none is used. `extract --no-gc-correct` writes no factor table and the same BED as with
correction on (the blacklist and the assay's targets still apply), so a tool run on it has
nothing to correct with. The sample's record names each population's table as
`none:gc correction disabled` ([`gc_factors_*`](../reference/output-files.md)), and a later
single tool that would correct with a table is refused. run-all rerun into the folder with
correction on extracts the BED again if it was extracted without it, to fit its tables: reused, it
had none, and every stage ran uncorrected. A BED that keeps the tables an earlier corrected run
fitted is reused, and corrects with them, when that run was this one's code; one made by another
commit is extracted again, and its tables fitted again.

Every PON's baselines are fitted to GC-corrected donors, so `--no-gc-correct` with a PON is
refused before any work: uncorrected features z-scored against them would carry the sample's GC
bias as signal. Add `--skip-pon` to write them unscored. Under run-all that leaves nothing
scored. The single `motif` and `region-mds` tools take no GC option, and what they write nothing
GC-weights, so over a folder `extract --no-gc-correct` wrote they still z-score against a PON.

So is a population without a model, with correction on: a panel whose on-target fragments are
too few to fit one runs them uncorrected, and run-all, the tools on the unified pipeline and
`region-entropy` refuse a PON for it, naming the population. run-all refuses after extraction,
the first moment the models are known, and before any table is scored; the folder keeps the
extraction, and a rerun into it with `--skip-pon` writes the features unscored.

In Nextflow, `--gc_correct false` passes `--no-gc-correct` to run-all, or to `extract` and every
tool that takes it in tool-level mode, and needs `--skip_pon`: without it the pipeline stops at
launch, since an assay loads its bundled PON unasked.

### Using Pre-computed Factors

```bash
# mFSD can use the tables from extract. It computes each fragment's GC from the
# reference, so the reference is required with them. On a panel, give both tables and
# the targets: each fragment is weighted by its own population's table.
krewlyzer mfsd -i sample.bam -V variants.vcf -g reference.fa \
    --correction-factors output/sample.correction_factors.tsv \
    --correction-factors-ontarget output/sample.correction_factors.ontarget.tsv \
    --target-regions targets.bed \
    -o output/
```

---

## Per-Tool GC Correction

| Tool | GC Option | Source | Notes |
|------|-----------|--------|-------|
| **run-all** | `--gc-correct` | Computes factors | Every stage below follows it, mFSD included |
| **extract** | `--gc-correct` | Computes factors | Generates `.correction_factors.tsv` |
| **FSC** | `--gc-correct` | From extract | Via `run_unified_pipeline` |
| **FSR** | `--gc-correct` | From extract | Via `run_unified_pipeline` |
| **FSD** | `--gc-correct` | From extract | Via `run_unified_pipeline` |
| **WPS** | `--gc-correct` | From extract | Via `run_unified_pipeline` |
| **OCF** | `--gc-correct` | From extract | Via `run_unified_pipeline` |
| **Region Entropy** | `--gc-correct` | From extract | TFBS/ATAC fragment weighting |
| **Region MDS** | | N/A | Uses raw motif counts (no GC correction) |
| **mFSD** | `--correction-factors`, `--correction-factors-ontarget` | From extract, named | Each fragment by its population's table; run-all passes both |
| **motif** | N/A | N/A | No GC correction |
| **UXM** | N/A | N/A | No GC correction |

### Panel Data (--target-regions)

When `--target-regions` is provided to `extract`:
- Two GC models: the off-target one from **off-target** fragments only, so capture bias does not
  enter it, and the on-target one from on-target fragments
- Each is fitted against its own expected counts: the off-target model against the genome's GC
  reference, the on-target model against the fragments its targets could yield (below)
- Generates both `.correction_factors.*` (off-target) and `.correction_factors.ontarget.*` (on-target), in the run's `--output-format`
- Each fragment is corrected with its own population's table in every table of the unified
  pipeline (FSC, FSR, FSD, OCF, WPS, panel WPS): an on-target fragment with the on-target one,
  any other with the off-target one. Gene FSC and the panel TFBS and ATAC sites use the on-target
  table for all their fragments, the genome-wide TFBS and ATAC the off-target one
- No table stands in for another: a population without its table runs uncorrected wherever its
  fragments are counted, and is not scored against a PON (below)

**What each model is fitted against.** A model's factors are its observed counts over its
expected counts, by length bin and GC. The targets' GC is not the genome's, so the on-target
model's expected counts are the fragments extraction could have counted on-target: for each
length bin, at its midpoint length, every fragment that overlaps a target, lies inside its contig
and misses the blacklist, at extraction's own GC. Fitted against the genome-wide reference
instead, the on-target model took the targets' own GC composition for bias and removed it too; on
the PON donors' panels that inverted the on-target GC bias rather than flattening it. Fitted
against its targets, it corrects capture's GC bias and leaves their composition alone.

**Which table a feature uses.** Every consumer finds its table through one resolver
(`core.gc_assets.resolve_gc_factors`): beside the BED only, where extraction wrote it with the
BED's fragments; Parquet, then `.tsv.gz`, then `.tsv`. TSV keeps full precision, so all three carry identical
factors and GC correction does not depend on the output format. Each sample's metadata records
the kind of table each population corrects with (`gc_factors_offtarget`, `gc_factors_ontarget`).

**Only extraction fits a table.** When it fitted no off-target table (a panel whose targets hold
almost every fragment), or the table is not beside the BED, no feature step fits one: run-all, the
tools on the unified pipeline (`fsc`, `fsr`, `fsd`, `wps`, `ocf`) and `region-entropy` run the
features that correct with it uncorrected, and warn, saying whether re-extracting can give one; a
single tool whose sample record names a table stops instead (below). A panel with no on-target
table runs its on-target fragments uncorrected in every table, never with the off-target one,
and warns. Extraction records it (`gc_correction_applied_offtarget=False`). Extraction never goes on
without a table it could not write, or without the genome's GC reference: either fails it, and a
rerun's earlier files stay as they were ([extract](../features/core/extract.md)). A table
that cannot be read stops the run before any feature that corrects with it is computed. A table
elsewhere, such as in the folder a tool writes to, is never used: it may be another extraction's.
Nor is one beside the BED when extraction's record says it wrote none
(`gc_correction_computed=False`): a feature step of an earlier build fitted it there, under
extraction's name. With no record beside the BED, as in a `build-pon --keep-sample-outputs` cache
kept by 0.9.2 or earlier, the table there is used, whatever wrote it. `build-pon` refuses a donor without extraction's table,
from a BAM or a BED, and stops; with `--allow-failures` it leaves the donor out. It refuses a
donor recorded as corrected with a table extraction did not write, by the record in a
`--from-outputs` folder or beside a BED.gz donor.

**Extraction records the choice, and every tool holds to it.** `extract`, run-all and `build-pon`
from a BAM write each population's choice into `{sample}.metadata` (`gc_factors_*`,
`gc_correction_applied_*`), found by the same resolver beside the BED they wrote, before any feature
is computed. A single tool never writes these fields. One whose tables differ from the record's (a
table on one side only, or two kinds) exits 1 before writing anything, as `wps --no-gc-correct`
does over a corrected extraction, or `wps` once the table is removed; rerun it with the GC setting
the record names, restore the table, or use a fresh output folder. Two runs without a table agree,
whatever the reasons. A tool compares only the tables it corrects with: over a panel's targets
both, since its on-target fragments are corrected with the on-target one; otherwise the
off-target one. A record without these fields, as 0.9.x wrote, stays without them, and `build-pon`
refuses it, in a `--from-outputs` folder or beside a BED.gz donor.

So `gc_correction_applied_*` says how a population's features are corrected by run-all, the tools
on the unified pipeline and `region-entropy`, with one exception: the single `mfsd` corrects with
whatever `--correction-factors` and `--correction-factors-ontarget` name, which the record does not
describe.

!!! warning "0.9.x cohorts"
    Up to 0.9.2, panel WPS, every TFBS and ATAC table, and gene FSC looked only for a plain
    `.tsv` factor table. Runs with `--output-format parquet`, or with `--compress` (the Nextflow
    default), write none, so those features ran **without GC correction**, while PON donors
    (built with TSV forced) were corrected. Gene FSC was uncorrected for samples and donors
    alike. Re-run those cohorts; `build-pon --from-outputs` refuses sample directories from
    before the fix.

---

## Building GC Reference Assets

The `build-gc-reference` command pre-computes reference GC data:

```bash
# Standard (WGS) mode
krewlyzer build-gc-reference hg19.fa -o data/gc/ -e hg19-blacklist.bed

# Panel mode (generates both WGS and on-target assets)
krewlyzer build-gc-reference hg19.fa -o data/gc/ -T msk_targets.bed
```

### Output Files

| Mode | File | Description |
|------|------|-------------|
| Standard | `valid_regions_{genome}.bed.gz` | 100kb bins for GC estimation |
| Standard | `ref_genome_GC_{genome}.parquet` | Expected fragment counts |
| Panel | `valid_regions_{genome}.ontarget.bed.gz` | Bins overlapping targets |
| Panel | `ref_genome_GC_{genome}.ontarget.parquet` | Expected counts over the 100 kb bins that overlap targets; no model is fitted against it (the on-target model is fitted against its targets at extraction) |

### Options

| Option | Description |
|--------|-------------|
| `-o, --output` | Output directory (required) |
| `-e, --exclude-regions` | Blacklist BED to exclude |
| `-T, --target-regions` | Target BED for panel mode |
| `--bin-size` | Bin size in bp (default: 100kb) |
| `-n, --genome-name` | Genome name (default: from FASTA) |

## Correction Factors File

The `extract` command generates `{sample}.correction_factors.tsv` (or `.tsv.gz` with `--compress`):

```tsv
length_bin_min	length_bin_max	gc_percent	observed	expected	correction_factor
75	80	36	53	1281884	1.0000
75	80	39	56	1259020	1.0000
...
```

| Column | Description |
|--------|-------------|
| `length_bin_min` | Fragment length bin lower bound (bp) |
| `length_bin_max` | Fragment length bin upper bound (bp) |
| `gc_percent` | GC content percentage (0–100) |
| `observed` | Raw fragment count |
| `expected` | Expected count: the genome's GC reference (off-target table) or the fragments the targets could yield (`.ontarget` table) |
| `correction_factor` | `expected / observed` — multiply raw counts by this |

---

## PON-based Hybrid Correction

When a PON model is provided, correction uses a **hybrid approach**:

```mermaid
flowchart LR
    obs[Observed Counts] --> pon[PON Correction]
    pon --> |"observed / pon_expected"| res[Residual LOESS]
    res --> |"pon_corrected / residual"| final[Final Counts]
```

**Algorithm:**
1. **PON correction**: Divide by assay-specific expected coverage
2. **Residual LOESS**: Fit sample-specific residual bias
3. **Final**: Divide PON-corrected counts by residual

This removes both assay-wide and sample-specific GC effects.

---

## Implementation Details

### Rust Module: `gc_correction.rs`

Key structures:

```rust
/// Fragment length bins (17 bins, 60-400bp)
pub struct LengthBin(u8);

/// GC correction factors lookup
pub struct CorrectionFactors {
    factors: HashMap<(LengthBin, u8), f64>,
    stats: HashMap<(LengthBin, u8), CorrectionBinStats>,
}

/// Apply LOESS-based correction
pub fn correct_gc_bias(
    gc_values: &[f64],
    counts: &[f64],
    config: Option<GcCorrectionConfig>
) -> Result<Vec<f64>>
```

### Python Interface

```python
from krewlyzer import _core

# Fit and write a sample's correction factors: extraction does this, and no other step fits one.
# Returns the number of bins written (0, and no file, when none could be fitted).
_core.gc.compute_and_write_gc_factors(
    observations,                  # {(length_bin, gc_percent): count}, from extraction
    "ref_genome_GC_hg19.parquet",  # the genome's GC reference
    "sample.correction_factors",   # base path; the format sets the extension
    output_format="both",   # "tsv", "parquet", or "both"
    compress=True,           # gzip-compress TSV output
)
```

---

## When to Disable

Disable GC correction (`--no-gc-correct`) when:

- Comparing raw signal across samples with known GC differences
- Validating uncorrected patterns
- Working with very small regions where LOESS may be unstable

For most applications, **keep correction enabled** (default).
