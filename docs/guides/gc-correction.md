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

Extraction fits one GC model per fragment population: the off-target one, and on a panel the
on-target one. Every feature then weights each fragment by its own population's model
(`gc_correction.rs`, `compute_gcfix_factors`):

1. **Observe.** Each fragment extraction keeps is counted by length bin and GC percent. The bins
   are 5 bp wide from 60 bp, 68 of them, the last holding every length from 395 bp. A fragment's
   GC is its G and C bases over its A, C, G and T bases (an N is neither), rounded to a whole
   percent.
2. **Expect.** The same cells, counted over the fragments the population could have produced:
   the genome's GC reference for the off-target model, the fragments its targets could yield for
   the on-target one ([below](#panel-data-target-regions)).
3. **Fit.** In each length bin, every GC percent where both counts exceed 50 gives a point,
   observed over expected. A bin with fewer than 10 points is not fitted. LOESS smooths the
   points across GC.
4. **Factor.** At each point, the bin's mean ratio over the smoothed ratio. A fragment's weight is
   its cell's factor. A cell without one (too few fragments there, or a length of 400 bp or more)
   weighs 1: those fragments are not corrected.

### LOESS settings

| Parameter | Value | Meaning |
|-----------|-------|---------|
| Fraction | 0.3 | Share of a bin's points each local fit uses |
| Iterations | 3 | Robustness iterations, which down-weight outlying points |
| Delta | 0.01 | A point within this GC distance of the last one fitted is interpolated, not fitted |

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
extraction, and a rerun into it with `--skip-pon` writes the features unscored. In Nextflow the
refusal fails the sample's run-all task: a profile that retries a failed task and then ignores it,
as the institutional one does, extracts the sample again on each retry and then leaves it out, and
the cohort check reports it as `EXPECTED.NO_FINGERPRINT` ([outputs](../nextflow/outputs.md)); its
task log names the population. Rerun it in a samplesheet of its own with `--skip_pon`.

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

`build-gc-reference` counts what the off-target model (below; no feature uses it yet) is fitted
against: at each length, how many windows of its regions hold each number of G and C bases.

```bash
krewlyzer build-gc-reference hg19.fa -o gc/                                          # whole genome
krewlyzer build-gc-reference hg19.fa -o gc/ --assay xs1                              # a bundled assay
krewlyzer build-gc-reference hg19.fa -o gc/ --assay mypanel -T mypanel.targets.bed   # your own targets
```

It writes one file, `{genome}.{assay}.gc_expected.parquet` (`{genome}.wgs.gc_expected.parquet`
without targets), with the columns `length`, `gc` and `expected`. A run looks for it in the data
folder, under `gc/GRCh37/` or `gc/GRCh38/`. The tables for XS1, XS2 and whole genomes on hg19 are
shipped. Each took 2 to 4 minutes on 16 cores.

| Option | Description |
|--------|-------------|
| `-o, --output` | Output directory (required) |
| `-G, --genome` | `hg19` (default), `GRCh37`, `hg38` or `GRCh38` |
| `-A, --assay` | The assay the table is for, as runs name it (default: whole genome) |
| `-T, --target-regions` | Targets BED (default: the assay's bundled one); needs `--assay` |
| `-e, --exclude-regions` | Blacklist BED (default: the genome's bundled one) |

The GC reference that today's factors are fitted against, `ref_genome_GC_{genome}.parquet`, is
shipped for GRCh37 and GRCh38.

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
| `observed` | Fragments extraction counted in the cell |
| `expected` | Expected count: the genome's GC reference (off-target table) or the fragments the targets could yield (`.ontarget` table) |
| `correction_factor` | The fragment's weight: the bin's mean observed/expected ratio over the smoothed ratio at this GC ([How It Works](#how-it-works)) |

---

## GC Correction and the PON

A PON corrects nothing. Each sample is corrected with its own models, and a PON's baselines are
fitted to donors corrected the same way: that is why uncorrected features, or a population
without a model, are not scored against one ([above](#disable-gc-correction)). The same way means
by the same method: a table says nothing of how it was fitted, so a run scored against a PON
refuses tables from an extraction older than the PON's floor, or from one that recorded no
release beside the BED ([Version compatibility](../reference/pon-models.md#version-compatibility)). FSC divides each
channel by the PON's baseline for it, from its `gc_bias` block (`gc_bias_ontarget` on target),
for its `*_log2` columns. FSR divides its short and long counts by the `gc_bias` baselines before
taking their ratio.

---

## Implementation Details

### Rust

- `gc_correction.rs::compute_gcfix_factors` fits one population's model ([How It Works](#how-it-works)).
- `gc_correction.rs::PopulationModels` holds a run's two models; `PopulationModels::weight` gives
  a fragment its population's factor in FSC, FSD, OCF and WPS, and `PopulationModels::factor` in
  mFSD. Region entropy weights every fragment of a run by one table
  (`CorrectionFactors::get_factor`), as [above](#panel-data-target-regions).
- `extract_motif.rs::on_target_expected` counts the on-target model's expected cells, from the
  reference, the targets and the blacklist extraction applied.

### Python Interface

```python
from krewlyzer import _core

# Fit and write one population's factors: extraction does this, and no other step fits one.
# Returns the number of cells written (0, and no file, when none could be fitted).
_core.gc.compute_and_write_gc_factors(
    observations,                  # {(length_bin, gc_percent): count}, from extraction
    expected,                      # the genome's GC reference (a path) for the off-target
                                   # model, or {(length_bin, gc_percent): count} for the
                                   # on-target one: extraction's targets' counts
    "sample.correction_factors",   # base path; the format sets the extension
    output_format="both",   # "tsv", "parquet", or "both"
    compress=True,           # gzip-compress TSV output
)
```

---

## The GC model (not used yet)

!!! note "Written, not used"
    Extraction fits this model for each population and writes it
    ([GC models](../reference/output-files.md#gc-models)). No feature uses it: every feature that
    corrects for GC uses the factors described above.

The model replaces the factors' bins with exact values: a weight for each fragment length and each
GC count.

**The key.** A fragment's cell is its exact length and the number of G and C bases left once 10 bp
are trimmed from each end, in upper or lower case. Another base in that window (an N, say) gives the
fragment no key, and so does a window under 20 bp. The trimmed bases are never read. This is GC
definition version 1. Lengths run from 40 to 1,000 bp.

**What was expected.** The model is fitted against counts of every window of every length in the
regions its fragments were counted over. One rule holds for both: a window or a fragment counts when
it lies on an autosome (chromosomes 1-22), shares no base with an excluded interval and, for the
on-target model, shares at least one with a target. What the off-target model excludes beside the blacklist depends on the run:

- **Whole genome:** the places a 100-base read cannot be placed in, because extraction drops reads
  that match several places. They come from UCSC's tracks: for hg19, 100-base stretches unique with up
  to 2 mismatches (CRG); for hg38, with none (Umap).
- **Panel:** everything within 20,000 bases of a target, because capture reaches past the target's
  end, and the repeats the assay's probes also capture, listed for XS1 and XS2 on hg19. Other targets
  have no such list: their off-target model may take that capture for GC bias, and the log says so.

A saved table of these counts is used only for the reference and regions it was counted for; otherwise
the run counts anew. At each length, only the GC counts holding 99.5% of the windows are fitted: the
support. The fit refuses windows and fragments of two references, told apart by a checksum of the
autosomes' bases.

**The fit.** At each length:

1. The ratio of the fragments' GC distribution to the expected one, over the support.
2. That ratio smoothed over length and GC together, each point a line fitted to its neighbours
   (Gaussian weights, SD 5 bp and 0.02 of GC fraction, nothing beyond 4 SD). A length needs 2,512
   fragments behind it, each neighbour's counted by those weights. One with fewer borrows from more
   neighbours: its SD along length is 10 bp, 15 bp and so on, the first that has enough.
3. A raw weight of one over the smoothed ratio, held between 1/10 and 10. A GC count outside the
   support takes the nearest one inside it.
4. The length's weights divided by their mean over its fragments, so the weights do not change its
   total. For a length that borrows, the mean is over the fragments behind it: its own few would
   pull their weights back to 1. Its total can move a little.

**What it refuses.** Below 100,000 fragments, the default minimum, there is no model, and a
fragment without a key, or outside the model, has no weight; it is never 1. The model reports the
share of weight taken from the support's edge or held at the cap, the share of fragments at lengths
that borrowed, and the fragments it could not key or place. For each length it holds the SD used and
the fragments behind it. A saved model names its genome, reference checksum, regions, support, trim,
GC definition, fit version (2) and fit settings. One without them, with another GC definition, or
whose rows contradict each other is not loaded.

---

## When to Disable

Disable GC correction (`--no-gc-correct`) only to see uncorrected signal, for instance what the
correction changes. Uncorrected features cannot be scored against a PON
([above](#disable-gc-correction)). Otherwise **keep correction enabled** (the default).
