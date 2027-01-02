# GC Bias Correction

How often a cfDNA fragment is sequenced depends on its GC content. Krewlyzer fits that dependence for
each sample, by exact fragment length and GC count, and weights each fragment by it.

## Why GC Correction?

DNA fragments with extreme GC content (very AT-rich or GC-rich) are under-represented due to:

1. **PCR amplification bias** - GC-rich regions amplify less efficiently
2. **Sequencing bias** - Certain GC ranges have lower quality scores
3. **Capture bias** - Hybridization efficiency varies with GC

Short and long fragments are affected differently. Without correction, a count or a size ratio carries
the library's GC bias beside the biology.

---

## How It Works

Extraction fits one GC model for each population of the sample's fragments and writes it beside the
BED ([GC models](../reference/output-files.md#gc-models)): one for a whole genome; for a panel, one for
the off-target fragments and one for the on-target ones. A feature then counts each fragment as its
weight, not as 1, from its own population's model.

**The key.** A fragment's cell is its exact length and the number of G and C bases left once 10 bp
are trimmed from each end, in upper or lower case. Another base in that window (an N, say) gives the
fragment no key, and so does a window under 20 bp. The trimmed bases are never read. This is GC
definition version 1. Lengths run from 40 to 1,000 bp. The BED's fifth column holds the count.

**What was expected.** The model is fitted against counts of every window of every length in the
regions its fragments were counted over. One rule holds for both: a window or a fragment counts when
it lies on an autosome (chromosomes 1-22), shares no base with an excluded interval and, for the
on-target model, shares at least one with a target. What the off-target model excludes beside the
blacklist depends on the run:

- **Whole genome:** the places a 100-base read cannot be placed in, because extraction drops reads
  that match several places. They come from UCSC's tracks: for hg19, 100-base stretches unique with up
  to 2 mismatches (CRG); for hg38, with none (Umap).
- **Panel:** everything within 1,000 bases of a target, because capture reaches past the target's
  end, and the repeats the assay's probes also capture, listed for XS1 and XS2 on hg19. Other targets
  have no such list: their off-target model may take that capture for GC bias, and the log says so.

These regions decide what a model is fitted on, not what it weights: a fragment on chromosome X or near
a target gets its weight from the same model. Captured repeats are the one exception.

**Captured repeats.** Off target, a fragment that shares a base with a repeat on the assay's list counts
as 1 in every GC-weighted value. The probes pulled it in, so its number says more about the capture than
about GC, and the off-target model, fitted on other DNA, does not describe it. The BED's sixth column
marks these fragments, on all chromosomes. On target they are weighted like any other.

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

**What has no weight.** A population needs a number of fragments in its regions for a model: 25,000
for a whole genome or for a panel's off-target fragments, 100,000 for the on-target ones. With a
model, a fragment without a key, or of a length outside it, has no weight: it is left out of every
GC-weighted value, never counted as 1 (off target on a captured repeat it is). mFSD's raw counts
still hold it, and the sample's record says how many there were (`gc_unweighted_fragments_*`).

**What a model says of itself.** The share of weight taken from the support's edge or held at the cap,
the share of fragments at lengths that borrowed, and, for each length, the SD used and the fragments
behind it. It names its genome, reference checksum, regions, support, trim, GC definition, fit version
(2) and fit settings; the hash of these is what the sample's record holds. A file without them, with
another GC definition, or whose rows contradict each other is not loaded.

---

## Usage

### Automatic (Default)

GC correction is **enabled by default**:

```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/
# Generates: sample.gc_model.parquet
```

### Disable GC Correction

```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o output/ --no-gc-correct
krewlyzer fsc -i sample.bed.gz --no-gc-correct -o output/
```

`run-all --no-gc-correct` fits no model and corrects no stage, mFSD included. A BED it reuses keeps the
models an earlier run fitted beside it, and none is used. `extract --no-gc-correct` writes no model and
the same BED as with correction on (the blacklist and the assay's targets still apply), so a tool run
on it has nothing to correct with. The record of a sample extracted so names each model as `none:gc
correction disabled` ([`gc_model_*`](../reference/output-files.md#metadata-tsv)), and a later single tool
that would correct with one is refused. run-all rerun into the folder with correction on extracts the
BED again if it was extracted without it, to fit its models. A BED that keeps the models an earlier
corrected run fitted is reused, and corrects with them, when that run was this one's code; one made by
another commit is extracted again, and its models fitted again.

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

### mFSD on Its Own

```bash
# mFSD reads the BAM, so it is given extract's models by name. It counts each fragment's GC
# from the reference, so the reference is required with them. On a panel, give both models
# and the assay, which finds its targets and its list of captured repeats: each fragment is
# weighted by its own population's model, and an off-target one on such a repeat counts as 1.
# For targets of your own, give --target-regions instead.
krewlyzer mfsd -i sample.bam -V variants.vcf -g reference.fa \
    --gc-model output/sample.gc_model.parquet \
    --gc-model-ontarget output/sample.gc_model.ontarget.parquet \
    --assay xs1 \
    -o output/
```

---

## Per-Tool GC Correction

| Tool | GC option | Models | Notes |
|------|-----------|--------|-------|
| **run-all** | `--gc-correct` | Fits them | Every stage below follows it, mFSD included |
| **extract** | `--gc-correct` | Fits them | Writes `.gc_model.parquet` and, for a panel, `.gc_model.ontarget.parquet` |
| **FSC**, **FSR**, **FSD**, **WPS**, **OCF** | `--gc-correct` | extract's, beside the BED | Via `run_unified_pipeline`. `WPS_background` is stacked from raw counts |
| **Region Entropy** | `--gc-correct` | extract's, beside the BED | TFBS and ATAC |
| **mFSD** | `--gc-model`, `--gc-model-ontarget` | extract's, named | Keeps raw counts beside the weighted ones; run-all passes both models |
| **Region MDS**, **motif**, **UXM** | N/A | N/A | Raw counts |

### Panel Data (--target-regions)

A panel's two populations never share a model. An on-target fragment is weighted by the on-target one,
any other by the off-target one, in every table: FSC, FSR, FSD, OCF, WPS and panel WPS. Gene FSC and
the panel TFBS and ATAC tables hold on-target fragments only, so they use the on-target model
throughout, and the genome-wide TFBS and ATAC the off-target one.

The on-target model is fitted against the windows that overlap a target. The targets' GC is not the
genome's: fitted against the genome, the model would take the targets' own GC composition for bias and
remove it too. Fitted against its targets, it corrects capture's GC bias and leaves their composition
alone.

A population without a model runs uncorrected wherever its fragments are counted, never with the other
population's model, and is not scored against a PON (above).

### Which Model a Feature Uses

**One lookup.** Every feature finds its models through `core.gc_assets.resolve_gc_models`: beside the
BED only, where extraction wrote them with the BED's fragments. They are Parquet whatever
`--output-format` says, so GC correction does not depend on it. A model elsewhere, such as in the folder
a tool writes to, is never used: it may be another extraction's.

**Only extraction fits one.** When a population has none, no feature step fits one: extract, run-all and
the tools warn once for each population, with the reason, and count its fragments uncorrected. A model
that cannot be read, or whose hash is not the one the record beside the BED names, stops the run before
any feature is computed. Extraction never goes on without a model it could not write, or without a
bundled list its regions need: either fails it, and a rerun's earlier files stay as they were
([extract](../features/core/extract.md)). `build-pon` refuses a donor without extraction's models, from
a BAM or a BED, and stops; with `--allow-failures` it leaves the donor out.

**Extraction records the choice, and every tool holds to it.** `extract`, run-all and `build-pon` from a
BAM write the hash of each population's model into `{sample}.metadata` (`gc_model_*`), or
`none:<reason>`, before any feature is computed. A single tool never writes these fields. One whose models
differ from the record's exits 1 before writing anything, as `wps --no-gc-correct` does over a corrected
extraction, or `wps` once the model is removed; rerun it with the GC setting the record names, restore
the model, or use a fresh output folder. Two runs without a model agree, whatever the reasons. A tool
compares only the models it corrects with: over a panel's targets both, otherwise the off-target one. A
record without these fields, as an earlier release wrote, stays without them, and `build-pon` refuses it,
in a `--from-outputs` folder or beside a BED.gz donor.

`gc_correction_applied_*` says whether a population's features were corrected: `False` where run-all
turned correction off over an extraction that fitted a model. The single `mfsd` corrects with whatever
`--gc-model` and `--gc-model-ontarget` name, which the record does not describe.

!!! warning "Samples from an earlier release"
    Every GC-weighted value changes with this model, so values from before and after it cannot be
    compared. A BED from an earlier release has no `gc_count` and no `captured_repeat` column and is
    refused: extract the sample again. Up to 0.9.2, panel WPS, every TFBS and ATAC table, and gene FSC also ran **without GC
    correction** under `--output-format parquet` or `--compress` (the Nextflow default), while the PON's
    donors were corrected.

---

## Building GC Reference Assets

`build-gc-reference` counts what the off-target model is fitted against: at each length, how many windows of its regions hold each number of G and C bases.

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

---

## GC Correction and the PON

A PON corrects nothing. Each sample is corrected with its own models, and a PON's baselines are
fitted to donors corrected the same way: that is why uncorrected features, or a population
without a model, are not scored against one ([above](#disable-gc-correction)). The PON names the
models its donors were corrected with, and a sample corrected with others is refused, with what
differs: the reference, the regions, or how they are fitted
([GC model compatibility](../reference/pon-models.md#gc-model-compatibility)). A run scored against a PON
also refuses models from an extraction older than the PON's floor, or from one that recorded no
release beside the BED ([Version compatibility](../reference/pon-models.md#version-compatibility)). FSC divides each
channel by the PON's baseline for it, from its `gc_bias` block (`gc_bias_ontarget` on target),
for its `*_log2` columns. FSR divides its short and long counts by the `gc_bias` baselines before
taking their ratio.

---

## Implementation Details

| Where | What |
|-------|------|
| `extract_motif.rs` | Counts the GC of each fragment it writes, and hands the fits their counts |
| `gc_reference.rs` | The regions a model is fitted against, and the windows expected there |
| `gc_model.rs` | The fit, the model's file, and its hash |
| `gc_models.rs` | A run's one or two models. `GcModels::weight` gives every feature a fragment's weight: 1 without a model and, off target, on a captured repeat; none for a fragment its model has no weight for |
| `core/gc_assets.py` | Which regions a run leaves out, which models it uses, and the warnings |

Why this model, and the measurements behind each choice, is in
`.agents/memory/decisions/gc-model.md`.

---

## When to Disable

Disable GC correction (`--no-gc-correct`) only to see uncorrected signal, for instance what the
correction changes. Uncorrected features cannot be scored against a PON
([above](#disable-gc-correction)). Otherwise **keep correction enabled** (the default).
