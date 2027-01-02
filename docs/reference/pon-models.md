# Panel of Normals (PON)

The Panel of Normals (PON) is a unified model built from healthy plasma samples that enables:

1. **Comparison at equal GC** - What GC-corrected healthy samples look like; each sample is corrected with [its own models](../guides/gc-correction.md)
2. **Z-score normalization** - Detect deviations from healthy baseline for all features
3. **Panel mode support** - Dual on/off-target baselines for capture panels

## Quick Start

```bash
# Build PON from healthy samples
krewlyzer build-pon samples.txt --assay msk-access-v2 -r hg19.fa -T targets.bed -o pon.parquet

# Use PON for sample processing
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -P pon.parquet
```

## Auto-PON Loading

When you specify an assay with `-A`, krewlyzer automatically loads the bundled PON:

```bash
# Auto-loads bundled PON for xs2 assay
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2 -G hg19
```

This is equivalent to explicitly passing `-P` with the bundled PON path.

## Skipping Z-Score Normalization (`--skip-pon`)

For **ML training workflows** where PON samples are used as true negatives, use `--skip-pon` to output raw features without z-score normalization:

```bash
# Process PON samples as ML negatives (no z-scores)
krewlyzer run-all -i pon_sample.bam -r hg19.fa -o out/ -A xs2 --skip-pon
```

!!! warning
    `-P` and `--skip-pon` are **mutually exclusive**. If you specify an explicit PON model, you want z-scores applied. Use `--skip-pon` only with `-A` (assay) for the ML negatives workflow.

The `--skip-pon` flag:
- Works with `-A/--assay` (auto-loads bundled PON but skips z-scores)
- Available on all tools: `run-all`, `fsc`, `fsd`, `fsr`, `wps`, `ocf`, `region-entropy`, `motif`
- Logs which tools are skipping normalization

## PON Variant Selection (`--pon-variant`)

For duplex sequencing workflows (fgbio/Marianas), use `--pon-variant duplex` to select PONs built from duplex consensus reads:

```bash
# Default: all_unique PON (maximum coverage for standard cfDNA)
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2

# Duplex PON (highest accuracy for duplex sequencing data)
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2 --pon-variant duplex
```

| Variant | Description | Best For |
|---------|-------------|----------|
| `all_unique` | Built from all unique reads | Standard cfDNA (default) |
| `duplex` | Built from duplex consensus reads | Duplex sequencing workflows |

!!! tip
    The `--pon-variant` flag is independent of the `--duplex` flag for mFSD. Use `--duplex` for mFSD weighting (enables cD tag usage), and `--pon-variant` for PON selection across all tools.

The `--pon-variant` flag:
- Defaults to `all_unique` (maximum coverage PON)
- Available on all PON-using tools: `run-all`, `fsc`, `fsd`, `fsr`, `wps`, `ocf`, `motif`, `region-entropy`, `region-mds`
- File structure: `pon/{genome}/{variant}/{assay}.{variant}.pon.parquet`

## PON Components

A PON is a single long-format Parquet with a `table` column; each block below is
one value of it. All 24 are present in the shipped GRCh37 models.

| Block | Description | Used by |
|---|---|---|
| `metadata` | Assay, cohort size, build date, and the provenance fields below | every reader |
| `gc_bias` | Expected coverage by GC content per fragment type | FSC, FSR, WPS |
| `fsd_baseline` | Size distribution per chromosome arm | FSD |
| `wps_baseline` | 200-position mean and σ profiles per anchor | WPS |
| `wps_baseline_panel` | As `wps_baseline`, on-target, over the anchors with a target within reach | WPS panel |
| `wps_shape_baseline` | Per-anchor baselines for the derived shape statistics, of both tables | WPS, WPS panel |
| `wps_background` | NRL and periodicity per Alu group | WPS background |
| `ocf_baseline` | Open-chromatin scores per tissue | OCF |
| `mds_baseline` | End-motif k-mer frequencies and motif diversity | EndMotif, MDS |
| `breakpoint_motif_baseline` | **Breakpoint** k-mer frequencies | BreakPointMotif |
| `tfbs_baseline` | Per-TF entropy mean/σ | Region entropy |
| `atac_baseline` | Per-cancer-type entropy mean/σ | Region entropy |
| `region_mds` | Per-gene MDS mean/σ | Region MDS |
| `region_mds_exon` | Per-exon MDS mean/σ | Region MDS |
| `fsc_gene_baseline` | Per-gene normalised depth mean/σ | FSC gene |
| `fsc_region_baseline` | Per-exon normalised depth mean/σ | FSC region |

!!! note "Breakpoint motifs are not end motifs"
    An end motif is the 4-mer at the fragment's 5′ terminus — what the nuclease
    left. A breakpoint motif spans the cut site and includes reference bases
    *not present in the fragment*. The two frequency vectors correlate only
    **0.696** on the same sample, so they need separate baselines. Before 0.9.0
    `BreakPointMotif` was scored against `mds_baseline` and its `frequency_z`
    measured the offset between two definitions rather than any departure from
    healthy.

### What a PON records about itself

`metadata` carries provenance, so a model can be identified after the fact:

| Field | Meaning |
|---|---|
| `krewlyzer_version` | The release the model **ships with**, set by `stamp-pon` — not the version of the code that happened to build it |
| `krewlyzer_commit` | The commit of the code that built it: from git when built from a checkout, or as the image or wheel was given it (`KREWLYZER_BUILD_COMMIT`). build-pon runs only from a commit with no uncommitted changes, and every donor was made by this commit. `stamp-pon` leaves it alone, and the release guide's Phase 2.8 diffs a release against it. Empty for a model built before it was recorded |
| `cohort_digest` | A salted, non-reversible fingerprint of the donor set: of the donors' names, sorted, each whole (`sample1.sorted.bam` is the donor `sample1.sorted`). Two builds from the same cohort match, by either route; it reveals nothing about who is in it |
| `cohort_label` | Optional free-text name |
| `input_kind` | `bam`, `bed` or `mixed` — what the cohort was read from, as its donors' records say (a donor whose motifs were `unavailable` was read from a fragment BED), so the gate can tell a block that was never asked for from one that failed. A PON `--from-outputs` built before it read the records says `outputs`, which the gate takes as read from BAMs: that route then refused a donor without motif tables, which only a BAM gives |
| `n_samples` | The donors the PON was built from: not one it refused, or one that failed under `--allow-failures` |
| `baseline_donors` | Per baseline, how many of those donors it was built from and why it left out any of the rest, as JSON: `{"fsc_gene_baseline": {"used": 20, "excluded": {"gene_fsc failed (KeyError)": 1}}, ...}`. `validate-pon` holds each baseline to the floor `n_samples` is held to |
| `gc_models` | The [GC models](output-files.md#gc-models) every donor was corrected with, as JSON: for each population its hash, and the hashes of the reference and the regions it was fitted against. A sample corrected with others is refused (see [GC model compatibility](#gc-model-compatibility)) |
| `build_date`, `assay`, `panel_mode` | As named |
| `target_regions_file`, `target_regions_sha256` | The target BED the PON was built for, by name and by its intervals (`""` without one). Its donors were run with those intervals; a run on other targets is refused (see [Targets compatibility](#targets-compatibility)) |

### Version compatibility

**A PON older than 0.9.0 is refused, and the run stops.** That release changed what several
features *mean* — a fabricated `wps_background`, floored σ, a region-MDS fitted
over a different fragment range — so an older model is not merely stale, it is
measuring something else, and every z-score against it is wrong in a way no
schema check can see.

The floor is a compatibility floor, not the package version: it moves only when a
release changes what a feature means, not with every release. The release that ships
the new WPS coordinate convention raises it, and every bundled PON is rebuilt with it.

**A sample's GC models are held to the same floor.** A PON's donors were corrected as the extraction
of its release fits GC models. So a run scored against a PON reads the release that extracted the sample, recorded beside its
BED (`extraction_krewlyzer_version`), and refuses models from an extraction older than the floor,
or from one that recorded none. Re-extract the sample, or pass `--skip-pon` to
write its features unscored.

```bash
# Deliberately score against an older model anyway
KREWLYZER_ALLOW_OLD_PON=1 krewlyzer run-all ...
```

It lifts both version checks, the PON's and the GC models', and lets a PON that names no GC models
score (see [GC model compatibility](#gc-model-compatibility)). It lifts nothing else: models whose
record cannot be read, or that differ from the ones the PON names, are still refused, and a panel
PON built before the targets digest is still refused by the
[targets check](#targets-compatibility) below.

The escape hatch exists on purpose. Without a documented way out, someone who
genuinely wants an old model for comparison edits the Parquet instead, and then
the version stops meaning anything.

### Targets compatibility

**A PON built on other targets than the run's is refused, and the run stops** before any
work. Its baselines are fitted to the regions its donors were measured on, so a sample measured
on other targets, or on none, would be compared with regions it was not measured on. Every route
that scores compares `target_regions_sha256` with the digest of the run's targets; a WGS PON
records `""` and matches only a WGS run. The digest is of the parsed intervals, so the same
targets gzipped, `chr`-named or in another order agree.

A panel PON that records no digest cannot show its targets and is refused on every run. That
includes every PON built before the interval digest: rebuild it with `build-pon` on the run's
targets, or pass `--skip-pon` to write the features unscored.

There is no override, unlike the version check's `KREWLYZER_ALLOW_OLD_PON`, on purpose: a
z-score against baselines fitted to other regions measures nothing, and `--skip-pon` already
writes everything else.

### GC model compatibility

**A sample corrected with other GC models than the PON's donors is refused** before any table is
scored. Two models of one hash were fitted against the same reference and the same regions, in the
same way; the features of a sample whose hash differs are not on the scale of the PON's baselines.
The PON names the model of each population its donors were corrected with (`gc_models`), and
run-all, the tools on the unified pipeline and `region-entropy` compare the sample's own with them,
off target and, for a panel, on target. The refusal says what differs:

| It says they differ in | Look at |
|---|---|
| the reference | the FASTA the sample was extracted with (`--reference`) |
| the regions they are fitted on | the targets, the blacklist (`--exclude-regions`), and the list of captured repeats, which the assay picks (`--assay`) |
| how they are fitted | the krewlyzer version: a release that changes the fit changes the hash |

Extract the sample as the donors were, pass a PON whose donors were extracted as it was, or pass
`--skip-pon` to write its features unscored. `motif` and `region-mds` score features nothing
GC-weights, and do not compare the models.

A PON built before it named them cannot show how its donors were corrected, and is refused before
any work, by run-all and by [`check-pon`](../cli/index.md#check-pon).

### σ that is not a measurement

Where a baseline could not measure a spread — every donor identical, or no donor
covering that position — the model stores **NaN**, and the scorers emit no
z-score rather than dividing by a placeholder.

This is enforced at both ends. Values below `1e-9` are treated as floating-point
residue rather than a spread: WPS is a difference of GC-weighted counts, so a
true zero computes as ~1e-17 instead of `0.0`, and dividing by that produced
z-scores up to 6.1 × 10¹⁸ before 0.9.0.

## Panel Mode

For capture panels (like MSK-ACCESS), use `--target-regions` when building the PON:

```bash
krewlyzer build-pon samples.txt -a msk-access-v2 -r hg19.fa -T targets.bed -o pon.parquet
```

This enables:

- **Each donor corrected per population** — on- and off-target fragments with their own GC models, as every sample is
- **Separate on/off-target baselines** — each main baseline is built from the donors' off-target
  fragments (their main tables), and its `_ontarget` twin from their on-target tables. The gene
  FSC, region FSC, region MDS and panel WPS baselines read the donors' on-target fragments in
  their regions.
- **A targets check** — Scoring refuses a PON built on other targets than the run's ([Targets compatibility](#targets-compatibility))

Panel mode generates these additional baselines:

| On-Target Baseline | Description |
|---|---|
| `gc_bias_ontarget` | GC correction from on-target reads |
| `fsd_baseline_ontarget` | Size distribution from on-target fragments |
| `mds_baseline_ontarget` | End-motif diversity from on-target fragments |
| `breakpoint_motif_baseline_ontarget` | Breakpoint motifs from on-target fragments |
| `wps_baseline_panel` | WPS profiles from on-target fragments, over the anchors with a target within reach |
| `ocf_baseline_ontarget` | OCF scores from on-target reads |
| `tfbs_baseline_ontarget` | TFBS entropy from on-target reads |
| `atac_baseline_ontarget` | ATAC entropy from on-target reads |

## Building a PON

See [build-pon CLI](../guides/building-pon.md) for detailed options.

**Requirements:**
- Minimum 10 healthy samples recommended
- Same assay/panel as samples to be processed
- Same reference genome

**A PON is written whole or not at all.** It must hold every block its build
should: the core ones, the on-target ones in panel mode, and the ones that need
BAM/CRAM input (motifs and Region-MDS) when its donors were read from BAMs, the
same list `validate-pon` checks (`PON.BLOCK_MISSING`). A baseline whose builder
fails stops the build. One that comes out empty, because no donor gave it input
or no entry was backed by 3 donors, is missing, and the build stops before
writing the PON, naming each missing block and the donors its input came from.
So does a model its own validation rejects. Both routes, `--from-outputs` and
from BAMs, exit 1 and write no PON; `--allow-failures` does not change this,
since it leaves donors out, not blocks.

**A table a baseline is built from is read or refused, never left out.** Both
routes read their donors' tables by one function: `--from-outputs` the folders
it is given, and a build from BAMs the folders its donors' runs wrote. A donor
with a table the build cannot read, cannot find, that has no rows, or that lacks
the columns its baseline is built from is refused, naming the file:
`skipping {sample}: {sample}.FSD.parquet: cannot be read (OSError)`,
`{sample}.fsc_counts.parquet: lacks the columns the gc input is built from`. The
build stops, unless `--allow-failures` goes on without it. The baseline builders
refuse such a table too, by name: one that is missing, has no rows, or lacks what
the baseline takes (size-bin columns for FSD, `region_id` for WPS, `group_id` for
WPS background, `gene` and `mds_mean` for Region-MDS). Each was left out of its
baseline while the model counted its donor.

**How the build stops.** Each of these stops, a donor that fails, and a missing
block end in one error line and exit 1, with no traceback. The line names a file
by its name only, never its path, since sample folders are named for the patient.
A donor that fails for any other reason is named with the error's class, as in
`✗ {sample}: failed (OSError)`. A sequential build stops at the first donor that
fails. A parallel build runs the rest of its queue and names each donor that
fails, and the line saying why it stopped comes last, naming them all.
`--verbose` adds the traceback, which can hold paths: read it before you share
it. Any other error is a bug, and keeps its traceback.

A table the builders written in Rust refuse (FSD, WPS and Region-MDS tables they
cannot read, or without the columns above) still ends in a traceback. It names
the file by its name only, and prints no local variables. Both routes check
those columns before any baseline is built, so this happens only if a table
changes during the build.

### Rebuilding without re-reading the BAMs (`--from-outputs`)

A from-scratch build re-extracts every fragment and takes roughly 15 hours for
a 47-donor cohort. Most rebuilds do not need that: **aggregation** is what
changed, not the per-sample features. `--from-outputs` re-aggregates a
directory of existing `run-all` outputs in minutes per model. It reads Parquet
only, the format `validate-output` judges and Nextflow writes by default: a
folder `run-all` wrote as TSV, its command-line default, is refused, naming
`--output-format parquet` (`both` serves too).

```bash
# --require-proper-pair: run-all reads with proper pairs only by default, build-pon does not
krewlyzer build-pon --from-outputs /path/to/runall_dirs \
    --assay xs1 --genome hg19 --require-proper-pair -o xs1.all_unique.pon.parquet
krewlyzer validate-pon xs1.all_unique.pon.parquet
```

This is how all four bundled models were rebuilt for 0.9.0 when the σ floor and
the BreakPointMotif baseline changed — both aggregation-stage fixes.

Use it when the **builder** changed. Use a full build when anything upstream of
it did: the fragment filters, the GC model, or the feature code itself. The
per-sample directories must still exist and must contain every table the model
needs, so confirm before relying on it — a cohort cleaned up after its last
build forces the full path.

Each donor's record must also say which blacklist its extraction applied
(`filters_blacklist_sha256`), since `run-all` scores every sample with one. A
donor with none applied, or whose record does not say (one written before the
blacklist was recorded), is refused. The donors must agree: if they name more than one
blacklist the build stops, and `-x` names the one the PON is for, refusing the
donors extracted with another. A donor refused for another reason (incomplete,
read with other filters, or holding a table that cannot be read) has no say.

The record must name the read filters too (the `filters_*` fields), and they
must be the build's own: the mapq, length range and duplicate filter it extracts
BAM donors with, and `--require-proper-pair`. So must its `genome`, `assay` and
target BED (`--genome`, `--assay` and the target BED the build resolves), the
target BED by its intervals (`target_regions_sha256`), never by path or name: Nextflow
stages it at a new path in every task, and another panel's BED can share its
name. A donor made with another, or whose record does not name one (one written
before it was recorded), is refused by name, so the donors also agree with each
other. `run-all` requires proper pairs by default and `build-pon` does not:
rebuild a cohort `run-all` read with its defaults with `--require-proper-pair`. A
donor that differs from the build in proper pairs alone is told so, with the
setting that takes it. run-all's E1 setting (`fsc_e1_aggregation`), which made
the gene FSC tables, is not the build's to decide: the donors must name it and
agree on it, or the build stops, even with `--allow-failures`, as it does for two
blacklists without `-x`.

Nor are the donors' GC models the build's to decide. They must be the same for every donor, off
target and, for a panel, on target (`gc_model_offtarget`, `gc_model_ontarget`), or the build stops,
even with `--allow-failures`, and says how many donors have each. The PON names the ones they agree
on. A donor whose record lacks what its models were fitted on (`gc_reference_sha256`,
`gc_territory_*`) is refused like any other.

Every donor must have been made by the build's own code, as its record says
(`krewlyzer_commit`, `krewlyzer_dirty`): a donor folder or a BED made by another
commit, by code with uncommitted changes, or by code that names no commit (a
package built without one, or a source tree git could not name), or whose record does not say (one
written before the commit was recorded, or whose `krewlyzer_dirty` is neither
true nor false), is refused by name. The version alone
names a release, which a build between two releases, or one with uncommitted
edits, shares with code that computes something else. Build the PON with the
code that made its donors, from a commit: build-pon stops before any work, by
either route, unless its own code names a commit and has no uncommitted changes.
From a source checkout, install with `pip install -e .`, which reads the commit
from git each time it runs; the release wheels and the Docker image name theirs.

A donor folder is one with a record, `{sample}.metadata`; one without is refused
as a run that did not finish. The record also says what each optional stage did
(`{stage}_status`), and a stage's tables are read only from a donor whose record
says it ran. A table of a stage that failed or could not run is not read, whoever
wrote it (run-all removes one an earlier run left, and keeps what the stage wrote
before it failed): the donor is left out of that stage's
baselines alone, and the build log and the PON (`baseline_donors`) count it with
the reason, for example `gene_fsc failed (KeyError)`. A build from BAMs reads the
folders its donors' runs wrote by the same function, in the same order, by the
donor name each folder's record gives, so a rebuild from its kept cache admits the
same donors to the same baselines and builds the same PON. That order also makes
the PON independent of the order the sample list gives its donors in, of the order
a parallel build finishes them in, and of what their folders are called. A donor given as a BED brings the record its extraction wrote into
the build's folder, without any stage an earlier run recorded there, and with the
build's assay, which its features are made with there. The build records its
stages as it does a BAM donor's: Region-MDS and the motifs, which read
alignments, as `unavailable`. A donor neither in a baseline nor
left out of it with a reason stops the build. A record with no status for a stage
the build reads leaves unknown which of its tables its run wrote, as one written
before stage outcomes were recorded does; its donor is refused by either route,
and must be rerun.

Every table a donor's run wrote is required: each core table, and each table of a
stage it ran. One that is absent, has no rows, or lacks the columns its baseline is
built from refuses the donor, as `validate-output` refuses such a table. Two kinds
are optional even then: `.MDS` and `.MDS.ontarget`, which are recomputed exactly
from the motif table, and the on-target TFBS and ATAC tables, which only an assay
with entropy regions of its own writes. A `--keep-sample-outputs` cache records
its stages as `run-all` does.

Every table a donor's baselines take is read whole before the build starts, from
its `.parquet`, the table `validate-output` judges. A TSV is never read, beside
the Parquet or in its place, so a table without a Parquet is missing. A donor
with a table that exists but cannot be read is refused by that file and the
error's class, for example `{sample}.FSD.parquet: cannot be read (OSError)`,
rather than left out of that table's baseline while the rest of the model
counts it. The build stops, or with `--allow-failures` builds without
the donor. A record that cannot be read is named the same way, not taken for a
record that does not say.

> [!NOTE]
> The cohort digest is computed from the donors' names, so re-aggregating the same
> cohort must leave it **unchanged**. A digest that moves means the inputs moved,
> not the aggregation — investigate before shipping the model.

## Using PON in Processing

When `--pon-model` is provided to `run-all`:

1. PON is loaded once and passed to all processors
2. Each feature computes z-scores against healthy baseline
3. Output includes both raw values and PON-normalized columns

## Output Columns

With PON, additional columns are added to outputs:

| Feature | PON Column(s) | Description |
|---------|--------------|-------------|
| FSC | `*_log2` | Log2 ratio vs PON expected |
| FSC Gene | `depth_zscore` | Gene-level depth z-score |
| FSC Region | `depth_zscore` | Exon-level depth z-score |
| FSD | `ratio_log2` | Size distribution log ratio |
| WPS | `wps_zscore` | Z-score vs region baseline |
| OCF | `ocf_zscore` | Z-score vs OCF baseline |
| Motif | `mds_z` | Z-score for MDS |
| TFBS | `entropy_z` | Z-score per TF |
| ATAC | `entropy_z` | Z-score per cancer type |
| Region MDS | `mds_z`, `mds_e1_z` | Gene-level and E1 z-scores |

## API Reference

```python
from krewlyzer.pon.model import PonModel

# Load existing PON
pon = PonModel.load("path/to/pon.parquet")

# Access components
gc_expected = pon.get_mean("short")  # Expected at median GC
variance = pon.get_variance("short")  # For reliability scoring

# Check panel mode
if pon.panel_mode:
    print(f"Built with: {pon.target_regions_file}")
```

---

## PON Baselines in Detail

### GC Bias Model (`gc_bias`)

Stores expected fragment coverage per GC content (0-100%) for each fragment type:

| Fragment Type | Size Range | Purpose |
|---------------|------------|---------|
| `short` | 65-149bp | Short fragment correction |
| `intermediate` | 150-259bp | Mono-nucleosomal |
| `long` | 260-400bp | Di-nucleosomal |
| `wps_long` | 120-180bp | WPS nucleosomal |
| `wps_short` | 35-80bp | WPS TF footprint |

### FSD Baseline (`fsd_baseline` / `fsd_baseline_ontarget`)

Size distribution per chromosome arm (46 arms):
- `expected`: Mean proportion at each size bin
- `std`: Standard deviation across PON samples

In panel mode, `fsd_baseline_ontarget` provides a separate baseline for on-target fragment distributions. This is used automatically when processing `{s}.FSD.ontarget.tsv`.

### WPS Baseline (`wps_baseline`)

Per-region nucleosome positioning metrics.

**Schema v1.0 (Scalar):**
- `wps_long_mean/std`: Single nucleosomal WPS value per region
- `wps_short_mean/std`: Single TF footprint value per region

**Schema v2.0 (Vector):**
- `wps_nuc_mean/std`: 200-element vector (nucleosomal footprint)
- `wps_tf_mean/std`: 200-element vector (TF footprint)

!!! tip
    v2.0 enables position-specific z-scores and **Shape Correlation Score** for cancer detection.

#### Shape Score Interpretation

| Score | Interpretation |
|-------|---------------|
| 0.9-1.0 | Healthy nucleosome positioning |
| 0.5-0.9 | Mild chromatin disorganization |
| <0.5 | Significant disruption (cancer signal) |

See [WPS Features](../features/core/wps.md) for output column details.

### OCF Baseline (`ocf_baseline` / `ocf_baseline_ontarget`)

Per-region open chromatin footprint:
- `ocf_mean/std`: OCF score baseline
- `sync_mean/std`: Synchronization score baseline

`ocf_baseline` is built from the donors' main tables (a panel's off-target fragments) and, in panel mode, `ocf_baseline_ontarget` from their on-target tables, so `{s}.OCF.tsv` and `{s}.OCF.ontarget.tsv` are each scored against the population they hold.

### MDS Baseline (`mds_baseline` / `mds_baseline_ontarget`)

Motif diversity expectations:
- `kmer_expected`: 256 4-mer frequencies from healthy samples
- `kmer_std`: Variability per k-mer
- `mds_mean/std`: Expected Motif Diversity Score

In panel mode, `mds_baseline_ontarget` provides a separate baseline computed from on-target fragments only. The on-target MDS z-score is written to `{s}.MDS.ontarget.tsv`.

### TFBS Baseline (`tfbs_baseline`)

Per-TF size entropy:
- `label_stats`: Mean/std entropy per TF (808 transcription factors)
- Enables z-score per TF for detailed regulatory analysis

### ATAC Baseline (`atac_baseline`)

Per-cancer-type size entropy:
- `label_stats`: Mean/std entropy per cancer type (23 types)
- Enables tissue-of-origin scoring

### Region MDS Baseline (`region_mds`)

Per-gene MDS expectations:
- `gene_baseline`: Dict of gene → {mds_mean, mds_std, mds_e1_mean, mds_e1_std}
- Enables gene-level anomaly detection
- E1 (first exon) tracked separately for promoter-proximal sensitivity

### FSC Gene Baseline (`fsc_gene_baseline`)

Per-gene normalized depth baseline (panel mode only):
- `data`: Dict of gene → (mean_depth, std_depth, n_samples)
- Requires minimum 3 samples for reliable statistics
- Clinical use: z-score >> 0 = amplification, z-score << 0 = deletion

### FSC Region Baseline (`fsc_region_baseline`)

Per-exon/probe normalized depth baseline (panel mode only):
- `data`: Dict of region_id → (mean_depth, std_depth, n_samples)
- Region IDs formatted as "chrom:start-end"
- Covers all exons (no filtering by variance)
- Enables detection of focal copy number changes affecting single exons

---

## Interpreting Z-Scores

Z-scores measure how many standard deviations a sample differs from the healthy PON baseline:

$$
z = \frac{x_{\text{sample}} - \mu_{\text{PON}}}{\sigma_{\text{PON}}}
$$

### Clinical Interpretation

| Z-Score Range | Interpretation | Action |
|---------------|----------------|--------|
| **-2 to +2** | Normal range | Within healthy variation |
| **|z| = 2-3** | Mild deviation | Monitor, may be noise |
| **|z| > 3** | Significant | Investigate for ctDNA |
| **|z| > 5** | Extreme | High tumor burden likely |

### Per-Feature Z-Score Meaning

| Feature | Z-Score Column | Positive Z Means | Negative Z Means |
|---------|----------------|------------------|------------------|
| **FSC** | `z_core_short` | More short fragments | Fewer short fragments |
| **FSD** | - | Shifted size distribution | - |
| **WPS** | `wps_nuc_z` | Stronger nucleosome signal | Disrupted nucleosomes |
| **OCF** | `ocf_z` | More open chromatin | Less accessible |
| **MDS** | `mds_z` | More diverse motifs | Less diverse |
| **TFBS** | `entropy_z` | Higher entropy (diverse sizes) | Lower entropy (restricted) |
| **ATAC** | `entropy_z` | Higher entropy | Lower entropy |
| **Region MDS** | `mds_z`, `mds_e1_z` | More diverse at gene | Restricted motifs (aberrant) |

### ML Feature Usage

```python
# Extract z-score features for classification
features = {
    "fsc_short_z": sample_fsc["z_core_short"].mean(),
    "wps_nuc_z": sample_wps["wps_nuc_z"].mean(),
    "mds_z": sample_motif["mds_z"],
}

# Higher |z| = more likely to be tumor
combined_signal = sum(abs(z) for z in features.values())
```

!!! tip
    **Combine z-scores across features** - Single extreme values may be noise, but consistent deviations across FSC, WPS, and MDS are highly indicative of ctDNA.

