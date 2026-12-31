<!--
GENERATED FILE -- DO NOT EDIT.

Concatenation of every Markdown file under docs/, produced by
scripts/build_all_docs.py. Edit the source document instead, then run:

    python scripts/build_all_docs.py

tests/unit/test_all_docs_generated.py fails if this file is out of date.
-->

---

# FILE: docs/cli/index.md

# CLI Reference

Krewlyzer provides a command-line interface for all feature extraction tools.

## Main Command

```bash
krewlyzer run-all -i sample.bam --reference hg19.fa --output results/
```

See [run-all](run-all.md) for the unified command that runs all features.

## Individual Commands

| Command | Description |
|---------|-------------|
| `extract` | Extract fragments from BAM |
| `fsc` | Fragment Size Coverage |
| `fsd` | Fragment Size Distribution |
| `fsr` | Fragment Size Ratio |
| `wps` | Windowed Protection Score |
| `motif` | End Motif extraction |
| `ocf` | Orientation-aware Fragmentation |
| `region-entropy` | TFBS/ATAC entropy |
| `region-mds` | Per-gene MDS |
| `mfsd` | Mutant Fragment Size Distribution |
| `uxm` | Fragment-level Methylation |
| `build-pon` | Build Panel of Normals |
| `build-gc-reference` | Counts a GC model is fitted against |

## Inspection and Validation

These inspect inputs or a finished output directory rather than producing
features.

!!! warning "`validate` and `validate-output` are different commands"
    `validate` checks the **assets going in** — is this BED well-formed, does
    it have the columns the Rust core expects. `validate-output` checks the
    **results coming out** against the downstream contract. One hyphen apart
    and neither substitutes for the other.

| Command | Purpose |
|---------|---------|
| [`validate`](#validate) | Check input **assets** before a run — BEDs, anchors, GC factors |
| [`describe-output`](#describe-output) | What is in each output file — shape, columns, ranges |
| [`report`](#report) | Single-sample HTML report: verdict, charts, interpretation |
| [`validate-output`](#validate-output) | Check one sample against the output contract |
| [`validate-cohort`](#validate-cohort) | Cross-sample degeneracy checks over fingerprints, and expected samples with none |
| [`validate-pon`](#validate-pon) | Check a PON **before** anything is scored against it |
| [`check-pon`](#check-pon) | Refuse, once, the PON a run with these options would refuse |
| [`stamp-pon`](#stamp-pon) | Record the release a built PON ships with |

---

### `validate` {#validate}

Checks the reference assets a run depends on, before the run rather than after
it. A malformed BED does not usually crash — it produces a table with fewer
rows than it should, which looks exactly like a quiet sample.

```bash
krewlyzer validate --genome hg19                    # every bundled asset
krewlyzer validate --genome hg19 --assay xs2        # ...plus assay-specific
krewlyzer validate --gene-bed my_genes.bed          # one custom file
```

| Option | Checks |
|--------|--------|
| `--genome` / `-G` | All bundled assets for `hg19` or `hg38` |
| `--assay` / `-A` | Assay-specific assets too (requires `--genome`) |
| `--gene-bed` | Gene BED: chrom, start, end, gene, \[name\] |
| `--targets-bed` | Panel target regions |
| `--arms-bed` | Chromosome arms: chrom, start, end, arm |
| `--wps-anchors` | WPS anchors, BED6 |
| `--ocr-file` | OCF open-chromatin regions |
| `--gc-factors` | GC correction factor table (`.parquet`, `.tsv.gz` or `.tsv`; six columns) |
| `--bin-file` | Genomic bins, BED3 |

Use `-G` before reporting a bundled-asset problem: a partial `git lfs pull`
leaves pointer files in place of the real assets, and this is what says so.

---

### `describe-output` {#describe-output}

Answers the question people ask before "is this correct?" — what are these
files and what is in them.

```bash
krewlyzer describe-output RESULTS/{sample_id}/            # Markdown to stdout
krewlyzer describe-output RESULTS/{sample_id}/ -o out.md  # or to a file
krewlyzer describe-output RESULTS/{sample_id}/ -o out.html
```

Per table: rows, columns, size, and what the contract does with it: *gated*
(checked, and an absent one fails the run), *checked* (checked when present) or
*inventory* (no column rules yet). Per
column: dtype, numeric range or example value, distinct count, null count.

Everything is measured from the file or read from the output contract, so a
table that gains a column changes the description automatically.

!!! note "Identifier columns are redacted"
    Sample directories are named for the patient and several tables carry the
    sample id as a *column value*. Knowing a column holds an identifier is the
    useful fact; which identifier is not. Everything else is the sample's real
    data — treat the output accordingly.

---

### `report` {#report}

A single-sample HTML report: cross-axis verdict, 16 charts, and each table's
data with its interpretation beside it.

```bash
pip install 'krewlyzer[report]'          # plotly, needed for charts
krewlyzer report RESULTS/{sample_id}/ -o report.html
krewlyzer report RESULTS/{sample_id}/ -o report.html --z-threshold 2.5
```

| Option | Default | Description |
|--------|---------|-------------|
| `--output` / `-o` | `report.html` | Where to write |
| `--sample-id` | directory name | Override the sample id |
| `--z-threshold` | `2.0` | \|z\| at which a verdict axis is flagged |

**Verdict.** Four independent axes — fragment size, nuclease cutting, tissue
shedding, chromatin accessibility — reported as *"N of M assessable axes
agree"*, never a single composite score. Direction differs per axis, and an
axis with no PON z-score is *not assessable* rather than counted as
disagreement.

**Organised by table.** Each section carries one output's chart, its why / how
/ what, and its columns together.

!!! warning "Internal use"
    The report contains one patient's measurements. It is generated on demand
    and is not published, committed, or shipped with the documentation. Use
    `describe-output` for anything structural that needs to leave the machine.

!!! info "Without a panel of normals"
    Every z-score and PON log-ratio is absent, which is most of the
    interpretable surface — three of the four verdict axes cannot be assessed.
    The report leads with a banner saying so and marks each affected column.
    Re-run the *feature extraction* with `run-all --pon-model ...` and
    report the new output; `report` has no PON option of its own, because
    it reads what is already on disk and never recomputes a feature.

`--z-threshold` is a **convention, not a clinical cut-off**, and the report
says so. No chart draws a threshold as a cut-off; reference lines appear only
where the value is a labelled literature anchor.

---

### `validate-output` {#validate-output}

Checks a finished directory against the contract its consumers rely on.

```bash
krewlyzer validate-output RESULTS/                       # a cohort directory
krewlyzer validate-output RESULTS/ --json-report out.json
krewlyzer validate-output RESULTS/{sample}/ --fingerprint-out fp.json
krewlyzer validate-output RESULTS/ --expect samplesheet.csv  # did every sample run?
```

Three layers: every table shaped correctly, and every table downstream reads
present; domain invariants; and **anti-degeneracy** — a metric identical across
every sample is an error, not a pass. A table kreview does not read, such as
UXM, has its values checked like any other; its absence, and the stage findings
about it below, are a WARN rather than an ERROR. The genome-wide OCF table and
the OCF `.sync` tables are the exception: kreview does not read them, but every
run with OCF writes the genome-wide table and its `.sync`, and the on- and
off-target `.sync` come with the on- and off-target summaries kreview reads, so
an absent one is an ERROR. A run without targets writes no on- or off-target
table, and is reported missing them all the same. Nine tables have no
column rules yet and are only listed: `mFSD`, `FSC.regions.e1only`, `fsc_counts`,
`fsc_counts.ontarget`, `correction_factors`, and the TFBS and ATAC `.sync` tables
and their on-target copies. All but `fsc_counts` and `correction_factors` belong to
a stage, and a run that did not run that stage is not asked for them.

Every name column a table has (`chrom`, `gene`, `tissue` and the rest of
`LABEL_COLUMNS` in `krewlyzer/core/output_utils.py`), whether the contract declares
it or not, must hold text. One stored as numbers, as an older krewlyzer wrote a
numeric-looking name, has lost its leading zeros: it is `{table}.WRONG_KIND.{column}`,
an ERROR, and the message says to re-run run-all for that sample.

It also reads what each optional stage did, from the `{stage}_status` columns
of `{sample}.metadata` ([Metadata](../reference/output-files.md#metadata-tsv)):

| Finding | Severity | When |
|---------|----------|------|
| `STAGE.FAILED` | ERROR if kreview reads one of the stage's tables, else WARN | The stage was run and failed. Replaces the "absent" finding for its tables, with the exception's class as the reason, at the severity the absence had. A failed MDS z-score is new: nothing reported it before |
| `STAGE.STALE_TABLE` | ERROR if kreview reads that table, else WARN | One of the stage's tables is present although it failed in this run: a previous run's, or partial. `features.json` carries it as this run's either way |
| `STAGE.UNEXPECTED_TABLE` | ERROR if kreview reads that table, else WARN | A table is present although its stage was not requested, had no input, or (for an on-target or off-target table) wrote nothing in this run, having no fragment on that side of the targets (for OCF, none there over an OCF region): left by an earlier run, and read as this run's (by `features.json`, and by kreview if it reads that table) |
| `STAGE.UNAVAILABLE` | WARN | UXM or mFSD was asked for but its input was missing; replaces the inventory "absent" WARN |
| `FORMAT.MIXED` | ERROR | A table or record is present in an extension outside the record's `table_formats`: a later run wrote into the folder with another `--output-format` (under Nextflow, published over an earlier `--outdir`), so the Parquet downstream reads may be the earlier run's. Only tables the contract names count, not BED, JSON or logs |
| `FORMAT.UNJUDGED` | SKIP | A record from before `table_formats` was recorded, with tables in more than one extension: a `both` run and two runs in different formats look the same, so the folder could not be checked |

run-all removes the tables an earlier run left of each stage its record says
did not run, and keeps what a stage wrote in this run before it failed. In a
folder it wrote, then, `STAGE.STALE_TABLE` can mean that partial output, and
either finding a table run-all did not remove: one an earlier version left, or
one a single tool wrote after it. Under Nextflow, a rerun published over a used
`--outdir` can leave either ([Nextflow](../nextflow/index.md)).

A stage that was not requested gives no finding when kreview reads none of its
tables (UXM, mFSD); a consumed table such as `MDS.gene` is still reported absent.
An absent table whose stage the record says was `unavailable` keeps its severity
and says why: `FSD.ontarget.parquet is absent: no on-target fragment of this run was counted
(fsd_ontarget=unavailable)`.
The z-score columns other stages add — `mds_z` in `MDS` and `MDS.ontarget`,
`mds_z` / `mds_e1_z` in `MDS.gene` — are required where the record says that
z-scoring ran, and not otherwise. A directory written before these columns
existed behaves as it did, except that `MDS.gene`'s z columns are no longer
required there.

Under `--strict-validation` run-all fails on a table kreview reads, or an OCF
table, that is absent or whose stage failed; a failed MDS z-score; a table kreview reads present beside a stage that failed
(`STAGE.STALE_TABLE`) or that did not run (`STAGE.UNEXPECTED_TABLE`); and a
malformed table with column rules, whoever reads it (a UXM table with no `total`,
for one, or whose shares break what UXM promises: none of its markers has a
classified read, a share where `total` is 0, or shares that do not sum to 1). run-all checks each sample alone, so a column that never varies is
found by `validate-output` or `validate-cohort` over the cohort.

Everything above checks the samples the directory holds; a sample that produced
nothing is not seen. `--expect` names the samples that were meant to run, as a
Nextflow samplesheet (its `sample` column) or a list of ids, one per line, and
reports each one the directory does not hold. Each id is trimmed as the pipeline
trims a samplesheet value, of the characters at or below U+0020 only, so a
non-breaking space stays part of it:

| Finding | Severity | When |
|---------|----------|------|
| `EXPECTED.NO_OUTPUT_DIRECTORY` | ERROR | No folder at all: the job never ran, or died before writing anything |
| `EXPECTED.DIRECTORY_HAS_NO_TABLES` | ERROR | A folder with no Parquet in it, which sample discovery skips |
| `EXPECTED.UNEXPECTED_SAMPLE` | WARN | A sample present but not expected: usually an id that does not round-trip, which makes the counts above unreliable |

| Exit | Meaning |
|------|---------|
| `0` | Contract satisfied |
| `1` | Contract violation |
| `2` | Structural failure — missing directory, unreadable Parquet |

A workflow should retry on `2` and escalate on `1`.

---

### `validate-cohort` {#validate-cohort}

The gather half. Degeneracy is inherently cross-sample: every sample can pass
alone while a metric is constant across all of them.

```bash
krewlyzer validate-cohort FINGERPRINTS/ --min-samples 3
krewlyzer validate-cohort FINGERPRINTS/ --expect samplesheet.csv --json-report cohort.json
```

Reads the ~20 KB fingerprints written by `validate-output --fingerprint-out`,
never the outputs themselves, so a large cohort reduces from megabytes rather
than terabytes. Below `--min-samples` the check reports SKIP, never PASS. A
fingerprint written by another version of the check is refused
(`FINGERPRINT.UNREADABLE`), not compared: regenerate it with
`validate-output --fingerprint-out`.

A sample with no fingerprint is simply absent from the cohort. `--expect`, read as
`validate-output` reads it, reports each expected sample with none as
`EXPECTED.NO_FINGERPRINT` (ERROR): its run did not finish or failed, its run
finished but the output check that writes the fingerprint did not run (the run's
log says `Output validation failed to run`), or its fingerprint could not be read.
A fingerprint for a sample not expected is
`EXPECTED.UNEXPECTED_SAMPLE` (WARN).

Two options are for a pipeline step that reports rather than gates, as the
Nextflow pipeline's cohort step does. `--warnings-out FILE` also writes the ERROR
and WARN findings as a few lines of text, a capped number of them naming a capped
number of samples each, for the pipeline to print; the file is empty when there
is nothing to show. `--exit-zero` exits `0` once the reports are written, whatever
they found; the report's `exit_code` keeps the verdict, and a crash still exits
non-zero. Without it the exit codes are `validate-output`'s.

## See Also

- [Nextflow Pipeline](../nextflow/index.md) - Batch processing
- [Features](../features/index.md) - Feature documentation

---

### `validate-pon` {#validate-pon}

`validate-output` gates the results of a run. This gates the **reference those
results are measured against**.

```bash
krewlyzer validate-pon model.pon.parquet
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet --json-report pon.json
```

Same exit codes as `validate-output`: `0` satisfied, `1` violation, `2`
structural. Its JSON report counts the models it checked, as `n_models` and
`models` (their file names), where `validate-output`'s counts `n_samples` and
`samples`.

| Check | Why |
|---|---|
| **σ is not one value repeated** | A baseline that cannot vary with its cohort was not fitted to one |
| σ is positive and finite | A z divided by zero is infinite, not conservative |
| `krewlyzer_version` recorded | 0.9.0 changes what every feature *means* |
| `cohort_digest` recorded | Otherwise the model cannot be reproduced or compared |
| entries backed by ≥ 3 samples | Below that a baseline entry is an anecdote |
| each baseline built from ≥ 3 donors (`PON.BASELINE_FEW_DONORS`) | A model of 21 donors can hold an on-target OCF baseline that a stage left to two, which no per-entry count shows; `baseline_donors` says why each donor was left out |
| donors recorded per baseline (`PON.NO_DONOR_COUNTS`, a warning) | Without them only the model as a whole is held to the floor. Every model built before they were recorded warns |
| name columns hold text (`PON.NAMES_AS_NUMBERS`) | A sample's names are read as text, so names an older krewlyzer stored as numbers match none of them; the run refuses such a PON too. Rebuild with `build-pon` |

!!! warning "Every PON shipped before 0.9.0 fails this"
    They carry a `wps_background` block hardcoded to `167.0 / 5.0 / 0.0 / 1.0`
    — identical across all 28 groups and all four models, from cohorts of 21
    and 47 samples — and no provenance at all. That is not a false positive;
    it is the reason the command exists. Rebuild with `build-pon`.

**Provenance contains no identifiers.** The cohort is recorded as a salted,
non-reversible digest of the sample IDs, plus an optional free-text
`--cohort-label`. Two builds from the same cohort produce the same digest; the
digest reveals nothing about who is in it. A PON ships in this repository, in
the Docker image and on PyPI, so it is the last place a patient identifier may
appear.

---

### `check-pon` {#check-pon}

Every run resolves its PON and loads it before any work, and stops on one it cannot score
against: a `--pon-model` that is not there, a PON it cannot load, one older than the version
floor ([Version compatibility](../reference/pon-models.md#version-compatibility)), one built
for another assay, or one built on other targets than the run's. `check-pon` takes run-all's PON
and targets options, resolves them and loads the PON by the same code, and makes that refusal
once, so a pipeline can make it before any sample starts: the
Nextflow pipeline runs it before any sample, and a refusal stops the run. Refused by each sample
instead, a retry-then-ignore policy turned it into a run that finished with no samples.

```bash
krewlyzer check-pon -P model.pon.parquet -A xs1   # this PON, for an xs1 run
krewlyzer check-pon -A xs1                        # the bundled xs1 PON, on the xs1 targets
krewlyzer check-pon -P model.pon.parquet -T panel.bed   # this PON, for a run on these targets
```

| Option | As in run-all |
|--------|---------------|
| `--pon-model` / `-P` | The PON to check |
| `--assay` / `-A` | The run's assay: picks the bundled PON when `-P` is not given, and is compared with the PON's |
| `--pon-variant` | `all_unique` (default) or `duplex`: which bundled PON |
| `--genome` / `-G` | `hg19` (default) or `hg38`: which bundled PONs and targets |
| `--target-regions` / `-T` | The run's targets, compared with the PON's. Without it, the bundled targets for `--assay`, as in run-all |
| `--skip-target-regions` | A run without targets (WGS), even when `--assay` has bundled targets |
| `--skip-pon` | A run that is not scored: no PON is resolved, and the targets still are |

The targets are resolved as run-all resolves them, with a PON or without: an assay with no
bundled targets for `--genome`, such as `xs1` on hg38, is refused unless `-T` names them.

Exit codes: `0` the PON is usable, or no PON is resolved (`--skip-pon`, or neither `-P` nor a
bundled PON for the assay, so a run with these options is not scored; it says why); `1` refused, with the reason
a run gives, an unsupported `--genome` or targets a run cannot resolve included, as run-all
refuses them; `2` a usage error, such
as an option it does not know. `validate-pon` is a different check: how a PON was built, reported rather
than refused.

---

### `stamp-pon` {#stamp-pon}

```bash
krewlyzer stamp-pon model.pon.parquet --version 0.9.0
krewlyzer stamp-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet --version 0.9.0 --dry-run
```

A PON is built from `develop`, where `pyproject.toml` still reads the previous
release — so the model records that version however new the code is. Rather
than bump before a four-hour build, set it here when cutting the release.

**This changes what the field means.** Afterwards `krewlyzer_version` is *the
release this model is published with*, not the code that produced it. That is
the definition a compatibility guard needs. `build_date` is untouched, so the
two together still say when it was actually built.

!!! warning "A stamp is an assertion, so it has to be earned"
    `stamp-pon` runs `validate-pon` first and **refuses on failure**. Without
    that it would be the shortest path to laundering: run it on one of the
    models carrying the fabricated `167.0 / 5.0` baseline and it would claim
    exactly the compatibility the guard exists to deny.

    `PON.NO_VERSION` alone does not block — that is the condition being fixed.
    `--force` exists for re-stamping a model that already passed, and says so.

Only the metadata row changes; every baseline is copied through unchanged and
the cohort digest is unaffected. **Re-run `validate-pon` afterwards** — the
file that ships should be the file that was checked.

---

# FILE: docs/cli/run-all.md

# Usage Guide

## Command Summary

| Command   | Description                                  |
|-----------|----------------------------------------------|
| `motif`   | Motif-based feature extraction               |
| `fsc`     | Fragment size coverage (`.FSC.tsv`)          |
| `fsr`     | Fragment size ratio (`.FSR.tsv`)             |
| `fsd`     | Fragment size distribution (`.FSD.tsv`)      |
| `wps`     | Windowed protection score (`.WPS.parquet`)    |
| `ocf`     | Orientation-aware fragmentation (`.OCF.tsv`) |
| `uxm`     | Fragment-level methylation (`.UXM.tsv`)      |
| `mfsd`    | Mutant fragment size distribution (`.mFSD.tsv`)|
| `run-all` | Run all features for a BAM                   |

---

## Architecture Flowchart

```mermaid
flowchart TB
    BAM["sample.bam"] --> EXTRACT["extract"]
    REF["Reference FASTA"] --> EXTRACT
    
    EXTRACT --> BED["sample.bed.gz"]
    EXTRACT --> MOTIF["EndMotif + MDS"]
    EXTRACT --> GC["GC Correction Factors"]
    
    BED --> PIPELINE["Unified Rust Pipeline"]
    GC --> PIPELINE
    
    PIPELINE --> FSC["FSC.tsv"]
    PIPELINE --> FSR["FSR.tsv"]
    PIPELINE --> FSD["FSD.tsv"]
    PIPELINE --> WPS["WPS.parquet"]
    PIPELINE --> OCF["OCF.tsv"]
    
    BED --> ENTROPY["TFBS/ATAC Entropy"]
    ENTROPY --> TFBS["TFBS.tsv"]
    ENTROPY --> ATAC["ATAC.tsv"]
    
    EXTRACT --> META["metadata.tsv"]
    
    subgraph "With --variants"
        BAM --> MFSD["mFSD.tsv"]
        MFSD_BAM["--mfsd-bam (optional)"] -.-> MFSD
        VCF["variants.vcf/maf"] --> MFSD
    end
    
    subgraph "With --assay (Panel Mode)"
        PIPELINE --> FSCG["FSC.gene.tsv"]
        FSCG --> FSCR["FSC.regions.tsv"]
        FSCR --> E1["FSC.regions.e1only.tsv"]
        BAM --> RMDS["Region-MDS"]
        RMDS --> MDSE["MDS.exon.tsv"]
        RMDS --> MDSG["MDS.gene.tsv"]
    end
    
    subgraph "With --target-regions"
        TARGETS["Target BED"] --> PIPELINE
        PIPELINE --> ON["*.ontarget.tsv files"]
    end
```

### Python/Rust Boundary

```mermaid
flowchart TB
    subgraph "Python Layer"
        CLI["run-all CLI (wrapper.py)"]
        UP["unified_processor.py"]
        PROC["*_processor.py (post-processing)"]
        PON["PonModel (normalization)"]
        ASSETS["AssetManager"]
    end
    
    subgraph "Rust Layer (_core)"
        EXTRACT["extract_fragments()"]
        UNIFIED["run_unified_pipeline()"]
        GC["GC correction"]
        FSC_R["FSC/FSR counting"]
        FSD_R["FSD per arm"]
        WPS_R["WPS profiling"]
        OCF_R["OCF calculation"]
    end
    
    CLI --> ASSETS
    CLI --> UP
    UP --> UNIFIED
    
    UNIFIED --> GC --> FSC_R & FSD_R & WPS_R & OCF_R
    
    FSC_R --> PROC
    FSD_R --> PROC
    WPS_R --> PROC
    OCF_R --> PROC
    
    PROC --> PON
```

---

## Reference Data
- **Reference Genome (FASTA):**
  - Download GRCh37/hg19 from [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/)
  - BAMs must be sorted, indexed, and aligned to the same build
- **Bin/Region/Marker Files:**
  - Provided in `krewlyzer/data/` (see options for each feature)

## Typical Workflow
The recommended way to run krewlyzer is using the **Unified Pipeline** via `run-all`, which processes the BAM file in a single pass for maximum efficiency.

```bash
# Optimized Unified Pipeline
krewlyzer run-all sample.bam --reference hg19.fa --output output_dir \
    --variants variants.maf --bin-input targets.bed --threads 4
```

Alternatively, you can run tools individually. Note that most tools require a fragment BED file (`.bed.gz`) produced by the `extract` command.

```bash
# 1. Extract fragments (BAM -> BED.gz)
krewlyzer extract -i sample.bam -r hg19.fa -o output_dir

# 2. Run feature tools using the BED file
krewlyzer fsc -i output_dir/sample.bed.gz --output output_dir/
krewlyzer wps -i output_dir/sample.bed.gz --output output_dir/
# ... (fsd, ocf, etc.)

# 3. Motif analysis (Independent of BED, uses BAM directly)
krewlyzer motif -i sample.bam -r hg19.fa -o output_dir 
```

## Targeted Panel Usage (ACCESS, etc.)

For targeted sequencing panels (e.g., MSK-ACCESS), FSC/FSR require a custom regions BED file instead of the default genome-wide 100kb bins:

```bash
# Using run-all with custom target regions
krewlyzer run-all sample.bam --reference hg19.fa --output out/ \
  --bin-input /path/to/MSK-ACCESS-v2_canonicaltargets.bed

# Or run FSC/FSR individually with target regions
krewlyzer fsc -i motif_out/sample.bed.gz -b targets.bed -w 1 -c 1 --output out_dir/
krewlyzer fsr -i motif_out/sample.bed.gz -b targets.bed -w 1 -c 1 --output out_dir/
```

!!! note
    Without `--bin-input`, FSC/FSR will produce zeros for targeted panels since data only covers specific gene regions, not genome-wide bins. The `--output` argument for individual tools specifies the **output directory**, not a filename.

## GC Correction (`--no-gc-correct`)

On by default, and an extraction then needs the genome's GC reference: a missing one, an
unfetched LFS pointer, or a file the fit cannot read, fails it before the pass over the BAM, and a
factor table or index that cannot be written fails it too (see
[extract](../features/core/extract.md)). `--no-gc-correct` fits no factor table and corrects no stage -- FSC, FSR, FSD,
WPS, OCF, TFBS, ATAC, gene FSC and mFSD alike -- and the sample's record names each table as
`none:gc correction disabled`. With a PON it is refused unless `--skip-pon` is given: the PON's
baselines are GC-corrected. A rerun with correction on extracts the BED again only if it was extracted without it.
See [GC Correction](../guides/gc-correction.md).

## PON and Z-Score Normalization

### Auto-PON with Assay Flag
When you specify an assay with `-A`, the bundled PON is automatically loaded:

```bash
# Auto-loads bundled PON for xs2 assay and applies z-scores
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2 -G hg19
```

### Skip Z-Score Normalization (`--skip-pon`)
For ML training workflows where PON samples are used as true negatives:

```bash
# Process PON samples as ML negatives (auto-loads PON but skips z-scores)
krewlyzer run-all -i pon_sample.bam -r hg19.fa -o out/ -A xs2 --skip-pon

# Individual tools also support --skip-pon
krewlyzer fsd -i sample.bed.gz -o out/ --skip-pon
```

!!! warning
    `-P/--pon-model` and `--skip-pon` are mutually exclusive.

### PON Variant Selection (`--pon-variant`)

For duplex sequencing workflows, select the appropriate PON variant:

```bash
# Default: all_unique PON (standard cfDNA, max coverage)
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2

# Duplex PON (highest accuracy for duplex consensus BAMs)
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ -A xs2 --pon-variant duplex
```

!!! note
    `--pon-variant` controls PON file selection, while `--duplex` (mFSD only) enables cD tag weighting.

## Output Formats

Krewlyzer outputs support multiple formats for different use cases.

### Unified JSON for ML

```bash
# Generate single JSON with ALL features for ML pipelines
krewlyzer run-all sample.bam --reference hg19.fa --output out/ --generate-json
# Output: out/sample.features.json (contains FSD, FSR, WPS, Motif, OCF, etc.)
```

!!! note "Output format"
    The `--output-format` flag controls output format for tabular features: `tsv` (default),
    `parquet`, or `both`. Use `--compress` to gzip-compress TSV outputs.

    **WPS exception:** `*.WPS.parquet`, `*.WPS_background.parquet`, and `*.WPS.panel.parquet`
    are **always Parquet** regardless of `--output-format`. WPS vectors are high-dimensional
    (thousands of 200-point profiles) and impractical as TSV.

    `*.fragments.parquet` (below) is always Parquet too.

    Use `--generate-json` to also produce a unified `{sample}.features.json` for ML pipelines.
    JSON output is compatible with any `--output-format` setting.

See [JSON Output](../features/output/json-output.md) for full documentation.

### One Row a Fragment (`--fragment-export`)

```bash
# Also write what each fragment's two reads say of it
krewlyzer run-all sample.bam --reference hg19.fa --output out/ --fragment-export
# Output: out/sample.fragments.parquet (a row for each line of out/sample.bed.gz)
```

For models of single fragments. No feature reads the file, and it is as sensitive as the BAM. Over a
folder whose BED has none, `run-all` extracts again. See
[The Fragments File](../features/core/extract.md#the-fragments-file).

---

# FILE: docs/development/changelog.md

--8<-- "CHANGELOG.md"

---

# FILE: docs/development/contributing-data.md

# Contributing Data Files

This guide explains how to add or modify data files in the Krewlyzer repository.

## Git LFS Setup

The `src/krewlyzer/data/` folder uses **Git LFS** (Large File Storage) for binary files.

### File Types Tracked

```gitattributes
src/krewlyzer/data/**/*.gz filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.parquet filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.bed filter=lfs diff=lfs merge=lfs -text
```

### Prerequisites

1. Install Git LFS:
   ```bash
   # macOS
   brew install git-lfs
   
   # Ubuntu
   apt-get install git-lfs
   ```

2. Initialize LFS in your clone:
   ```bash
   cd krewlyzer
   git lfs install
   ```

### Cloning with LFS

```bash
# Clone with LFS files
git clone https://github.com/msk-access/krewlyzer.git

# If LFS files weren't pulled, fetch them
git lfs pull
```

---

## Adding New Panel Assets

### 1. Target Regions

Place in `src/krewlyzer/data/targets/GRCh37/`. Use the panel's capture probes, not its designed
regions: a fragment is on-target when it overlaps a target. `scripts/build_targets.py` builds the
file from probe lists: put them in the `sources/` folder there, add the assay and its lists to
`SOURCES` in the script, then run it with `--assay`. A list holds the rows of a Picard interval
list without its `@` header lines: tab-separated contig (`1`-`22`, `X` or `Y`, no `chr`), first
base and last base (1-based, both included), then any further fields.

The on-target TFBS and ATAC tables read the genome-wide sites these targets overlap, so a panel
needs no site files of its own. The targets file itself:

```bash
# File: {assay}.targets.bed.gz
# Format: BED3 or BED4
chr1  11166102  11166202  MTOR_exon1
chr1  27022522  27022622  ARID1A_exon1
```

---

## File Format Requirements

| File Type | Format | Index | Notes |
|-----------|--------|-------|-------|
| Targets | BED3/4 | Optional | 0-based coordinates |
| TFBS | BED4 | `.tbi` | Col4 = TF name |
| ATAC | BED4 | `.tbi` | Col4 = cancer type |
| WPS Anchors | BED6 | `.tbi` | TSS/CTCF regions |
| Gene BEDs | BED6 | None | Per-gene exon regions |

### Compression

- Use **bgzip** (not gzip) for indexed files:
  ```bash
  bgzip file.bed
  tabix -p bed file.bed.gz
  ```

- BGZF format is required for tabix indexing

---

## Registering Assets

`AssetManager` in `src/krewlyzer/assets.py` finds a new assay's targets by name, as
`targets/{genome}/{assay}.targets.bed.gz`. Its gene BED also needs the assay added to the ones
`get_bundled_gene_bed` in `src/krewlyzer/core/gene_bed.py` accepts. A new kind of file needs a
lookup in `AssetManager`.

Adding, changing or removing a file that krewlyzer reads changes the digest by which it recognises
a data folder of its own version:

1. Stage the change with `git add`, a removed file's too. The test reads the files git lists, so it
   misses a new file that is not staged.
2. Run `pytest tests/unit/test_external_data_dir.py`. It fails and shows the new value.
3. Write that value to `src/krewlyzer/data/DIGEST` and to `DATA_DIGEST` in `src/krewlyzer/assets.py`.

---

## Committing LFS Files

```bash
# Stage new files, and the digest they change
git add src/krewlyzer/data/targets/GRCh37/new_assay.targets.bed.gz \
    src/krewlyzer/data/DIGEST src/krewlyzer/assets.py

# Verify LFS tracking
git lfs status

# Commit
git commit -m "feat: add new_assay target regions"

# Push (uploads to LFS)
git push origin main
```

---

## Troubleshooting

### "LFS object not found"

```bash
git lfs fetch --all
git lfs checkout
```

### Large clone size

```bash
# Clone without LFS content (faster)
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/msk-access/krewlyzer.git

# Pull only needed LFS files
git lfs pull --include="src/krewlyzer/data/gc/**"
```

---

# FILE: docs/development/contributing.md

--8<-- "CONTRIBUTING.md"

---

# FILE: docs/development/developer-guide.md

# Developer Guide

This guide covers the Krewlyzer codebase architecture for contributors.

## Repository Structure

```
krewlyzer/
├── src/krewlyzer/          # Python package
│   ├── cli.py              # Typer CLI entry point
│   ├── wrapper.py          # run-all orchestration
│   ├── assets.py           # AssetManager for bundled data
│   ├── extract.py          # BAM → BED extraction
│   ├── fsc.py              # Fragment size coverage
│   ├── fsd.py              # Fragment size distribution
│   ├── fsr.py              # Fragment size ratio
│   ├── wps.py              # Windowed protection score
│   ├── ocf.py              # Orientation-aware fragmentation
│   ├── motif.py            # End motif analysis
│   ├── mfsd.py             # Mutant fragment size distribution
│   ├── region_entropy.py   # TFBS/ATAC region entropy
│   ├── region_mds.py       # Per-gene MDS
│   ├── uxm.py              # Fragment-level methylation
│   ├── build_gc_reference.py # GC reference generation
│   ├── core/               # Shared processors
│   │   ├── asset_resolution.py  # Target/PON resolution logic
│   │   ├── asset_validation.py  # Asset validation checks
│   │   ├── bam_utils.py         # BAM utilities
│   │   ├── feature_serializer.py # JSON output
│   │   ├── fsc_processor.py     # FSC post-processing
│   │   ├── fsd_processor.py     # FSD post-processing
│   │   ├── fsr_processor.py     # FSR post-processing
│   │   ├── gc_assets.py         # GC resolution helper
│   │   ├── gene_bed.py          # Gene BED parsing
│   │   ├── logging.py           # Startup banner and logging
│   │   ├── motif_processor.py   # Motif post-processing
│   │   ├── ocf_processor.py     # OCF post-processing
│   │   ├── pon_integration.py   # PON post-processing
│   │   ├── region_entropy_processor.py # TFBS/ATAC processor
│   │   ├── sample_processor.py  # Per-sample orchestration
│   │   ├── unified_processor.py # Unified pipeline Python layer
│   │   ├── wps_processor.py     # WPS post-processing
│   │   └── utils.py, resource_utils.py
│   ├── pon/                # PON model code
│   │   ├── model.py        # PonModel dataclass
│   │   └── build.py        # PON building logic
│   └── data/               # Bundled assets (Git LFS)
├── rust/                   # Rust backend
│   ├── Cargo.toml
│   └── src/
│       ├── lib.rs          # PyO3 module exports
│       ├── pipeline.rs     # Unified pipeline entry
│       ├── engine.rs       # Core engine utilities
│       ├── bed.rs          # BGZF/gzip BED reader
│       ├── filters.rs      # Which reads extraction uses
│       └── (feature modules: see table below)
├── tests/                  # Test suite (244 tests, 4 skipped)
├── docs/                   # MkDocs documentation
└── nextflow/               # Nextflow pipeline
    ├── main.nf
    ├── nextflow.config
    ├── modules/local/       # Per-tool NF modules
    └── subworkflows/local/  # Subworkflows
```

---

## Rust Backend Architecture

### Module Structure

```
lib.rs
├── extract_motif     # BAM extraction module
├── gc                # GC correction module  
├── run_unified_pipeline  # Main pipeline function
└── configure_threads # Thread pool setup
```

### Key Rust Modules

| Module | Purpose |
|--------|---------||
| `lib.rs` | PyO3 module exports and thread config |
| `pipeline.rs` | Unified pipeline coordination |
| `engine.rs` | Core engine utilities |
| `bed.rs` | BGZF/gzip BED reader |
| `inputs.rs` | The one way to open a BAM or reference FASTA: refuses one htslib cannot read |
| `fragment.rs` | One fragment, joined from both its reads, and where a read places it: the span rule, and the 3 bases Marianas trims, which extraction, region MDS and mFSD share |
| `intervals.rs` | The one overlap rule, a sorted search, for the targets and the blacklist |
| `region_file.rs` | The one reader of a targets file and a blacklist, and what one read of it gave: path, bytes and intervals |
| `targets.rs` | `Targets`: the one on-target check every route uses, and a digest of the intervals |
| `blacklist.rs` | `Blacklist`: the regions a run leaves out, and the digest of the file |
| `extract_motif.rs` | BAM parsing, fragment + motif extraction from `fragment.rs`'s records |
| `motif_utils.rs` | Shared 4-mer encoding, MDS, GC utils |
| `fsc.rs` | Fragment size coverage + gene aggregation |
| `fsd.rs` | Per-arm size distribution + PON log-ratio |
| `wps.rs` | Dual-stream WPS, FFT, smoothing |
| `ocf.rs` | Orientation-aware fragmentation + PON z-score |
| `mfsd.rs` | Mutant fragment size distribution |
| `region_entropy.rs` | TFBS/ATAC entropy + PON z-score |
| `region_mds.rs` | Per-gene MDS at exon boundaries |
| `uxm.rs` | Fragment-level methylation (UXM) |
| `gc_correction.rs` | LOESS GC bias correction |
| `gc_reference.rs` | Pre-computed GC reference generation; expected counts over a territory |
| `gc_model.rs` | The GC model by exact length and GC count; no feature uses it yet |
| `pon_builder.rs` | PON model construction |
| `filters.rs` | Which reads extraction uses |


### Unified Pipeline

All feature computation goes through `run_unified_pipeline`:

```rust
pub fn run_unified_pipeline(
    _py: Python,
    bed_path: PathBuf,
    // GC correction: the factor table extraction fitted beside the BED (None = uncorrected)
    correction_input_path: Option<PathBuf>,
    // FSC
    fsc_bins: Option<PathBuf>, fsc_output: Option<PathBuf>,
    // WPS Foreground (TSS/CTCF anchors)
    wps_regions: Option<PathBuf>, wps_output: Option<PathBuf>, wps_panel_output: Option<PathBuf>,
    // WPS Background (Alu stacking)
    wps_background_regions: Option<PathBuf>, wps_background_output: Option<PathBuf>,
    wps_empty: bool,
    // FSD
    fsd_arms: Option<PathBuf>, fsd_output: Option<PathBuf>,
    // OCF
    ocf_regions: Option<PathBuf>, ocf_output: Option<PathBuf>,
    // Target regions for on/off-target split (panel mode)
    targets: Option<Py<Targets>>,
    // Output format: "tsv", "parquet", or "both"
    output_format: &str,
    // Gzip-compress TSV outputs
    compress: bool,
    silent: bool,
) -> PyResult<()>
```

### Adding a New Feature

1. **Create Rust module** (`rust/src/new_feature.rs`)
2. **Add to lib.rs** module exports
3. **Create Python wrapper** (`src/krewlyzer/new_feature.py`)
4. **Add to CLI** in `cli.py`
5. **Integrate with run_unified_pipeline** if applicable
6. **Add to FeatureSerializer** for JSON output
7. **Write tests** in `tests/unit/` and `tests/integration/`

---

## Python Architecture

### Tool Pattern

All standalone tools follow this pattern:

```python
def tool_name(
    input: Path = typer.Option(...),
    output: Path = typer.Option(...),
    # ... options
):
    # 1. Initialize AssetManager
    assets = AssetManager(genome)
    
    # 2. Run the unified pipeline through run_features, as run-all does. It finds the GC
    #    factor table extraction wrote beside the BED (core.gc_assets.resolve_gc_factors),
    #    or runs uncorrected and records why: no feature step fits a table.
    from .core.unified_processor import run_features
    outputs = run_features(input, output, sample_name, enable_<feature>=True, ...)
    
    # 3. Post-process (Python)
    from .core.tool_processor import process_tool
    process_tool(output_file, ...)
```

### AssetManager

Centralizes access to bundled data:

```python
assets = AssetManager("hg19")

# Properties
assets.gc_reference      # GC ref parquet
assets.valid_regions     # Valid regions BED
assets.bins_100kb        # Default bins
assets.wps_anchors       # WPS anchors BED

# Assay-aware methods
assets.get_gene_bed("xs2")     # Panel gene BED
assets.get_pon("xs2")          # Bundled PON
```

### FeatureSerializer

Collects all features into unified JSON:

```python
serializer = FeatureSerializer(sample_id, version="X.Y.Z")
serializer.add_fsc(fsc_df)
serializer.add_fsc_e1(fsc_e1_df)
serializer.add_wps(wps_df)
serializer.add_motif(edm_df, bpm_df, mds, mds_z)
serializer.add_ocf(ocf_df)
serializer.add_mfsd(mfsd_df)
serializer.add_uxm(uxm_df)
serializer.add_qc("total_fragments", 1234567)
serializer.save(output_dir)

# Or load from existing outputs
serializer = FeatureSerializer.from_outputs(
    sample_id=sample_id,
    output_dir=output_dir,
    version="X.Y.Z"
)
```

---

## Testing

Krewlyzer has **244 tests** (4 skipped) across unit, integration, and e2e categories.

**→ [Testing Guide](testing-guide.md)** for complete documentation including:
- Feature → test file mapping
- Fixture reference
- Test writing examples

### Quick Commands

```bash
# All tests
pytest tests/

# Fast unit tests only
pytest tests/unit/

# Specific feature
pytest tests/unit/test_fsc.py

# With coverage
pytest tests/ --cov=krewlyzer --cov-report=html
```

!!! tip
    **Modifying a feature?** Check the [Feature → Test Map](testing-guide.md#feature--test-map) to find which test file to update.

---

## Rust Development

### Building

!!! warning "Always build from **project root**, not `rust/`"
    Running `maturin develop` from `rust/` builds a `krewlyzer_core` wheel that
    does NOT update the `.so` at `src/krewlyzer/_core.cpython-*.so`.
    Running from the project root builds the `krewlyzer` wheel which correctly
    installs the extension module.

```bash
# Debug build (fast compile, slow run)
maturin develop

# Release build (slow compile, fast run)
maturin develop --release

# Verify the installed build timestamp
python -c "import krewlyzer._core as c; import os, datetime; print(datetime.datetime.fromtimestamp(os.path.getmtime(c.__file__)))"
```

### Testing Rust

```bash
# Run Rust tests (currently minimal)
cargo test

# Check before committing
cargo clippy -- -D warnings
cargo fmt --check
```

### Debugging

```bash
# Enable verbose logging
RUST_LOG=debug krewlyzer run-all -i sample.bam ...

# Or in Python
python -c "
import logging
logging.basicConfig(level=logging.DEBUG)
from krewlyzer import _core
# ... your test code
"
```

---

## Code Style

### Python

- Use `typer` for CLIs
- Use `rich` for logging/progress
- Type hints for all public functions
- Docstrings (Google style)

### Rust

- Run `cargo fmt` before committing
- Address `cargo clippy` warnings
- Use `anyhow::Result` for error handling
- Log with `log::info!`, `log::debug!`

---

## Known Gotchas

### `Path.with_suffix()` and Compound Extensions

!!! danger "NEVER use `Path.with_suffix()` on paths with compound dot-separated names"

Krewlyzer output files use compound names like `sample.MDS.exon`, `sample.EndMotif.ontarget`,
`sample.FSC.regions.e1only`. Python's `Path.with_suffix()` replaces only the **last** dot-segment,
which silently corrupts these paths:

| Expression | Expected | Actual |
|---|---|---|
| `Path("P-XXX.MDS.exon").with_suffix(".tsv")` | `P-XXX.MDS.exon.tsv` | `P-XXX.MDS.tsv` ❌ |
| `Path("P-XXX.MDS.ontarget").with_suffix(".tsv")` | `P-XXX.MDS.ontarget.tsv` | `P-XXX.MDS.tsv` ❌ |
| `Path("P-XXX.EndMotif").with_suffix(".tsv")` | `P-XXX.EndMotif.tsv` | `P-XXX.tsv` ❌ |

**Safe pattern — always use string concatenation:**

```python
# ✅ CORRECT: preserves all dot-segments
output_path = base.parent / (base.name + ".tsv")

# ❌ WRONG: replaces last dot-segment
output_path = base.with_suffix(".tsv")
```

**Compound names in krewlyzer** (all vulnerable to `with_suffix()`):
`MDS.exon`, `MDS.gene`, `MDS.ontarget`, `EndMotif`, `EndMotif.ontarget`,
`BreakPointMotif`, `EndMotif1mer`, `FSC.gene`, `FSC.regions`,
`FSC.regions.e1only`, `OCF.sync`, `TFBS.sync`, `ATAC.sync`.

This gotcha caused a silent data loss bug in v0.8.0 where `MDS.exon.tsv` and
`MDS.gene.tsv` were never generated. Test coverage: `tests/unit/test_compound_extension.py`.

---

### PyO3 + Rayon: Always Release the GIL Before `par_iter`

When calling Rayon `par_iter()` from a `#[pyfunction]`, the GIL must be
released first. Otherwise, `pyo3-log` (our global logger) tries to acquire
the GIL from worker threads while the main thread holds it — **deadlock**.

```rust
// ✅ CORRECT: release GIL before parallel work
fn my_function(py: Python, ...) -> PyResult<...> {
    let results = py.allow_threads(|| {
        items.par_iter().map(|item| {
            info!("Processing {}", item);  // safe — GIL is released
            process(item)
        }).collect()
    });
    Ok(results)
}

// ❌ WRONG: GIL held during par_iter
fn my_function(...) -> PyResult<...> {
    let results = items.par_iter().map(|item| {
        info!("Log from worker");  // DEADLOCK — pyo3-log needs GIL
        process(item)
    }).collect();
    Ok(results)
}
```

**Affected modules** (all patched in v0.8.3):
`mfsd.rs`, `uxm.rs`, `extract_motif.rs`, `region_mds.rs`.

**Rule**: Any `#[pyfunction]` using `rayon::par_iter()` MUST accept `py: Python`
and wrap the parallel block in `py.allow_threads(|| { ... })`.

This gotcha caused 16-hour wall-time hangs on the IRIS HPC cluster in v0.8.2.

---

### `_core.pyi` — Rust Extension Stub Maintenance

`src/krewlyzer/_core.pyi` is a **type stub** for the compiled Rust/PyO3 extension
(`krewlyzer._core`). It tells mypy what functions and submodules exist without
inspecting the binary `.so` — following the same pattern as
[py-gbcms `_rs.pyi`](https://github.com/msk-access/py-gbcms/blob/main/src/gbcms/_rs.pyi).

**Update this file whenever you:**

- Add a new `#[pyfunction]` to any `rust/src/*.rs` file
- Add a new sub-PyModule registered in `rust/src/lib.rs`
- Change the signature (parameters or return type) of an existing exported function

```bash
# After updating rust/src/*.rs, update the stub and verify:
python -m mypy src/krewlyzer/ --ignore-missing-imports --no-error-summary
# Must exit 0 with no output. Commit .rs and .pyi changes together.
```

!!! warning "Stub drift causes CI failures"
    If `_core.pyi` is out of sync, mypy will report `attr-defined` errors in
    Python files that call the Rust functions, even if the code runs correctly at runtime.

---

## Contributing Checklist

- [ ] Code follows existing patterns
- [ ] Added/updated tests
- [ ] Updated documentation
- [ ] Ran `pytest tests/` — 357 pass, 4 skipped
- [ ] If Rust functions changed: updated `src/krewlyzer/_core.pyi` stub
- [ ] Ran Python lint (matches CI lint job):
    ```bash
    ruff check src/krewlyzer/
    black --check src/krewlyzer/
    python -m mypy src/krewlyzer/
    python scripts/check_output_format.py
    ```
- [ ] Ran Rust lint:
    ```bash
    cargo fmt && cargo clippy -- -D warnings
    ```
- [ ] Updated CHANGELOG.md

See [CONTRIBUTING.md](contributing.md) for full guidelines.

---

# FILE: docs/development/release-guide.md

# Release Guide

This guide documents the process for releasing new versions of Krewlyzer following Git Flow.

---

## Prerequisites

- Git LFS installed and configured
- Access to push to `origin`
- All tests passing on develop branch

!!! important
    **Version Format**: Use `0.5.2` (no `v` prefix) everywhere - code, filenames, and git tags.

---

## Git Flow Overview

```mermaid
gitGraph
    commit id: "develop"
    branch release/X.Y.Z
    commit id: "bump version"
    commit id: "update CHANGELOG"
    checkout main
    merge release/X.Y.Z tag: "X.Y.Z"
    checkout develop
    merge release/X.Y.Z
```

---

## Phase 1: Create Release Branch

```bash
# Ensure you're on latest develop
git checkout develop
git pull origin develop

# Create release branch
git checkout -b release/X.Y.Z

# Verify
git branch --show-current
```

---

## Phase 2: Update Version Files

### Version Locations

Line numbers are deliberately omitted: the previous table pointed at
`wrapper.py:674` and `feature_serializer.py:54,291`, none of which held a
version by the time anyone read it. A stale pointer in a release checklist is
worse than no pointer, because it invites editing the wrong line.

| Category | File | Notes |
|----------|------|-------|
| **Python** | `src/krewlyzer/__init__.py` | `__version__` — the single source of truth |
| **Python** | `pyproject.toml` | packaging metadata |
| **Rust** | `rust/Cargo.toml` | crate version |
| **Rust** | `rust/Cargo.lock` | auto-updated by `cargo check` |
| **Nextflow** | `nextflow/nextflow.config` | `manifest.version` — **not** a container tag; there is no container pin in this file, and the `sed` over container tags never matches it. 0.9.0 shipped with this still reading 0.8.3. Pinned by `tests/unit/test_nextflow_version.py` |
| **Nextflow** | `nextflow/main.nf` | container tag |
| **Modules** | `nextflow/modules/local/krewlyzer/*/main.nf` | 2 per module (container + `versions.yml`) |

Everything on the Python side other than `__init__.py` imports `__version__`.
`wrapper.py` and `core/feature_serializer.py` used to keep their own copies;
`tests/unit/test_version_stamp.py` fails if one reappears.

### Quick Update Script

```bash
VERSION="X.Y.Z"
OLD_VERSION="A.B.C"  # Current version before bump

# Python
# src/krewlyzer/__init__.py is the single source of truth for the Python side.
# wrapper.py and core/feature_serializer.py used to carry their own copies and
# needed their own sed lines; they now import __version__, so there is nothing
# to substitute. tests/unit/test_version_stamp.py fails if a copy reappears.
sed -i '' "s/__version__ = \".*\"/__version__ = \"${VERSION}\"/g" src/krewlyzer/__init__.py
sed -i '' "s/version = \"${OLD_VERSION}\"/version = \"${VERSION}\"/g" pyproject.toml

# Rust
sed -i '' "s/version = \"${OLD_VERSION}\"/version = \"${VERSION}\"/g" rust/Cargo.toml
cd rust && cargo check && cd ..

# Nextflow
sed -i '' "s/${OLD_VERSION}/${VERSION}/g" nextflow/nextflow.config
sed -i '' "s/${OLD_VERSION}/${VERSION}/g" nextflow/main.nf
find nextflow/modules -name "main.nf" -exec sed -i '' "s/${OLD_VERSION}/${VERSION}/g" {} \;
```

!!! warning "Verify the bump landed"
    Every command above depends on `OLD_VERSION` being exactly right, and
    nothing in `sed` reports a pattern that matched nothing. Run this
    afterwards — it fails if `__init__.py`, `pyproject.toml` and
    `rust/Cargo.toml` disagree, or if any module has reintroduced a version
    literal of its own:

    ```bash
    pytest tests/unit/test_version_stamp.py -q
    ```

    Then confirm nothing is left behind:

    ```bash
    git grep -n "${OLD_VERSION}" -- . ':!CHANGELOG.md' ':!docs'
    ```

    Remaining hits in `CHANGELOG.md` and `docs/` are expected: those are
    historical references to how an older release behaved, and rewriting them
    would falsify the record.

---

## Phase 2.5: Update Documentation Versions

Docker image versions are referenced in documentation files:

| File | Version Location |
|------|------------------|
| `docs/index.md` | Docker pull and run examples |

Verify rather than trust this table — it previously named three files that hold
no version at all, which is the stale pointer this guide warns about in Phase 2:

```bash
grep -rn "ghcr.io/msk-access/krewlyzer:[0-9]" docs/ README.md
```

### Update Script

```bash
OLD_VERSION="A.B.C"
VERSION="X.Y.Z"

# Substitute only the container tag, never a bare version number: docs contain
# historical references ("default changed in 0.9.0") that a blanket sed would
# falsify.
grep -rln "krewlyzer:${OLD_VERSION}" docs/ README.md \
  | xargs sed -i '' "s|krewlyzer:${OLD_VERSION}|krewlyzer:${VERSION}|g"

# Verify
grep -rn "ghcr.io/msk-access/krewlyzer:[0-9]" docs/ README.md
```

!!! note "`:latest` is published"
    `release.yml` tags every release as both `:X.Y.Z` and `:latest`, and the
    README's quick-start pulls `:latest` deliberately. This guide previously
    claimed the opposite; three sources disagreed with it.

    Pin an explicit version anywhere reproducibility matters -- a pipeline
    module, a paper's methods -- and leave `:latest` to the quick-start.

---

## Phase 2.6: Regenerate the aggregated documentation

`krewlyzer_all_docs.md` is a single-file concatenation of `docs/`, generated
rather than hand-maintained. Any doc edit in the release — including the
version bumps in Phase 2.5 — leaves it stale.

```bash
python scripts/build_all_docs.py
```

CI runs `--check` and fails if it is out of date, so this cannot be skipped
silently.

---

## Phase 2.7: Stamp the bundled PONs — only if they were rebuilt

**Skip this unless the models changed in this release.** A stamp is a claim
about which krewlyzer semantics a model's baselines match, not a shipping
label, and re-stamping an unchanged model rewrites 543 MB of Parquet to say
something it already said. Every rewrite is a new immutable LFS object, so a
release cadence of six a year adds ~3 GB annually of byte-different,
information-identical blobs — against a download quota that is already
exhausted.

It is also a footgun. Phase 2.8 warns that raising the floor requires a
*rebuild*, "not merely a re-stamp", because stamping a model that predates a
semantic change "would launder exactly the incompatibility the floor exists to
catch". Stamping by default puts that laundering one command away, two sections
earlier in the same checklist.

A model stamped 0.9.0 keeps clearing a `(0, 9, 0)` floor at any later release,
so nothing breaks by leaving it alone. 0.9.1 skipped this step for exactly that
reason.

When the models *were* rebuilt: the version-update script in Phase 2 uses
`sed`, and a PON is a Parquet file — so they are the one place a version
literal does not get updated by it. They record the version of whatever built
them, which is a `develop` checkout still reporting the previous release.

```bash
krewlyzer stamp-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet --version X.Y.Z
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet
```

A stamp changes the file, and so the data folder's digest: update it as
[Registering Assets](contributing-data.md#registering-assets) says.

`stamp-pon` refuses to stamp a model that fails `validate-pon`, so a broken
model cannot be blessed by this step. Re-run `validate-pon` afterwards anyway:
the file that ships should be the file that was checked.

Commit the restamped models with `git lfs push --all` **before** pushing the
branch, or the pointers land without the objects.

## Phase 2.8: Does this release change what a PON means?

Almost always **no**, and then there is nothing to do here.

`MIN_PON_VERSION` in `src/krewlyzer/pon/provenance.py` is a compatibility
floor, not the package version. It is a tuple — `(0, 9, 0)` — precisely so the
`sed` in Phase 2 cannot move it, and so a PON stamped 0.9.0 keeps working
across ordinary releases. Ordinary releases leave it alone.

Raise it **only** when this release changes what an existing feature *means*,
such that a PON built before it would score samples against a different
quantity. The 0.9.0 examples:

- `wps_background` held a hardcoded `167.0 / 5.0` for every group
- six σ floors turned "no spread measured" into a divisor
- region-MDS was fitted over 65–400 bp while samples are measured over
  65–1000 bp — a median bias of +1.15 σ in every gene

The next release is one: it ships the new WPS coordinate convention (#83), which
moves every WPS value a baseline holds. Its version bump fails
`test_a_release_after_the_wps_convention_change_raises_the_floor` until the floor
moves past the last release built with the old convention.

Raising it is two edits: the tuple, and its `pon.min_version` entry in
`src/krewlyzer/validate/claims.py`, which pins the value the docs quote. The
tests read the floor rather than restating it, so they move with it.

Adding a *new* feature or block is not that: an older PON simply lacks it, and
`validate-pon`'s packing-list check reports the absence.

If you do raise it, every bundled PON must be rebuilt — not merely re-stamped.
Stamping a model that predates the change would launder exactly the
incompatibility the floor exists to catch.

Raising it also refuses, when scored against a PON, every sample an older release
extracted: its GC factor tables are held to the same floor, by the release recorded
beside its BED. Cohorts scored against the rebuilt PONs are re-extracted, not only
re-scored.

The floor guards one direction only. A release before it refuses only a model
older than *its own* floor, so it accepts a model built by a release that raised
it and scores against it with no error: after the WPS convention change, WPS
measured one way against baselines measured the other. Rolling back past a
raised floor therefore takes the PONs back too. The models bundled in the
Docker image go back with the image. A model from outside the image does not:
one passed by path (`--pon-model`, or the pipeline's `--pon_model` or a
samplesheet's `pon` column), or one read from the data
folder `KREWLYZER_DATA_DIR` names, which takes the place of the image's own.
(A release that checks that folder's `DIGEST` refuses another release's folder;
one from before the check does not.)
Point each at the earlier release's models, or skip PON scoring: `--skip-pon`
on the command line, which refuses `--pon-model` beside it, or `--skip_pon` in
the pipeline, which ignores every PON source.

To answer the question, diff this release against the commit each bundled PON
was built from, rather than relying on memory. A PON records it
(`krewlyzer_commit`: build-pon runs only from a commit with no uncommitted
changes), `stamp-pon` leaves it alone, and `validate-pon` prints it on each
model's first line ("built by krewlyzer X.Y.Z at commit <sha>"):

```bash
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet
git diff <sha> -- rust/src src/krewlyzer
```

A model built before the commit was recorded says "commit unrecorded"; for it,
memory is all there is.

## Phase 3: Update CHANGELOG

Add new entry at the top of `CHANGELOG.md`:

```markdown
## [X.Y.Z] - YYYY-MM-DD

### Added
- Feature descriptions

### Changed
- Breaking changes and modifications

### Fixed
- Bug fixes

### Documentation
- Doc updates
```

---

## Phase 4: Verify and Commit

```bash
# Run tests
pytest tests/ -v --tb=short

# Verify Rust compiles
cd rust && cargo check && cd ..

# Check version
python -c "from krewlyzer import __version__; print(__version__)"

# Commit
git add -A
git commit -m "chore: bump version to X.Y.Z"

# Push release branch for review
git push -u origin release/X.Y.Z
```

---

## Phase 4.5: Re-pin the data image — only if the bundled data changed

**Skip this unless `src/krewlyzer/data/**` changed in this release.**

CI reads the bundled data out of the release image rather than pulling 674 MB of
LFS on every push, pinned by digest in `.github/data-image.txt`. The pin is a
digest and not `:latest` so a re-run of an old commit's CI uses the same bytes
the original run did.

Do this **after** the tag has published the image, since the digest does not
exist until then:

```bash
TOKEN=$(curl -s "https://ghcr.io/token?scope=repository:msk-access/krewlyzer:pull" | jq -r .token)
curl -sI -H "Authorization: Bearer $TOKEN" \
  -H "Accept: application/vnd.oci.image.index.v1+json" \
  "https://ghcr.io/v2/msk-access/krewlyzer/manifests/X.Y.Z" | grep -i docker-content-digest
```

Put that digest on the last line of `.github/data-image.txt`, update the version
comment above it, and land it on `develop` with the back-merge.

!!! note "Forgetting this costs LFS budget, and it announces itself"
    The pin only has to move when the *data* moves. CI takes a file from the
    image only when it is byte-identical to the one this commit records, and
    downloads the others from LFS (`scripts/restore_lfs_objects.py`), so a stale
    pin cannot serve the wrong data. But every run downloads the changed files
    again, and a notice on the run names them and their size. The bundled PONs
    are 570 MB of the 674 MB, so merge a change to them just before the release.

---

## Phase 5: Finalize Release

Open a PR from the release branch into `main` and get it reviewed. `main` has no
`pull_request` rule, so GitHub will report `BLOCKED` from the `update` rule while
an admin merge still goes through — that status is not a real blocker.

**Merge with a merge commit, never squash.** The tag sits on this history; a
squash flattens the release branch into one commit and the `--no-ff` shape the
rest of this guide assumes is gone.

```bash
# After the PR is merged, tag the merge commit on main
git checkout main
git pull origin main

# Confirm you are tagging the right thing before you publish anything
grep -h '"X.Y.Z"' pyproject.toml rust/Cargo.toml src/krewlyzer/__init__.py | wc -l   # expect 3
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet                     # expect 0 findings

git tag -a X.Y.Z -m "Release X.Y.Z"
git push origin X.Y.Z
```

Pushing the tag triggers `release.yml`, which **publishes to PyPI and pushes the
container**. PyPI cannot be un-published, only yanked — so verify before pushing
the tag, not after.

### Sync develop: merge `main`, not the release branch

```bash
# Open a PR: base develop, head main  (develop requires one approval)
gh pr create --base develop --head main --title "Merge main back to develop after X.Y.Z"
```

Git Flow's usual advice is `git merge --no-ff release/X.Y.Z` into `develop`. **Do
not do that here.** It leaves each branch holding a merge commit the other lacks,
so `main` sits permanently one commit ahead and there is no cheap way to ask
whether everything released is also in `develop`.

Merging `main` instead makes it an ancestor of `develop`, so the question has a
one-line answer that is valid after every release:

```bash
git merge-base --is-ancestor main develop && echo "develop has everything released"
```

The two produce identical *files*; only the graph differs. Adopted during 0.9.0.

### The GitHub Release

`release.yml` creates it, using the CHANGELOG section for the tag as the body.
Two consequences worth knowing before you tag:

- **A missing CHANGELOG section fails the step.** It runs last, so PyPI and the
  container are already published if this is what breaks — write the section
  first.
- **Long sections are truncated** at a heading boundary with a link to the full
  entry. 0.9.0's was 103,376 characters against GitHub's 125,000 limit.

Before 0.9.0 this was manual and got forgotten, which is why the guide now says
so explicitly rather than leaving the Releases page to habit.

### Confirm it actually published

The `Published artifacts` workflow runs automatically once `Release` finishes
and asks the registries directly — PyPI, GHCR, the docs site's `stable` alias,
and the Release object. Same check by hand:

```bash
python scripts/check_release_artifacts.py
```

It exists because 0.9.0 passed every workflow while the docs site served 0.8.3
and no Release object existed. Green CI means the steps that *are* configured
ran; it says nothing about steps that were deleted or never written. Exit 2 is
"could not reach a registry" and is not a pass — rerun it.

### Clean up

```bash
git branch -d release/X.Y.Z
git push origin --delete release/X.Y.Z
```

---

## Git LFS

Large files are tracked via Git LFS (see `.gitattributes`):

```
src/krewlyzer/data/**/*.gz filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.parquet filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.bed filter=lfs diff=lfs merge=lfs -text
```

Ensure Git LFS is installed before cloning:

```bash
git lfs install
git clone https://github.com/msk-access/krewlyzer.git
```

---

## Nextflow Module Locations

Each module has 2 version references:

| Module | Container Line | versions.yml Line |
|--------|----------------|-------------------|
| build_pon | 13 | 63 |
| extract | 13 | 68 |
| fsc | 14 | 67 |
| fsd | 13 | 60 |
| fsr | 13 | 63 |
| mfsd | 13 | 62 |
| motif | 13 | 55 |
| ocf | 13 | 63 |
| region_entropy | 14 | 73 |
| region_mds | 14 | 79 |
| runall | 18 | 183 |
| uxm | 13 | 55 |
| wps | 14 | 76 |

---

# FILE: docs/development/testing-guide.md

# Testing Guide

## Overview

Krewlyzer has **248 tests** covering all features via pytest.

| Category | Tests | Speed | Location |
|----------|:-----:|-------|----------|
| **Unit** | 155 | <1s | `tests/unit/` |
| **Integration** | 52 | 5-30s | `tests/integration/` |
| **CLI** | 10 | 2-5s | `tests/cli/` |
| **E2E** | 3 | 30-60s | `tests/e2e/` |
| **Asset Resolution** | 19 | <1s | `tests/test_asset_resolution.py` |

!!! note
    **Rust code is tested via Python.** The `test_rust_python_equivalence.py` suite verifies Rust output matches Python implementations.

---

<a id="feature--test-map"></a>
## Feature → Test Map

**When modifying a feature, update the corresponding test file:**

| Feature | Test File(s) | Tests |
|---------|--------------|:-----:|
| **FSC** | `unit/test_fsc.py` | 7 |
| **FSD** | `unit/test_fsd.py`, `integration/test_fsd_cli.py` | 8 |
| **FSR** | `integration/test_fsr_cli.py` | 3 |
| **WPS** | `unit/test_wps.py`, `integration/test_wps_cli.py` | 19 |
| **Motif** | `integration/test_motif.py` | 3 |
| **OCF** | `integration/test_ocf.py` | 1 |
| **mFSD** | `integration/test_mfsd.py` | 9 |
| **UXM** | `integration/test_uxm.py` | 1 |
| **Region Entropy** | `integration/test_region_entropy.py` | 10 |
| **Extract** | `integration/test_extract.py` | 4 |
| **PON Model** | `unit/test_pon_model.py` | 51 |
| **PON Validation** | `unit/test_pon_validation.py` | 14 |
| **PON Build** | `integration/test_pon.py`, `test_pon_dual_gc.py` | 8 |
| **Gene BED** | `unit/test_gene_bed.py` | 25 |
| **Asset Manager** | `unit/test_asset_manager.py` | 10 |
| **External Data Dir** | `unit/test_external_data_dir.py` | 6 |
| **Asset Resolution** | `test_asset_resolution.py` | 19 |
| **BGZF Reader** | `unit/test_bgzf_reader.py` | 5 |
| **Normalization** | `unit/test_normalization.py` | 6 |
| **run-all flags** | `unit/test_run_all_flags.py` | 6 |
| **Rust/Python** | `unit/test_rust_python_equivalence.py` | 11 |
| **Real Data** | `integration/test_real_data.py` | 5 |

---

## Running Tests

```bash
# All tests
pytest tests/

# By category
pytest tests/unit/           # Fast unit tests
pytest tests/integration/    # Tool integration
pytest tests/e2e/            # Full pipeline

# Specific feature
pytest tests/unit/test_fsc.py
pytest tests/unit/test_wps.py -v

# Stop on first failure
pytest -x

# With coverage
pytest tests/ --cov=krewlyzer --cov-report=html
```

---

## Test Markers

```bash
pytest -m unit           # Unit tests only
pytest -m integration    # Integration tests
pytest -m "not slow"     # Skip slow tests
```

---

## Data Availability

!!! important
    The **entire `src/krewlyzer/data/` folder is EXCLUDED from PyPI wheels** to keep size <100MB.
    Tests that require bundled data files are **automatically skipped** in CI/PyPI installs.

### Data by Install Method

| Install Method | Data Files | Test Coverage |
|----------------|:----------:|:-------------:|
| `pip install krewlyzer` (PyPI) | ❌ None | ~85% (skips asset tests) |
| `pip install -e .` (git clone) | ✅ All | 100% |
| Docker image | ✅ All | 100% |

### How It Works

Tests that verify bundled assets use the `@requires_data` decorator from `conftest.py`:

```python
from conftest import requires_data

@requires_data
class TestAssetManager:
    def test_gene_bed_exists(self):
        # Skipped if data not available
        ...
```

### Running Full Tests Locally

```bash
# Clone the repository (includes data/)
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer

# Development install (uses source data directly)
pip install -e ".[test]"

# Run all tests - data-dependent tests will pass
pytest tests/ -v
```

### External Data Directory

For PyPI installs, you can provide data via environment variable:

```bash
export KREWLYZER_DATA_DIR=/path/to/krewlyzer/src/krewlyzer/data
pytest tests/ -v
```

---

## Fixtures

Key fixtures from `tests/conftest.py`:

| Fixture | Description |
|---------|-------------|
| `temp_bam` | Minimal BAM with proper pair |
| `temp_bedgz` | Minimal BED.gz (3 fragments) |
| `temp_reference` | FASTA reference (12kb chr1) |
| `temp_bins` | FSC bins file |
| `temp_arms` | FSD arms file |
| `temp_transcripts` | WPS transcripts file |
| `temp_ocr` | OCF regions file |
| `temp_vcf` | mFSD variants file |
| `full_test_data` | Bundle for run-all |
| `real_bam` | Production data (3142 reads; header matches the 2Mb `real_reference`) |
| `real_pon` | MSK-ACCESS v1 PON |

---

## Adding Tests

### Naming Convention
- **File**: `test_<feature>.py`
- **Function**: `test_<action>_<expected>()`

### Example Unit Test
```python
@pytest.mark.unit
def test_fsc_counts_fragments_by_size(temp_bedgz, temp_bins):
    """FSC should categorize fragments into size bins."""
    result = fsc.count_fragments(temp_bedgz, temp_bins)
    
    assert "core_short" in result.columns
    assert result["total"].sum() > 0
```

### Example Integration Test
```python
@pytest.mark.integration
def test_fsc_cli_produces_output(temp_bedgz, temp_bins, tmp_path):
    """FSC CLI should write TSV output."""
    from typer.testing import CliRunner
    from krewlyzer.cli import app
    
    runner = CliRunner()
    result = runner.invoke(app, [
        "fsc", "-i", str(temp_bedgz), 
        "-b", str(temp_bins), "-o", str(tmp_path)
    ])
    
    assert result.exit_code == 0
    assert (tmp_path / "test.FSC.tsv").exists()
```

### Example Data-Dependent Test
```python
from conftest import requires_data

@requires_data
def test_bundled_gene_bed_loads(manager):
    """Test bundled gene BED (only runs with source data)."""
    path = manager.get_gene_bed("xs1")
    assert path.exists()
```

---

## See Also

- [Developer Guide](developer-guide.md) - Setup and architecture
- [Contributing](contributing.md) - PR process

---

# FILE: docs/features/core/extract.md

# Fragment Extraction

**Command**: `krewlyzer extract`

!!! info "Plain English"
    Extract converts your BAM file into cfDNA fragments with quality information.
    It's the first step for most analyses—think of it as "preprocessing" your sequencing data.

    **Key output**: `.bed.gz` file containing fragment coordinates and GC correction factors.

---

## Purpose
The `extract` module serves as the entry point for most analysis workflows. It processes a BAM file to extract valid cell-free DNA (cfDNA) fragments and saves them in a standardized, compressed BED format with GC content.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM[BAM File] --> RUST[Rust Backend]
    REF[Reference FASTA] --> RUST
    GC_REF[GC Reference] --> RUST
    
    RUST --> BED["sample.bed.gz"]
    RUST --> META["metadata.tsv"]
    RUST --> FACTORS["correction_factors.tsv"]
    
    subgraph "With --target-regions"
        TARGETS[Target BED] --> RUST
        RUST --> GC_OFF["GC model from OFF-target only"]
    end
```

---

## Biological Context
Raw sequencing data (BAM) contains reads that must be paired and filtered to reconstruct physical DNA fragments. This step standardizes the data, removing PCR duplicates and low-quality mappings, ensuring downstream analysis focuses on high-confidence unique molecules.

---

## Usage
```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output_dir/ [options]
```

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input BAM file |
| `--reference` | `-r` | PATH | *required* | Reference genome FASTA (indexed) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--genome` | `-G` | TEXT | hg19 | Genome build for bundled assets (targets, blacklist, GC reference); an unknown build is an error, and so is a bundled file the run needs that is missing (see `--assay` and `--exclude-regions`) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for auto-loading bundled targets. A named assay whose bundled targets are missing is an error, not WGS; `wgs` has none by design |
| `--target-regions` | `-T` | PATH | | Target BED (panel mode: one GC model per population) |
| `--skip-target-regions` | | FLAG | | Disable panel mode even when --assay is specified |
| `--gc-correct` | | FLAG | True | Compute GC correction factors. The genome's GC reference must then be in the data folder (`KREWLYZER_DATA_DIR`, or the copy in the package): a missing one, an unfetched LFS pointer, or a file the fit cannot read, fails the run before the pass over the BAM. `--no-gc-correct` skips only the factor tables: `--assay` targets and the blacklist still apply, as in `run-all` |
| `--exclude-regions` | `-x` | PATH | bundled blacklist | BED file of regions to exclude (default: the genome's bundled blacklist, with or without `--gc-correct`; if it is missing, that is an error). To exclude nothing, pass an empty file or `/dev/null`. A directory is refused, and so is anything else not a regular file (a pipe, as process substitution gives, or a device, which may never end). So is a file with a line that cannot be read (fewer than 3 tab-separated fields, a coordinate that is not a whole number or is above 2147483647, an end not past its start), named with its line |
| `--mapq` | `-q` | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--skip-duplicates` | | FLAG | True | Skip duplicate reads |
| `--require-proper-pair` | | FLAG | True | Require proper read pairs |
| `--fragment-export` | | FLAG | | Also write `{sample}.fragments.parquet`, [a row for each fragment](#the-fragments-file) |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.bed.gz` | [One line for each fragment](#the-fragment-bed): its place and its GC, block-gzipped |
| `{sample}.bed.gz.tbi` | Tabix index for random access |
| `{sample}.metadata.tsv`  | Run statistics and configuration (tabular) |
| `{sample}.gc_model.parquet`, `{sample}.gc_model.ontarget.parquet` | The [GC model](../../reference/output-files.md#gc-models) of the off-target fragments and, with targets, of the on-target ones: for each population with at least 100,000 fragments to fit it on |
| `{sample}.correction_factors.tsv` | GC correction factors (with --gc-correct), when at least one length bin had enough fragments to fit |
| `{sample}.fragments.parquet` | With `--fragment-export`: a row for each line of the BED |

`{sample}.metadata.*` is the sample's record, and downstream's completion marker. It repeats the
filters this run applied (`filters_mapq`, `filters_min_length`, `filters_max_length`,
`filters_skip_duplicates`, `filters_require_proper_pair`, and `filters_blacklist_sha256`, the
blacklist's SHA-256) and says in `gc_correction_computed` whether the off-target factor table was
written.

`extract` refuses, before writing anything, a folder that holds any feature table for the sample
(UXM's aside: it reads the BAM at a fixed mapq, never the BED) or whose record run-all or a single
tool has written into: a new BED would leave the tables made from the old one looking current, and
replacing that record would drop its provenance and stage columns. Rerunning `extract` over a
folder it wrote alone is allowed, with the same genome, assay, targets, format and filters; other
filters are refused like any other setting. The targets are compared by file name and by their
intervals (`target_regions_sha256`): another `targets.bed` of the same name is refused, and the same
file at another path, as Nextflow stages it, is accepted. run-all reuses a BED `extract` wrote only when the
filters match; with others it is refused. It also reuses one only when the record names this run's
commit and neither run had uncommitted changes (`krewlyzer_commit`, `krewlyzer_dirty`); otherwise
it extracts the BED again, with its GC factor and motif tables, so the record never names code
that did not make them. From a tree with uncommitted changes, or an install that names no commit
(a plain `pip install .`), every run-all extracts again.

A record written before `target_regions_sha256` names its target BED by file name only, which
cannot show which target BED split the BED. run-all extracts such a BED again, under this run's
target BED, and rewrites or removes every table it was split for: a panel folder from an earlier
release is extracted again on its first run-all, one more read of the BAM. Whenever run-all
extracts again, it first removes, with the earlier record, the earlier run's tables made from the
BED it replaces, and UXM's, which reads the BAM, unless that record names this run's code. A run-all
stopped after moving the new BED in (a time limit, a preempted node) leaves that BED and its
record with none of them beside it until the next run-all, not the earlier run's tables under a
record naming this run's code. The tools reading the BED
cannot extract: under such a record, the folder's or the one beside
a BED they are given from another folder, they compare the target BED by name only and say so
in a WARNING, and their on-target tables are corrected with the GC
factors fitted on the earlier split until run-all extracts the BED again. Both refuse a folder where the BED, its index, the record,
a GC factor table or the fragments file is a link to a file elsewhere: every check would read it as this folder's own,
and the record is stamped in place, through the link into the other folder.

A rerun writes its BED, index, GC factor tables, fragments file and record into a hidden folder inside the output
folder (`.{sample}.extracting.*`) and moves them in only once every one is written, so a rerun
that fails before then (a BAM damaged mid-file, a full disk while the BED, its index, a GC factor
table or the record is written, a GC reference that cannot be read, Ctrl-C) exits non-zero and
leaves the earlier files byte-identical, still matching each other. Only a population with no
fragments, or none that can be fitted, writes no table and goes on with a warning; like any rerun
that writes none, it removes the earlier one. The earlier record is removed before anything moves
and the new one moves in last, so a record is in the folder only once every other file of its run
is. If a move
itself fails, or is interrupted, the folder holds no record, so
nothing vouches for what is left, and the error says to run again into a fresh output folder (a
folder holding feature tables refuses `extract` and run-all without a record). With
`--output-format both`, a move failing between the record's two copies leaves the new set whole,
and the error names the copy that is in; if a copy of the earlier record cannot be removed, nothing
has moved, and the error names the copies left. A successful rerun replaces the index, and removes
the earlier tables whether or not it fitted its own, since a table belongs to the BED it was fitted
on. The
earlier BED stays until the new one is moved in, so the folder needs room for both. The hidden
folder is removed however the run fails, unless the process is ended by a signal (a scheduler's
time limit or cancellation, `kill`): then it is left behind, with what it held, a BED among it.
Nothing reads it, and the next extraction of the sample into the folder names it in a warning;
once no extraction is running into the folder, it can be deleted. run-all's extraction, and the
PON build's for each donor, work the same way.

`--chromosomes` was removed. It was accepted and ignored, so a run asking for one chromosome
wrote the whole genome; it is now refused as an unknown option. There is no chromosome subset:
to lower memory, lower `--threads`.

### The Fragment BED

`{sample}.bed.gz` has five tab-separated columns and no header, sorted by contig and start:

| Column | Description |
|--------|-------------|
| `chrom`, `start`, `end` | The fragment, 0-based and half-open |
| `gc` | GC fraction of all its bases on the reference, to 4 decimals. `NA` where the reference has no A, C, G or T there, or lacks the contig |
| `gc_count` | How many of its bases are G or C, without the outer 10 on each side: with the length, what the [GC model](../../guides/gc-correction.md) looks it up by. `.` where one of the bases counted is unknown (N), or fewer than 20 are left to count |

Every feature but the motifs, mFSD and UXM is computed from this file. A line that is not of this form
is an error that names it, and no table is written. So is a BED of an earlier version, which has four
columns: extract the sample again.

### The Fragments File

The BED keeps five values of each fragment. `--fragment-export` also
writes `{sample}.fragments.parquet`, with what else the fragment's two reads say of it: how they
align, their qualities, clips and first 8 bases, the raw reads behind a consensus read, and the
fragment's distance to the nearest target. Row *i* of the file is line *i* of the BED.
[Output files](../../reference/output-files.md#fragments) lists its 49 columns and shows how to read
one region of it.

- No feature is computed from it, and no other output changes when it is written.
- It is as sensitive as the BAM. Keep it where the BAM may be kept.
- Expect 12 to 16 bytes a fragment: about 150 MB for 10 million fragments. Before the pass over the BAM,
  the run stops if the disk has less than 17 bytes free for every two reads that the BAM's index
  counts. It does not see a quota. A CRAM's index counts no reads, so there the run says that
  nothing was checked, and goes on.
- It is one set with its BED. `run-all` keeps both when it reuses the BED, with or without the flag.
  When it extracts again without the flag, it removes the earlier file and names it in a warning. With
  the flag, over a BED that has none, it extracts again.
- The record says whether the run wrote one: `fragment_export_status` is `ran` or `not_requested`.

### How a Fragment's Two Reads Are Used

A fragment is written once, from its read 1: that read's outer end and the aligner's template
length give the interval. Its two reads are joined by name as the BAM is read, and the log says how
they compare:

| In the log | The fragment is written | Meaning |
|------------|:---:|---------|
| pairs agree | yes | Both reads pass the filters, and their outermost bases are the interval written |
| pairs that do not | yes | Both pass, and their outermost bases are another interval |
| no read 2 joined | yes | Read 1 passes and no read 2 was joined to it |
| read 2 refused | yes | Read 2 fails MAPQ, or the duplicate or proper-pair filter |
| no read 1 joined | **no** | Read 2 passes and no read 1 was joined to it |
| read 1 refused | **no** | Read 2 passes; read 1 fails MAPQ, or the duplicate or proper-pair filter |

A read is joined to none when the BAM lacks its mate, or holds it unmapped, QC-fail or with a template
length outside the limits. Such a read 2 is a fragment that `extract` loses today, as is one whose
read 1 is refused. A read can also miss a mate that the BAM does hold: when the two start further
apart than the maximum length, when several fragments share one name, or when a mate position is wrong
within the maximum length of one of the 10 Mb borders between the parts that threads read. If both
pass, each is then counted in its own row and nothing is lost: the fragment is written from its read 1.

Fragments that the blacklist excludes are in none of the counts. The end motifs come from every read
that passes and is at least as long as a motif, so a lost fragment still gives one unless its read is
shorter. XS1's come from the reference instead, whatever the read's length: see the next section.

### Reads That Marianas Trimmed (XS1)

Marianas, which makes XS1's consensus reads, deletes 3 bases from both ends of each one it writes,
after it has removed the UMI. Its reads therefore place a fragment 3 bases inside its own ends: 6
bases too short, with bases 4 to 7 where its end motif should be. Extraction puts the 3 bases back
at each end of every read whose name starts with `Marianas:`. No other read changes.

- **Position and length** reach 3 bases further at both ends. The length limits, the blacklist, the
  targets and GC all use the fragment as restored.
- **Motifs** come from the reference, because the reads no longer hold those bases. A variant in the
  last bases of a fragment is therefore not seen in its motif.
- **At a contig's end** a fragment is restored only as far as the contig goes, and an end that lies
  past it gives no motif. Nor does any end on a contig that the reference lacks. A warning says how
  many there are.

The UMI is not used, nor the positions in the read's name. XS2's reads (fgbio) are not trimmed. XS1
and XS2 end-motif tables still differ for reasons other than the trim, so do not compare one with
the other.

### GC Correction Factors Format

| Column | Description |
|--------|-------------|
| `len_bin` | Fragment length bin (0-16) |
| `gc_bin` | GC content (0.00-1.00) |
| `factor` | Correction multiplier |
| `observed` | Raw fragment count |
| `expected` | LOESS-predicted count |
| `n_fragments` | Number of fragments in bin |

---

## Panel Mode (--assay or --target-regions)

For targeted sequencing panels (MSK-ACCESS), use `--assay` to auto-load bundled targets, or `--target-regions` for a custom target file:

```bash
# Recommended: Auto-load bundled targets for xs2 assay
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --assay xs2

# Alternative: Explicit target file
krewlyzer extract -i sample.bam -r hg19.fa -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

### Why This Matters

```mermaid
flowchart TB
    subgraph "Without --target-regions"
        ALL[All Fragments] --> GC_ALL["GC model biased by capture"]
        GC_ALL --> BAD["❌ Incorrect correction"]
    end
    
    subgraph "With --target-regions"
        OFF[Off-Target Only] --> GC_OFF["GC model from unbiased reads"]
        GC_OFF --> GOOD["✅ Accurate correction"]
    end
```

**Problem**: On-target fragments have GC bias from hybridization probes. Using all fragments for GC modeling contaminates the correction factors.

**Solution**: With `--target-regions`, extraction fits two GC models, each from its own population's fragments: the off-target one against the genome's GC reference, the on-target one against the fragments its targets could yield. Every table weights each fragment by its own population's model ([GC correction](../../guides/gc-correction.md#panel-data-target-regions)).

### Outputs in Panel Mode

| Output | Description |
|--------|-------------|
| `correction_factors.tsv` | GC factors from **off-target only** (unbiased) |
| `correction_factors.ontarget.tsv` | GC factors from **on-target only**, fitted against the targets' GC (for on-target fragments) |
| `sample.bed.gz` | All fragments (on + off-target) |

!!! tip
    Every table weights each fragment by its own population's model. For `krewlyzer mfsd`, give
    both: `--correction-factors` the off-target table, `--correction-factors-ontarget` the
    on-target one, with the panel's targets (`--target-regions` or `--assay`). run-all passes
    them itself.

!!! important
    The BED file contains all fragments. Target filtering happens **per-tool** using the same `--target-regions` flag in FSC, FSD, WPS, etc.

---

## BAM Compatibility

### Duplex/Consensus BAMs

If you're using duplex or consensus BAMs, disable the proper pair filter:

```bash
krewlyzer extract -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair
```

| BAM Type | Proper Pairs? | Flag Needed? |
|----------|---------------|--------------|
| Standard WGS | ✅ Yes | Default works |
| Standard Panel | ✅ Yes | Default works |
| Duplex/UMI | ❌ No | `--no-require-proper-pair` |
| Consensus | ❌ No | `--no-require-proper-pair` |

### Auto-Detection

The `run-all` command automatically detects BAM compatibility issues and suggests the correct flags.

---

## See Also

- [GC Correction](../../guides/gc-correction.md) - LOESS algorithm details
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues
- [Glossary](../../reference/glossary.md) - Terminology reference

---

# FILE: docs/features/core/fsc.md

# Fragment Size Coverage (FSC)

**Command**: `krewlyzer fsc`

!!! info "Plain English"
    FSC counts how many DNA fragments of each size fall into each genomic region.
    Think of it as a "heatmap" of fragment sizes across the genome.

    **Use case**: Copy number detection - regions with more short fragments suggest tumor amplification.

---

## Purpose
Computes GC-corrected coverage of cfDNA fragments in 6 biologically-meaningful size channels per genomic bin. Designed for ML feature extraction in cancer detection.

---

## Biological Context

### Why Fragment Sizes Matter

cfDNA fragments are not random—their sizes reflect the chromatin state of their source cells:

| Fragment Size | Source | Biological Meaning |
|---------------|--------|-------------------|
| **Short (<100bp)** | Open chromatin, active transcription | TF footprints, regulatory elements |
| **~167bp** | Mono-nucleosome | "Classic" cfDNA peak |
| **~334bp** | Di-nucleosome | Linked nucleosomes |
| **Long (>260bp)** | Multi-nucleosome | Necrosis, incomplete digestion |

**Cancer signature**: Tumors release shorter cfDNA fragments than healthy cells due to:
- Altered nucleosome positioning
- Different apoptotic pathways
- Chromatin accessibility changes

### 6-Channel ML Features

FSC partitions fragments into **non-overlapping** channels optimized for ML:

| Channel | Size Range | Biological Meaning | Cancer Relevance |
|---------|------------|-------------------|------------------|
| **ultra_short** | 65-100bp | Di-nucleosomal debris | Early apoptosis markers |
| **core_short** | 101-149bp | Sub-nucleosomal | Specific chromatin states |
| **mono_nucl** | 150-220bp | Mono-nucleosomal | Classic cfDNA (reference) |
| **di_nucl** | 221-260bp | Di-nucleosomal | Transitional |
| **long** | 261-400bp | Multi-nucleosomal | Necrosis-associated |
| **ultra_long** | 401-1000bp | Extended fragments | Necrosis, fetal cfDNA, late apoptosis |

!!! note "Non-overlapping"
    Each fragment is counted in exactly one channel. This prevents multicollinearity in ML models.

---

## Implementation Details

### Counting Pipeline

```mermaid
flowchart LR
    BED["sample.bed.gz"] --> RUST["Rust Backend"]
    BINS["100kb Bins"] --> RUST
    GC["GC Correction"] --> RUST
    
    RUST --> FSC["FSC.tsv"]
    
    subgraph "6 Channels"
        FSC --> US["ultra_short (65-100bp)"]
        FSC --> CS["core_short (101-149bp)"]
        FSC --> MN["mono_nucl (150-220bp)"]
        FSC --> DN["di_nucl (221-260bp)"]
        FSC --> LG["long (261-400bp)"]
        FSC --> UL["ultra_long (401-1000bp)"]
    end
    
    subgraph "With --pon-model"
        FSC --> PON["PON log₂ ratios"]
    end
    
    subgraph "With --target-regions"
        RUST --> FSC_ON["FSC.ontarget.tsv"]
    end
```

### Python/Rust Architecture

```mermaid
flowchart TB
    subgraph "Python (CLI)"
        CLI["fsc.py"] --> UP["unified_processor.py"]
        UP --> ASSETS["AssetManager"]
    end
    
    subgraph "Rust Backend"
        UP --> RUST["_core.run_unified_pipeline()"]
        RUST --> GC["GC correction"]
        GC --> COUNT["6-channel counting (65-1000bp)"]
    end
    
    subgraph "Python (Post-processing)"
        COUNT --> PROC["fsc_processor.py"]
        PROC --> AGG["Window aggregation"]
        AGG --> PON["PON log2 ratios"]
        PON --> OUT["FSC.tsv"]
        PON --> GENE["FSC.gene.tsv"]
        GENE --> REG["FSC.regions.tsv"]
        REG --> E1["filter_fsc_to_e1()"]
        E1 --> E1OUT["FSC.regions.e1only.tsv"]
    end
```

### Aggregation Strategy

!!! warning "Critical"
    Aggregation should match your analysis goal.

| Data Type | Bin Input | Aggregation | Use Case |
|-----------|-----------|-------------|----------|
| **WGS** | 100kb genome tiles | 50 bins → **5Mb** | Arm-level CNV |
| **WGS focal** | 100kb genome tiles | **No aggregation** | Focal amps (EGFR, MYC) |
| **Panel** | Exon/Gene targets | **No aggregation** | Gene-level resolution |

!!! tip "Auto-detection"
    When `--target-regions` is provided in `run-all`, aggregation is **automatically disabled** to preserve gene-level resolution for panel data.

**Why this matters:**
- 5Mb aggregation is great for detecting **arm-level** events (e.g., 1p/19q co-deletion)
- Focal amplifications (e.g., EGFR amp <1Mb) are **washed out** by 5Mb aggregation
- Panel targets are already gene-resolution—aggregation destroys their value

**Recommendation:**
- For **broad CNV detection** (tumor fraction, aneuploidy): Use aggregated 5Mb windows
- For **focal analysis** (driver genes, amplicons): Preserve raw bin resolution


### GC Correction Details

Each fragment receives a **weight** based on its (length, GC%) bin:

```
weight = correction_factors[(length, gc_pct)]
channel_count += weight  # Instead of += 1
```

This removes GC bias **before** ML, not after. The correction factors come from:
- **WGS**: Computed from all genome-wide fragments
- **Panel** (`--target-regions`): one model per population, each fitted on its own fragments; a fragment is weighted by its population's model ([GC correction](../../guides/gc-correction.md#panel-data-target-regions))

### Bin Assignment

Fragments are assigned to bins based on **overlap** (not midpoint):

```rust
// If fragment overlaps bin, count it
tree.query(start, end, |bin| {
    bin.channel_count += weight;
});
```

A fragment spanning two bins counts in **both**. This is intentional for coverage metrics.

---

## Usage

```bash
# Basic (auto-loads bundled 100kb bins)
krewlyzer fsc -i sample.bed.gz -o output/ --genome hg38

# With PoN for log2 ratios
krewlyzer fsc -i sample.bed.gz -o output/ --pon-model cohort.pon

# Custom bin size
krewlyzer fsc -i sample.bed.gz -o output/ --bin-input custom_bins.bed
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file (output from extract) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--bin-input` | `-b` | PATH | | Custom bin file (default: 100kb genome-wide) |
| `--pon-model` | `-P` | PATH | | PON model whose baselines the counts are normalised against |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--target-regions` | `-T` | PATH | | Target BED (for on/off-target FSC split) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--assay` | `-A` | TEXT | | Assay type (xs1/xs2) for gene-centric FSC |
| `--windows` | `-w` | INT | 100000 | Window size for aggregation |
| `--continue-n` | `-c` | INT | 1 with target regions, else 50 | 100 kb bins per output row; run-all's rule |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--gc-correct` | | FLAG | True | Apply GC bias correction |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |

---


## Output Format

Output: `{sample}.FSC.tsv`

### Base Columns (always present)

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start` | int | Window start (0-based) |
| `end` | int | Window end |
| `ultra_short` | float | GC-weighted count (65–100 bp) |
| `core_short` | float | GC-weighted count (101–149 bp) |
| `mono_nucl` | float | GC-weighted count (150–220 bp) |
| `di_nucl` | float | GC-weighted count (221–260 bp) |
| `long` | float | GC-weighted count (261–400 bp) |
| `ultra_long` | float | GC-weighted count (401–1000 bp) |
| `total` | float | GC-weighted total (65–1000 bp) |
| `mean_gc` | float | Mean GC fraction of this window's fragments, without those of unknown GC; empty when none is known |

### PoN Columns (when `--pon-model` provided)

| Column | Type | Description |
|--------|------|-------------|
| `*_log2` | float | log2(channel / PoN_mean) |
| `*_reliability` | float | 1 / (PoN_variance + k) |

!!! note
    Log2 ratios are signed: positive = above PoN mean, negative = below.

---

## WGS vs Panel Data (MSK-ACCESS)

| Aspect | WGS | Panel (MSK-ACCESS) |
|--------|-----|-------------------|
| **Coverage** | Uniform genome-wide | High on-target, sparse off-target |
| **GC correction source** | All fragments | **Off-target only** |
| **Typical depth** | ~30x genome | ~1000x on-target |
| **Best bins** | All bins reliable | On-target bins only |

### Panel Mode Details

When you provide `--target-regions` to `run-all`:

1. **GC model training**: Uses only off-target reads (unbiased by capture)
2. **Counting**: All reads are counted (on-target + off-target)
3. **Interpretation**: On-target bins have high counts, off-target bins are sparse

```bash
krewlyzer run-all sample.bam -g ref.fa -o out/ \
    --target-regions msk_access_baits.bed
```

### Panel Recommendations

| Feature | Recommendation |
|---------|----------------|
| **Which bins to use** | Filter to high-coverage bins (>100 fragments) |
| **Channel ratios** | More robust than absolute counts |
| **PoN** | Build from same panel type only |

---

## ML Feature Engineering

### Raw Features (per 5Mb window)
- 5 channel counts (ultra_short, core_short, mono_nucl, di_nucl, long)
- 1 total count

### Derived Features (recommended)
- **Channel ratios**: `short / long`, `mono_nucl / total`
- **Log2 ratios vs PoN**: Tumor-specific deviations
- **Reliability-weighted**: Use reliability scores in loss functions

### Example: Short-to-Long Ratio

```python
df['short_long_ratio'] = (df['ultra_short'] + df['core_short']) / (df['long'] + 1e-9)
```

Higher ratio = more short fragments = potential tumor signal

<a id="fsc-ratios-vs-fsr--not-redundant"></a>

!!! note "FSC ratios vs FSR — not redundant"
    The `*_ratio` columns in `FSC.gene.tsv` and `FSC.regions.tsv` are **simple proportions**: `channel / total` per gene or exon. They answer *"what fraction of fragments at this gene are short?"*

    [FSR](fsr.md) is different in two key ways:
    
    1. **PON-normalized BEFORE ratio**: `normalize(short) / normalize(long)` — removes batch effects and library size before dividing, so cross-sample comparisons are valid
    2. **Window-level** (5 Mb genome tiles), not gene-level

    **When to use which:**
    
    | Use case | Use |
    |----------|-----|
    | Gene-level copy-number composition | `FSC.gene.tsv` `*_ratio` columns |
    | Tumor fraction / genome-wide cancer signal | `FSR.tsv` `short_long_ratio` (PON-normalized) |
    | ML features for per-gene models | FSC gene ratios |
    | ML features for pan-cancer models | FSR `short_long_log2` |

---

## Normalization Order

1. **GC-weighting** (Rust): Raw counts × correction factor per (length, GC) bin
2. **Window aggregation** (Python): 50 bins → 5Mb windows
3. **PoN log-ratio** (Python): log2(sample / PoN mean) when PoN model provided

!!! important
    GC correction is applied **first** in Rust, not after. This ensures all downstream features are GC-unbiased.

---

## Panel Mode (--target-regions)

For targeted sequencing panels (MSK-ACCESS), use `--target-regions` to generate **separate on/off-target outputs**:

```bash
krewlyzer fsc -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS_targets.bed \
    --bin-input gene_level_bins.bed
```

### Processing with Target Regions

```mermaid
flowchart TB
    BED["sample.bed.gz"] --> SPLIT{"Fragment Location"}
    
    SPLIT -->|"Overlaps target"| ON["On-Target"]
    SPLIT -->|"Does not overlap"| OFF["Off-Target"]
    
    ON --> FSC_ON["FSC.ontarget.tsv"]
    OFF --> FSC_OFF["FSC.tsv"]
```

### Output Files

| File | Contents | Use Case |
|------|----------|----------|
| `{sample}.FSC.tsv` | **Off-target** fragments | Unbiased global signal (primary) |
| `{sample}.FSC.ontarget.tsv` | **On-target** fragments | Gene-level local signal |

`FSC.ontarget` is absent when the run counted no on-target fragment (FSC counts one only in a
bin it overlaps, so targets outside every bin count for none): the run says so and
removes an earlier run's copy ([when a variant is absent](../../reference/output-files.md#complete-on-target-off-target-file-inventory)).

!!! important
    **Off-target = unbiased** – preferred for fragmentomics biomarkers.  
    **On-target = capture-biased** – reflects library prep + target selection.

### When to Use On-Target FSC

| Use Case | Recommended |
|----------|-------------|
| CNV detection | Off-target |
| Tumor fraction | Off-target |
| Gene-level amplification | **On-target** |
| Panel-specific features | Both |

---

## Gene-Centric FSC (MSK-ACCESS)

For MSK-ACCESS panels, use `--assay` to aggregate fragment counts by **gene** instead of genomic windows:

```bash
krewlyzer fsc -i sample.bed.gz -o output/ --assay xs2
```

### Output Files

| File | Description | Rows |
|------|-------------|------|
| `{sample}.FSC.tsv` | Standard window-based FSC | ~28,000 |
| `{sample}.FSC.gene.tsv` | Gene-level FSC | 146 (xs2) |
| `{sample}.FSC.regions.tsv` | Per-exon/target FSC | ~1,000 |

### Gene FSC Output Format (`{sample}.FSC.gene.tsv`)

| Column | Type | Description |
|--------|------|-------------|
| `gene` | str | HGNC gene symbol |
| `n_regions` | int | Number of exons/targets for this gene |
| `total_bp` | int | Total covered base pairs |
| `ultra_short` | float | GC-weighted count (65–100 bp) |
| `core_short` | float | GC-weighted count (101–149 bp) |
| `mono_nucl` | float | GC-weighted count (150–220 bp) |
| `di_nucl` | float | GC-weighted count (221–260 bp) |
| `long` | float | GC-weighted count (261–400 bp) |
| `ultra_long` | float | GC-weighted count (401–1000 bp) |
| `total` | float | GC-weighted total count |
| `ultra_short_ratio` | float | `ultra_short / total` |
| `core_short_ratio` | float | `core_short / total` |
| `mono_nucl_ratio` | float | `mono_nucl / total` |
| `di_nucl_ratio` | float | `di_nucl / total` |
| `long_ratio` | float | `long / total` |
| `ultra_long_ratio` | float | `ultra_long / total` |
| `normalized_depth` | float | RPKM-like: `(total × 10⁹) / (total_bp × total_frags)` |

!!! warning "Band boundaries changed in 0.9.0"
    Before 0.9.0 the gene and region tables used their own size bands, which had
    drifted from the genome-bin bands documented above: `mono_nucl` covered
    150–259 bp, `di_nucl` covered 260–399 bp, and `long` covered everything from
    400 bp up. A column named `di_nucl` therefore held the genome table's `long`
    range. The bands are now shared with the genome path, and `ultra_long` is
    emitted as a sixth channel rather than being folded into `long`.

    The six ratios sum to 1. The five that existed before sum to
    `1 - ultra_long_ratio`. Values from earlier releases are not comparable.

### Region FSC Output Format (`{sample}.FSC.regions.tsv`)

Per-exon/target output for fine-grained copy number analysis:

| Column | Type | Description |
|--------|------|-------------|
| `chrom` | str | Chromosome |
| `start` | int | Region start (0-based) |
| `end` | int | Region end |
| `gene` | str | Gene symbol |
| `region_name` | str | Exon/target identifier |
| `region_bp` | int | Region length in bp |
| `ultra_short` | float | GC-weighted count (65–100 bp) |
| `core_short` | float | GC-weighted count (101–149 bp) |
| `mono_nucl` | float | GC-weighted count (150–220 bp) |
| `di_nucl` | float | GC-weighted count (221–260 bp) |
| `long` | float | GC-weighted count (261–400 bp) |
| `ultra_long` | float | GC-weighted count (401–1000 bp) |
| `total` | float | GC-weighted total count |
| `ultra_short_ratio` | float | `ultra_short / total` |
| `core_short_ratio` | float | `core_short / total` |
| `mono_nucl_ratio` | float | `mono_nucl / total` |
| `di_nucl_ratio` | float | `di_nucl / total` |
| `long_ratio` | float | `long / total` |
| `ultra_long_ratio` | float | `ultra_long / total` |
| `normalized_depth` | float | RPKM-like depth |

The same 0.9.0 band correction applies here — see the warning above.

### E1-Only FSC Output

**File**: `{sample}.FSC.regions.e1only.tsv`

Per Helzer et al. (2025), promoter-proximal regions (E1) are Nucleosome Depleted Regions (NDRs) with distinct fragmentation patterns, often showing stronger cancer signal than whole-gene averages.

!!! info "What this table contains, as of 0.9.0"
    A region qualifies as E1 if it overlaps **either** the canonical
    transcript's exon 1 (`is_e1`) **or** another basic protein-coding
    transcript's first exon (`is_alt_e1`). Both are genuine transcription
    starts, and restricting to the canonical one discards most of a panel:

    | tile overlaps… | xs1 / 128 | xs2 / 146 |
    |---|---:|---:|
    | canonical (MANE) exon 1 only | 25 | 33 |
    | **either flag — what this table uses** | **40** | **48** |
    | any transcript's exon 1, incl. minor isoforms | 79 | 90 |

    Alternative promoters are the norm — a gene carries a median of 13 distinct
    annotated first exons. Minor and non-coding isoforms are excluded upstream
    in `scripts/build_gene_bed.py`, because their annotated starts are not
    evidence of a live promoter; that exclusion is the gap between 40 and 79.

    **Genes with neither flag are omitted.** Before 0.9.0 this table emitted one
    row per gene regardless, so a gene whose exon 1 the panel never captured got
    an arbitrary internal exon labelled E1 — 98 of 146 rows on a real xs2
    sample. Dropping them makes the table smaller and true.

    Selection no longer depends on coordinate order, so it is correct on the
    minus strand. `FSC.regions` now carries `strand`, `is_e1` and `is_alt_e1`
    so a consumer can tell canonical from alternative.

    A gene BED without those columns still works and still produces a table,
    but falls back to the lowest-start region per gene with a warning saying so.

**Usage**:
```bash
# Default: E1-only file generated automatically with --assay
krewlyzer run-all -i sample.bam -r ref.fa -o out/ -A xs2

# Disable E1-only generation
krewlyzer run-all -i sample.bam -r ref.fa -o out/ -A xs2 --disable-e1-aggregation
```

### Normalized Depth (RPKM-like)

Both gene and region outputs include `normalized_depth`:

$$
\text{normalized_depth} = \frac{\text{count} \times 10^9}{\text{region_bp} \times \text{total_fragments}}
$$

This enables cross-sample depth comparisons independent of library size and region size.

**Which fragments count.** In panel mode, gene and region FSC count only on-target fragments:
those that share at least one base with a target. `total_fragments` is the number of on-target
fragments counted, so a gene's depth is relative to the sample's on-target library. An off-target
fragment whose midpoint falls inside a gene counts in neither table. Without targets (WGS, or
`--skip-target-regions`), every fragment counts.

### Supported Assays

| Assay | Flag | Genes |
|-------|------|:-----:|
| MSK-ACCESS v1 | `--assay xs1` | 128 |
| MSK-ACCESS v2 | `--assay xs2` | 146 |

!!! tip
    Gene-level FSC is useful for **gene-specific amplification** detection and **integration with variant calling** pipelines.

### GC Correction for Gene FSC

In panel mode, gene-level FSC counts on-target fragments only (see *Which fragments count* above) and corrects them with the **on-target GC correction factors** (`.correction_factors.ontarget.*`, any format), the model fitted on that population.

**Why this matters:**
- Different genes have different GC content
- High-GC genes (e.g., *EGFR*) capture with different efficiency than low-GC genes
- Without correction, high-GC genes appear **falsely deleted**, low-GC genes appear **amplified**

**How it works:**
```python
# Instead of raw counting (+= 1):
weight = correction_factors[(len_bin, gc_pct)]
gene_count += weight  # GC-corrected counting
```

**Log output example:**
```
Aggregating FSC by gene: 146 genes, GC correction: ON (weighted counting)
Processed 2.4M fragments, 2.4M assigned to genes
  GC correction: avg_weight=1.898, missing_gc=0
```

!!! note
    On-target factors are automatically used when available. If not found, raw counting is used with a debug log message.

---

## See Also

- **Citation**: [Cristiano et al. (2019)](../../resources/citation.md#fsc) - DELFI fragmentomics paper
- **PON**: [Z-Score Normalization](../../reference/pon-models.md) - Log2 ratio computation
- **Inputs**: [File Formats](../../reference/input-formats.md#bins) - Bin file format
- **Related**: [FSR](fsr.md) (ratios), [FSD](fsd.md) (distribution), [Extract](extract.md) (BED.gz source)
- **Guides**: [Panel Mode](../../guides/panel-mode.md), [GC Correction](../../guides/gc-correction.md)
- **CLI**: [`run-all`](../../cli/run-all.md) - Unified pipeline
- **Nextflow**: [Parameters](../../nextflow/parameters.md) - Batch processing

## References

!!! quote "References"
    Snyder et al. (2016). Cell-free DNA comprises an in vivo nucleosome footprint that informs its tissues-of-origin. *Cell*, 164(1-2), 57-68.

    Cristiano et al. (2019). Genome-wide cell-free DNA fragmentation in patients with cancer. *Nature*, 570(7761), 385-389.

---

# FILE: docs/features/core/fsd.md

# Fragment Size Distribution (FSD)

**Command**: `krewlyzer fsd`

!!! info "Plain English"
    FSD creates a "histogram" of fragment sizes for each chromosome arm.
    Healthy samples have a peak at ~166bp. Cancer samples show a left-shifted peak (~145bp).

    **Use case**: Detect aneuploidy and copy number changes by comparing arm-level size distributions.

---

## Purpose

Computes high-resolution (5bp bins) fragment length distributions per chromosome arm. Produces ML-ready features with log-ratio normalization and on/off-target split for panel data.

---

## Processing Flowchart

```mermaid
flowchart LR
    BED["sample.bed.gz"] --> PIPELINE["Rust Pipeline"]
    ARMS["Chromosome Arms"] --> PIPELINE
    GC["GC Correction"] --> PIPELINE
    PIPELINE --> FSD["FSD.tsv"]
    
    subgraph "With --pon-model"
        FSD --> PON["PON Normalization"]
        PON --> LOGR["FSD.tsv + _logR columns"]
    end
    
    subgraph "With --target-regions"
        PIPELINE --> FSD_ON["FSD.ontarget.tsv"]
    end
```

### Python/Rust Architecture

```mermaid
flowchart TB
    subgraph "Python (CLI)"
        CLI["fsd.py"] --> UP["unified_processor.py"]
        UP --> ASSETS["AssetManager"]
    end
    
    subgraph "Rust Backend"
        UP --> RUST["_core.run_unified_pipeline()"]
        RUST --> GC["GC correction"]
        GC --> HIST["187-bin histogram per arm (65-999bp)"]
    end
    
    subgraph "Python (Post-processing)"
        HIST --> PROC["fsd_processor.py"]
        PROC --> PON["PON log-ratio"]
        PON --> OUT["FSD.tsv"]
    end
```

## Biological Context

### Why Fragment Sizes Matter

cfDNA fragment sizes reflect nucleosome positioning and chromatin state in source cells:

| Fragment Size | Source | Biological Significance |
|---------------|--------|------------------------|
| **~145bp** | Core nucleosome | Minimal DNA protection |
| **~166bp** | Mono-nucleosome + linker | "Classic" cfDNA peak |
| **~334bp** | Di-nucleosome | Stable chromatin regions |
| **10bp periodicity** | DNA helical pitch | Rotational phasing |

### Cancer Signature

| Signal | Healthy Plasma | Cancer (ctDNA) |
|--------|----------------|----------------|
| Modal peak | ~166bp | Left-shifted (~145bp) |
| 10bp periodicity | Clear | Often disrupted |
| Arm-level variation | Minimal | Increased (correlates with CNAs) |

!!! note "Why arm-level?"
    Chromosome arms have distinct chromatin environments. Tumor-derived cfDNA shows arm-specific fragmentation shifts that correlate with copy number alterations.

---

## Usage

```bash
# Basic usage
krewlyzer fsd -i sample.bed.gz -o output_dir/ --genome hg19

# With PON for log-ratio normalization
krewlyzer fsd -i sample.bed.gz -o output_dir/ -P msk-access.pon.parquet

# Panel data (MSK-ACCESS) with on/off-target split
krewlyzer run-all -i sample.bam -r ref.fa -o out/ \
    --target-regions panel_targets.bed
```

---

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file (from extract) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--arms-file` | `-a` | PATH | | Chromosome arms BED file |
| `--target-regions` | `-T` | PATH | | Target BED (enables on/off split) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for bundled assets |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--pon-model` | `-P` | PATH | | PON model for z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--gc-correct` | | FLAG | True | Apply GC bias correction |
| `--threads` | `-t` | INT | 0 | Threads (0=all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |

---


## Output Files

### `{sample}.FSD.tsv` (Off-Target / Default)

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | Chromosome arm (e.g., "chr1:0-125000000") |
| `65-69`, `70-74`, ..., `995-999` | float | GC-weighted counts in 187 bins (5bp steps, 65-999bp) |
| `total` | float | Sum of all bins |
| `65-69_logR`, ... | float | log2(sample / PoN_expected) *(with -P)* |
| `pon_stability` | float | 1 / (variance + k) *(with -P)* |

### `{sample}.FSD.ontarget.tsv` (Panel Mode Only)

Same schema as above, but for fragments overlapping target regions.

Absent when the run counted no on-target fragment (FSD counts one only within a chromosome arm
and in `[65, 400)` bp): the run says so and removes an earlier
run's copy ([when a variant is absent](../../reference/output-files.md#complete-on-target-off-target-file-inventory)).

!!! important
    **Off-target = unbiased** (preferred for biomarkers)  
    **On-target = capture-biased** (use cautiously for local analysis only)

---

## GC Correction

When `--gc-correct` is enabled (default):

```
Normalization Order:
1. GC-weighting (Rust): raw_count × gc_correction_factor
2. PoN log-ratio (Python): log2((sample + 1) / (pon + 1))
```

| GC Option | Effect |
|-----------|--------|
| Enabled | Corrects for PCR/capture GC bias |
| Disabled (`--no-gc-correct`) | Raw counts (faster, biased) |

!!! tip
    See [GC Correction Details](../../guides/gc-correction.md) for the LOESS algorithm.

---

## PON Integration

With `--pon-model`, FSD outputs include log-ratio normalization:

| Column | Formula | Interpretation |
|--------|---------|----------------|
| `{bin}_logR` | `log2((sample + 1) / (PoN_expected + 1))` | > 0 = above normal |
| `pon_stability` | `1 / (variance + 0.01)` | Higher = more reliable |

**Formulas:**

**Log-Ratio:**

$$
\text{logR} = \log_2 \left( \frac{\text{sample_count} + 1}{\text{PoN_expected} + 1} \right)
$$

**PON Stability:**

$$
\text{stability} = \frac{1}{\text{variance} + 0.01}
$$

**Algorithm:**
1. For each arm and size bin, retrieve PoN expected value
2. Compute log-ratio with pseudocount (+1) for zero-handling
3. Calculate stability from PoN variance (inverse weighting)

!!! tip
    See [PON Models](../../reference/pon-models.md) for model structure and building.

---

## Clinical Interpretation

### Interpreting Log-Ratio Values

| `*_logR` Value | Meaning | Possible Cause |
|----------------|---------|----------------|
| **~0** | Normal | No deviation from healthy |
| **> 0.5** | Elevated short fragments | Tumor-derived cfDNA |
| **< -0.5** | Depleted | Copy number loss? |

### Arm-Level Variation

| Pattern | Interpretation |
|---------|----------------|
| Uniform across arms | Healthy profile |
| Single arm deviation | Focal CNA or arm-level event |
| Multiple arm deviations | High tumor fraction (aneuploidy) |

---

## 187-Bin Structure (65-999bp, 5bp steps)

| Bin Range | Size Range | Description |
|-----------|------------|-------------|
| 0 | 65-69bp | Ultra-short (sub-nucleosomal) |
| 1-6 | 70-99bp | Short fragments |
| 7-16 | 100-149bp | Core mono-nucleosomal |
| 17-30 | 150-219bp | Peak mono-nucleosomal |
| 31-50 | 220-319bp | Di-nucleosomal |
| 51-86 | 320-499bp | Multi-nucleosomal |
| 87-186 | 500-999bp | Extended range |

!!! note
    The pipeline uses 5bp bins from 65bp to 999bp, yielding 187 columns. This extended range (up to 1000bp) captures multi-nucleosomal fragments for comprehensive FSD analysis.

---

## Panel Data Mode

For targeted sequencing (MSK-ACCESS):

```bash
krewlyzer fsd -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS-v2_targets.bed
```

| Output | Contents | Use Case |
|--------|----------|----------|
| `.FSD.tsv` | Off-target fragments | Unbiased arm-level biomarkers |
| `.FSD.ontarget.tsv` | On-target fragments | Local context (capture-biased) |

!!! warning
    On-target FSD has capture bias and should not be used for global fragmentomics.

---

## See Also

- [Input File Formats](../../reference/input-formats.md#arms-bed) - Arms BED format for `--arms-file`
- [GC Correction](../../guides/gc-correction.md) - LOESS algorithm details
- [PON Models](../../reference/pon-models.md) - Building and using PON
- [Citation](../../resources/citation.md) - DELFI paper references
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues

---

# FILE: docs/features/core/fsr.md

# Fragment Size Ratio (FSR)

**Command**: `krewlyzer fsr`

!!! info "Plain English"
    FSR measures the ratio of short (tumor-enriched) to long (healthy) DNA fragments.
    A higher `short_long_ratio` means more tumor-derived DNA in your sample.

    **Example**: `short_long_ratio = 1.5` suggests ~30% tumor burden (vs. ~0.9 in healthy plasma).

---

## Purpose
Computes short/long fragment ratios for cancer biomarker analysis. Uses PoN-normalization **before** ratio calculation for accurate cross-sample comparison.

---

## Processing Flowchart

```mermaid
flowchart LR
    BED["sample.bed.gz"] --> RUST["Rust Pipeline"]
    BINS["100kb Bins"] --> RUST
    GC["GC Correction"] --> RUST
    
    RUST --> COUNTS["Raw Counts"]
    
    subgraph "Normalization Order"
        COUNTS --> NORM["PoN Normalize"]
        NORM --> RATIO["Compute Ratio"]
    end
    
    RATIO --> FSR["FSR.tsv"]
```

### Python/Rust Architecture

```mermaid
flowchart TB
    subgraph "Python (CLI)"
        CLI["fsr.py"] --> UP["unified_processor.py"]
        UP --> ASSETS["AssetManager"]
    end
    
    subgraph "Rust Backend"
        UP --> RUST["_core.run_unified_pipeline()"]
        RUST --> GC["GC correction"]
        GC --> COUNT["Size bin counting"]
    end
    
    subgraph "Python (Post-processing)"
        COUNT --> PROC["fsr_processor.py"]
        PROC --> PON["PON normalization"]
        PON --> OUT["FSR.tsv"]
    end
```

---

## Biological Context

The ratio of short to long fragments is a key indicator of tumor burden in cfDNA:

| Fragment Type | Size Range | Biological Source |
|---------------|------------|-------------------|
| **ultra_short** | 65-99bp | TF footprints, highly tumor-specific |
| **core_short** | 100-149bp | Tumor DNA (sub-nucleosomal, ~145bp peak) |
| **mono_nucl** | 150-259bp | Standard mono-nucleosomal cfDNA |
| **di_nucl** | 260-399bp | Di-nucleosomal (healthy chromatin) |
| **long** | 400+bp | Very long fragments |

**Key Biomarker**: `short_long_ratio` — where "short" = ultra_short + core_short (65–149 bp) and "long" = di_nucl + long (221–400+ bp). Higher ratio = higher probability of tumor DNA.

### Why Short Fragments = Tumor?

Tumor cells have abnormal chromatin structure:
- **Disrupted nucleosome positioning** → non-canonical cutting
- **Smaller protected regions** → shorter fragments
- **Result**: Tumor cfDNA peaks at ~145bp vs. healthy cfDNA at ~166bp

---

## Usage
```bash
# Basic usage
krewlyzer fsr -i sample.bed.gz -o output_dir/ --sample-name SAMPLE

# With PON normalization (recommended)
krewlyzer fsr -i sample.bed.gz -o output/ -P cohort.pon.parquet

# Panel data with on/off-target split
krewlyzer fsr -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file (output from extract) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--bin-input` | `-b` | PATH | | Custom bin file |
| `--pon-model` | `-P` | PATH | | PON model whose baselines the counts are normalised against |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--target-regions` | `-T` | PATH | | Target BED (for on/off-target split) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for bundled assets |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--windows` | `-w` | INT | 100000 | Window size |
| `--continue-n` | `-c` | INT | 1 with target regions, else 50 | 100 kb bins per output row; run-all's rule |
| `--gc-correct` | | FLAG | True | Apply GC bias correction |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |

---

## Size Bin Definitions

FSR uses the Rust backend's 5-channel size bins:

| Bin Name | Size Range | Biological Meaning |
|----------|------------|-------------------|
| `ultra_short` | 65-100bp | TF footprints, highly tumor-specific |
| `core_short` | 101-149bp | **Primary tumor biomarker** |
| `mono_nucl` | 150-220bp | Standard mono-nucleosomal |
| `di_nucl` | 221-260bp | Di-nucleosomal |
| `long` | 261-400bp | Multi-nucleosomal |

> [!IMPORTANT]
> FSR and FSC share **one** counter (`count_fragments_by_bins` in
> `rust/src/fsc.rs`), so these are the same boundaries documented for
> [FSC](fsc.md). Earlier revisions of this page listed a different set
> (65-99 / 100-149 / 150-259 / 260-399 / 400+) that the code has never used.

> [!WARNING]
> **`total` is not the sum of the channels.** `total` counts every fragment
> from 65-1000bp, but only five channels are returned, so fragments of
> 401-1000bp inflate `total` while belonging to no channel. On a realistic
> library with a long-fragment tail this can be >10% of the total, and the
> shortfall varies per sample with its necrotic content. For ML features
> prefer `channel / sum(channels)` over `channel / total`, or subtract the
> long tail explicitly.

---

## Formulas

### Normalization Order (Critical)

!!! important
    FSR normalizes counts to PoN **BEFORE** computing ratios.

**Step 1 - Normalize short:**

$$
\text{short\_norm} = \frac{\text{short\_count}}{\text{PoN\_short\_mean}}
$$

where `short_count = ultra_short + core_short` (65–149 bp)

**Step 2 - Normalize long:**

$$
\text{long\_norm} = \frac{\text{long\_count}}{\text{PoN\_long\_mean}}
$$

where `long_count = di_nucl + long` (221–400+ bp)

**Step 3 - Compute ratio:**

$$
\text{short\_long\_ratio} = \frac{\text{short\_norm}}{\text{long\_norm}}
$$

This removes batch effects **before** ratio calculation, ensuring accurate cross-sample comparison.

**Step 4 - Log2 ratio (ML-ready):**

$$
\text{short\_long\_log2} = \log_2(\text{short\_long\_ratio})
$$

| log2 Value | Meaning |
|------------|---------|
| 0 | Equal short/long (baseline) |
| > 0.5 | **Elevated short fragments** (tumor signal) |
| < -0.5 | Depleted short fragments |

---

## Output Format

Output: `{sample}.FSR.tsv` / `{sample}.FSR.ontarget.tsv` (panel mode)

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | Genomic region, e.g. `chr1:0-5000000` (WGS) or `chr1:0-100000` (panel) |
| `short_count` | int | Short fragments: ultra_short + core_short (65–149 bp) |
| `long_count` | int | Long fragments: di_nucl + long (221–400+ bp) |
| `total_count` | int | Total fragments in window |
| `short_norm` | float | `short_count / PON_short_mean` — PON-normalized short |
| `long_norm` | float | `long_count / PON_long_mean` — PON-normalized long |
| `short_long_ratio` | float | `short_norm / long_norm` — **primary biomarker** |
| `short_long_log2` | float | `log2(short_long_ratio)` — ML-ready signed metric |
| `short_frac` | float | `short_count / total_count` — raw proportion |
| `long_frac` | float | `long_count / total_count` — raw proportion |

---

## Panel Mode (--target-regions)

For targeted sequencing panels (MSK-ACCESS):

```bash
krewlyzer fsr -i sample.bed.gz -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

### Output Files

| File | Contents | Use Case |
|------|----------|----------|
| `{sample}.FSR.tsv` | **Off-target** fragment ratios (100kb windows) | Unbiased ratio (primary biomarker) |
| `{sample}.FSR.ontarget.tsv` | **On-target** fragment ratios (100kb windows) | Capture-region analysis |

`FSR.ontarget` is absent when the run counted no on-target fragment in FSC's bins: the run says
so and removes an earlier run's copy ([when a variant is absent](../../reference/output-files.md#complete-on-target-off-target-file-inventory)).

!!! warning "Do not mix off-target and on-target in the same model"
    `FSR.tsv` and `FSR.ontarget.tsv` are not on the same scale — the on-target pool has different GC bias and fragment size distributions. Always use the same variant consistently across all samples in a cohort.

---

## Clinical Interpretation

| Metric | Healthy Plasma | Cancer (ctDNA) |
|--------|----------------|----------------|
| Modal fragment size | ~166bp | Left-shifted (~145bp) |
| `short_long_ratio` | ~0.8-1.0 (baseline) | **>1.2 elevated** |
| Interpretation | Normal profile | Elevated tumor burden |

### Decision Flowchart

```mermaid
flowchart TD
    FSR[FSR Results] --> Q1{"short_long_ratio > 1.3?"}
    Q1 -->|Yes| HIGH[High tumor burden]
    Q1 -->|No| Q2{"short_long_ratio > 1.1?"}
    Q2 -->|Yes| MOD[Moderate tumor signal]
    Q2 -->|No| LOW[Low/no detectable tumor]
```

!!! note
    Thresholds depend on your cohort and should be validated against known samples.

---

## See Also

- [FSC](fsc.md) – Full 5-channel coverage
- [FSD](fsd.md) – Size distribution by arm
- [PON Models](../../reference/pon-models.md) – Normalization baselines
- [Glossary](../../reference/glossary.md) – Terminology reference
- [Citation](../../resources/citation.md) – DELFI paper references

---

# FILE: docs/features/core/wps.md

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
        GC --> WPS_BG["WPS background (Alu)"]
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

**What it is**: Stacked WPS profiles from ~770,000 Alu elements across the genome.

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

---

# FILE: docs/features/index.md

# Features Overview

Krewlyzer provides 11 standalone feature extraction commands plus a unified `run-all` pipeline.

## Quick Comparison

| Command | Input | Output | Primary Use Case |
|---------|-------|--------|------------------|
| [`extract`](core/extract.md) | BAM | `.bed.gz`, `.metadata.tsv` | Fragment extraction & GC factors |
| [`motif`](regulatory/motif.md) | BAM | `.EndMotif.tsv`, `.MDS.tsv` | Fragmentation patterns |
| [`fsc`](core/fsc.md) | BED.gz | `.FSC.tsv` | Copy number detection |
| [`fsr`](core/fsr.md) | BED.gz | `.FSR.tsv` | Tumor fraction estimation |
| [`fsd`](core/fsd.md) | BED.gz | `.FSD.tsv` | Size distribution analysis |
| [`wps`](core/wps.md) | BED.gz | `.WPS.parquet` | Nucleosome positioning |
| [`ocf`](regulatory/ocf.md) | BED.gz | `.OCF.tsv` | Tissue of origin |
| [`region-entropy`](regulatory/region-entropy.md) | BED.gz | `.TFBS.tsv`, `.ATAC.tsv` | Regulatory region analysis |
| [`uxm`](methylation/uxm.md) | Bisulfite BAM | `.UXM.tsv` | Methylation shares per marker |
| [`mfsd`](variant/mfsd.md) | BAM + VCF/MAF | `.mFSD.tsv` | Mutant vs wild-type sizes |
| `run-all` | BAM | All outputs | Complete analysis |

---

## Workflow Diagram

```mermaid
flowchart LR
    BAM[BAM File] --> extract
    extract --> BED[.bed.gz]
    BAM --> motif
    
    BED --> fsc
    BED --> fsr
    BED --> fsd
    BED --> wps
    BED --> ocf
    
    BAM --> mfsd
    VCF[VCF/MAF] --> mfsd
    
    BS_BAM[Bisulfite BAM] --> uxm
    
    subgraph outputs[Output Files]
        fsc --> FSC[.FSC.tsv]
        fsr --> FSR[.FSR.tsv]
        fsd --> FSD[.FSD.tsv]
        wps --> WPS[.WPS.parquet]
        ocf --> OCF[.OCF.tsv]
        motif --> MOTIF[.EndMotif.tsv]
        mfsd --> MFSD[.mFSD.tsv]
        uxm --> UXM[.UXM.tsv]
    end
    
    BED --> tfbs[region-entropy]
    BAM --> rmds[region-mds]
    tfbs --> TFBS[.TFBS.tsv / .ATAC.tsv]
    rmds --> RMDS2[.MDS.exon.tsv / .MDS.gene.tsv]
```

---

## Feature Categories

### Fragmentation Features

| Feature | Biological Signal | Clinical Application |
|---------|-------------------|---------------------|
| **FSC** | Fragment coverage by size class | CNV detection, copy number profiling |
| **FSR** | Short/Long fragment ratios | Tumor fraction estimation |
| **FSD** | Size distribution per arm | Nucleosome patterns, ctDNA detection |

### Nucleosome & Chromatin

| Feature | Biological Signal | Clinical Application |
|---------|-------------------|---------------------|
| **WPS** | Nucleosome protection scores | Tissue of origin, gene regulation |
| **OCF** | Open chromatin fragmentation | Tissue-specific cfDNA detection |
| **Motif** | End motif diversity (MDS) | Fragmentation patterns, cancer detection |
| **Region Entropy** | TFBS/ATAC size distribution | Regulatory element alterations, cancer detection |

### Specialized

| Feature | Biological Signal | Clinical Application |
|---------|-------------------|---------------------|
| **mFSD** | Mutant vs wild-type sizes | MRD monitoring, ctDNA quantification |
| **UXM** | U/X/M shares of reads per marker | Cell-type deconvolution, once [#119](https://github.com/msk-access/krewlyzer/issues/119) lands |

---

## Choosing Features

### For Cancer Detection
```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o output/
# Focus on: FSR (tumor fraction), FSC (CNV), Motif (MDS)
```

### For Tissue of Origin
```bash
# Run WPS and OCF
krewlyzer wps -i sample.bed.gz -o output/
krewlyzer ocf -i sample.bed.gz -o output/
```

### For MRD Monitoring
```bash
# Compare mutant vs wild-type fragment sizes
krewlyzer mfsd -i sample.bam -V variants.vcf -o output/
```

### For Methylation Markers
```bash
# Requires bisulfite sequencing BAM
krewlyzer uxm -i bisulfite.bam -o output/
```

---

## Common Options

All feature commands share these core options:

| Option | Description |
|--------|-------------|
| `-o, --output` | Output directory (required) |
| `-s, --sample-name` | Override sample name |
| `-G, --genome` | Genome build: hg19/hg38 |
| `-t, --threads` | Thread count (0=all) |
| `-v, --verbose` | Enable verbose logging |

See individual feature pages for command-specific options, or [JSON Output](output/json-output.md) for format details.

---

## Additional Resources

- **[JSON Output](output/json-output.md)** - Unified JSON for ML pipelines (`--generate-json`)
- **[Panel Mode](../guides/panel-mode.md)** - MSK-ACCESS and targeted panel analysis (`--assay`)
- **[PON Building](../guides/building-pon.md)** - Creating cohort baselines for z-score normalization

---

# FILE: docs/features/methylation/uxm.md

# Fragment-level Methylation (UXM)

**Command**: `krewlyzer uxm`

> **Plain English**: UXM measures, at each methylation marker, the shares of reads that are
> unmethylated, mixed or methylated. Different tissues have unique methylation signatures—like a
> "fingerprint" for each cell type.
>
> **Use case**: the method's use is cell-type deconvolution - whether cfDNA comes from liver, immune
> cells, tumor, etc. krewlyzer's values cannot be used for it yet: see
> [What krewlyzer counts](#what-krewlyzer-counts).

---

## Purpose
Computes the proportions of Unmethylated (U), Mixed (X), and Methylated (M) reads over each methylation marker. The method is built for cell-type deconvolution; krewlyzer does not deconvolve, and its shares are not yet comparable with the atlas (see [What krewlyzer counts](#what-krewlyzer-counts)).

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM["Bisulfite BAM"] --> RUST["Rust Backend"]
    MARKERS["Methylation Markers"] --> RUST
    
    RUST --> UXM["UXM.tsv"]
    
    subgraph "Per Read"
        RUST --> CLASS{"CpG Methylation"}
        CLASS -->|"≤25%"| U["Unmethylated (U)"]
        CLASS -->|"25-75%"| X["Mixed (X)"]
        CLASS -->|"≥75%"| M["Methylated (M)"]
    end
```

---

## Biological Context

Fragment-level methylation (UXM, [Loyfer et al., 2022](../../resources/citation.md#uxm)) reveals cell-of-origin and cancer-specific methylation patterns in cfDNA. In the method, each cfDNA fragment over a marker is classified by the share of its CpGs inside the marker that are methylated. krewlyzer does not count fragments yet: see [What krewlyzer counts](#what-krewlyzer-counts).

---

## Usage

```bash
# Basic usage
krewlyzer uxm -i bisulfite.bam -o output_dir/ --genome hg19

# With custom marker file
krewlyzer uxm -i bisulfite.bam -o output/ \
    --mark-input custom_markers.bed.gz
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Bisulfite sequencing BAM |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--mark-input` | `-m` | PATH | Auto | Path to genomic marker file |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |
| `--output-format` | `-F` | TEXT | tsv | `tsv`, `parquet` or `both` |
| `--compress` | | FLAG | | Gzip the TSV |

---

## Output Format

Output: `{sample}.UXM.tsv` (or `.parquet`, `.tsv.gz`: the run's `--output-format`), one row per
marker, in the marker file's order.

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | `chrom:start-end`, the marker file's spelling of the contig |
| `total` | int | Reads classified: they passed the filters and carry at least one CpG call |
| `U` | float | Share of `total` that is U; `NaN` when `total` is 0 |
| `X` | float | Share of `total` that is X; `NaN` when `total` is 0 |
| `M` | float | Share of `total` that is M; `NaN` when `total` is 0 |

A marker whose contig the BAM lacks under either spelling (`chr1` or `1`) has `total` 0.

### What UXM refuses

UXM exits non-zero and writes no table when:

- the marker file or the BAM with its index cannot be opened (`OSError`);
- the marker file holds no marker, or a line is not `chrom start end` with start before end
  (`ValueError`, naming the line);
- no marker's contig is in the BAM (`ValueError`);
- a fetch or a read fails part-way (`OSError`);
- no marker has a classified read: the message says whether no read passed the filters, the reads
  carry no Bismark methylation string (`XM:Z`; bwa's and bowtie2's `XM:i` is a mismatch count, not
  one), or none had enough CpG calls (`ValueError`).

Under `run-all` the failure is recorded as `uxm_status=failed`, with the error's class in
`uxm_error`; the message is in the log. The rest of the sample's features are still written.

An extraction into the folder (`extract`, or `run-all` extracting again) removes the sample's UXM
table, with a warning naming it, unless the record it replaces names the code now running. UXM
reads the BAM, not the BED, so a new BED leaves the table current, but only that record says
which code made it. A table `krewlyzer uxm` wrote into a folder without a record goes too: run
`uxm` after the extraction, or into a folder of its own.

---

## What krewlyzer counts

krewlyzer classifies **reads**, not fragments:

- Each read is classified on its own, so both mates of a pair over a marker are counted.
- Every CpG call in the read's `XM` string counts, inside the marker or not.
- One call is enough (`MIN_CPG = 1`).
- A read needs a mapping quality of at least 20 (`MAP_QUALITY`). Duplicate, unmapped, secondary
  and supplementary reads are skipped; QC-fail reads, and pairs that are not proper pairs, are
  kept.
- These filters are fixed. None of run-all's read filters reaches UXM: `--mapq`, `--minlen`,
  `--maxlen`, `--skip-duplicates`, `--require-proper-pair` and `--exclude-regions` apply to the
  sample's own BAM, not to the bisulfite BAM.

!!! warning "Not yet comparable with the atlas"
    So `total`, U, X and M are not yet comparable with the Loyfer et al. atlas, or with
    `wgbstools` run as it built the atlas (`homog -l 4`, which clips each fragment to the marker).
    Those count each fragment once, use only its CpGs inside the marker and need at least 4 of
    them; and their reads are filtered differently: mapq at least 10, proper pairs only, QC-fail
    reads dropped, supplementary ones kept. Making UXM count the same way is
    [#119](https://github.com/msk-access/krewlyzer/issues/119).

---

## Classification

```
                   CpG Methylation Level
    ├──────────────┬──────────────┬──────────────┤
    0%            25%            75%           100%
    │      U      │      X       │      M      │
    │ Unmethylated│    Mixed     │ Methylated  │
```

| Class | Threshold | Interpretation |
|-------|-----------|----------------|
| **U** | ≤25% CpGs methylated | Cell-type specific unmethylated |
| **X** | 25-75% | Heterogeneous/mosaic |
| **M** | ≥75% CpGs methylated | Stably methylated |

> [!NOTE]
> These thresholds are defined as `METHY_THRESHOLD = 0.75` and
> `UNMETHY_THRESHOLD = 0.25` in `src/krewlyzer/uxm.py`. They must straddle a
> gap: if both are set to the same value the backend's `ratio >= methy` test
> fires first and the **X class becomes unreachable**, silently emitting
> `X = 0.0` for every region.

---

## Clinical Interpretation

The figures below are the atlas's, computed from fragments. Read
[What krewlyzer counts](#what-krewlyzer-counts) before setting krewlyzer's values beside them.

### Healthy cfDNA Composition

Based on the Human Methylation Atlas:

| Cell Type | Contribution |
|-----------|--------------|
| Megakaryocytes | ~31% |
| Granulocytes | ~30% |
| Monocytes/Macrophages | ~20% |
| Endothelial | ~6% |
| Hepatocytes | ~3% |
| Lymphocytes | ~3% |

### Cancer Detection

| Pattern | Interpretation |
|---------|----------------|
| Altered tissue proportions | Tumor shifts composition |
| Non-hematopoietic increase | Possible tumor cfDNA |
| Resolution | Can detect ~0.1% tumor fractions |

---

## See Also

- [Citation](../../resources/citation.md#uxm) - Loyfer et al. paper
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues

---

# FILE: docs/features/output/json-output.md

# JSON Feature Output

The `--generate-json` flag produces a single JSON file containing all features for ML integration.

```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    --assay xs2 \
    --generate-json
```

This generates `{sample}.features.json` alongside the standard TSV/Parquet outputs.

---

## Top-Level Structure

```json
{
  "schema_version": "1.0",
  "sample_id": "sample_001",
  "krewlyzer_version": "0.6.0",
  "timestamp": "2026-02-28T19:00:00",
  "metadata": {
    "genome": "hg19",
    "assay": "xs2",
    "panel_mode": true
  },
  "features": {
    "fsc": { ... },
    "fsc_gene": [ ... ],
    "fsc_region": [ ... ],
    "fsc_region_e1": [ ... ],
    "fsc_counts": [ ... ],
    "fsr": { ... },
    "fsd": { ... },
    "wps": { ... },
    "wps_panel": { ... },
    "wps_background": { ... },
    "motif": { ... },
    "ocf": { ... },
    "tfbs": { ... },
    "atac": { ... },
    "gc_factors": { ... },
    "mfsd": { ... },
    "region_mds": { ... },
    "uxm": { ... }
  },
  "qc": { ... }
}
```

A value that was not measured (`NaN` or infinite in the table it comes from) is written `null`,
so the file parses with any strict JSON parser.

---

## Feature Schemas

Where a feature is split, `off_target` holds its main table: a panel's off-target fragments, every
fragment for WGS. `on_target` holds its `.ontarget` table, a panel's on-target fragments, and is
absent for WGS. `sync` and `sync_ontarget` follow the same rule, and so do the motif keys (`edm` and
`edm_on_target`, and the rest).

### FSC (Fragment Size Coverage)

Window-based fragment size counts. Split into `off_target` and `on_target`.

```json
"fsc": {
  "off_target": [
    {
      "region": "chr1:0-500000",
      "ultra_short": 123,
      "core_short": 4567,
      "mono_nucl": 8901,
      "di_nucl": 2345,
      "long": 678,
      "total": 16614,
      "log_ratio_core_short": -0.15,
      "zscore_core_short": -1.23
    }
  ],
  "on_target": [ ... ]
}
```

| Field | Type | Description |
|-------|------|-------------|
| `region` | string | Genomic window coordinates |
| `ultra_short` | int | Fragments 65–99 bp |
| `core_short` | int | Fragments 100–149 bp |
| `mono_nucl` | int | Fragments 150–259 bp |
| `di_nucl` | int | Fragments 260–399 bp |
| `long` | int | Fragments 400+ bp |
| `log_ratio_*` | float | Log₂(observed/expected) vs PON |
| `zscore_*` | float | Z-score vs PON (if PON provided) |

---

### FSC Gene (Panel Mode Only)

Gene-level fragment size aggregation. Only present with `--assay`.

```json
"fsc_gene": [
  {
    "gene": "ATM",
    "n_regions": 62,
    "total_bp": 8432,
    "ultra_short": 1234,
    "core_short": 5678,
    "mono_nucl": 9012,
    "core_short_ratio": 0.282,
    "normalized_depth": 1245.67,
    "z_core_short": -0.45
  }
]
```

---

### FSC Region (Panel Mode Only)

Per-exon/target fragment size data. More granular than gene-level.

```json
"fsc_region": [
  {
    "chrom": "1",
    "start": 11168235,
    "end": 11168345,
    "gene": "MTOR",
    "region_name": "MTOR_target_02",
    "region_bp": 110,
    "ultra_short": 8.0,
    "core_short": 229.0,
    "mono_nucl": 804.0,
    "di_nucl": 88.0,
    "total": 1129.0,
    "normalized_depth": 1272.71
  }
]
```

---

### FSC Region E1 (Panel Mode Only)

First exon (E1) per gene. E1 = promoter-proximal region with stronger cancer signal (Helzer et al. 2025).

```json
"fsc_region_e1": [
  {
    "chrom": "14",
    "start": 105238685,
    "end": 105238805,
    "gene": "AKT1",
    "region_name": "exon_AKT1_15a_1",
    "region_bp": 120,
    "ultra_short": 19.0,
    "mono_nucl": 635.0,
    "total": 1082.0,
    "normalized_depth": 3039.77
  }
]
```

!!! tip
    Use `fsc_region_e1` for **early cancer detection** models where promoter fragmentation changes are a primary signal.

---

### FSC Counts (Per-Bin Fragment Counts)

The fragment counts `fsc` and `fsr` are computed from, one record per 100 kb bin. Source: `{sample}.fsc_counts.tsv`.

```json
"fsc_counts": [
  {
    "chrom": "chr1",
    "start": 0,
    "end": 100000,
    "ultra_short": 41.25,
    "core_short": 160.5,
    "mono_nucl": 702.75,
    "di_nucl": 98.5,
    "long": 57.25,
    "ultra_long": 6.0,
    "total": 1066.25,
    "mean_gc": 0.4123
  }
]
```

!!! note
    With GC correction on, each fragment adds its GC correction factor rather than 1, so the counts are GC-weighted and not whole numbers. They are written exactly, so a bin's six channels add up to its `total` to float precision.

---

### FSR (Fragment Size Ratios)

PON-normalized short/long ratios for tumor detection. Split into `off_target` and `on_target`.

```json
"fsr": {
  "off_target": [
    {
      "region": "chr1:0-5000000",
      "short_count": 12450,
      "long_count": 8200,
      "total_count": 28614,
      "short_norm": 1.23,
      "long_norm": 0.98,
      "short_long_ratio": 1.26,
      "short_long_log2": 0.33,
      "short_frac": 0.435,
      "long_frac": 0.287
    }
  ],
  "on_target": [ ... ]
}
```

| Field | Type | Description |
|-------|------|-------------|
| `region` | string | Genomic window (`chr:start-end`) |
| `short_count` | int | Short fragments: ultra_short + core_short (65–149 bp) |
| `long_count` | int | Long fragments: di_nucl + long (221–400+ bp) |
| `total_count` | int | Total fragment count |
| `short_norm` | float | `short_count / PON_short_mean` |
| `long_norm` | float | `long_count / PON_long_mean` |
| `short_long_ratio` | float | `short_norm / long_norm` — primary cancer biomarker |
| `short_long_log2` | float | `log2(short_long_ratio)` — ML-ready signed metric |
| `short_frac` | float | `short_count / total_count` |
| `long_frac` | float | `long_count / total_count` |

---

### FSD (Fragment Size Distribution)

Per-arm size distribution profiles. Split into `off_target` and `on_target`.

```json
"fsd": {
  "off_target": {
    "arms": ["1p", "1q", "2p", "..."],
    "size_bins": ["65-69", "70-74", "...", "395-399"],
    "counts": [[123, 456, ...], [...]],
    "total": [12345, 13456, ...]
  },
  "on_target": { ... }
}
```

| Field | Type | Description |
|-------|------|-------------|
| `arms` | string[] | Chromosomal arm labels |
| `size_bins` | string[] | Fragment size range labels (bp) |
| `counts` | int[][] | Count matrix: arms × size bins |
| `total` | int[] | Total fragment count per arm |

---

### WPS (Windowed Protection Score)

Nucleosome positioning profiles. Stored as **columnar arrays** (one entry per region), not row records: a per-bin field holds one array per region, one value per bin.

```json
"wps": {
  "regions": ["ENSG00000142611_TSS", "ENSG00000157764_TSS", "..."],
  "chrom": ["1", "7", "..."],
  "center": [11166302, 140453136, "..."],
  "wps_nuc": [[24.5, 18.2, "..."], "..."],
  "wps_tf": [[-3.2, -1.8, "..."], "..."],
  "wps_nuc_z": [[1.2, 0.8, "..."], "..."],
  "prot_frac_nuc": [[0.62, 0.55, "..."], "..."],
  "prot_frac_tf": [[0.41, null, "..."], "..."]
}
```

| Field | Type | Description |
|-------|------|-------------|
| `regions` | string[] | Region IDs (one entry per anchor) |
| `wps_nuc` | float[][] | Nucleosomal WPS (120–180 bp fragments), one value per bin |
| `wps_tf` | float[][] | TF footprint WPS (35–80 bp fragments), one value per bin |
| `wps_nuc_z` | float[][] | Per-bin z-score of `wps_nuc` against the PON baseline; only with a PON. A region with no usable baseline profile is `null` in place of its array, here and in a `wps_panel` record; a bin whose baseline sigma is below the floor is `null` |
| `prot_frac_*` | float[][] | Protected fraction per bin, in [0, 1]; `null` where no fragment reaches the bin (NaN in `WPS.parquet`) |

!!! tip "Reconstructing a DataFrame"
    ```python
    import pandas as pd
    wps = features["wps"]
    df = pd.DataFrame({"region_id": wps["regions"], "wps_nuc": wps["wps_nuc"], ...})
    ```

---

### WPS Panel (Panel Mode Only)

`WPS.panel.parquet` as row records: the on-target fragments over the anchors with a target within reach, with the bins they can reach (`reachable_nuc`, `reachable_tf`). A bin out of reach is `null` in the profiles.

```json
"wps_panel": {
  "n_anchors": 373,
  "data": [
    {
      "region_id": "ATM_TSS",
      "chrom": "11",
      "center": 108093559,
      "strand": "+",
      "wps_nuc": [22.1, 20.4, "..."],
      "wps_tf": [-2.8, -2.1, "..."],
      "prot_frac_nuc": [0.59, 0.57, "..."],
      "prot_frac_tf": [0.38, null, "..."],
      "wps_nuc_z": [0.9, 0.7, "..."]
    }
  ]
}
```

---

### WPS Background

Alu element hierarchical stacking profiles (global, family, per-chromosome groups).

```json
"wps_background": {
  "n_elements": 27,
  "data": [
    {
      "group_id": "Global_All",
      "stacked_wps_nuc": [0.12, 0.08, "..."],
      "stacked_wps_tf": [-0.03, -0.01, "..."],
      "alu_count": 142567,
      "mean_wps_nuc": 0.11,
      "mean_wps_tf": -0.02,
      "nrl_bp": 192.4,
      "nrl_deviation_bp": 2.4,
      "periodicity_score": 0.78,
      "adjusted_score": 0.69,
      "fragment_ratio": 0.31
    }
  ]
}
```

| Field | Type | Description |
|-------|------|-------------|
| `group_id` | string | `Global_All`, `Family_AluY/S/J/Other`, `Chr{N}_All` |
| `stacked_wps_nuc` | float[] | 30-bin binned WPS nucleosomal profile |
| `nrl_bp` | float | Nucleosome Repeat Length in bp (expected ~190 bp) |
| `periodicity_score` | float | SNR-based quality 0–1 |
| `adjusted_score` | float | Periodicity score penalized by NRL deviation |

---

### Motif

End motif (EDM) and breakpoint motif (BPM) 4-mer frequencies, plus MDS scores for off-target and on-target.

```json
"motif": {
  "edm": { "AAAA": 0.0042, "AAAC": 0.0039, "...": "..." },
  "bpm": { "AAAA": 0.0038, "AAAC": 0.0041, "...": "..." },
  "edm_1mer": { "A": 0.197, "C": 0.345, "G": 0.321, "T": 0.138 },
  "mds": 0.8234,
  "mds_z": -1.23,
  "edm_on_target": { "AAAA": 0.0051, "...": "..." },
  "bpm_on_target": { "AAAA": 0.0043, "...": "..." },
  "mds_on_target": 0.7918,
  "mds_z_on_target": -0.91
}
```

| Field | Type | Description |
|-------|------|-------------|
| `edm` | dict | 256 4-mer frequencies at fragment **ends** (off-target) |
| `bpm` | dict | 256 4-mer frequencies at **breakpoints** (off-target) |
| `edm_1mer` | dict | Single-base composition at fragment ends (A/C/G/T) |
| `mds` | float | Motif Diversity Score (off-target) |
| `mds_z` | float | MDS z-score vs PON (only with `--pon-model`) |
| `edm_on_target` | dict | On-target EDM frequencies (panel mode only) |
| `bpm_on_target` | dict | On-target BPM frequencies (panel mode only) |
| `mds_on_target` | float | On-target MDS (panel mode only) |
| `mds_z_on_target` | float | On-target MDS z-score vs PON (panel + `--pon-model`) |

---

### OCF (Orientation-aware cfDNA Fragmentation)

Open chromatin footprint scores by tissue type, one population per table, with their positional sync profiles.

```json
"ocf": {
  "off_target": [ { "tissue": "Liver", "score": 0.42, "n_fragments": 12345 } ],
  "on_target":  [ { "tissue": "Liver", "score": 0.51, "n_fragments": 3421 } ],
  "sync":          [ { "pos": -150, "strand_ratio": 0.61, "..." } ],
  "sync_ontarget": [ { ... } ]
}
```

| Sub-key | When present | Description |
|---------|-------------|-------------|
| `off_target` | `OCF.tsv` written | The main table: a panel's off-target fragments, every fragment for WGS |
| `on_target` | `OCF.ontarget.tsv` written (panel mode) | On-target fragments |
| `sync` | `OCF.sync.tsv` written | Positional strand-specific profiles of the main table |
| `sync_ontarget` | `OCF.ontarget.sync.tsv` written (panel mode) | Sync profiles for on-target |

---

### TFBS (Transcription Factor Binding Site Entropy)

Fragment size entropy at TFBS regions. Includes sync (per-TF × per-size) profiles.

```json
"tfbs": {
  "off_target": [
    { "region": "CTCF_chr1_12345", "entropy": 3.45, "n_fragments": 234, "mean_size": 167.5 }
  ],
  "on_target": [ ... ],
  "sync": [ { "tf": "CTCF", "size_bin": 150, "count": 234, "fraction": 0.052 } ],
  "sync_ontarget": [ ... ]
}
```

---

### ATAC (Chromatin Accessibility Regions)

Fragment size entropy at ATAC-seq accessible regions. Includes sync (per-tissue × per-size) profiles.

```json
"atac": {
  "off_target": [
    { "region": "peak_chr1_23456", "entropy": 3.21, "n_fragments": 189, "mean_size": 145.2 }
  ],
  "on_target": [ ... ],
  "sync": [ { "tissue": "BRCA", "size_bin": 150, "count": 189, "fraction": 0.041 } ],
  "sync_ontarget": [ ... ]
}
```

---

### GC Factors (Diagnostic)

Each population's GC factor table, as extraction wrote it: `off_target` fitted against the
genome's GC reference, `on_target` (panel only) against the fragments its targets could yield. A
population without a table has no key.

!!! note
    **Not recommended for ML features.** The GC correction is already applied to FSC/FSR/FSD. Use those corrected values instead. GC factors are useful for QC, batch effect detection, and panel development.

```json
"gc_factors": {
  "off_target": [
    { "length_bin_min": 165, "length_bin_max": 170, "gc_percent": 45,
      "observed": 1520, "expected": 1384211, "correction_factor": 1.12 }
  ],
  "on_target": [ ... ]
}
```

---

### mFSD (Mutant Fragment Size Distribution)

Per-variant fragment size distribution metrics. Only present when a MAF file is provided.

```json
"mfsd": {
  "enabled": true,
  "n_variants": 47,
  "variants": [
    {
      "Chrom": "17", "Pos": 7577548, "Ref": "C", "Alt": "T", "VarType": "SNP",
      "REF_Count": 234, "ALT_Count": 12, "NonREF_Count": 8, "N_Count": 45, "Total_Count": 299,
      "REF_Weighted": 221.4, "ALT_Weighted": 11.3, "NonREF_Weighted": 7.6, "N_Weighted": 42.8, "VAF_GC_Corrected": 0.048,
      "ALT_LLR": 3.41, "REF_LLR": -3.41,
      "REF_MeanSize": 168.3, "ALT_MeanSize": 142.7, "NonREF_MeanSize": 155.1, "N_MeanSize": 171.2,
      "Delta_ALT_REF": -25.6, "KS_ALT_REF": 0.31, "KS_Pval_ALT_REF": 0.003,
      "Delta_ALT_NonREF": -12.4, "KS_ALT_NonREF": 0.18, "KS_Pval_ALT_NonREF": 0.041,
      "Delta_REF_NonREF": 13.2, "KS_REF_NonREF": 0.15, "KS_Pval_REF_NonREF": 0.089,
      "Delta_ALT_N": -28.5, "KS_ALT_N": 0.34, "KS_Pval_ALT_N": 0.001,
      "Delta_REF_N": -3.1, "KS_REF_N": 0.08, "KS_Pval_REF_N": 0.621,
      "Delta_NonREF_N": -16.1, "KS_NonREF_N": 0.19, "KS_Pval_NonREF_N": 0.033,
      "VAF_Proxy": 0.049, "Error_Rate": 0.027, "N_Rate": 0.150, "Size_Ratio": 0.848, "Quality_Score": 0.731,
      "ALT_Confidence": "HIGH", "KS_Valid": true
    }
  ]
}
```

When no MAF is provided: `"mfsd": { "enabled": false }`

| Field Group | Columns | Description |
|------------|---------|-------------|
| Variant info | `Chrom`, `Pos`, `Ref`, `Alt`, `VarType` | Variant coordinates and type |
| Counts | `REF_Count`, `ALT_Count`, `NonREF_Count`, `N_Count`, `Total_Count` | Raw fragment counts per allele class |
| GC-Weighted | `REF_Weighted`, `ALT_Weighted`, `NonREF_Weighted`, `N_Weighted`, `VAF_GC_Corrected` | GC-bias corrected counts/VAF |
| Log-Likelihood | `ALT_LLR`, `REF_LLR` | Log-likelihood ratios (duplex/low-N) |
| Mean Sizes | `REF_MeanSize`, `ALT_MeanSize`, `NonREF_MeanSize`, `N_MeanSize` | Mean fragment size per allele class |
| KS Tests | `Delta_*/KS_*/KS_Pval_*` | Kolmogorov–Smirnov distance + p-value (6 pairings) |
| Derived | `VAF_Proxy`, `Error_Rate`, `N_Rate`, `Size_Ratio`, `Quality_Score` | Summary biomarker values |
| Flags | `ALT_Confidence`, `KS_Valid` | Quality flags |

---

### Region MDS (Per-Exon/Gene Motif Diversity Score)

Per-exon and gene-level MDS from `region-mds` command. Present when `--region-mds` is run.

```json
"region_mds": {
  "n_exons": 1820,
  "mds_exon_mean": 0.512,
  "mds_exon_std": 0.041,
  "exon": [
    {
      "gene": "ATM",
      "name": "ATM:exon1",
      "chrom": "11",
      "start": 108093558,
      "end": 108093795,
      "strand": "+",
      "n_fragments": 234,
      "mds": 0.531
    }
  ],
  "n_genes": 146,
  "mds_e1_mean": 0.504,
  "gene": [
    {
      "gene": "ATM",
      "n_exons": 23,
      "n_fragments": 5210,
      "mds_mean": 0.519,
      "mds_e1": 0.531,
      "mds_std": 0.038
    }
  ]
}
```

| Field | Level | Description |
|-------|-------|-------------|
| `exon[]` | Exon | Per-exon records from `{sample}.MDS.exon.tsv` |
| `exon[].mds` | Exon | MDS for this exon/target region |
| `exon[].name` | Exon | Exon identifier (`gene:exonN` for WGS, target name for panel) |
| `mds_exon_mean` | Summary | Mean MDS across all exons |
| `mds_exon_std` | Summary | Std dev of per-exon MDS |
| `gene[]` | Gene | Per-gene records from `{sample}.MDS.gene.tsv` |
| `gene[].mds_mean` | Gene | Mean MDS across all exons of this gene |
| `gene[].mds_e1` | Gene | MDS of the first exon (E1) — promoter proxy |
| `mds_e1_mean` | Summary | Mean E1 MDS across all genes |

---

### UXM (Methylation)

CpG methylation features. Only present when methylation BAM input is provided.

```json
"uxm": {
  "enabled": true,
  "data": [
    { "region": "chr1:0-500000", "total": 100, "U": 0.82, "X": 0.05, "M": 0.13 }
  ]
}
```

A marker with no classified read has `"total": 0` and `null` for `U`, `X` and `M`.

When no methylation input: `"uxm": { "enabled": false }`

---

## ML Integration Example

```python
import json
import pandas as pd

with open("sample.features.json") as f:
    features = json.load(f)

# FSC off-target (genome-wide)
df_fsc = pd.DataFrame(features["fsc"]["off_target"])

# WPS — reconstruct DataFrame from columnar arrays
wps = features["wps"]
df_wps = pd.DataFrame({"region_id": wps["regions"], "wps_nuc": wps["wps_nuc"], "wps_tf": wps["wps_tf"]})
print(f"WPS anchors: {len(df_wps)}")

# Region MDS — per-gene E1 MDS
df_mds_gene = pd.DataFrame(features["region_mds"]["gene"])
print(f"Mean E1 MDS: {features['region_mds']['mds_e1_mean']:.3f}")

# mFSD — variant-level fragment size shift
if features.get("mfsd", {}).get("enabled"):
    df_mfsd = pd.DataFrame(features["mfsd"]["variants"])
    print(f"mFSD variants: {features['mfsd']['n_variants']}")

# Motif diversity
mds_z = features["motif"].get("mds_z", 0)
print(f"MDS: {features['motif']['mds']:.4f}")
```

---

## JSON Generation with Panel Mode

For MSK-ACCESS panels:

```bash
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    --assay xs2 \
    --target-regions targets.bed \
    --pon-model xs2.pon.parquet \
    --generate-json
```

Panel mode adds these additional features to the JSON:
- `fsc_gene`: 146 genes (gene-level FSC)
- `fsc_region`: per-exon FSC
- `fsc_region_e1`: first-exon FSC
- `wps_panel`: the anchors with a target within reach
- `wps_background`: Alu stacking profiles
- `ocf.on_target`, `tfbs.on_target`, `atac.on_target`: panel-specific entropy
- PON z-scores across all features

---

## Output File Structure

Krewlyzer generates TSV/Parquet files alongside the optional unified JSON:

### Core Fragmentomics

```
out/
├── sample.FSD.tsv                   # Fragment size distribution (arm-level)
├── sample.FSD.ontarget.tsv          # Panel mode: on-target FSD
├── sample.FSR.tsv                   # Fragment size ratio (short/long)
├── sample.FSR.ontarget.tsv          # Panel mode: on-target FSR
├── sample.FSC.tsv                   # Fragment size coverage (bin-level)
├── sample.FSC.ontarget.tsv          # Panel mode: on-target FSC
├── sample.FSC.gene.tsv              # Gene-level FSC (with --assay)
├── sample.FSC.regions.tsv           # Exon-level FSC (aggregate_by='region')
├── sample.FSC.regions.e1only.tsv    # E1-only FSC (first exon per gene)
├── sample.fsc_counts.tsv            # Per-bin fragment counts behind FSC/FSR (GC-weighted)
└── sample.correction_factors.tsv    # GC correction factors
```

### WPS (Windowed Protection Score)

```
out/
├── sample.WPS.parquet               # Per-region WPS profiles (foreground)
├── sample.WPS.panel.parquet         # On-target, anchors near a target
└── sample.WPS_background.parquet    # Alu stacking profiles (background)
```

### Motif & Tissue-of-Origin

```
out/
├── sample.EndMotif.tsv              # 4-mer end motif frequencies (off-target)
├── sample.EndMotif.ontarget.tsv     # 4-mer end motif frequencies (on-target)
├── sample.EndMotif1mer.tsv          # Single-base end compositions (A/C/G/T)
├── sample.BreakPointMotif.tsv       # 4-mer breakpoint motif frequencies
├── sample.BreakPointMotif.ontarget.tsv
├── sample.MDS.tsv                   # Motif Diversity Score (off-target)
├── sample.MDS.ontarget.tsv          # Motif Diversity Score (on-target)
├── sample.MDS.exon.tsv              # Per-exon MDS (region-mds command)
├── sample.MDS.gene.tsv              # Per-gene aggregated MDS (region-mds command)
├── sample.OCF.tsv                   # Orientation-aware fragmentation (panel: off-target)
├── sample.OCF.ontarget.tsv          # Panel mode: on-target OCF
└── sample.OCF.sync.tsv              # Positional strand-specific profiles
```

### Region Entropy (TFBS/ATAC)

```
out/
├── sample.TFBS.tsv                  # TF binding site entropy (808 factors)
├── sample.TFBS.ontarget.tsv         # Panel mode: on-target TFBS
├── sample.TFBS.sync.tsv             # Per-TF × per-size profiles
├── sample.TFBS.ontarget.sync.tsv
├── sample.ATAC.tsv                  # ATAC-seq peak entropy (23 cancer types)
├── sample.ATAC.ontarget.tsv         # Panel mode: on-target ATAC
├── sample.ATAC.sync.tsv             # Per-tissue × per-size profiles
└── sample.ATAC.ontarget.sync.tsv
```

### Variant (mFSD)

```
out/
├── sample.mFSD.tsv                  # Per-variant fragment size metrics (46 columns)
└── sample.mFSD.distributions.tsv    # Per-variant size histograms (optional)
```

### Methylation (UXM)

```
out/
└── sample.UXM.tsv                   # CpG methylation U/X/M fractions
```

### Unified Output

```
out/
├── sample.metadata.tsv              # Run metadata and QC metrics (tabular)
└── sample.features.json             # All features (with --generate-json)
```

!!! note
    The `--generate-json` flag produces the unified JSON **in addition to** the standard TSV/Parquet outputs.

---

## See Also

- [Pipeline Integration](../../nextflow/index.md) - `run-all` command and `--generate-json` flag
- [Input File Formats](../../reference/input-formats.md) - Custom input file specifications
- [Troubleshooting](../../resources/troubleshooting.md) - Common format issues

---

# FILE: docs/features/regulatory/motif.md

# Motif-based Feature Extraction

**Command**: `krewlyzer motif`

!!! info "Plain English"
    Motif analysis looks at the 4-letter DNA sequences at fragment ends.
    Different enzymes cut DNA at different sequences—tumors have more diverse cutting patterns.

    **Key metric**: MDS (Motif Diversity Score) - **lower MDS = more stereotyped cutting = potential tumor signal**

---

## Purpose
Extracts end motif, breakpoint motif, and Motif Diversity Score (MDS) from sequencing fragments.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM[BAM File] --> RUST[Rust Backend]
    REF[Reference FASTA] --> RUST
    RUST --> EM["EndMotif.tsv"]
    RUST --> BM["BreakPointMotif.tsv"]
    RUST --> MDS["MDS.tsv"]
    
    subgraph "With --target-regions"
        RUST --> EM_ON["EndMotif.ontarget.tsv"]
        RUST --> BM_ON["BreakPointMotif.ontarget.tsv"]
    end
```

---

## Biological Context
Motif analysis of cfDNA fragment ends reveals tissue-of-origin, nucleosome positioning, and nuclease activity. MDS quantifies motif diversity, which may be altered in cancer. See [Zhou et al., 2020](../../resources/citation.md#motif) for details.

---

## Usage
```bash
krewlyzer motif -i /path/to/input.bam -r /path/to/reference.fa -o /path/to/output_dir \
    -k 4 --threads 4
```

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input BAM file |
| `--reference` | `-r` | PATH | *required* | Reference genome FASTA (indexed) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--target-regions` | `-T` | PATH | | Target BED (for on/off-target motifs) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for bundled assets |
| `--pon-model` | `-P` | PATH | | PON model for MDS z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--kmer` | `-k` | INT | 4 | K-mer size for motif extraction |
| `--exclude-regions` | `-x` | PATH | bundled blacklist | Exclude regions BED (the genome's blacklist, as run-all). A line that cannot be read is an error, as for [`extract`](../core/extract.md) |
| `--mapq` | `-q` | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--skip-duplicates` | | FLAG | True | Skip duplicate reads (`--no-skip-duplicates` to keep them) |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--require-proper-pair` | | FLAG | True | Require proper pairs (disable for duplex) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.EndMotif.tsv` | K-mer frequencies at fragment 5' ends |
| `{sample}.BreakPointMotif.tsv` | K-mer frequencies flanking breakpoints |
| `{sample}.MDS.tsv` | Motif Diversity Score |
| `{sample}.EndMotif1mer.tsv` | 1-mer frequencies with C-end fraction (Jagged Index) |

The bases outside the fragment come from the reference FASTA, upper or lower case alike. So do all
the bases of an XS1 motif, whose reads were
[trimmed at both ends](../core/extract.md#reads-that-marianas-trimmed-xs1).

---

## Jagged Index (1-mer End Motifs)

The Jagged Index captures the fraction of fragment ends terminating with Cytosine (C), which is elevated in tumor-derived cfDNA with "jagged" single-stranded overhangs.

### Output: EndMotif1mer.tsv

```tsv
base    count     fraction
A       661428    0.188214
C       1261449   0.358953    # ← C-end fraction
G       849433    0.241712
T       741931    0.211121
# c_fraction    0.358953
# entropy       1.952998
# c_bias        0.108953
```

### Metrics

| Metric | Formula | Interpretation |
|--------|---------|----------------|
| `c_fraction` | C_count / total_count | Fraction of C-ending fragments |
| `entropy` | Shannon entropy (0-2 bits) | Randomness of 1-mer distribution |
| `c_bias` | c_fraction - 0.25 | Deviation from expected 25% |

### C-End Fraction Interpretation

| c_fraction | c_bias | Interpretation |
|------------|--------|----------------|
| 0.25-0.30 | 0 to +0.05 | Normal / healthy-like |
| 0.30-0.35 | +0.05 to +0.10 | Mildly elevated (possible tumor) |
| >0.35 | >0.10 | **Elevated** (tumor signal) |

### Biological Basis

cfDNA fragmentation by DNASE1L3 produces fragments with single-stranded 5' overhangs ("jagged ends"). Tumor-derived cfDNA shows:
- **~87.8% jagged ends** (vs lower in healthy)
- **Higher C-end fraction** due to preferential C-terminal cutting

!!! tip
    The C-end fraction complements MDS for detecting tumor-derived cfDNA.
    Use both metrics together for improved sensitivity.

---

## Formulas

### Motif Diversity Score (MDS)

MDS quantifies the randomness of 4-mer end motifs using normalized Shannon entropy:

$$
\text{MDS} = \frac{-\sum_{i} p_i \times \log_2(p_i)}{\log_2(4^k)}
$$

**Variables:**
- $p_i$ = frequency of the i-th motif
- $k$ = k-mer length (default: 4)
- Result range: $[0, 1]$

**Interpretation:**

| MDS Value | Meaning |
|-----------|---------|
| ~1.0 | Random/diverse (healthy-like) |
| < 0.8 | Stereotyped (possible tumor signal) |

---

## PON Normalization

When `--pon-model` is provided, MDS output includes z-score normalization:

```bash
krewlyzer motif -i sample.bam -r hg19.fa -o output/ \
    --pon-model healthy_cohort.pon.parquet
```

### Output Columns with PON

| Column | Formula | Description |
|--------|---------|-------------|
| `MDS` | Shannon entropy | Raw score (0-1) |
| `mds_z` | `(MDS - PON_mean) / PON_std` | Z-score vs healthy baseline |

### Z-Score Interpretation

| mds_z | Meaning |
|-------|---------|
| -2 to +2 | Within normal range |
| < -2 | **Abnormally low diversity** (possible tumor) |
| > +2 | Rare (check data quality) |

!!! tip
    Lower MDS (negative z-score) indicates stereotyped cutting patterns often associated with tumor-derived cfDNA.

---

## Panel Mode (--target-regions)

When `--target-regions` is provided, motif analysis produces **separate outputs** for on-target and off-target fragments:

```bash
krewlyzer motif -i sample.bam -r hg19.fa -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

### Outputs in Panel Mode

| File | Contents | Use Case |
|------|----------|----------|
| `{sample}.EndMotif.tsv` | **Off-target** fragments | Unbiased global motif signal |
| `{sample}.EndMotif.ontarget.tsv` | **On-target** fragments | Local capture region analysis |
| `{sample}.MDS.tsv` | Off-target MDS | Primary biomarker |

The on-target tables (`EndMotif`, `BreakPointMotif` and `MDS`) are absent when the run counted
no on-target fragment: the run says so and removes an earlier run's copies ([when a
variant is absent](../../reference/output-files.md#complete-on-target-off-target-file-inventory)).

!!! important
    **Off-target = unbiased** – preferred for fragmentomics biomarkers.  
    **On-target = capture-biased** – use cautiously; reflects library prep artifacts.

### Why Split?

```mermaid
flowchart TB
    subgraph "On-Target (Capture Bias)"
        CAP["Hybridization probes"] --> BIAS["GC & motif bias"]
        BIAS --> LOCAL["Local signal only"]
    end
    
    subgraph "Off-Target (Unbiased)"
        WGS["Random cfDNA"] --> PURE["True biological signal"]
        PURE --> GLOBAL["Global fragmentomics"]
    end
```

For panel data (MSK-ACCESS), on-target fragments have capture bias from hybridization probes. Off-target reads represent unbiased cfDNA and should be used for motif biomarkers.

---

## Clinical Interpretation

| Metric | Healthy | Cancer (ctDNA) |
|--------|---------|----------------|
| MDS | Higher (random) | Lower (stereotyped) |
| Jagged ends | Lower | **Higher** (87.8% jagged) |
| Specific motifs | Baseline | Cancer-associated enriched |

### Biological Basis
- cfDNA fragmentation driven by nucleases (DNASE1, DNASE1L3)
- ~87.8% of cfDNA molecules have jagged (single-stranded) ends
- Tumor-derived fragments show higher jaggedness than wild-type

---

## See Also

- [Citation & Scientific Background](../../resources/citation.md#motif) - Zhou et al. paper
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues

---

# FILE: docs/features/regulatory/ocf.md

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

---

# FILE: docs/features/regulatory/region-entropy.md

# Region Entropy (TFBS/ATAC Size Entropy)

**Command**: `krewlyzer region-entropy`

!!! info "Plain English"
    Region Entropy calculates the diversity of fragment sizes at regulatory regions.
    A high entropy value indicates many different fragment sizes; low entropy indicates uniform sizes.

    **Use case**: Cancer detection and subtyping - tumor cfDNA shows altered nucleosome positioning at specific regulatory elements.

!!! note
    This feature is based on **Helzer KT, et al. (2025)** "Analysis of cfDNA fragmentomics metrics and commercial targeted sequencing panels" published in *Nature Communications*.

---

## Purpose

Calculates Shannon entropy of fragment size distributions at:
- **TFBS**: Transcription Factor Binding Sites (808 factors from GTRD)
- **ATAC**: Cancer-specific ATAC-seq peaks (23 cancer types from TCGA)

These metrics enable cancer phenotyping from targeted sequencing panels without requiring whole genome sequencing.

---

## Scientific Background

### From Helzer et al. 2025

Fragmentomics-based analysis of cell-free DNA (cfDNA) has emerged as a method to infer epigenetic and transcriptional data. While many reports analyze whole genome sequencing (WGS), **targeted exon panels can be similarly employed for cancer phenotyping with minimal decrease in performance** despite their smaller genomic coverage.

The study assessed 13 fragmentomics metrics including:
- Fragment length proportions (small fragments, Shannon entropy)
- Normalized fragment read depth
- End motif diversity score (MDS)
- **TFBS entropy** - fragments overlapping transcription factor binding sites
- **ATAC entropy** - fragments overlapping cancer-specific open chromatin regions

Key findings relevant to TFBS/ATAC entropy:
- Diversity metrics like Shannon entropy measure the **spread of fragment sizes** in a region
- TFBS and ATAC entropy work well for **cancer detection and subtyping**
- These metrics can be applied to **commercial targeted sequencing panels**

### Biological Mechanism

Fragment size distributions at regulatory regions reflect **nucleosome positioning**:

- **Nucleosome-bound DNA**: ~147bp core + ~20bp linker = ~167bp
- **Open chromatin (active TF binding)**: Variable sizes due to transcription factor binding
- **Tumor alterations**: Aberrant nucleosome positioning → altered size distributions

Cancer cells exhibit:
- **Epigenetic dysregulation** → Changed TFBS accessibility
- **Altered enhancer usage** → Different ATAC peak patterns  
- **Tissue-specific signatures** → Cancer type identification

---

## Processing Flowchart

```mermaid
flowchart LR
    BED["sample.bed.gz"] --> RUST["Rust Backend<br/>(par_iter)"]
    TFBS["TFBS regions"] --> RUST
    ATAC["ATAC regions"] --> RUST
    
    RUST --> ENTROPY["Entropy Calculation"]
    
    subgraph "Per Region Label (Parallel)"
        ENTROPY --> COUNT["Fragment count"]
        ENTROPY --> SIZES["Size distribution"]
        SIZES --> SHANNON["Shannon Entropy"]
    end
    
    SHANNON --> TSV["TFBS.tsv / ATAC.tsv"]
    TSV --> PON["PON Z-score"]
```

!!! tip "Performance"
    Region-level parallelization via Rayon `par_iter()` enables efficient multi-core processing of TFBS/ATAC regions.

---

## Shannon Entropy Formula

$$
H = -\sum_{i} p_i \log_2(p_i)
$$

Where:
- $p_i$ = Proportion of fragments with size $i$
- High entropy = Many equally represented sizes (diverse)
- Low entropy = One dominant size (uniform)

As described in Helzer et al.: "Shannon entropy was calculated on the frequency of the fragment lengths... This yielded a single entropy value for each [TF/cancer type] in each sample."

---

## Usage

```bash
# Basic usage (computes both TFBS and ATAC)
krewlyzer region-entropy -i sample.bed.gz -o output_dir/

# TFBS only
krewlyzer region-entropy -i sample.bed.gz -o output/ --no-atac

# ATAC only with PON normalization
krewlyzer region-entropy -i sample.bed.gz -o output/ \
    --no-tfbs --pon-model healthy.pon.parquet

# Via run-all (automatic when assets available)
krewlyzer run-all -i sample.bam -r hg19.fa -o output/
```

---

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input .bed.gz file (from extract) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--tfbs/--no-tfbs` | | FLAG | `--tfbs` | Enable/disable TFBS entropy |
| `--atac/--no-atac` | | FLAG | `--atac` | Enable/disable ATAC entropy |
| `--tfbs-regions` | | PATH | | Custom TFBS regions BED.gz |
| `--atac-regions` | | PATH | | Custom ATAC regions BED.gz |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/GRCh37/hg38/GRCh38) |
| `--gc-correct/--no-gc-correct` | | FLAG | `--gc-correct` | Apply GC bias correction |
| `--pon-model` | `-P` | PATH | | PON model for z-score normalization |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization (for ML negatives) |
| `--target-regions` | `-T` | PATH | | Target regions BED (panel mode: generates .ontarget.tsv) |
| `--skip-target-regions` | | FLAG | | Force WGS mode (ignore bundled targets from --assay) |
| `--threads` | `-t` | INT | 0 | Number of threads (0 = all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |

---

## Assets

### TFBS Regions

**Source**: [Gene Transcription Regulation Database (GTRD)](https://gtrd.biouml.org/) v19.10

As described in Helzer et al.: "A collection of consensus Homo sapiens TFBSs was downloaded from the Gene Transcription Regulation Database (GTRD, v19.10). For each TF, the **top 5000 sites with the greatest amount of experimental support** were used for analysis. TFs with fewer than 5000 sites were discarded, leaving a total of **808 TFs** used for the analysis."

| Genome | File | TF Count | Sites per TF |
|--------|------|----------|--------------|
| GRCh37 | `TFBS.GRCh37.bed.gz` | 808 | 5,000 |
| GRCh38 | `TFBS.GRCh38.bed.gz` | 808 | 5,000 |

**Format:**
```
chr1  10000  10500  CTCF
chr1  15000  15200  FOXA1
```

### ATAC Regions

**Source**: [TCGA ATAC-seq Pan-Cancer Atlas](https://gdc.cancer.gov/about-data/publications/ATACseq-AWG)

As described in Helzer et al.: "Consensus genomic regions from Assay for Transposase Accessible Chromatin with sequencing (ATAC-seq) data was downloaded from The Cancer Genome Atlas (TCGA) for **23 different cancer types**."

| Genome | File | Cancer Types |
|--------|------|--------------|
| GRCh37 | `ATAC.GRCh37.bed.gz` | 23 |
| GRCh38 | `ATAC.GRCh38.bed.gz` | 23 |

**Cancer Types:**
ACC, BLCA, BRCA, CESC, CHOL, COAD, ESCA, GBM, HNSC, KIRC, KIRP, LAML, LGG, LIHC, LUAD, LUSC, MESO, PCPG, PRAD, SKCM, STAD, TGCT, THCA, UCEC

**Format:**
```
chr1  10000  10500  BRCA
chr1  15000  15200  LUAD
```

**Data Source**: Region files are from [Zhao-Lab-UW-DHO/fragmentomics_metrics](https://github.com/Zhao-Lab-UW-DHO/fragmentomics_metrics/)

---

## Panel Mode (Dual Output)

For targeted sequencing panels (like MSK-ACCESS), krewlyzer counts each fragment in one table,
by which side of the targets it lies on:

1. **Main (`.tsv`)**: off-target fragments at every TFBS/ATAC site of the genome-wide set
2. **On-target (`.ontarget.tsv`)**: on-target fragments at the sites the run's own targets
   overlap (a site sharing at least one base with a target)

```mermaid
flowchart LR
    SITES["Genome-wide TFBS / ATAC sites"]
    OFF["Off-target fragments"] --> MAIN["sample.TFBS.tsv / sample.ATAC.tsv"]
    ON["On-target fragments"] --> ONT["sample.TFBS.ontarget.tsv / sample.ATAC.ontarget.tsv"]
    SITES --> MAIN
    SITES -->|"sites a target overlaps"| ONT
```

One pass reads the sites once for both tables. A table no fragment reached is not written, and
the sample's record says why (`tfbs_ontarget_status`, `atac_ontarget_status`, and `tfbs_status`,
`atac_status` for the main tables). A WGS run writes the main tables only, from every fragment.

### Usage

```bash
# With --assay → loads the assay's bundled targets
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ --assay xs2

# Or with target regions → enables panel mode
krewlyzer run-all -i sample.bam -r hg19.fa -o out/ \
    -T msk-access-v2.targets.bed
```

### Output Files (Panel Mode)

| File | Description | GC Correction |
|------|-------------|---------------|
| `{sample}.TFBS.tsv` | Off-target fragments, all 808 TFs | Off-target GC model |
| `{sample}.TFBS.ontarget.tsv` | On-target fragments, TFs with a site a target overlaps | **On-target GC model** |
| `{sample}.TFBS.sync.tsv` | Detailed size distributions (off-target) | - |
| `{sample}.TFBS.ontarget.sync.tsv` | Detailed size distributions (on-target) | - |
| `{sample}.ATAC.tsv` | Off-target fragments, all 23 cancer types | Off-target GC model |
| `{sample}.ATAC.ontarget.tsv` | On-target fragments, cancer types with a peak a target overlaps | **On-target GC model** |

!!! note
    On-target outputs use on-target GC correction factors, for capture-biased data.
    Without an on-target table they run uncorrected, never with the off-target one,
    and the run warns, as run-all does. With a PON, the run is refused instead
    (exit 1, before any table is written), since uncorrected tables cannot be
    z-scored against baselines fitted to corrected donors. To write them unscored,
    rerun with `--skip-pon` ([GC correction](../../guides/gc-correction.md#panel-data-target-regions)).

---

## PON Normalization

With a PON model, raw entropy is converted to Z-scores:

$$
Z = \frac{\text{entropy} - \mu_{\text{PON}}}{\sigma_{\text{PON}}}
$$

### Building PON with TFBS/ATAC

```bash
krewlyzer build-pon -i samples.txt -r hg19.fa -o healthy.pon.parquet
```

The PON model stores:
- `tfbs_baseline`: Per-TF mean/std entropy from healthy samples
- `atac_baseline`: Per-cancer-type mean/std entropy from healthy samples

### Applying PON

```bash
krewlyzer region-entropy -i sample.bed.gz -o out/ \
    -P healthy.pon.parquet
```

**Output with PON:**
```tsv
label   count   mean_size   entropy   z_score
CTCF    1234    167.2       5.23      1.45
FOXA1   892     165.8       4.98      -0.32
```

---

## Output Format

### TFBS Output: `{sample}.TFBS.tsv`

| Column | Type | Description |
|--------|------|-------------|
| `label` | TEXT | Transcription factor name (e.g., CTCF, FOXA1) |
| `count` | FLOAT | GC-weighted fragment count overlapping TF regions |
| `mean_size` | FLOAT | Mean fragment size at these regions |
| `entropy` | FLOAT | Shannon entropy of size distribution (bits) |
| `z_score` | FLOAT | PON-normalized z-score. **`NaN` when no PON was supplied, or when the label is absent from the baseline** — never 0, which would be indistinguishable from a measured "exactly at baseline" |

### ATAC Output: `{sample}.ATAC.tsv`

| Column | Type | Description |
|--------|------|-------------|
| `label` | TEXT | Cancer type (e.g., BRCA, LUAD, COAD) |
| `count` | FLOAT | GC-weighted fragment count overlapping cancer peaks |
| `mean_size` | FLOAT | Mean fragment size at these regions |
| `entropy` | FLOAT | Shannon entropy of size distribution (bits) |
| `z_score` | FLOAT | PON-normalized z-score. **`NaN` when no PON was supplied, or when the label is absent from the baseline** — never 0, which would be indistinguishable from a measured "exactly at baseline" |

---

## Interpretation

### Entropy Values

> [!WARNING]
> **Do not use absolute entropy cut-offs.** Earlier revisions of this page gave
> "4-6 = normal healthy range" and "> 8 = possible tumor signal". Those bands
> are not anchored to any constant in the code and do not describe real output:
> a healthy-like fragment-size distribution over a few thousand fragments
> already measures **~6.9 bits**, and exceeding 8 bits would require ~2^8 = 256
> near-equally-likely distinct fragment sizes, which nucleosome-peaked cfDNA
> does not produce.
>
> Entropy magnitude also scales with fragment count per label, so it is not
> comparable across labels or samples on its own. **Interpret the PON
> `z_score`, not the raw entropy.**

### Z-Scores

| Z-Score | Interpretation |
|---------|----------------|
| -2 to +2 | Within normal range |
| +2 to +3 | Elevated (possible cancer signal) |
| > +3 | Significantly elevated |
| < -2 | Significantly reduced |

---

## Algorithm Details

### Rust Backend (`region_entropy.rs`)

Following the methodology from Helzer et al.:

1. **Load regions**: Read BED.gz with label in 4th column
2. **Intersect fragments**: For each region, collect fragments with minimum 1bp overlap
3. **Build histograms**: Count fragments per size (bins 0..1000bp; the effective
   range is whatever `extract` emitted, by default 65-1000bp)
4. **Compute entropy**: Shannon entropy from normalized histogram
5. **Output**: TSV with label, count, mean_size, entropy

### Python Processing (`region_entropy_processor.py`)

1. **Load raw output**: Read Rust-generated TSV
2. **Apply PON baseline**: If model provided, compute Z-scores
3. **Write final output**: TSV with z_score column

---

## Performance

| Dataset | Regions | Time | Memory |
|---------|---------|------|--------|
| TFBS (808 TFs) | ~4M regions | ~30s | ~500MB |
| ATAC (23 types) | ~700K regions | ~20s | ~400MB |

---

## Citation

If you use this feature, please cite:

!!! quote "Reference"
    **Helzer KT, Sharifi MN, Sperger JM, et al.** Analysis of cfDNA fragmentomics metrics and commercial targeted sequencing panels. *Nat Commun* **16**, 9122 (2025). https://doi.org/10.1038/s41467-025-64153-z

**Data source:**
- GitHub: [Zhao-Lab-UW-DHO/fragmentomics_metrics](https://github.com/Zhao-Lab-UW-DHO/fragmentomics_metrics/)

---

## See Also

- [Extract](../core/extract.md) – Generate input .bed.gz files
- [Build PON](../../guides/building-pon.md) – Create PON models with TFBS/ATAC baselines
- [OCF](ocf.md) – Related open chromatin feature
- [Citation](../../resources/citation.md#region-entropy) – All scientific references

---

# FILE: docs/features/regulatory/region-mds.md

# Region MDS — Per-Exon Motif Diversity Score

**Command**: `krewlyzer region-mds`

!!! info "Plain English"
    Region MDS calculates motif diversity at each gene's exons individually.
    This reveals *where* aberrant fragmentation is occurring rather than just *if* it's happening globally.

    **Key metric**: E1 MDS - **lower E1 MDS = aberrant fragmentation at first exon = possible cancer signal**

---

## Purpose

Calculates per-region Motif Diversity Score (Shannon entropy of 4-mer end motifs) from BAM files, enabling detection of localized fragmentation patterns at individual genes.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM[BAM File] --> RUST[Rust Backend]
    REF[Reference FASTA] --> RUST
    BED[Gene BED] --> RUST
    RUST --> EXON["MDS.exon.tsv"]
    RUST --> GENE["MDS.gene.tsv"]
    
    subgraph "Gene-Level Aggregation"
        EXON --> AGG[Aggregate by gene]
        AGG --> GENE
    end
```

---

## Biological Context

Based on **Helzer et al. (2025)**, cfDNA fragments show characteristic 4-mer end motif patterns that vary by genomic location. In cancer:

- E1 (first exon) near promoters shows most pronounced MDS changes
- Lower MDS indicates restricted motif usage (potentially tumor-derived)
- Per-gene analysis enables detection of specific aberrant loci

See [Citation & Scientific Background](../../resources/citation.md#region-mds) for methodology details.

---

## Usage

```bash
# Panel mode with bundled gene BED
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2

# WGS mode
krewlyzer region-mds sample.bam ref.fa output/ --assay wgs

# Custom gene BED
krewlyzer region-mds sample.bam ref.fa output/ --gene-bed custom.bed
```

---

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `bam_input` | | PATH | *required* | Input BAM file (indexed) |
| `reference` | | PATH | *required* | Reference genome FASTA, the one the BAM was aligned to: another assembly is refused. XS1 motifs come from it, whose reads were [trimmed at both ends](../core/extract.md#reads-that-marianas-trimmed-xs1) |
| `output` | | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name (default: derived from BAM filename) |
| `--gene-bed` | `-g` | PATH | | Custom gene/exon BED file |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--assay` | `-a` | TEXT | | Assay code (xs1, xs2, wgs) for bundled gene BED |
| `--target-regions` | `-T` | PATH | | Targets BED: only fragments that share a base with one are counted, and the PON is compared with them (default: the assay's bundled targets) |
| `--skip-target-regions` | | FLAG | | No targets (WGS): count every fragment, even when `--assay` has bundled targets |
| `--e1-only` | | FLAG | | Only output E1 (first exon) results |
| `--mapq` | | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--pon-model` | `-P` | PATH | | PON model for z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--threads` | `-t` | INT | 0 | Number of threads (0 = all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--silent` | | FLAG | | Suppress progress bar |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.MDS.exon.tsv` | Per-exon/target MDS scores |
| `{sample}.MDS.gene.tsv` | Gene-level aggregated MDS |

### MDS.exon.tsv Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `name` | Exon/region name |
| `chrom` | Chromosome, without `chr` (`1`..`22`, `X`, `Y`, `M`) whatever the gene BED's naming |
| `start` | Start position |
| `end` | End position |
| `strand` | Strand (+/-) |
| `n_fragments` | Fragment count |
| `mds` | Motif Diversity Score |
| `mds_z` | Z-score against the PON's per-exon baseline (with `--pon-model`) |

!!! note "Label columns are text"
    `gene`, `name`, `chrom` and `strand` are strings in Parquet, in each table
    that has them, even when every value is a number (`chrom` of `1`, a numeric
    gene identifier).
    Before this, their type followed their contents, and a table as large as the
    WGS gene BED's failed to write at all.

!!! note "`mds_z` needs a PON built by 0.9.0 or later"
    The per-exon baseline (`region_mds_exon`) is new in 0.9.0. Against an
    older PON the column is `NaN` and a line is logged saying so — the exon
    score itself is unaffected.

    `NaN` also appears where the exon is absent from the baseline, which
    usually means the PON was built for a different panel. Measured on a real
    cohort, exon coverage is much better than "per-exon" suggests: every exon
    appears in every sample of its assay, and under 0.25% carry fewer than 10
    fragments. So a `NaN` here is worth investigating rather than assuming
    thin coverage.

### MDS.gene.tsv Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `n_exons` | Number of exons |
| `n_fragments` | Total fragment count |
| `mds_mean` | Mean MDS across exons |
| `mds_e1` | MDS of first exon (E1) |
| `mds_std` | Standard deviation |
| `mds_z` | Z-score vs PON (with `--pon-model`) |
| `mds_e1_z` | E1 z-score vs PON (with `--pon-model`) |

---

## Formulas

### Motif Diversity Score (MDS)

MDS is the Shannon entropy of the 4-mer end-motif distribution, **normalised by
the maximum possible entropy** so it lands in `[0, 1]`:

$$
\text{MDS} = \frac{-\sum_{i} p_i \times \log_2(p_i)}{\log_2(256)}
$$

**Variables:**
- $p_i$ = frequency of the i-th 4-mer motif (256 possible)
- $\log_2(256) = 8$ — the entropy of a perfectly uniform 4-mer distribution
- Result range: **0 to 1** (higher = more diverse)

**Interpretation:**

| MDS Value | Meaning |
|-----------|---------|
| Higher (~0.95–1.0) | Random/diverse motifs (healthy) |
| Lower (~0.75–0.90) | Stereotyped motifs (potentially aberrant) |

> [!IMPORTANT]
> This section previously showed the **unnormalised** formula and a "~6.0 to
> ~8.0" range — the raw entropy in bits, which the tool has never emitted. The
> clinical table further down this same page quoted ~0.95–1.0, so the page
> contradicted itself. `motif_utils.rs` divides by 8, and
> `tests/invariants/test_biological_direction.py` asserts the result stays
> inside `[0, 1]`.
>
> If you built a threshold from the old numbers, it is off by a factor of 8.

---

## E1 (First Exon) Significance

The first exon of each gene is identified by **transcription order** (which
depends on strand) and tracked separately:

1. **Promoter proximity**: E1 is closest to the promoter region
2. **Transcription start**: Contains or abuts the TSS
3. **Cancer sensitivity**: Shows most pronounced MDS changes in cancer

### Strand handling

E1 is the transcriptionally first exon, **not** simply the lowest coordinate:

| Strand | E1 is the exon with the... |
|--------|----------------------------|
| `+`    | **lowest** start coordinate |
| `-`    | **highest** start coordinate |

> [!IMPORTANT]
> Strand handling depends on which gene BED you feed it, and until 0.9.0 the
> panel assets carried **no strand column at all** — the parser substituted
> `+` for every region. So the strand-aware fix applied only to WGS; on
> `xs1`/`xs2` the lowest coordinate still won, and `mds_e1` reported the
> **last** exon for every minus-strand gene.
>
> The 0.9.0 assets carry strand *and* a precomputed `is_e1`, which
> `region-mds` now reads directly instead of re-deriving. If you have
> `MDS.gene.tsv` from an earlier version, minus-strand `mds_e1` / `mds_e1_z`
> are not comparable — for panels that is **every** minus-strand gene.
>
> Feeding a legacy 5-column panel BED still works but now logs a warning
> saying E1 will not be strand-aware, rather than silently producing a
> plausible number.

> [!WARNING]
> **On a targeted panel, "first exon" is ambiguous — genes have several.**
> Alternative promoters are the norm: a gene carries a median of 13 distinct
> annotated first exons. The panel captures the *canonical* (MANE) exon 1 for
> only 25 of 128 `xs1` genes, but another basic protein-coding transcript's
> first exon for 15 more — so 40 have a genuine transcription start captured,
> and 88 have none.
>
> The bundled gene BEDs record all three cases separately, so a model can weigh
> them rather than treating every `mds_e1` as promoter signal:
>
> | column | meaning |
> |---|---|
> | `is_e1` | overlaps the canonical transcript's exon 1 |
> | `is_alt_e1` | overlaps another basic protein-coding transcript's exon 1 |
> | `is_first_captured` | most 5′ captured tile; always exists, often internal |
>
> Which transcript counts as canonical is configurable — see
> `--transcript-overrides` in `scripts/build_gene_bed.py` — because a panel
> designed around specific clinical transcripts should not have MANE imposed
> on it.
>
> WGS is unaffected: every exon of the canonical transcript is present.

> [!NOTE]
> `mds_e1` has three distinguishable states:
>
> | value | meaning |
> |---|---|
> | a number | E1 exists and had fragments |
> | `0.0` | E1 exists but had **no** fragments |
> | `NaN` | this gene has **no E1 region at all** |
>
> The `NaN` case used to collapse into `0.0`, which is the worst available
> choice — MDS lives in `[0, 1]` and *lower means more abnormal*, so a
> fabricated `0.0` reads as maximal tumour signal. It is common rather than
> rare: 88 of 128 `xs1` genes have no tile on any annotated first exon.
>
> It never falls through to the next exon with coverage.

!!! tip
    Focus on `mds_e1` in the gene output for maximum sensitivity to promoter-proximal aberrations.

---

## PON Z-Score Normalization

When `--pon-model` is provided, z-scores enable comparison against healthy baseline:

```bash
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2 \
    --pon-model healthy_cohort.pon.parquet
```

The PON is compared with the run's targets before any work, as every tool compares them: `-T`,
else none under `--skip-target-regions`, else the assay's bundled targets. A PON built on other
targets is refused, as a usage error (exit 2). The targets must also be those the sample folder's
record names, as every tool's must, scored or not: they select the fragments Region MDS counts.

**Which fragments count.** With targets, Region MDS counts only on-target fragments: those whose
span (the outer bases of the read pair, not the read alone) shares at least one base with a
target. An off-target fragment inside an exon counts nowhere. Without targets (WGS, or
`--skip-target-regions`), every fragment in the gene BED's regions counts.

### Z-Score Formula

```
z = (observed_mds - expected_mds) / std_mds
```

### Z-Score Interpretation

| Z-Score | Meaning |
|---------|---------|
| -2 to +2 | Within normal range |
| < -2 | **Abnormally low diversity** (possible tumor) |
| > +2 | Unusually high (check data quality) |

---

## Gene BED Format

The tool supports two formats (see [Input Formats](../../reference/input-formats.md)):

### Panel Format (5 columns)
```
chr1	1000	2000	TP53	exon_01
chr1	3000	4000	TP53	exon_02
```

### WGS Format (8 columns)
```
chr1	1000	2000	ENSG00000141510	NM_000546	TP53	1	+
chr1	3000	4000	ENSG00000141510	NM_000546	TP53	2	+
```

---

## Integration with run-all

Region MDS runs automatically when `--assay` is specified:

```bash
krewlyzer run-all -i sample.bam -r ref.fa -o output/ --assay xs2 --generate-json
```

### E1-Only Mode

For promoter-focused analysis, use `--region-mds-e1-only` to process only first exons:

```bash
# Standalone
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2 --e1-only

# Via run-all
krewlyzer run-all -i sample.bam -r ref.fa -o output/ --assay xs2 --region-mds-e1-only
```

!!! tip
    E1-only mode reduces processing time and output size for promoter-centric cancer detection.

See [Panel Mode](../../guides/panel-mode.md) for details on panel-specific processing.

---

## Clinical Interpretation

| Metric | Healthy | Cancer (ctDNA) |
|--------|---------|----------------|
| Gene MDS Mean | Higher (~0.95-1.0) | Lower at affected genes |
| E1 MDS | Similar to mean | **Decreased at oncogenes/TSGs** |
| Cross-gene std | Low (consistent) | Variable (heterogeneous) |

### Biological Basis

- cfDNA fragmentation reflects chromatin accessibility and nuclease activity
- Promoter-proximal regions (E1) are sensitive to transcriptional state
- Cancer-associated genes show altered fragmentation near promoters

---

## See Also

- [Citation & Scientific Background](../../resources/citation.md#region-mds) - Helzer et al. (2025)
- [Motif Extraction](motif.md) - Global MDS analysis
- [OCF](ocf.md) - Orientation-aware fragmentation
- [JSON Output](../output/json-output.md) - File format details

---

# FILE: docs/features/variant/mfsd.md

# Mutant Fragment Size Distribution (mFSD)

**Command**: `krewlyzer mfsd`

> **Plain English**: mFSD compares fragment sizes at known mutation sites.
> Fragments carrying the mutation (ALT) tend to be shorter than healthy fragments (REF).
>
> **Use case**: MRD monitoring - track tumor DNA by comparing mutant vs. wild-type fragment sizes.

---

## Purpose
Compares the size distribution of mutant vs. wild-type fragments at variant sites, with support for all small variant types and 4-way fragment classification.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM["sample.bam"] --> RUST["Rust Backend"]
    VCF["variants.vcf/maf"] --> RUST
    REF["Reference FASTA"] --> RUST
    
    RUST --> MFSD["mFSD.tsv"]
    
    subgraph "Per Variant"
        RUST --> CLASS{"Classify Reads"}
        CLASS --> REF_F["REF fragments"]
        CLASS --> ALT_F["ALT fragments"]
        CLASS --> NONREF["NonREF"]
        CLASS --> N_F["N fragments"]
    end
    
    subgraph "Statistics"
        REF_F --> KS["KS Test"]
        ALT_F --> KS
        KS --> PVAL["p-value, Delta"]
    end
```

---

## Biological Context

Mutant ctDNA fragments are typically **shorter** (~145bp) than wild-type cfDNA (~166bp) due to:
- Altered nucleosome positioning in tumor cells
- Different chromatin accessibility
- Enhanced apoptosis patterns

This module quantifies this difference using high-depth targeted sequencing data.

---

## Variant Types Supported

| Type | Example | Description |
|------|---------|-------------|
| **SNV** | A>T | Single nucleotide variant |
| **MNV** | AT>GC | Multi-nucleotide variant |
| **Insertion** | A>ATG | Pure insertion |
| **Deletion** | ATG>A | Pure deletion |
| **Complex** | ATG>CT | Mixed substitution + indel |

---

## Usage

```bash
# Basic usage with VCF
krewlyzer mfsd -i sample.bam -V variants.vcf -o output_dir/

# With MAF file and GC correction, on a panel: each fragment is weighted by its own
# population's model from extract, on-target fragments by the on-target one
krewlyzer mfsd -i sample.bam -V variants.maf -o output/ -g hg19.fa \
    --correction-factors extract/sample.correction_factors.parquet \
    --correction-factors-ontarget extract/sample.correction_factors.ontarget.parquet \
    --assay xs2

# With per-variant distributions
krewlyzer mfsd -i sample.bam -V variants.vcf -o output/ \
    --output-distributions
```

---

## Dual BAM Support

For optimal results with duplex sequencing panels (e.g., MSK-ACCESS), use separate BAMs:

| BAM Type | Use Case | Why |
|----------|----------|-----|
| `all_unique` | FSC, FSD, WPS, OCF | Maximum coverage for background features |
| `duplex` | mFSD | Highest accuracy for variant detection |

### Via run-all CLI

```bash
# Provide dedicated duplex BAM for mFSD
krewlyzer run-all -i sample.all_unique.bam --mfsd-bam sample.duplex.bam \
    -r hg19.fa -o out/ --assay xs2 --variants sample.maf --no-require-proper-pair
```

!!! note
    When `--mfsd-bam` is provided, duplex weighting is **auto-enabled**.
    If no duplex tags (cD/Marianas) are found, a warning is logged but processing continues with weight=1.0.
    A `--mfsd-bam` that does not exist fails mFSD (`mfsd_status=failed` in the metadata) rather
    than falling back to the main BAM with duplex weighting off, as it once did silently.
    mFSD reads `--mfsd-bam` with the run's read filters, the proper-pair filter included, and
    run-all samples it first as it samples the main BAM: a consensus BAM, which carries no
    proper-pair flag, is refused under `--require-proper-pair` (the default), naming
    `--no-require-proper-pair`.

### Via Nextflow Samplesheet

```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
ACCESS_001,/path/to/sample.all_unique.bam,/path/to/sample.duplex.bam,,,,/path/to/variants.maf,true,XS2,,
```

---

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input BAM file |
| `--variants` | `-V` | PATH | *required* | VCF or MAF file with variants, plain or gzipped (`.vcf.gz` / bgzip) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--reference` | `-g` | PATH | | Reference FASTA for GC correction |
| `--correction-factors` | `-F` | PATH | | extract's off-target (genome-wide) GC table: weights every fragment not on a target |
| `--correction-factors-ontarget` | | PATH | | extract's on-target GC table on a panel: weights the fragments on a target. Refused without targets |
| `--target-regions` | `-T` | PATH | | Target BED: a fragment sharing a base with a target is on target |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for its bundled targets |
| `--genome` | `-G` | TEXT | hg19 | Genome build, for `--assay`'s bundled targets |
| `--skip-target-regions` | | FLAG | | No targets even when `--assay` has bundled ones |
| `--duplex` | `-D` | FLAG | | Enable duplex consensus weighting (fgbio/Marianas) |
| `--mapq` | `-q` | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--skip-duplicates` | | FLAG | True | Skip reads flagged duplicate (0x400); `--no-skip-duplicates` counts them. Consensus BAMs (duplex ACCESS) are not marked by MarkDuplicates, so there it changes nothing |
| `--require-proper-pair` | | FLAG | True | Drop paired reads not flagged a proper pair (0x2), as run-all does by default. Consensus BAMs (duplex ACCESS) carry no such flag: use `--no-require-proper-pair`; the BAM is sampled first, and a run almost no read would pass is refused, naming it |
| `--output-distributions` | `-d` | FLAG | | Output per-variant size distributions |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |

---

!!! note "Base Quality Filtering"
    Base quality filtering (`--min-baseq`) is available when mFSD is invoked via `krewlyzer run-all --min-baseq <N>`.
    The standalone `krewlyzer mfsd` command does not expose this flag directly.

---

## Duplex Sequencing Support

mFSD supports **duplex consensus sequencing** for ultra-sensitive variant detection. When `--duplex` is enabled, fragments from high-confidence duplex families receive higher weight in statistical calculations.

### Supported Duplex Formats

#### XS2: fgbio/Picard

Uses SAM auxiliary tags set by [fgbio CallDuplexConsensusReads](https://fulcrumgenomics.github.io/fgbio/tools/latest/CallDuplexConsensusReads.html):

| Tag | Meaning | Use in mFSD |
|-----|---------|-------------|
| `aD` | Max depth of strand A single-strand consensus | SS-A depth |
| `bD` | Max depth of strand B single-strand consensus | SS-B depth |
| `cD` | **Max depth of duplex consensus** | **Primary weight source** |
| `aM/bM/cM` | Min depth at any point | Quality check |
| `aE/bE/cE` | Error rate | Quality filter |

**Example SAM record:**
```
read1   0   chr1   1000   60   100M   *   0   150   ACGT...   IIII...   cD:i:5   aD:i:8   bD:i:7
```

#### XS1: Marianas

Encodes family size in the read name per [Marianas documentation](https://cmo-ci.gitbook.io/marianas/read-name-information):

```
Marianas:UMI1+UMI2:contig:start:posCount:negCount:contig2:start2:pos2:neg2
```

| Position | Field | Example |
|----------|-------|---------|
| 0 | `Marianas` | Marianas |
| 1 | UMI | ACT+TTA |
| 2 | Read1 contig | 2 |
| 3 | Read1 start | 48033828 |
| 4 | Read1 (+) count | 4 |
| 5 | Read1 (-) count | 3 |

**Family size = posCount + negCount** (e.g., 4 + 3 = 7)

A read on a contig with a colon in its name, such as an HLA allele of GRCh38, gives no family size,
because its fields cannot be told apart: its fragment weighs 1.

Marianas also trims 3 bases from both ends of each read, so its reads give a fragment 6 bases too
short. mFSD adds them to the fragment's size, as
[extraction does](../core/extract.md#reads-that-marianas-trimmed-xs1), with or without `--duplex`. It
reads REF and ALT only from bases that are in the read: a variant in the 3 trimmed bases is counted
in no class.

### Duplex Weighting Formula

When `--duplex` is enabled, each fragment receives a weight based on its duplex family size:

$$
\text{weight} = \max(\ln(\text{family_size}), 1.0)
$$

| Family Size | Weight | Interpretation |
|-------------|--------|----------------|
| 1 | 1.0 | Single read (no UMI collapse) |
| 2 | 1.0 | Minimum duplex (capped) |
| 3 | 1.1 | Low-confidence duplex |
| 5 | 1.6 | Moderate confidence |
| 10 | 2.3 | High confidence |
| 50 | 3.9 | Very high confidence |

### Interpretation in Duplex Mode

!!! important
    When `--duplex` is enabled, `ALT_Weighted` and `REF_Weighted` will exceed raw counts.
    A ratio of **~1.6x** indicates typical duplex family sizes of 3-5.

| Column | Without Duplex | With Duplex |
|--------|----------------|-------------|
| `ALT_Count` | Raw fragment count | Raw fragment count |
| `ALT_Weighted` | = ALT_Count | = Σ(weight × fragment) |
| `VAF_GC_Corrected` | Based on raw | Based on weighted counts |

**Example:**
```
Variant at chr1:156845927
  ALT_Count    = 393
  ALT_Weighted = 691  (ratio = 1.76)
  → Indicates high-confidence duplex families
```

---

## Log-Likelihood Ratio (LLR) Scoring

For **low fragment count scenarios** (common in duplex/panel sequencing), traditional KS tests are unreliable. mFSD provides LLR scoring as a probabilistic alternative.

### LLR Formula

$$
\text{LLR} = \sum_{i=1}^{n} \left[ \log P(\text{size}_i | \text{Tumor}) - \log P(\text{size}_i | \text{Healthy}) \right]
$$

Using Gaussian models:
- **Healthy**: μ = 167bp, σ = 30bp (nucleosomal periodicity)
- **Tumor**: μ = 145bp, σ = 35bp (sub-nucleosomal fragments)

> [!NOTE]
> These are the values compiled into `LLRModelParams::human()`
> (`rust/src/mfsd.rs`). Earlier revisions of this page quoted σ = 35 / σ = 25,
> which the code has never used.

### LLR Output Columns

| Column | Range | Interpretation |
|--------|-------|----------------|
| `ALT_LLR` | any | Log-likelihood ratio for ALT fragments |
| `REF_LLR` | any | Log-likelihood ratio for REF fragments |

### LLR Interpretation Guide

| LLR Value | Interpretation | Action |
|-----------|----------------|--------|
| **> 5** | Strong tumor signal | High confidence in tumor-derived fragments |
| **0 to 5** | Weak tumor signal | Possible tumor, verify with other evidence |
| **-5 to 0** | Weak healthy signal | Likely healthy, low tumor content |
| **< -5** | Strong healthy signal | Consistent with healthy cfDNA |

!!! tip
    For low-N variants, prefer `ALT_LLR` over `KS_Pval_ALT_REF`. The LLR is
    robust with even 1-2 fragments. `MIN_FOR_KS` is **2**, so the tool will
    report `KS_Valid = TRUE` from as few as 2 ALT and 2 REF fragments — treat
    p-values computed from single-digit counts with suspicion even though the
    tool marks them valid.

### Clinical Example: MRD Detection

```
Variant at TP53:chr17:7577539
  ALT_Count = 3           # Above MIN_FOR_KS (2), so KS runs
  KS_Valid  = TRUE        # ...but 3 fragments is thin evidence
  ALT_LLR   = 4.2         # Positive = tumor-like fragments
  REF_LLR   = -89.5       # Negative = healthy-like REF population

  → Interpretation: ALT fragments show tumor signature despite low count.
    Lead on ALT_LLR here; KS_Valid = TRUE does not mean the p-value is
    well-powered at n = 3.
```

---

## Cross-Species and Assay Support

The LLR model uses Gaussian distributions for healthy and tumor fragment length peaks. These parameters can be customized for different species or library preparations.

### Built-in Presets

| Preset | Healthy μ | Healthy σ | Tumor μ | Tumor σ | Use Case |
|--------|-----------|-----------|---------|---------|----------|
| **human** (default) | 167bp | 30bp | 145bp | 35bp | Human cfDNA |
| **canine** | 153bp | 25bp | 130bp | 30bp | Canine cfDNA |
| **ssdna** | 157bp | 30bp | 135bp | 35bp | Single-stranded library prep |

> [!WARNING]
> Only `human()` is reachable today. `calc_log_likelihood_ratio()` hardcodes it
> and `calculate_mfsd()` exposes no model parameter, so `canine()`, `ssdna()`
> and `custom()` are currently dead code and the Python snippet below does not
> affect a run.

### Biological Rationale

Fragment length peaks vary across species due to:
- **Nucleosome spacing differences** - Canine nucleosomes are more tightly packed
- **Chromatin structure** - Different histone modifications
- **Library preparation** - ssDNA preps capture shorter fragments

```mermaid
flowchart LR
    subgraph "Human cfDNA"
        H_HEALTHY["Healthy: ~167bp"] 
        H_TUMOR["Tumor: ~145bp"]
    end
    
    subgraph "Canine cfDNA"
        C_HEALTHY["Healthy: ~153bp"]
        C_TUMOR["Tumor: ~135bp"]
    end
    
    H_HEALTHY --> DELTA1["Δ = -22bp"]
    H_TUMOR --> DELTA1
    C_HEALTHY --> DELTA2["Δ = -18bp"]
    C_TUMOR --> DELTA2
```

### Python API Access

```python
from krewlyzer._core import LLRModelParams

# Use built-in presets
human_params = LLRModelParams.human()
canine_params = LLRModelParams.canine()
ssdna_params = LLRModelParams.ssdna()

# Custom parameters
custom = LLRModelParams(
    healthy_mu=160.0,
    healthy_sigma=32.0,
    tumor_mu=140.0,
    tumor_sigma=20.0
)
```

!!! note
    CLI support for preset selection is planned for a future release.
    Currently, the Rust backend defaults to human parameters.

---


## Fragment Classification

Fragments are classified into 4 categories:

```mermaid
flowchart TB
    READ["Fragment at variant site"] --> CHECK{"Base at variant?"}
    CHECK -->|"Matches REF"| REF["REF category"]
    CHECK -->|"Matches ALT"| ALT["ALT category"]
    CHECK -->|"Other base"| NONREF["NonREF category"]
    CHECK -->|"N base"| N["N category"]
```

| Category | Description | Interpretation |
|----------|-------------|----------------|
| **REF** | Supports reference allele | Healthy cfDNA |
| **ALT** | Supports alternate allele | Tumor signal |
| **NonREF** | Other base (not REF/ALT/N) | Sequencing errors |
| **N** | Contains N at variant | Low quality |

---

## Formulas

### KS Test (Kolmogorov-Smirnov)

$$
\text{KS statistic} = \max |F_1(x) - F_2(x)|
$$

Where:
- $F_1(x)$ = CDF of ALT fragment sizes
- $F_2(x)$ = CDF of REF fragment sizes

### Size Delta

$$
\Delta_{\text{ALT-REF}} = \text{ALT_MeanSize} - \text{REF_MeanSize}
$$

**Expected:**
- Healthy: $\approx 0$
- Cancer: $< 0$ (ALT shorter)

### VAF Proxy

$$
\text{VAF_Proxy} = \frac{\text{ALT_Count}}{\text{REF_Count} + \text{ALT_Count}}
$$

---

## Output Format

### Main Output: `{sample}.mFSD.tsv`

| Column Group | Columns | Description |
|--------------|---------|-------------|
| **Variant Info** (5) | `Chrom`, `Pos`, `Ref`, `Alt`, `VarType` | Variant coordinates and type |
| **Raw Counts** (5) | `REF_Count`, `ALT_Count`, `NonREF_Count`, `N_Count`, `Total_Count` | Fragment counts per allele class |
| **GC-Weighted Counts** (5) | `REF_Weighted`, `ALT_Weighted`, `NonREF_Weighted`, `N_Weighted`, `VAF_GC_Corrected` | GC-bias corrected counts and VAF |
| **Log-Likelihood Ratio** (2) | `ALT_LLR`, `REF_LLR` | Log-likelihood ratios (useful for low-N duplex variants where KS unreliable) |
| **Mean Sizes** (4) | `REF_MeanSize`, `ALT_MeanSize`, `NonREF_MeanSize`, `N_MeanSize` | Mean fragment size per allele class |
| **KS Tests** (18) | `Delta_*/KS_*/KS_Pval_*` × 6 allele pairings | Kolmogorov–Smirnov distance + p-value for: ALT-REF, ALT-NonREF, REF-NonREF, ALT-N, REF-N, NonREF-N |
| **Derived** (5) | `VAF_Proxy`, `Error_Rate`, `N_Rate`, `Size_Ratio`, `Quality_Score` | Computed summary biomarkers |
| **Flags** (2) | `ALT_Confidence`, `KS_Valid` | Quality indicators (`HIGH`/`LOW`/`NONE`; TRUE/FALSE) |

### Optional: `{sample}.mFSD.distributions.tsv`

With `--output-distributions`:
```tsv
Chrom  Pos    Ref  Alt  Category  Size  Count
chr1   12345  A    T    REF       145   3
chr1   12345  A    T    REF       166   12
chr1   12345  A    T    ALT       142   2
```

---

## Clinical Interpretation

| Metric | Healthy | Cancer (ctDNA) |
|--------|---------|----------------|
| `Delta_ALT_REF` | ~0 | **Negative** (ALT shorter) |
| `Size_Ratio` | ~1.0 | **< 1.0** |
| `VAF_Proxy` | 0 | > 0 (correlates with TF) |

### MRD Settings
- Low fragment counts (1-2) produce `NA`
- `ALT_Confidence`: HIGH (≥5), LOW (1-4), NONE (0)
- `KS_Valid`: TRUE if REF and ALT ≥2 fragments each

---

## See Also

- [PON Models](../../reference/pon-models.md) – the baselines features are scored against
- [Citation](../../resources/citation.md#mfsd) – Scientific references

---

# FILE: docs/getting-started/concepts.md

# What is Cell-Free DNA?

> **New to liquid biopsy?** This page explains the biological foundation of cfDNA analysis.
> Already familiar? Skip to [Getting Started](quickstart.md).

---

## The Liquid Biopsy Revolution

When cells in your body die—whether from normal turnover, injury, or disease—they release tiny pieces of their DNA into the bloodstream. These fragments, called **cell-free DNA (cfDNA)**, circulate briefly before being cleared by the liver and kidneys.

Here's the breakthrough: **cfDNA carries information about its source tissue**.

For cancer patients, this means tumor DNA fragments (called **ctDNA** - circulating tumor DNA) mix with healthy cfDNA in the blood. By analyzing a simple blood draw, we can:

- Detect cancer without a tissue biopsy
- Monitor treatment response in real-time
- Catch cancer recurrence earlier than imaging
- Identify the tissue of origin for cancers of unknown primary

```
     ┌─────────────────────────────────────────────────────┐
     │                    Blood Sample                     │
     │  ┌───────────────────────────────────────────────┐  │
     │  │  cfDNA Pool                                   │  │
     │  │                                               │  │
     │  │  ~~~~  Normal cell DNA (~95-99%)             │  │
     │  │  ▓▓▓▓  Tumor DNA (ctDNA, ~1-5%)              │  │
     │  │                                               │  │
     │  └───────────────────────────────────────────────┘  │
     └─────────────────────────────────────────────────────┘
```

---

## Why Fragment Sizes Matter

This is where it gets interesting. Cancer cells don't just release different DNA sequences—they release **differently-sized fragments**.

### The Nucleosome Connection

DNA in your cells isn't floating freely—it's wrapped around protein spools called **nucleosomes**. Each nucleosome protects about 147 base pairs (bp) of DNA. When cells die, enzymes cut the DNA between nucleosomes, creating fragments.

```
                          Nucleosome (~147bp protected)
                          ┌──────────────────────┐
     ═══════════════════════════════════════════════════════
                 ▲                            ▲
                 │                            │
              Cut here                     Cut here
              (linker DNA)                (linker DNA)
```

**The result**: Most cfDNA fragments are ~166bp long (147bp nucleosome + ~20bp linker DNA).

### Cancer Changes the Pattern

Tumor cells have abnormal chromatin (DNA packaging). This leads to:

| Characteristic | Healthy cfDNA | Tumor cfDNA (ctDNA) |
|---------------|---------------|---------------------|
| **Dominant size** | ~166bp | ~145bp (shorter!) |
| **Size distribution** | Sharp peak | Broader, left-shifted |
| **10bp periodicity** | Strong (DNA helix twist) | Often disrupted |
| **Nucleosome pattern** | Regular spacing | Irregular |

**Key insight**: By measuring the ratio of short fragments (tumor-enriched) to long fragments (healthy-enriched), we can estimate tumor burden.

---

## What Krewlyzer Extracts

Krewlyzer analyzes cfDNA sequencing data to extract **fragmentomics features**—numerical signatures that capture these biological patterns.

### The Feature Categories

```mermaid
flowchart TB
    BAM[Blood Sample BAM] --> KREW[Krewlyzer]
    
    KREW --> SIZE[Fragment Size Features]
    KREW --> MOTIF[Cutting Pattern Features]
    KREW --> NUC[Nucleosome Features]
    KREW --> MUT[Mutation Features]
    
    SIZE --> FSC[FSC: Coverage by size]
    SIZE --> FSR[FSR: Short/Long ratio]
    SIZE --> FSD[FSD: Distribution per arm]
    
    MOTIF --> EDM[End Motifs: 4-mer frequencies]
    MOTIF --> MDS[MDS: Diversity score]
    
    NUC --> WPS[WPS: Protection scores]
    NUC --> OCF[OCF: Orientation patterns]
    
    MUT --> MFSD[mFSD: Mutant vs wild-type]
```

### What Each Feature Tells You

| Feature | What It Measures | Clinical Application |
|---------|------------------|---------------------|
| **FSR** | Short vs long fragment ratio | **Tumor burden estimation** |
| **FSD** | Size distribution per chromosome arm | Copy number changes, aneuploidy |
| **WPS** | Nucleosome protection patterns | Tissue of origin, gene regulation |
| **OCF** | Fragment orientation at open chromatin | Tissue-specific cfDNA detection |
| **MDS** | Diversity of fragment end sequences | Chromatin accessibility changes |
| **mFSD** | Fragment sizes at known mutations | MRD monitoring, variant tracking |

---

## A Real-World Example

Let's walk through what happens when you analyze a cancer patient's blood:

### 1. Input: Sequenced Blood Sample
You have a BAM file from sequencing cfDNA extracted from a blood draw.

### 2. Run Krewlyzer
```bash
krewlyzer run-all -i patient_blood.bam -r hg19.fa -o results/
```

### 3. Examine Key Outputs

**FSR (Fragment Size Ratio):**
```
region              short_count  long_count  short_long_ratio
chr1:0-5000000      12,450       8,200       1.52
chr1:5000000-10M    11,890       7,950       1.50
...
```

A `short_long_ratio` of **1.5** (vs. ~0.9 in healthy samples) suggests elevated tumor burden.

**FSD (Fragment Size Distribution):**
The size histogram shows a left-shifted peak at ~148bp instead of the healthy ~166bp.

**WPS (Windowed Protection Score):**
Disrupted periodicity at ~190bp suggests abnormal nucleosome spacing—a hallmark of cancer.

---

## Who Uses Krewlyzer?

| User Type | Use Case |
|-----------|----------|
| **Cancer researchers** | Studying tumor evolution, treatment resistance |
| **Clinical lab developers** | Building liquid biopsy diagnostic assays |
| **Bioinformaticians** | Creating ML models for early cancer detection |
| **Pharmaceutical teams** | Monitoring drug response in clinical trials |
| **Translational scientists** | Connecting fragmentomics to biology |

---

## Next Steps

Ready to start analyzing your data?

1. **[Installation](installation.md)** - Get Krewlyzer running
2. **[Getting Started](quickstart.md)** - Your first analysis in 5 minutes
3. **[Glossary](../reference/glossary.md)** - Terminology reference
4. **[Features Overview](../features/index.md)** - Detailed feature documentation

---

## Further Reading

### Key Papers

- **DELFI (2019)**: [Cristiano et al., Nature](https://doi.org/10.1038/s41586-019-1272-6) - Genome-wide fragment analysis for cancer detection
- **Nucleosome Footprinting (2016)**: [Snyder et al., Cell](https://doi.org/10.1016/j.cell.2015.11.050) - WPS and tissue-of-origin
- **OCF (2019)**: [Sun et al., Genome Research](https://doi.org/10.1101/gr.239616.118) - Orientation-aware fragmentation

See [Citation & Scientific Background](../resources/citation.md) for complete references.

---

# FILE: docs/getting-started/index.md

# Getting Started

Welcome to Krewlyzer! This section will help you get up and running quickly.

## Quick Links

| Page | Description |
|------|-------------|
| [Installation](installation.md) | Install via pip, Docker, or from source |
| [Quickstart](quickstart.md) | 5-minute tutorial |
| [Concepts](concepts.md) | Fragmentomics background and key concepts |

## Recommended Path

1. **Install** Krewlyzer via your preferred method
2. **Run the quickstart** to process your first sample
3. **Learn the concepts** to understand what the outputs mean
4. **Explore features** to customize your analysis

---

# FILE: docs/getting-started/installation.md

# Installation

## Quick Reference

| Method | Best For | Includes Data |
|--------|----------|---------------|
| **Docker/Singularity** | Production & HPC | ✅ All bundled |
| **Clone + Install** | Development | ✅ Via Git LFS |
| **pip + Data Clone** | Custom environments | ⚠️ Requires env var |

---

## Option 1: Docker (Recommended)

The easiest way to run Krewlyzer with all dependencies and data:

```bash
# Use a specific release tag (no :latest tag is published)
docker pull ghcr.io/msk-access/krewlyzer:X.Y.Z
```

!!! important "Versioned Tags Only"
    We publish versioned tags only (e.g., `:0.5.3`). There is no `:latest` tag.
    Replace `X.Y.Z` with the version from [releases](https://github.com/msk-access/krewlyzer/releases).

### Running with Docker

```bash
docker run --rm -v $PWD:/data ghcr.io/msk-access/krewlyzer:X.Y.Z \
    run-all -i /data/sample.bam \
    --reference /data/hg19.fa \
    --output /data/results/ \
    --assay xs2
```

!!! tip "Volume Mounting"
    Use `-v $PWD:/data` to mount your current directory. All paths use the `/data/` prefix. For Nextflow pipelines, volume mounting is automatic.

---

## Option 2: Singularity/Apptainer (HPC)

For HPC clusters where Docker isn't available:

```bash
# Pull and convert to Singularity Image Format (SIF)
singularity pull krewlyzer.sif docker://ghcr.io/msk-access/krewlyzer:X.Y.Z

# Or using Apptainer (newer name for Singularity)
apptainer pull krewlyzer.sif docker://ghcr.io/msk-access/krewlyzer:X.Y.Z
```

### Running with Singularity

```bash
singularity exec krewlyzer.sif krewlyzer run-all \
    -i /path/to/sample.bam \
    --reference /path/to/hg19.fa \
    --output /path/to/results/ \
    --assay xs2
```

!!! tip "HPC Bind Paths"
    Singularity auto-binds `$HOME`, `/tmp`, and `$PWD`. For other paths, use `-B /scratch:/scratch`.

---

## Option 3: Clone Repository

Full installation with bundled data (for development or when Docker isn't available):

```bash
# Clone repository with LFS data
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer
git lfs pull

# Install in development mode
pip install -e .

# Verify
krewlyzer --version
```

!!! info "Why This Works Without Configuration"
    With `pip install -e .` (editable mode), Python runs code directly from the source directory.
    Asset paths resolve to `src/krewlyzer/data/` where all LFS files exist.

!!! note "Which commit an install names"
    Every sample's record names the commit of the code that made it (`krewlyzer_commit`), and
    `build-pon` runs only from code that names one, with no uncommitted changes. An editable
    install reads the checkout's commit, and whether it has uncommitted changes, from git each
    time it runs. A plain `pip install .` names none, and run-all then extracts every sample again
    rather than reuse a BED no commit vouches for. The release wheels and the Docker image name
    theirs. A build of your own names one only when given both `KREWLYZER_BUILD_COMMIT` (the full
    SHA) and `KREWLYZER_BUILD_DIRTY` (`true` or `false`), and stops on the first without the
    second.

---

## Option 4: pip Install + Data Clone

For environments where you want PyPI code with external data:

### Step 1: Install Package

```bash
pip install krewlyzer
```

### Step 2: Clone Data Repository

```bash
# Shallow clone (faster, code not needed)
VERSION="$(krewlyzer --version | cut -d' ' -f2)"
git clone --depth 1 --branch "$VERSION" \
    https://github.com/msk-access/krewlyzer.git ~/.krewlyzer-data-"$VERSION" \
    && cd ~/.krewlyzer-data-"$VERSION" && git lfs pull
```

If git says the folder already exists, that release was cloned before: go to the folder and take
Step 3. After any other error, delete the folder, which is not complete, and run the commands again.

The clone takes the data of the release you installed. krewlyzer refuses the data of another
version, so after each upgrade take Steps 2 and 3 again. The earlier clone stays as it was, for the
runs still using it and for going back to that release: delete it once neither needs it.

Do not update a clone in place. `git checkout` reports success even when it could not replace a
file, which leaves the new version's `DIGEST` beside the earlier data, and krewlyzer cannot tell.
A run still going when the files change can also use some of each version, and its record can name
the new targets for work done with the earlier ones.

If you installed from a commit and not a release, take the data of that commit, as the data of the
release whose number it reports may differ:

```bash
git clone --no-checkout https://github.com/msk-access/krewlyzer.git ~/.krewlyzer-data-COMMIT \
    && cd ~/.krewlyzer-data-COMMIT && git checkout COMMIT && git lfs pull
```

### Step 3: Configure Environment Variable

```bash
# From the clone's folder: set it for this session, and in the shell profile for later ones
cd src/krewlyzer/data && export KREWLYZER_DATA_DIR="$PWD" \
    && printf 'export KREWLYZER_DATA_DIR=%q\n' "$KREWLYZER_DATA_DIR" >> ~/.bashrc
```

!!! warning "Required for pip Install"
    The `KREWLYZER_DATA_DIR` environment variable is **required** when installing via pip.
    The wheel carries no `data/` folder. Without the variable, an assay's bundled targets
    and the genome's default blacklist cannot be found, and a run that needs either stops
    with an error naming the missing folder. Passing them explicitly (`-T`, `-x`) clears
    those two errors only: the PON, GC reference, gene BED and WPS anchors are bundled too,
    and a run without them records each stage it could not do.

---

## Requirements

- **OS**: Linux or macOS (tested on Ubuntu 20.04+, macOS 12+)
- **Python**: 3.10+
- **RAM**: ≥16GB recommended for large BAM files
- **Reference**: Indexed FASTA file (hg19 or hg38)

---

## Reference Genome Setup

Download and index the reference genome:

=== "hg19 (GRCh37)"
    ```bash
    wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz
    gunzip hg19.fa.gz
    samtools faidx hg19.fa
    ```

=== "hg38 (GRCh38)"
    ```bash
    wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
    gunzip hg38.fa.gz
    samtools faidx hg38.fa
    ```

---

## Bundled Data Files

Krewlyzer includes annotation files in `src/krewlyzer/data/`:

| Directory | Contents |
|-----------|----------|
| `ChromosomeBins/` | 100kb genome bins (hg19, hg38) |
| `ChromosomeArms/` | Chromosome arm definitions |
| `WpsAnchors/` | WPS anchor regions (TSS + CTCF) |
| `OpenChromatinRegion/` | Tissue-specific OCR for OCF |
| `MethMark/` | Methylation markers for UXM |
| `pon/` | Panel of Normals models |
| `TFBS/` | GTRD meta-clusters for region entropy |
| `ATAC/` | TCGA ATAC peaks for region entropy |

---

## Troubleshooting

### "Asset not found" or "PON not found"

If you installed via `pip install krewlyzer`, you need to set up the data directory, as in
[Step 2](#step-2-clone-data-repository) and [Step 3](#step-3-configure-environment-variable).

### "KREWLYZER_DATA_DIR holds the data of another krewlyzer version"

`KREWLYZER_DATA_DIR` still names the clone of the version you upgraded from. Clone this version's
data and point the variable at it, as in [Step 2](#step-2-clone-data-repository) and
[Step 3](#step-3-configure-environment-variable). A data folder of your own making is refused as well,
unless it holds the `DIGEST` file of this version's `src/krewlyzer/data/`: copy that file only
if the folder's files are this version's.

### "ModuleNotFoundError: krewlyzer._core"

The Rust extension failed to build. Ensure you have:

- Python 3.10+
- C compiler (`gcc` or `clang`)
- Rust toolchain (install via [rustup](https://rustup.rs/))

Reinstall with verbose output:

```bash
pip install krewlyzer -v
```

### "htslib not found"

Install htslib development files:

=== "Ubuntu/Debian"
    ```bash
    sudo apt-get install libhts-dev
    ```

=== "macOS"
    ```bash
    brew install htslib
    ```

### Memory Errors

For large BAM files, increase available memory or reduce the thread count:

```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --threads 4
```

---

# FILE: docs/getting-started/quickstart.md

# Getting Started

Get running with Krewlyzer in 5 minutes.

## Quick Install

=== "Docker (Recommended)"
    ```bash
    docker pull ghcr.io/msk-access/krewlyzer:X.Y.Z  # Replace X.Y.Z with latest release version
    ```

=== "Clone + Install"
    ```bash
    git clone https://github.com/msk-access/krewlyzer.git && cd krewlyzer
    git lfs pull && pip install -e .
    ```

=== "pip + Data Clone"
    ```bash
    pip install krewlyzer
    VERSION="$(krewlyzer --version | cut -d' ' -f2)"
    git clone --depth 1 --branch "$VERSION" \
        https://github.com/msk-access/krewlyzer.git ~/.krewlyzer-data-"$VERSION" \
        && cd ~/.krewlyzer-data-"$VERSION" && git lfs pull \
        && export KREWLYZER_DATA_DIR="$PWD/src/krewlyzer/data"
    ```

!!! note "pip Users"
    See [Installation Guide](installation.md) for `KREWLYZER_DATA_DIR` setup.

## Your First Analysis

Run all fragmentomics features on a BAM file:

```bash
krewlyzer run-all sample.bam \
    --reference hg19.fa \
    --output results/
```

## Check Results

```bash
ls results/
# sample.bed.gz                    # Extracted fragments
# sample.metadata.tsv              # Run metadata and QC metrics (tabular)
# sample.correction_factors.tsv    # GC correction factors
# sample.EndMotif.tsv              # End motif frequencies
# sample.EndMotif1mer.tsv          # 1-mer motifs + Jagged Index
# sample.BreakPointMotif.tsv       # Breakpoint motif frequencies
# sample.MDS.tsv                   # Motif Diversity Score
# sample.FSC.tsv                   # Fragment size coverage
# sample.FSR.tsv                   # Fragment size ratios
# sample.FSD.tsv                   # Size distribution by arm
# sample.WPS.parquet               # Windowed protection scores
# sample.WPS_background.parquet    # WPS background (Alu)
# sample.OCF.tsv                   # Orientation-aware fragmentation
# sample.TFBS.tsv                  # TFBS entropy (808 TFs)
# sample.ATAC.tsv                  # ATAC entropy (23 cancer types)
# sample.features.json             # Unified JSON for ML
```

## Common Workflows

### Targeted Panel (MSK-ACCESS)

For MSK-ACCESS v1 or v2 panels, use the `--assay` flag for panel-optimized analysis:

```bash
krewlyzer run-all sample.bam \
    --reference hg19.fa \
    --output results/ \
    --assay xs2 \
    --target-regions MSK-ACCESS-v2_targets.bed
```

This enables:
- **Gene-level FSC** aggregation (146 genes)
- **Dual WPS output** (genome-wide + panel-specific)
- **On/off-target splitting** for all features

For PON normalization:
```bash
krewlyzer run-all sample.bam \
    --reference hg19.fa \
    --output results/ \
    --assay xs2 \
    --target-regions targets.bed \
    --pon-model xs2.pon.parquet \
    --generate-json
```

**→ [Full MSK-ACCESS Quickstart](../guides/msk-access-quickstart.md)** for detailed workflows.

### With Variant Analysis

Add mutant fragment size analysis using a VCF/MAF:

```bash
krewlyzer run-all sample.bam \
    --reference hg19.fa \
    --output results/ \
    --variants variants.maf
```

### Individual Tools

Run specific features separately:

```bash
# Extract fragments first
krewlyzer extract -i sample.bam -r hg19.fa -o output/

# Then run feature tools on the BED
krewlyzer fsc -i output/sample.bed.gz -o output/
krewlyzer wps -i output/sample.bed.gz -o output/
```

## Next Steps

- [Installation Guide](installation.md) - Detailed setup instructions
- [Usage Guide](../cli/run-all.md) - Full CLI reference
- [Feature Documentation](../features/core/extract.md) - Per-feature details
- [Nextflow Pipeline](../nextflow/index.md) - Batch processing

---

# FILE: docs/guides/building-pon.md

# build-pon

Build a unified Panel of Normals (PON) model from healthy plasma samples.

## Synopsis

```bash
krewlyzer build-pon SAMPLE_LIST --assay NAME -r REFERENCE -o OUTPUT [OPTIONS]
```

## Description

Creates a PON model containing all baselines needed for cfDNA analysis from a cohort of healthy samples:

- **GC Bias Model** - For coverage correction
- **FSD Baseline** - Fragment size distributions per arm
- **WPS Baseline** - Nucleosome protection per region
- **OCF Baseline** - Open chromatin footprinting per region
- **MDS Baseline** - Motif diversity and k-mer frequencies
- **TFBS Baseline** - Transcription factor binding site entropy (808 TFs)
- **ATAC Baseline** - ATAC-seq peak entropy (23 cancer types)

This model is used for bias correction and z-score normalization during sample processing.

!!! warning "Build from a commit"
    build-pon stops before any work unless the code running it names a commit and has no
    uncommitted changes: every donor must have been made by that code, and the PON records the
    commit (`krewlyzer_commit`). In a checkout, commit your changes first. From a source checkout,
    install with `pip install -e .`, which reads the commit from git each time it runs; the
    release wheels and the Docker image name theirs. Its donors must be made by the same commit:
    run-all records it in each one's `{sample}.metadata`.

## Arguments

| Argument | Description |
|----------|-------------|
| `SAMPLE_LIST` | Text file with paths to BAM or BED.gz files (one per line) |

## Required Options

| Option | Description |
|--------|-------------|
| `-a, --assay` | Assay name (e.g., `msk-access-v2`). `xs1` and `xs2` load their bundled targets; any other name except `wgs` needs `--target-regions`, or `--skip-target-regions` for a WGS PON, and is an error without one |
| `-r, --reference` | Reference FASTA file (indexed) |
| `-o, --output` | Output PON model file (`.pon.parquet`) |

## Optional Parameters

| Option | Default | Description |
|--------|---------|-------------|
| `-G, --genome` | hg19 | Genome build (hg19/GRCh37/hg38/GRCh38) |
| `-T, --target-regions` | None | BED file with target regions (panel mode) |
| `--skip-target-regions` | False | Force WGS mode (ignore bundled targets from --assay) |
| `-x, --exclude-regions` | Bundled blacklist | Blacklist BED applied when extracting BAM donors: the genome's bundled one by default, as `run-all` applies to every sample scored against the PON, and an error if it is missing. A BED.gz donor is not extracted: the record beside it must name this blacklist. To exclude nothing, pass an empty file. A line that cannot be read is an error, as for [`extract`](../features/core/extract.md). With `--from-outputs`, nothing is extracted: `-x` names the blacklist every donor's record must carry, and without it the donors' records must agree |
| `-W, --wps-anchors` | Built-in | WPS anchors BED.gz (merged TSS+CTCF) |
| `-b, --bin-file` | Built-in | Bin file for FSC/FSR |
| `--temp-dir` | System temp | Directory for temporary files |
| `-p, --threads` | 4 | Total threads (divided among parallel samples) |
| `-P, --parallel-samples` | 1 | Number of samples to process in parallel |
| `--memory-per-sample` | 12 | Expected memory per sample in GB (panel: 12-20, WGS: 4-8) |
| `--sample-timeout` | 3600 | Max seconds per sample (0=no timeout) |
| `--allow-failures` | False | Continue if a sample fails |
| `--require-proper-pair` | False | Only properly paired reads. Off by default; `run-all` and `extract` default to on. A BED.gz or `--from-outputs` donor must have been extracted with the same setting, and one that differs in nothing else is told this setting takes it |
| `-v, --verbose` | False | Verbose output |

## Pipeline Flow

```mermaid
flowchart TB
    subgraph Input
        SL["sample_list.txt"]
        BAM["BAM/CRAM files"]
        BED["BED.gz files"]
    end
    
    subgraph "Per-Sample Processing (Parallel with -P)"
        EXT["Extract fragments"]
        GC["GC observations"]
        FSD["FSD per arm"]
        WPS["WPS per anchor"]
        OCF["OCF per region"]
        MDS["MDS k-mers"]
        FSC_G["FSC gene/region"]
        TFBS["TFBS entropy"]
        ATAC["ATAC entropy"]
        RMDS["Region MDS"]
    end
    
    subgraph "Baseline Aggregation"
        AGG_GC["GC bias curves\nmean/std per bin"]
        AGG_FSD["FSD baseline\nmean/std per arm"]
        AGG_WPS["WPS baseline\nmean/std per region"]
        AGG_OCF["OCF baseline\nmean/std per region"]
        AGG_MDS["MDS baseline\nk-mer mean/std"]
        AGG_FSC["FSC gene/region\nmean/std per gene"]
        AGG_TFBS["TFBS baseline\nmean/std per TF"]
        AGG_ATAC["ATAC baseline\nmean/std per type"]
        AGG_RMDS["Region MDS\nmean/std per gene"]
    end
    
    subgraph Output
        PON["PON.parquet"]
    end
    
    SL --> BAM & BED
    BAM --> EXT --> GC & FSD & WPS & OCF & MDS & FSC_G & TFBS & ATAC & RMDS
    BED --> GC & FSD & WPS & OCF
    
    GC --> AGG_GC --> PON
    FSD --> AGG_FSD --> PON
    WPS --> AGG_WPS --> PON
    OCF --> AGG_OCF --> PON
    MDS --> AGG_MDS --> PON
    FSC_G --> AGG_FSC --> PON
    TFBS --> AGG_TFBS --> PON
    ATAC --> AGG_ATAC --> PON
    RMDS --> AGG_RMDS --> PON
```

## Examples

**WGS Mode:**
```bash
krewlyzer build-pon healthy_samples.txt \
    --assay wgs-hg19 \
    --skip-target-regions \
    --reference hg19.fa \
    --output wgs.pon.parquet
```

**Panel Mode (MSK-ACCESS):**
```bash
krewlyzer build-pon healthy_samples.txt \
    --assay msk-access-v2 \
    --reference hg19.fa \
    --target-regions msk_access_targets.bed \
    --output msk-access.pon.parquet \
    --threads 16
```

**HPC with custom temp directory:**
```bash
krewlyzer build-pon healthy_samples.txt \
    --assay xs1 \
    --reference hg19.fa \
    --target-regions msk_access_v1_targets.bed \
    --temp-dir /scratch/$USER/pon_tmp \
    --output xs1.pon.parquet \
    --threads 16 \
    --verbose
```


## Input Formats

**Sample list file (`samples.txt`):**
```
/path/to/sample1.bam
/path/to/sample2.bam
/path/to/sample3.bed.gz
```

Each input is one donor, named by its file name without its folder and one input extension
(`.bam`, `.cram`, `.bed.gz` or `.bed`), from the end only: `sample1.sorted.bam` is the donor
`sample1.sorted`. Its folder of tables, its record and the cohort digest all use that name.

The list is checked before any donor is extracted:

- **A donor given twice** stops the build, naming the donor and how often it is given: the same
  file twice, two files of one name in two folders, or a BAM and a BED.gz of one donor.
  `--allow-failures` does not choose one. `--from-outputs` stops the same way on two folders
  whose records hold one donor's name.
- **An input that does not exist** is named by its donor's name. The build stops, or with
  `--allow-failures` builds without it and counts it as failed.

Both BAM/CRAM and BED.gz inputs are supported:

| Input Type | Extraction | MDS Baseline | Speed |
|------------|------------|--------------|-------|
| **BAM/CRAM** | Full | ✓ Included | Slower |
| **BED.gz** | Skip | ✗ Not available | Faster |

!!! note
    **MDS baseline requires BAM/CRAM input** because it needs fragment end sequences for k-mer extraction. BED.gz files only contain coordinates.

!!! warning "A BED.gz donor needs its GC factor tables"
    Give each BED.gz beside the GC factor table `krewlyzer extract` wrote with it
    (`{sample}.correction_factors.*`, and `.ontarget.*` too for a panel). No step but extraction
    fits one, and a donor without them is refused: the build stops, or with `--allow-failures`
    leaves that donor out. Its record (`{sample}.metadata.*`) must say so too, as a
    `--from-outputs` donor folder's must: a BED whose record says no table was fitted, names one
    extraction did not write (a feature step's refit, `recomputed`), or was written before the
    record named them, is refused before any donor is read.

!!! warning "A BED.gz donor needs its record, naming the PON's blacklist, read filters, genome and target BED"
    The build does not extract a BED, so neither its blacklist (`-x`, or the genome's bundled
    one), its read filters (the mapq, length range and duplicate filter it extracts BAM donors
    with, and `--require-proper-pair`), its genome (`--genome`) nor its target BED ever reach one.
    Each BED.gz is held instead to the record its extraction wrote beside it
    (`{sample}.metadata.*`). A donor is refused, by name and before any donor is read, if its
    record is missing or cannot be read, says no blacklist was applied, names another blacklist
    than the build's, does not name one of these settings (a record written before it was
    recorded), or names another value of one than the build's. The target BED is compared by
    its intervals (`target_regions_sha256`), not by path or name: the same intervals gzipped,
    reordered, or with or without `chr` are the same targets. The build stops, or with
    `--allow-failures` builds without it. This is the rule `--from-outputs` holds a donor folder
    to. A BED.gz given as a link is judged by the record beside the BED it reaches, where its GC
    factor tables are found too. Extract BED donors with the blacklist, read filters, genome and
    target BED the PON is built with: `krewlyzer extract` requires proper pairs by default and
    `build-pon` does not, so give one of them the other's setting.

## Output

!!! note "Intermediate file format"
    `build-pon` always uses **TSV format** for per-sample intermediate scratch files written
    to `--temp-dir`, regardless of any global `--output-format` setting. This is by design:
    the aggregation loop reads these files with `pd.read_csv(sep="\t")` and they are deleted
    when the build ends, whether it succeeds or stops with an error, unless
    `--keep-sample-outputs` names a folder to keep them in. The final output (`*.pon.parquet`)
    is always Parquet.

The output is a Parquet file containing:

| Component | Description | Used By |
|-----------|-------------|---------|
| **Metadata** | assay, build_date, n_samples, reference, panel_mode | All |
| **GC Bias** | Expected coverage by GC bin for short/intermediate/long fragments | FSC, FSR |
| **FSD Baseline** | Mean/std size proportions per chromosome arm | FSD |
| **WPS Baseline** | Mean/std WPS per transcript region | WPS |
| **OCF Baseline** | Mean/std OCF per open chromatin region | OCF |
| **MDS Baseline** | K-mer frequencies and MDS mean/std | Motif |
| **TFBS Baseline** | Mean/std entropy per TF (808 factors) | Region Entropy |
| **ATAC Baseline** | Mean/std entropy per cancer type (23 types) | Region Entropy |
| **Region MDS Baseline** | Per-gene MDS mean/std for E1 | Region MDS |
| **FSC Gene Baseline** | Per-gene normalized depth mean/std | FSC Gene |
| **FSC Region Baseline** | Per-exon normalized depth mean/std | FSC Region |

In **panel mode**, additional on-target baselines are included:

| Component | Description |
|-----------|-------------|
| **GC Bias (ontarget)** | On-target GC correction model |
| **FSD Baseline (ontarget)** | On-target FSD stats |
| **TFBS Baseline (ontarget)** | Panel-specific TF entropy |
| **ATAC Baseline (ontarget)** | Panel-specific ATAC entropy |

## Panel Mode

When `--target-regions` is provided:

1. GC model trained on **off-target fragments only** (unbiased by capture)
2. FSD/WPS include separate on-target statistics
3. Output model includes `panel_mode=true` in metadata

## Recommendations

- **Minimum samples**: 10+ for stable baselines
- **FSC gene/region**: Requires minimum **3 samples** per gene for statistics
- **Same assay**: All samples must be from the same assay
- **Same reference**: Must match reference used for processing
- **Healthy samples**: Use confirmed non-cancer samples only

## MDS Baseline

The **MDS (Motif Diversity Score)** baseline is computed from k-mer frequencies at fragment ends:

| Metric | Description |
|--------|-------------|
| `kmer_expected` | Mean frequency per 4-mer across samples |
| `kmer_std` | Standard deviation per 4-mer |
| `mds_mean` | Mean MDS (Shannon entropy) |
| `mds_std` | MDS standard deviation |

!!! important
    MDS baseline **requires BAM/CRAM input** because it needs fragment end sequences. BED.gz files cannot provide this data.

Z-score interpretation:

| mds_z | Interpretation |
|-------|----------------|
| -2 to +2 | Normal range |
| < -2 | Abnormally low diversity |
| > +2 | Rare, check data quality |

## HPC Usage (SLURM)

For running `build-pon` on HPC clusters with SLURM, use one of these approaches:

### Resource Planning

| Parallel Samples | Memory | CPUs | Est. Time (50 samples) |
|-----------------|--------|------|------------------------|
| 2 | 50 GB | 16 | ~48 hours |
| 4 | 100 GB | 32 | ~24 hours |
| 6 | 150 GB | 48 | ~12 hours |

!!! tip
    High-coverage panel data (e.g., MSK-ACCESS) typically uses **15-20 GB per sample** during peak extraction. WGS data may use less. Start conservative and adjust based on memory logs.

### sbatch Script (Recommended)

Create `run_pon.sh`:

```bash
#!/bin/bash
#SBATCH --partition=your_partition
#SBATCH --job-name=build_pon
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=150G
#SBATCH --time=12:00:00
#SBATCH --output=pon_build_%j.out
#SBATCH --error=pon_build_%j.err

# Create temp directory
mkdir -p ./pon_temp

krewlyzer build-pon samples.txt \
  --assay your-assay \
  -r /path/to/reference.fasta \
  -o output.pon.parquet \
  --temp-dir ./pon_temp \
  --threads 48 \
  -P 6 \
  --memory-per-sample 20 \
  --sample-timeout 7200 \
  --allow-failures \
  -v
```

Submit with:
```bash
sbatch run_pon.sh
```

### srun One-liner

```bash
mkdir -p ./pon_temp && srun \
  --partition=your_partition \
  --job-name=build_pon \
  --nodes=1 \
  --ntasks=1 \
  --cpus-per-task=48 \
  --mem=150G \
  --time=12:00:00 \
  krewlyzer build-pon samples.txt \
    --assay your-assay \
    -r /path/to/reference.fasta \
    -o output.pon.parquet \
    --temp-dir ./pon_temp \
    --threads 48 -P 6 --memory-per-sample 20 \
    --sample-timeout 7200 --allow-failures -v \
  2>&1 | tee pon_build.log
```

### Key SLURM Parameters

| Parameter | Value | Explanation |
|-----------|-------|-------------|
| `--nodes=1` | 1 | Single node (Python multiprocessing doesn't span nodes) |
| `--ntasks=1` | 1 | One main process (parallelism handled internally) |
| `--cpus-per-task` | 48 | All CPUs available to the process |
| `--mem` | 150G | 6 samples × 20 GB + buffer |

### Key krewlyzer Parameters

| Parameter | Example | Description |
|-----------|---------|-------------|
| `-P` / `--parallel-samples` | 6 | Concurrent samples (internal workers) |
| `--threads` | 48 | Total threads (divided among workers) |
| `--memory-per-sample` | 20 | Memory hint for auto-mode (panel: 15-20 GB) |
| `--sample-timeout` | 7200 | Per-sample timeout in seconds (2 hours) |
| `--temp-dir` | ./pon_temp | Local scratch directory |
| `--allow-failures` | - | Continue if a sample fails |

!!! warning
    If jobs are OOM-killed, reduce `-P` or increase `--mem`. The new memory monitoring will log usage at each processing stage.

---

## Rebuilding the bundled PONs

`scripts/build_pon.sh` takes the two things that differ between the four
models as arguments:

!!! danger "Check the environment first — and don't use the version string"
    ```bash
    micromamba activate krewlyzer
    krewlyzer validate-pon --help >/dev/null && echo "has the PON work"
    python scripts/check_pon_env.py
    ```

    **`krewlyzer --version` will not tell you.** It reports `0.8.3` on current
    `develop` and will keep doing so until the release bump, so a version
    comparison rejects exactly the build you want. The presence of
    `validate-pon` is the honest test: it answers "does this code have the PON
    fixes", which is the actual question.

    It matters because the failure is silent. A `build-pon` without these fixes
    exits 0 on a model whose `wps_background` is a hardcoded `167.0/5.0` —
    which is how four of them shipped. The first attempt at this rebuild ran 18
    minutes on such a build before the banner was noticed.

    `validate-pon` only says the install has the PON rebuild work, not the
    fixes since. `scripts/check_pon_env.py` asks the code itself, running each
    fix on input whose answer is known, and exits 1 naming the one missing:
    among them, that a blacklist line it cannot read is refused and that
    `build-pon` applies a blacklist to its donors. An install without those
    extracts donors with none of it, or only part, and still exits 0.

    The script runs both checks and refuses in either case, but check anyway.
    It finds `check_pon_env.py` in the checkout it was submitted from
    (`$SLURM_SUBMIT_DIR`), or in `KREWLYZER_REPO`.

```bash
SAMPLE_LIST=<list> REFERENCE=<fasta> OUTPUT_DIR=<dir> sbatch scripts/build_pon.sh <assay> <variant>
```

`SAMPLE_LIST` and `REFERENCE` (the genome FASTA) are required, and neither is derived or
defaulted: a missing one stops the script before `krewlyzer` runs. **The variant comes from the
sample list, not a flag** — `build-pon` has none, and `all_unique` and `duplex`
differ only in which BAMs the list points at. So each variant needs its own
list, and only you know which is which; a script that guessed the filename
would build the wrong variant under the right name.

Overridable by environment variable: `OUTPUT_DIR`, `KEEP_DIR`, `COHORT_LABEL`,
`KREWLYZER_ENV`, `KREWLYZER_REPO`.

Each run ends by calling `krewlyzer validate-pon` on what it produced. **A
build that produces a model the gate rejects has not succeeded**, whatever
`build-pon`'s exit code said — that check is why four models carrying a
fabricated baseline shipped for months.

### What to watch in the log

| Line | What it means if it looks wrong |
|------|--------------------------------|
| `WPS background baseline: N/28 group_ids with a measured spread` | Anything below 28/28 on a real cohort means the source columns are not what the builder expects |
| `WPS baseline skipped N of M anchors` | Expected to be large for **duplex** (~36–38%), small for all_unique (~4.5%). Large for all_unique is worth stopping for |
| `Region MDS exon baseline: N/M exons` | Should be all of them; exon coverage is dense, not sparse |
| `... every {key} has the identical std` | The fabricated-baseline signature. Stop |

### Why `--keep-sample-outputs`

Per-sample features used to be extracted to a temp directory and deleted on
success, so every rebuild re-ran extraction over every BAM — hours — and
leave-one-out calibration would have cost *n* of those. The script keeps them,
and they survive a failed build. A rerun re-extracts every donor; the build
prints instead the `--from-outputs` command that rebuilds from the kept folders,
with how many of the donors the sample list gave that rebuild takes. In a log
file the command is one line, to paste as it is. The rebuild reads the folders by
the function the build read them by, in the same order, so it builds the same
PON; when the build left a donor out, the command carries `--allow-failures`, and
the rebuild names that donor's folder as it refuses it. An input that did not exist
has no folder, and is counted all the same. A donor whose run raised once its folder
was complete, as a worker does that dies handing back its result, is built from, as
the rebuild would, with a WARNING naming the error; a parallel build judges it once
every worker has exited, when no folder can still change. A build that stops on a
donor prints the command only when every donor has a folder: a sequential build
stops at its first failure, and a rebuild from the donors before it would hold
fewer than the cohort without saying so. The log names the donors without a
folder instead. After a stop the command writes beside `--output`, named for its
donors (`pon.4-of-5-donors.parquet`), never over it: the PON already there stays
as it was until you check the new one with `krewlyzer validate-pon` and move it
into place. Each folder, a BED donor's too, holds its donor's tables as
Parquet, the format `--from-outputs` reads.

The directory must be new or empty: `build-pon` refuses one an earlier run used,
because the rebuild reads every folder and file in it as this build's. Give each
build its own `KEEP_DIR`.

### After the build

1. `krewlyzer validate-pon` on all four (the script does one; check the set).
2. Diff each new model against the one it replaces, per block, and keep it as
   the acceptance record.
3. `git lfs push --all` **before** pushing the branch, or the pointers land
   without the objects.

!!! warning "Expect the numbers to move"
    0.9.0 changes what several features mean — reverse-strand fragment
    placement moves ~half of all fragments, FSC bands were realigned, E1 comes
    from GENCODE flags, and NRL is data-dependent for the first time. Do not
    compare a 0.9.0 PON against an older one value-by-value; the old values
    were measuring something else.

---

# FILE: docs/guides/gc-correction.md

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

---

# FILE: docs/guides/msk-access-quickstart.md

# MSK-ACCESS Quickstart

This guide walks through analyzing MSK-ACCESS panel data with Krewlyzer.

## Prerequisites

- Krewlyzer installed (`pip install krewlyzer` or Docker)
- MSK-ACCESS BAM file (sorted, indexed)
- Reference genome (hg19.fa)

---

## Basic Panel Analysis

```bash
krewlyzer run-all -i ACCESS_sample.bam \
    --reference hg19.fa \
    --output results/ \
    --assay xs2 \
    --target-regions MSK-ACCESS-v2_targets.bed
```

### What This Does

| Flag | Effect |
|------|--------|
| `--assay xs2` | Enables MSK-ACCESS v2 optimizations |
| `--target-regions` | Splits outputs into on/off-target |

---

## Output Files

### Standard Outputs

| File | Description |
|------|-------------|
| `sample.bed.gz` | Extracted fragments |
| `sample.FSC.tsv` | Fragment size coverage |
| `sample.FSC.ontarget.tsv` | FSC for on-target regions |
| `sample.FSR.tsv` | Fragment size ratios |
| `sample.FSD.tsv` | Size distribution by arm |
| `sample.WPS.parquet` | Nucleosome protection (genome-wide) |
| `sample.OCF.tsv` | Tissue of origin footprint |
| `sample.EndMotif.tsv` | End motif frequencies |
| `sample.MDS.tsv` | Motif Diversity Score |

### Panel-Specific Outputs (with `--assay`)

| File | Description |
|------|-------------|
| `sample.FSC.gene.tsv` | **Gene-level FSC** (146 genes for xs2) |
| `sample.WPS.panel.parquet` | **On-target WPS** at the anchors near a target (a few hundred) |

---

## With PON Normalization

For z-score computation against healthy baselines:

```bash
krewlyzer run-all -i ACCESS_sample.bam \
    --reference hg19.fa \
    --output results/ \
    --assay xs2 \
    --target-regions MSK-ACCESS-v2_targets.bed \
    --pon-model xs2.pon.parquet
```

This adds z-score columns to all outputs (e.g., `z_core_short`, `wps_nuc_z`, `mds_z`).

---

## JSON Output for ML

Generate a unified JSON file for machine learning pipelines:

```bash
krewlyzer run-all -i ACCESS_sample.bam \
    --reference hg19.fa \
    --output results/ \
    --assay xs2 \
    --target-regions MSK-ACCESS-v2_targets.bed \
    --pon-model xs2.pon.parquet \
    --generate-json
```

This creates `sample.features.json` with all features. See [JSON Output](../features/output/json-output.md) for schema details.

---

## Assay Options

| Assay Code | Panel | Genes |
|------------|-------|:-----:|
| `xs1` | MSK-ACCESS v1 | 128 |
| `xs2` | MSK-ACCESS v2 | 146 |

XS1's consensus reads lack 3 bases at both ends, which krewlyzer
[puts back](../features/core/extract.md#reads-that-marianas-trimmed-xs1) whatever `--assay` says: it
goes by the reads' names. Do not compare XS1 end motifs with XS2's.

---

## Standalone Tool Examples

### FSC with Gene Aggregation

```bash
krewlyzer fsc -i sample.bed.gz -o results/ \
    --assay xs2 \
    --target-regions targets.bed
```

Outputs: `sample.FSC.tsv` + `sample.FSC.gene.tsv`

### WPS with Dual Output

```bash
krewlyzer wps -i sample.bed.gz -o results/ \
    --assay xs2 \
    --target-regions targets.bed
```

Outputs: `sample.WPS.parquet` (genome-wide) + `sample.WPS.panel.parquet` (panel genes)

---

## Building Your Own PON

Create a PON from your healthy plasma samples:

```bash
# Create sample list file
ls /path/to/healthy/*-duplex.bam > healthy_samples.txt

# Build PON (HPC with custom temp directory)
krewlyzer build-pon healthy_samples.txt \
    --assay xs2 \
    --reference hg19.fa \
    --target-regions MSK-ACCESS-v2_targets.bed \
    --temp-dir /scratch/$USER/pon_tmp \
    --output xs2.pon.parquet \
    --threads 16 \
    --verbose
```

> **Tip**: Use `--temp-dir` to specify a directory with more disk space than `/tmp`. Each BAM extraction creates temporary BED.gz files (~100MB each).

---

## Nextflow Batch Processing

For multiple samples, use the Nextflow pipeline:

```bash
nextflow run nextflow/main.nf \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

### Samplesheet Example

```csv
sample,bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
ACCESS_001,/data/sample1.bam,,,,,false,XS2,,
ACCESS_002,/data/sample2.bam,,,,,false,XS2,,
ACCESS_003,/data/sample3.bam,,,,,false,XS2,,
```

When `assay=XS2` is set:
- PON: krewlyzer's bundled `xs2.all_unique.pon.parquet` (`xs2.duplex.pon.parquet` with
  `--pon_variant duplex`), unless the row's `pon` or `--pon_model` names one. Both are GRCh37
  (the default `--genome hg19`): with `--genome hg38` none is bundled, and a row that names its
  own targets runs unscored
- Targets: krewlyzer's bundled `xs2.targets.bed.gz` (GRCh37), unless the row's `targets` or
  `--targets` names a file. None are bundled for hg38: there a row without its own stops the run
  at its PON check
- Scoring: the bundled PONs record no targets digest, so until they are rebuilt every run that
  resolves one is refused, and the pipeline stops at its PON check before any sample starts.
  Meanwhile, `--skip_pon` writes the features unscored; to score them, name a PON built with this
  version on the same targets in the row's `pon` or `--pon_model`
  ([Building Your Own PON](#building-your-own-pon)).
  Container runs use the last release's image, which has no `check-pon`, so until the next release
  this example stops at that check in a container, under `--skip_pon` too

---

## Key Differences from WGS

| Aspect | WGS | MSK-ACCESS |
|--------|-----|------------|
| Coverage | Uniform | Targeted |
| GC Model | All fragments | **Off-target only** |
| FSC Output | Windows | + **Gene-level** |
| WPS Output | Genome-wide | + **Panel-specific** |
| Fragments used | All | Split on/off-target |

---

## Troubleshooting

### "0% of reads pass filters"

Duplex/consensus BAMs need:
```bash
krewlyzer run-all ... --no-require-proper-pair
```

### Missing Gene BED

Ensure bundled data is present:
```bash
ls $(python -c "from krewlyzer.assets import AssetManager; a=AssetManager('hg19'); print(a.base_path)")/genes/GRCh37/
# Should show: xs1.genes.bed.gz, xs2.genes.bed.gz
```

---

## Next Steps

- [Panel Mode Details](panel-mode.md) - How on/off-target splitting works
- [PON Building](building-pon.md) - Create your own PON
- [JSON Schema](../features/output/json-output.md) - ML integration
- [Troubleshooting](../resources/troubleshooting.md) - Common issues

---

# FILE: docs/guides/panel-mode.md

# Panel Mode

Panel mode enables accurate cfDNA analysis for capture-based sequencing panels like MSK-ACCESS.

## Overview

When using targeted capture panels, two key issues affect cfDNA analysis:

1. **GC Bias**: Capture probes introduce additional GC bias on top of sequencing bias
2. **Coverage Splitting**: On-target fragments behave differently than off-target fragments

Panel mode addresses both by:
- Correcting each fragment with its own population's GC model: off-target fragments with one fitted on them against the genome's GC, on-target fragments with one fitted on them against the targets' GC
- Computing **dual baselines** for on-target and off-target regions separately

## Enabling Panel Mode

### GC Reference Assets

A panel needs no GC assets of its own. The genome's GC reference, shipped for GRCh37 and GRCh38,
is what the off-target model is fitted against; the on-target model is fitted at extraction, against the fragments the panel's targets
could yield. A new panel needs only its targets BED.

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
  fragments its targets could yield, and the off-target one against the genome's GC reference

### Dual Correction Factor Files

In panel mode, `krewlyzer extract` generates TWO correction factor files:

| File | Source | Used For |
|------|--------|----------|
| `{sample}.correction_factors.tsv` | Off-target fragments | Primary biomarker analysis |
| `{sample}.correction_factors.ontarget.tsv` | On-target fragments | Copy number, variant calling |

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
    Each fragment is corrected with its own population's GC table: on-target fragments with
    `.correction_factors.ontarget.*` (any format), every other fragment with
    `.correction_factors.*`. See [GC correction](gc-correction.md#panel-data-target-regions).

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

---

# FILE: docs/includes/abbreviations.md

<!-- Abbreviation definitions for Krewlyzer documentation -->
<!-- These provide hover tooltips for technical acronyms -->

*[FSD]: Fragment Size Distribution - Distribution of fragment lengths across chromosome arms
*[FSC]: Fragment Size Coverage - Coverage depth by fragment size across genomic bins
*[FSR]: Fragment Size Ratio - Ratio of short to long fragments
*[WPS]: Windowed Protection Score - Nucleosome positioning signal around regulatory sites
*[OCF]: Orientation-aware cfDNA Fragmentation - Fragment end patterns near open chromatin
*[MDS]: Motif Diversity Score - Entropy/diversity of end motif patterns
*[EDM]: End Dinucleotide Matrix - 16x16 matrix of terminal dinucleotide frequencies
*[BPM]: Breakpoint Motif - 4-mer motif frequencies at fragment breakpoints
*[PON]: Panel of Normals - Reference model from healthy plasma samples
*[UXM]: Fragment-level Methylation - Unmethylated, Mixed and Methylated shares of the reads over each marker
*[mFSD]: Mutant Fragment Size Distribution - Size distribution around somatic mutations
*[cfDNA]: Cell-free DNA - Circulating DNA fragments in blood plasma
*[ctDNA]: Circulating tumor DNA - Tumor-derived cfDNA fragments
*[BAM]: Binary Alignment Map - Compressed sequence alignment file format
*[BED]: Browser Extensible Data - Genomic interval file format
*[TSV]: Tab-Separated Values - Plain text tabular data format
*[GC]: Guanine-Cytosine content - Percentage of G and C nucleotides
*[TFBS]: Transcription Factor Binding Sites - DNA sequences bound by TFs
*[ATAC]: Assay for Transposase-Accessible Chromatin - Open chromatin assay
*[TSS]: Transcription Start Site - Gene transcription initiation position
*[CTCF]: CCCTC-binding factor - Chromatin architecture protein
*[HPC]: High-Performance Computing - Cluster computing environment
*[SIF]: Singularity Image Format - Container image format for HPC

---

# FILE: docs/index.md

# Welcome to Krewlyzer

<p align="center">
  <img src="https://raw.githubusercontent.com/msk-access/krewlyzer/main/src/krewlyzer/logo.svg" alt="Krewlyzer logo" width="120"/>
</p>

<p align="center">
  <a href="https://deepwiki.com/msk-access/krewlyzer"><img src="https://deepwiki.com/badge.svg" alt="Ask DeepWiki"></a>
</p>

**Krewlyzer** is a robust, user-friendly command-line toolkit for extracting a wide range of biological features from cell-free DNA (cfDNA) sequencing data. It is designed for cancer genomics, liquid biopsy research, and clinical bioinformatics, providing high-performance, reproducible feature extraction from BAM files.

Krewlyzer draws inspiration from [cfDNAFE](https://github.com/Cuiwanxin1998/cfDNAFE) and implements state-of-the-art methods for fragmentation, motif, and methylation analysis, all in a modern Pythonic interface with rich parallelization and logging.

---

## TL;DR

Krewlyzer extracts **fragmentomics features** from cfDNA sequencing data:

1. **Input**: BAM file (aligned reads from blood sample)
2. **Output**: Tables of numerical features for ML/statistical analysis
3. **Use case**: Cancer detection, treatment monitoring, tissue-of-origin

**One command does it all:**
```bash
krewlyzer run-all -i sample.bam --reference hg19.fa --output results/
```

> **New to cfDNA?** Start with [What is Cell-Free DNA?](getting-started/concepts.md)  
> **Visual learner?** See the [Overview PDF](resources/overview.md)  
> **Need terminology help?** See the [Glossary](reference/glossary.md)

---

## Key Features

*   **Motif Analysis**: End motifs, breakpoint motifs, and diversity scores.
*   **Fragment Size Analysis**: Coverage (FSC), Ratios (FSR), and Distributions (FSD).
*   **Nucleosome Positioning**: Windowed Protection Scores (WPS).
*   **Tissue of Origin**: Orientation-aware Fragmentation (OCF).
*   **Methylation**: Fragment-level methylation patterns (UXM).
*   **Mutant Analysis**: Mutant vs. Wild-type fragment size comparison (mFSD).

## System Requirements

- Linux or macOS (tested on Ubuntu 20.04, macOS 12+)
- Python 3.8+
- ≥16GB RAM recommended for large BAM files
- [Docker](https://www.docker.com/) (optional, for easiest setup)

## Installation

### With Docker (Recommended)
```bash
docker pull ghcr.io/msk-access/krewlyzer:0.9.2
# Example usage:
docker run --rm -v $PWD:/data ghcr.io/msk-access/krewlyzer:0.9.2 run-all -i /data/sample.bam --reference /data/hg19.fa --output /data/output_dir
```

### With uv / pip
```bash
uv venv .venv
source .venv/bin/activate
uv pip install krewlyzer
```
Or install from source:
```bash
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer
uv pip install .
```

---

# FILE: docs/nextflow/examples.md

# Nextflow Examples

Common workflows for batch processing with Krewlyzer.

## Basic Run

```bash
nextflow run msk-access/krewlyzer \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

## MSK-ACCESS Panel

```bash
nextflow run msk-access/krewlyzer \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

With samplesheet:
```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
ACCESS_001,/data/sample1.bam,,,,,,false,XS2,,
ACCESS_002,/data/sample2.bam,,,,,,false,XS2,,
```

## With Variant Analysis

```bash
nextflow run msk-access/krewlyzer \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

With samplesheet:
```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
SAMPLE_001,/data/sample1.bam,,,/data/variants.vcf,,,,XS2,,
SAMPLE_002,/data/sample2.bam,,,,,/data/cohort.maf,false,XS2,,
```

## Using Docker

```bash
nextflow run msk-access/krewlyzer \
    -profile docker \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

## SLURM Cluster

```bash
nextflow run msk-access/krewlyzer \
    -profile slurm \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

## IRIS HPC (MSK)

For running on MSKCC's IRIS cluster, use the [nf-core/configs](https://github.com/nf-core/configs) institutional profile:

```bash
nextflow run msk-access/krewlyzer \
    -profile iris \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir /path/to/results/
```

!!! tip
    The `iris` profile automatically configures:
    - SLURM executor with proper queue settings
    - Singularity with pre-cached images at `/path/to/singularity_image_library` (the site's image library)
    - Scratch paths and work directories

For preemptable (faster) queue:

```bash
nextflow run msk-access/krewlyzer \
    -profile iris \
    --preemptable true \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir /path/to/results/
```

To submit a whole run as one Slurm job, `scripts/run_krewlyzer_iris.sh` runs the pipeline from a
checkout of this repository. It names no site path: set the pipeline and the reference first, in
the shell you submit from. Submit from the run folder, which holds `samplesheet.csv` and receives
`results/`. It runs the Nextflow its `nf-env` micromamba environment provides, which must be
Nextflow 26.04.0 or later; the script sets no `NXF_VER`. Use 26.11.0-edge there: on 26.04 and
26.10 a run never ends once Slurm refuses a task ([why, and how to set it](index.md#refused-submissions)).

```bash
export KREWLYZER_PIPELINE=/path/to/krewlyzer/nextflow/main.nf
export KREWLYZER_REF=/path/to/hg19.fa
cd /path/to/run
sbatch /path/to/krewlyzer/scripts/run_krewlyzer_iris.sh
```

To resume a stopped run, submit again from the same folder with `--resume`:

```bash
sbatch /path/to/krewlyzer/scripts/run_krewlyzer_iris.sh --resume
```

A missing setting stops the job before Nextflow starts, with a message in `krewlyzer_<jobid>.err`.

## Resume Failed Run

```bash
nextflow run msk-access/krewlyzer \
    -resume \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

---

# FILE: docs/nextflow/index.md

# Nextflow Pipeline

Run Krewlyzer at scale with the Nextflow pipeline.

## Quick Start

```bash
nextflow run msk-access/krewlyzer \
    --samplesheet samples.csv \
    --ref /path/to/hg19.fa \
    --outdir results/
```

!!! warning "One `--outdir` per configuration"
    Results are copied into `{outdir}/{sample}/`, and a later run copies its files over the
    earlier one's without removing any the later run did not make. Rerunning a sample with
    different settings (another `--assay`, no targets, another `output_format`, another
    `--use_runall`) into the same `--outdir` would leave the first run's extra tables beside the
    second run's record, read as current. The CLI refuses such a rerun; the pipeline's tasks
    cannot see the published folder, so use a fresh `--outdir`. One case is checked: tool-level
    mode (`--use_runall false`) refuses a sample run-all published there, before that sample's
    tasks run. Nothing else is, run-all over an earlier tool-level or run-all folder included. `krewlyzer validate-output` on the published folder reports tables in two
    formats as `FORMAT.MIXED`, and an on-target table (or OCF off-target one) beside a record
    that says the run wrote none as `STAGE.UNEXPECTED_TABLE`; another assay it cannot see, nor
    the on-target FSC counts, which `build-pon --from-outputs` reads.

## Requirements

Nextflow 26.04.0 or later. The pipeline types its parameters in `main.nf`, which needs 26.04's
parser: without the types, that parser passes a command-line value as text, so
`--skip_pon false` reached the pipeline as `"false"`, which reads as true (see
[Parameters](parameters.md#values-on-the-command-line)).

Nextflow 25.10 stops at launch, before any task. Its default parser cannot read the types, and
refuses a parameter given on the command line, though the config declares it:

```
Parameter `samplesheet` was specified on the command line or params file but is not declared in the script or config
```

Its strict parser (`NXF_SYNTAX_PARSER=v2`) reads the types, but the modules would not see them.
It requires `--isolated` and `--preemptable`, which have no default in the pipeline:

```
Parameter `isolated` is required but was not specified on the command line, params file, or config
```

Given them, the version floor stops it:

```
Nextflow version 25.10.4 does not match workflow required version: >=26.04.0
```

Run it with `NXF_VER=26.04.6 nextflow run ...`, or install Nextflow 26.04.0 or later. On a
Slurm cluster, use 26.11.0-edge instead: see [below](#refused-submissions).

A site that sets `NXF_SYNTAX_PARSER=v1`, which brings back the older parser, stops every launch
too, since that parser cannot read the types:

```
Unknown method invocation `params`
```

Unset it for this pipeline (`unset NXF_SYNTAX_PARSER`); 26.04's default parser is the one the
types need.

### On a Slurm cluster: Nextflow 26.11.0-edge or later {#refused-submissions}

On Nextflow 26.04 and 26.10, a run never ends once Slurm refuses one of its tasks and the
task's error strategy ignores the failure, as `-profile iris` does after three retries.
The ignored task never closes its outputs, so every task waiting on them waits for good. Slurm
can refuse a task whose request breaks a limit of its partitions, such as a retry asking for more
time than they allow, or that is sent to a partition the account may not use, such as
`--preemptable true` from an account without access to it. This is a Nextflow bug
([nextflow-io/nextflow#7893](https://github.com/nextflow-io/nextflow/issues/7893)), fixed in
26.11.0-edge ([nextflow-io/nextflow#7894](https://github.com/nextflow-io/nextflow/pull/7894)).
Tested on 26.04.0, 26.04.4, 26.04.6 and 26.10.7, which all wait, and on 26.11.0-edge, which ends.
The same fix returns a slot the refused submission held: before it, each refusal keeps one of
the process's `maxForks` slots for good, even when a retry is accepted, so a process with a
`maxForks` limit, such as `FILTER_MAF` (half of `--queue_size`), stops starting tasks once
enough of its submissions have been refused.

On 26.10.7 the console shows the refusals, then nothing more:

```
[e3/4ed8cf] NOTE: Error submitting process 'NFCORE_KREWLYZER:KREWLYZER:FILTER_MAF (SAMPLE_A)' for execution -- Execution is retried (1)
[31/618107] NOTE: Error submitting process 'NFCORE_KREWLYZER:KREWLYZER:FILTER_MAF (SAMPLE_A)' for execution -- Execution is retried (2)
[f6/d3502f] NOTE: Error submitting process 'NFCORE_KREWLYZER:KREWLYZER:FILTER_MAF (SAMPLE_A)' for execution -- Execution is retried (3)
[94/058f4f] NOTE: Error submitting process 'NFCORE_KREWLYZER:KREWLYZER:FILTER_MAF (SAMPLE_A)' for execution -- Error is ignored
```

and some minutes later `.nextflow.log` says `No more task to compute -- The following nodes are
still active`. Neither log gives Slurm's reason. `sbatch --test-only .command.run` prints it
without queuing a job, run in the last attempt's work directory: the one in brackets on the
`Error is ignored` line (`work/94/058f4f...` above). An earlier attempt may have asked for
less, and pass. On 26.11.0-edge every attempt shows the same hash, and the last attempt's
directory is the one with the highest `-N` suffix.

26.11.0-edge is an edge release, not a stable one. No stable release has the fix yet (26.10.7,
the latest when this was written, still waits), so until one does, "or later" means a later edge
release. Bioconda packages no edge releases. Set `NXF_VER=26.11.0-edge` and the Nextflow launcher
downloads that release into `$NXF_HOME/framework` (by default `~/.nextflow`) the first time it
runs, on the machine it runs on, which needs network access there. `scripts/run_krewlyzer_iris.sh`
runs inside a Slurm job, so that is a compute node; where compute nodes have no network access,
run `nextflow -version` once with `NXF_VER` set on a machine that has it and shares `$NXF_HOME`.
In the environment `scripts/run_krewlyzer_iris.sh` activates, set it once:

```bash
micromamba env config vars set NXF_VER=26.11.0-edge -n nf-env   # conda: conda env config vars set
```

It then overrides the release the environment installs. Once that environment installs a stable
release with the fix, remove it: `micromamba env config vars unset NXF_VER -n nf-env`.

On 26.11.0-edge such a run ends, with exit status 0, and the tasks after the refused one never
run for that sample. **Exit status 0 does not mean every sample ran.** Each refused attempt is a
row in `{outdir}/pipeline_info/execution_trace.txt` with status `FAILED` and no Slurm job id
(`native_id` is `-`); a refused attempt whose retry was accepted leaves such a row too. Each
launch replaces that file, so copy it before relaunching with `-resume`, or the earlier launch's
rows are gone.
`krewlyzer validate-output {outdir} --expect samplesheet.csv` reports each sample in the
samplesheet that has no output directory (`EXPECTED.NO_OUTPUT_DIRECTORY`) or a directory with no
Parquet tables (`EXPECTED.DIRECTORY_HAS_NO_TABLES`); without `--expect`, a sample that produced nothing is
not seen. A sample whose folder holds some tables and lacks others, as a refused tool leaves in
tool-level mode (`--use_runall false`), is reported table by table (`<TABLE>.ABSENT`), with or
without `--expect`. `--expect` counts every folder in `{outdir}` as present, one another run left
included, so give each run its own `--outdir`, as the warning at the top of this page advises
(a relaunch with `-resume` is the same run). A refused cohort-level task, such as
`KREWLYZER_VALIDATE_COHORT`, leaves every sample in place.

In run-all mode with Parquet output, the run also says so itself: its cohort check names each
sample that produced no fingerprint (`EXPECTED.NO_FINGERPRINT`) in a `WARN` line, and in
`{outdir}/pipeline_info/cohort.validation.json`. If the cohort check is itself refused, the run
says that it wrote no report. Both are said as the run ends, so on Slurm both need 26.11.0-edge.
See [Outputs](outputs.md).

## Workflow Architecture

The pipeline uses a Nextflow-native parallel pattern:

```mermaid
flowchart TB
    BAM["sample.bam"] --> EXTRACT["KREWLYZER_EXTRACT"]
    EXTRACT --> BED["sample.bed.gz"]
    
    BED --> MOTIF["KREWLYZER_MOTIF"]
    BED --> FSC["KREWLYZER_FSC"]
    BED --> FSR["KREWLYZER_FSR"]
    BED --> FSD["KREWLYZER_FSD"]
    BED --> WPS["KREWLYZER_WPS"]
    BED --> OCF["KREWLYZER_OCF"]
    BED --> ENTROPY["KREWLYZER_REGION_ENTROPY"]
    
    BAM --> RMDS["KREWLYZER_REGION_MDS"]
    
    subgraph "Parallel Paths"
        METH_BAM["meth.bam"] --> UXM["KREWLYZER_UXM"]
        BAM2["BAM + MAF"] --> MFSD["KREWLYZER_MFSD"]
    end
```

## Documentation

| Page | Description |
|------|-------------|
| [Samplesheet](samplesheet.md) | Input samplesheet format |
| [Parameters](parameters.md) | All pipeline parameters |
| [Outputs](outputs.md) | Output channels and files |
| [Examples](examples.md) | Workflow examples |

## Features

- **Parallel processing** - Process multiple samples simultaneously
- **Resume support** - Resume failed runs
- **Container support** - Docker/Singularity
- **Cloud ready** - AWS, Google Cloud, Azure

## Performance Benchmarks

Real-world performance from MSK-ACCESS v1/v2 duplex plasma samples:

| Sample Type | Duration | CPU Usage | Peak Memory |
|-------------|----------|-----------|-------------|
| Healthy control | 2-5 min | 90-140% | 1.7-1.9 GB |
| ctDNA plasma | 4-6 min | 190-300% | 2.8-3.2 GB |

!!! note "Tested Configuration"
    - Docker with amd64 emulation on Apple Silicon
    - 8 CPUs, 32 GB memory
    - Panel mode with `--skip-pon` and `--duplex` enabled

## See Also

- [CLI Reference](../cli/index.md) - Command-line usage
- [Panel Mode](../guides/panel-mode.md) - MSK-ACCESS workflows

---

# FILE: docs/nextflow/outputs.md

# Nextflow Outputs

Output files produced by the Krewlyzer Nextflow pipeline.

## WGS Output Directory

```
results/
├── {sample}.bed.gz                         # Extracted fragments
├── {sample}.bed.gz.tbi                     # Tabix index
├── {sample}.fragments.parquet              # A row a fragment (only with --fragment_export)
├── {sample}.metadata.tsv                   # Run metadata and QC metrics (tabular)
├── {sample}.correction_factors.tsv         # GC correction factors
├── {sample}.EndMotif.tsv                   # 4-mer end motif frequencies
├── {sample}.EndMotif1mer.tsv               # 1-mer end motif + Jagged Index
├── {sample}.BreakPointMotif.tsv            # Breakpoint motif frequencies
├── {sample}.MDS.tsv                        # Motif Diversity Score
├── {sample}.FSC.tsv                        # Fragment size coverage
├── {sample}.FSR.tsv                        # Fragment size ratio
├── {sample}.FSD.tsv                        # Fragment size distribution (per arm)
├── {sample}.WPS.parquet                    # WPS nucleosome profiles (foreground)
├── {sample}.WPS_background.parquet         # WPS Alu stacking (background)
├── {sample}.OCF.tsv                        # OCF tissue-of-origin scores
├── {sample}.OCF.sync.tsv                   # OCF sync scores (detail)
├── {sample}.TFBS.tsv                       # TFBS entropy (808 TFs)
├── {sample}.ATAC.tsv                       # ATAC entropy (23 cancer types)
└── {sample}.features.json                  # Unified ML features (--generate_json)
```

## Panel Mode Outputs (with `--assay` or `--targets`)

When assay or targets are provided, additional on-target and panel-specific files are generated.
Each table holds one population: every main table above holds the off-target fragments, each
`.ontarget` table the on-target ones, and the gene FSC, region FSC and region MDS tables the
on-target fragments in their regions, as `WPS.panel` does at the anchors near a target.

```
results/
├── ... (all WGS outputs above) ...
│
│── # GC Correction
├── {sample}.correction_factors.ontarget.tsv    # On-target GC factors
│
│── # Motif (on-target split)
├── {sample}.EndMotif.ontarget.tsv
├── {sample}.BreakPointMotif.ontarget.tsv
├── {sample}.MDS.ontarget.tsv
│
│── # FSC (gene-centric + regions)
├── {sample}.FSC.ontarget.tsv                   # On-target FSC
├── {sample}.FSC.gene.tsv                       # Gene-level FSC (e.g., 146 genes for xs2)
├── {sample}.FSC.regions.tsv                    # Per-exon/target FSC
├── {sample}.FSC.regions.e1only.tsv             # E1-only FSC (first exon per gene)
│
│── # FSD (on-target split)
├── {sample}.FSD.ontarget.tsv
│
│── # WPS on-target (the anchors with a target within reach)
├── {sample}.WPS.panel.parquet                  # Their WPS profiles
│
│── # OCF on-target (the main OCF tables hold the off-target fragments)
├── {sample}.OCF.ontarget.tsv
├── {sample}.OCF.ontarget.sync.tsv
│
│── # TFBS/ATAC (on-target + sync)
├── {sample}.TFBS.ontarget.tsv
├── {sample}.TFBS.sync.tsv
├── {sample}.TFBS.ontarget.sync.tsv
├── {sample}.ATAC.ontarget.tsv
├── {sample}.ATAC.sync.tsv
├── {sample}.ATAC.ontarget.sync.tsv
│
│── # Region MDS (per-gene/exon)
├── {sample}.MDS.exon.tsv                       # Per-exon MDS scores
└── {sample}.MDS.gene.tsv                       # Gene-level aggregated MDS
```

## mFSD Variant Outputs (with VCF/MAF in samplesheet)

```
results/
├── {sample}.mFSD.tsv                       # Per-variant mFSD summary
└── {sample}.mFSD.distributions.tsv         # Per-variant size distributions (optional)
```

## UXM Methylation Outputs (with `meth_bam` in samplesheet)

```
results/
└── {sample}.UXM.tsv                        # Fragment-level methylation
```

## Validation Artifacts (Parquet runs)

Written per sample by `run-all`, and gathered once per cohort:

| File | Scope | Contents |
|------|-------|----------|
| `{sample}.validation.json` | sample | Contract findings for that sample |
| `{sample}.fingerprint.json` | sample | ~20 KB summary — a hash and two counts per column |
| `cohort.validation.json` | cohort | Cross-sample degeneracy findings, and each expected sample with no fingerprint. In `{outdir}/pipeline_info/` |

The split exists because **degeneracy is inherently cross-sample**: every sample
can pass on its own while a metric is constant across all of them. A sample
directory is ~1.5 GB, so the gather step compares fingerprints rather than
re-reading tables.

The gather step is also the one step that sees the whole cohort, so it is given
the samplesheet's samples and reports each one with no fingerprint as
`EXPECTED.NO_FINGERPRINT` (ERROR). That is a sample whose run-all was refused or
failed and then ignored, as the institutional profile does after its retries,
including one that `--strict_validation` failed after its fingerprint was written;
or one whose run-all finished but whose output check did not run (its log says
`Output validation failed to run`). Without it, such a sample is simply absent and
the run ends with exit status 0. Under a profile that does not ignore a failed
task, such as `local` or `slurm` here, a failed run-all stops the run instead. A
fingerprint for a sample not in the samplesheet is `EXPECTED.UNEXPECTED_SAMPLE`
(WARN).

The step reports; it never fails the run. Its ERROR and WARN findings are printed
as `WARN` lines on the console and in `.nextflow.log`, the first few of them, and
every one is in `cohort.validation.json`. If the step itself fails, it is retried
three times and then ignored, and the run says that it wrote no report: a
`cohort.validation.json` already in `pipeline_info` is then from an earlier run.

Skipped entirely unless `--output_format` is `parquet` or `both` — see
[Parameters](parameters.md#output-parameters).

!!! note "Tool-level mode"
    `--use_runall false` produces no fingerprints, so cohort validation is
    skipped rather than run on a partial set, which would report degeneracy
    findings that are artefacts of the missing samples. Nor is a sample that
    produced nothing reported; the run warns so. Check completion after the run
    with `krewlyzer validate-output {outdir} --expect samplesheet.csv`.

## Tool-level mode (`--use_runall false`)

Each tool runs as its own task. It is given the sample's assay, targets, PON and WPS anchors,
as run-all is, and publishes its tables into `{outdir}/{sample}/`, the folder run-all publishes
into.

!!! warning "No completion marker yet"
    `{sample}.metadata.*` is not published in this mode. Downstream takes that file to mean the
    sample is complete, and extraction's record would appear before any feature table, without
    `krewlyzer_version` or `pon_applied`. So a sample from a fresh `--outdir` is not read
    downstream, and `krewlyzer validate-output` reports `COMPLETION.MARKER_ABSENT`. Use run-all
    for a cohort.

!!! warning "Refused over a run-all sample"
    A sample whose `{outdir}/{sample}/` already holds a record (`*.metadata.parquet`, `.tsv` or
    `.tsv.gz`), which only run-all publishes, stops the pipeline before any of that sample's
    tool-level tasks runs. Every tool-level module publishes into that folder, so the run would
    replace run-all's BED, GC factor tables and feature tables while run-all's record still said
    `ran`, and keep a factor table the new extraction did not fit. Use a fresh `--outdir`. Samples
    are checked as they arrive, so other samples' tasks may already have published when one is
    refused. Not covered: over an earlier tool-level run's folder nothing is refused (there is no
    record, so `-resume` works), and files the second run does not write, such as a factor table
    it could not fit, stay; nor is run-all over a tool-level folder, where tool-level tables
    run-all does not write stay beside its new record.

Left out of `--outdir`: `fsr`'s copy of `fsc_counts` (`fsc` copies the same table there).

Still different from run-all:

- mFSD is GC-corrected only for a sample the run extracts: it reads the BAM and is given
  extraction's tables, so for a samplesheet BED's sample (the BED tools read the tables beside
  that BED) and an `mfsd_bam`-only row it runs uncorrected. Run-all always extracts.
- `--region_mds_e1_only` is not applied: `krewlyzer region-mds` has no such option.
- A sample with no variants in the MAF gets a 0-row `mFSD` table. Run-all writes none and records
  `mfsd_status = no_variants`. Tool-level mode drops only filtered MAFs of 100 bytes or less, and a
  real MAF's header alone is longer.
- On a genome with no bundled OCF regions (hg38), the `ocf` task succeeds and writes no table; only
  a WARNING in its log says why. Run-all writes none either, and records it in the sample's
  metadata (`ocf_status = unavailable`).

---

## Output Changes in 0.9.0

Six output families changed value semantics. Values are **not comparable**
across this boundary, and PON baselines built on uncollapsed input should be
rebuilt.

| Output | Change |
|--------|--------|
| Every positional family — `WPS`, `OCF`, TFBS/ATAC, `MDS.exon/gene`, `FSC.gene/regions` | Fragment coordinates corrected when R1 is the rightmost mate (~48% of reads on uncollapsed input) |
| `FSC.gene.*`, `FSC.regions.*` | Size bands aligned to the genome-bin bands; new `ultra_long` and `ultra_long_ratio` |
| `FSC.regions.*` | New `strand`, `is_e1`, `is_alt_e1` columns |
| `FSC.regions.e1only.*` | Selects on the E1 flags; genes with no annotated first exon are omitted rather than represented by an internal exon |
| `MDS.gene.mds_e1`, `mds_e1_z` | Strand-aware on panel data for the first time; `NaN` where the gene has no E1, instead of a fabricated `0.0` |
| `WPS_background.*` | NRL family is data-dependent; new `nrl_at_band_limit` marks a right-censored estimate |

---

## Available Modules

| Module | Description |
|--------|-------------|
| `KREWLYZER_EXTRACT` | Fragment extraction |
| `KREWLYZER_FSC` | Fragment Size Coverage |
| `KREWLYZER_FSR` | Fragment Size Ratio |
| `KREWLYZER_FSD` | Fragment Size Distribution |
| `KREWLYZER_WPS` | Windowed Protection Score |
| `KREWLYZER_OCF` | Orientation cfDNA Fragmentation |
| `KREWLYZER_MOTIF` | End Motif & MDS |
| `KREWLYZER_REGION_ENTROPY` | TFBS/ATAC entropy |
| `KREWLYZER_REGION_MDS` | Per-gene MDS |
| `KREWLYZER_UXM` | Methylation |
| `KREWLYZER_MFSD` | Mutant Fragment Size |
| `KREWLYZER_RUNALL` | Full pipeline |
| `KREWLYZER_BUILD_PON` | Build PON |

---

# FILE: docs/nextflow/parameters.md

# Nextflow Parameters

All parameters for the Krewlyzer Nextflow pipeline. See `nextflow.config` for defaults.

## Values on the command line

The pipeline requires Nextflow 26.04.0 or later ([why](index.md#requirements)), and types its
parameters, so a value given on the command line means what a `-params-file` would:

- A boolean takes `true` or `false` (`True`, `TRUE`, `False` and `FALSE` too). A bare flag
  (`--skip_pon` with no value), or an empty value (`--skip_pon ''`), is `true`, as Nextflow
  reads a flag with no value.
- Any other value (`no`, `yes`, `1`) stops the run at launch, from the command line or a
  `-params-file`. In a YAML params file, YAML itself reads an unquoted `no` as `false` and
  `yes` as `true` before Nextflow sees them, so those two run; quoted (`'no'`), they stop it.
- A number parameter (`--mapq`, `--minlen`, `--maxlen`, `--min_baseq`, `--threads`,
  `--queue_size`, `--validate_min_samples`) takes a whole number; anything else
  stops the run at launch. For `--queue_size` the message is `Unable to parse config file`,
  which does not name it, as the config reads it.
- So does a parameter neither the pipeline nor the profile's config declares: a misspelling, or
  `--skip-pon` for `--skip_pon`. Each was ignored before, with exit 0.

`--isolated` and `--preemptable` belong to the institutional profile (`-profile iris`), which
reads them to choose each task's queue. The pipeline types them as booleans, so they take `true`
or `false` too.

## Required Parameters

| Parameter | Description |
|-----------|-------------|
| `--samplesheet` | CSV with sample information ([format](samplesheet.md)) |
| `--ref` | Reference genome FASTA (indexed) |

## General Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--outdir` | `./results` | Output directory |
| `--targets` | | Targets for every row whose `targets` is empty. With neither, an `XS1` or `XS2` row uses krewlyzer's bundled targets for `--genome`, and stops the run at its check on hg38, where none are bundled; a `WGS` row, or one with no assay, runs without targets. One that does not exist stops the run at launch, unless `--skip_target_regions` |
| `--genome` | `hg19` | Genome build: `hg19`, `GRCh37`, `hg38` or `GRCh38` (the enum in `nextflow_schema.json`). Anything else stops the run at launch |
| `--threads` | `8` | Threads per process |
| `--verbose` | `false` | Enable verbose logging |
| `--silent` | `false` | Suppress progress bars. Read only by tool-level `region-mds` |

## Mode Selection

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--use_runall` | `true` | `true` = unified `run-all` (default), `false` = tool-level subworkflow: one task per tool, no completion marker yet ([Outputs](outputs.md#tool-level-mode-use_runall-false)) |

## PON Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--pon_model` | | PON for every row whose `pon` is empty. With neither, krewlyzer uses its bundled PON for the row's assay, `--pon_variant` and `--genome`; one is bundled only for `XS1` and `XS2` on GRCh37 (`hg19`), so any other row with neither runs unscored if its targets resolve. None are bundled for hg38 either: an `XS1` or `XS2` row there needs its own `targets` or `--targets`, or its check stops the run; with them it runs unscored, which its check says only in the check task's output. Each setting a row with a `bam` or a `bed` runs with, its assay, its PON and its targets, is checked once with `krewlyzer check-pon` before any sample starts, under `--skip_pon` too; a refusal of any one stops the whole run with the reason. A bundled PON is refused on every run until it is rebuilt: it records no digest of its targets |
| `--pon_variant` | `all_unique` | PON variant: `all_unique` or `duplex` |
| `--skip_pon` | `false` | Skip PON z-score normalization. Overrides every PON source: the samplesheet's `pon` column, the assay's bundled PON and `--pon_model` are all ignored, and no PON is checked or validated. Each row's targets are still checked before any sample starts, as each sample resolves them unscored: targets that cannot be resolved stop the run. |

## Panel & WPS Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--wps_anchors` | | WPS anchors BED, in place of the bundled genome-wide one. One that does not exist stops the run at launch |
| `--wps_background` | | Custom WPS background Alu BED (auto-loaded if not set). One that does not exist stops the run at launch |

## Filter & Algorithm Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--mapq` | `20` | Minimum mapping quality |
| `--minlen` | `65` | Minimum fragment length |
| `--maxlen` | `1000` | Maximum fragment length |
| `--min_baseq` | `20` | Minimum base quality for mFSD variant calling |
| `--duplex` | `true` | Enable duplex weighting for mFSD (graceful fallback) |
| `--skip_duplicates` | `true` | Skip duplicate reads |
| `--require_proper_pair` | `false` | Require proper pairs (disable for duplex BAMs). `false` passes `--no-require-proper-pair` to run-all and to tool-level `extract`, `motif` and `mfsd`; `true` passes nothing, so each tool keeps its own default, which is to require them (before this release, tool-level mFSD never applied it) |
| `--exclude_regions` | | BED file of regions to exclude |

None of these read filters reaches UXM, which reads the bisulfite BAM with its own fixed filters
(see [UXM](../features/methylation/uxm.md#what-krewlyzer-counts)).

## Feature Toggles

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--no_tfbs` | `false` | Disable TFBS region entropy |
| `--no_atac` | `false` | Disable ATAC region entropy |
| `--skip_target_regions` | `false` | Force WGS mode. Overrides every targets source: the samplesheet's `targets` column, the assay's bundled targets and `--targets` are all ignored. |
| `--disable_e1_aggregation` | `false` | Skip E1-only FSC aggregation |
| `--region_mds_e1_only` | `false` | Run region-MDS on E1 (first exon) only |

## Output Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--generate_json` | `true` | Generate unified `features.json` for ML pipelines |
| `--fragment_export` | `false` | Also write `{sample}.fragments.parquet`, a row for each fragment of the BED ([The Fragments File](../features/core/extract.md#the-fragments-file)). In both modes. As sensitive as the BAM |
| `--output_format` | `parquet` | Feature output format: `tsv`, `parquet`, or `both`; any other value is read as `tsv`. **Default changed from `tsv` in 0.9.0.** WPS outputs are always Parquet regardless of this setting. |
| `--compress_tsv` | `false` | Gzip-compress all TSV outputs (`.tsv.gz`). Applies only when `output_format` is `tsv` or `both`. Maps to the `--compress` flag in the Python CLI. |
| `--strict_validation` | `false` | Fail a sample's run-all task when its output violates the contract. The report and fingerprint are still written, but a failed task passes nothing on. Where a failed task is ignored, as the institutional profile does after its retries, the run goes on and the cohort check reports the sample under `EXPECTED.NO_FINGERPRINT`; under `local` or `slurm` the run stops at that sample. The cohort check itself only reports, with or without this flag. |
| `--validate_min_samples` | `3` | Minimum samples before cross-sample degeneracy checks are meaningful. Below this the cohort step reports SKIP, never PASS. |
| `--gc_correct` | `true` | Apply GC bias correction. `false` passes `--no-gc-correct` to run-all, or in tool-level mode (`--use_runall false`) to `extract` and every tool that takes it: no factor table is fitted and no table is corrected, mFSD included. A PON's baselines are GC-corrected, and an assay loads its bundled PON unasked, so `false` without `--skip_pon` stops the pipeline at launch, for a run with no PON too. |
| `--queue_size` | `100` | `FILTER_MAF` runs at most half this many tasks at once. Give it on the command line or in a `-params-file`: a `-c` config's value does not reach it. The executor's limit is `-qs` (default 100). |
| `--partition` | `null` | Partition for `run-all` tasks (their retries go to `--long_partition` when it is set). The institutional profile reads it too, for the other tasks |
| `--long_partition` | `null` | Partition for **retried** `run-all` tasks whose grown time request no longer fits the shortest partition in `--partition`. See below. |

### `--long_partition` and partition lists

A retry asks for more time than the attempt before it — 2h, then 4h, then 6h.
On a scheduler configured `EnforcePartLimits = ALL`, a **partition list enforces
the intersection of the limits while offering the union of the nodes**. Passing
`--partition short,long` therefore caps every request at the *short* partition's
limit, and a 4h retry is not rerouted to the long partition — it is refused
before it queues:

```
allocation failure: Requested time limit is invalid (missing or exceeds some limit)
```

The effect is that any task needing a second attempt fails to submit, three
times, and is then dropped by the retry policy's fallback.

Set `--long_partition` to a partition whose limit covers the grown request and
retries go there instead:

```bash
--partition "short_queue,long_queue" --long_partition long_queue
```

Leave it unset and nothing changes: attempt 1 and every retry use `--partition`
as given. Check your scheduler with `scontrol show config | grep -i
EnforcePartLimits` — under `ANY` this does not apply.

!!! warning "Selecting `tsv` produces a cohort the downstream consumer cannot read"
    kreview reads **Parquet only**. A tsv-only run additionally **skips output
    validation**, because the contract describes the Parquet surface.

    Both failures are silent: every reader downstream swallows exceptions and
    yields an empty feature dict, so a cohort produced with the default simply
    does not appear — no error, no warning, no missing-file complaint.

    This is why the default changed to `parquet` in 0.9.0. Set `tsv` or
    `both` only when you need the text tables; the pipeline logs a warning at
    start whenever the selection is anything but `parquet` or `both`.

## See Also

- [Samplesheet Format](samplesheet.md)
- [CLI Parameters](../cli/run-all.md)
- [Pipeline Outputs](outputs.md)

---

# FILE: docs/nextflow/samplesheet.md

# Samplesheet Format

The Nextflow pipeline accepts a CSV samplesheet with the following columns:

## Columns

```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
```

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `sample` | TEXT | ✓ | Sample identifier, one row per sample |
| `bam` | PATH | run-all | WGS/Panel BAM file (all_unique for panels) |
| `mfsd_bam` | PATH | | Duplex BAM for mFSD (falls back to `bam` if empty) |
| `meth_bam` | PATH | | Bisulfite BAM for UXM |
| `vcf` | PATH | | VCF for mFSD, used when `maf` is empty |
| `bed` | PATH | | Pre-extracted `.bed.gz`, read in tool-level mode when `bam` is empty |
| `maf` | PATH | | MAF for mFSD (takes precedence over `vcf`) |
| `single_sample_maf` | BOOL | | Skip MAF filtering if `true` |
| `assay` | TEXT | | Assay code: `XS1`, `XS2`, `WGS`, in any case; empty for another panel, with `pon` and `targets` |
| `pon` | PATH | | Sample-specific PON (overrides assay) |
| `targets` | PATH | | Sample-specific targets (overrides assay) |

## Input Logic

A row runs the tools its columns name. Run-all mode (`use_runall`, the
default) reads every feature from a BAM, so a row without a `bam` runs only in
tool-level mode.

| Row has | Run-all mode | Tool-level mode |
|---------|--------------|-----------------|
| `bam` | Extract, then every feature | Extract, then each tool |
| `bam` + `vcf`/`maf` | + mFSD | + mFSD |
| `bam` + `mfsd_bam` + `vcf`/`maf` | + mFSD on the duplex BAM | + mFSD on the duplex BAM |
| `bam` + `meth_bam` | + UXM | + UXM |
| `bed` | Refused | FSC, FSR, FSD, WPS, OCF, region entropy |
| `bed` + `meth_bam` | Refused | The six above + UXM |
| `meth_bam` | Refused | UXM |
| `mfsd_bam` + `vcf`/`maf` | Refused | mFSD |

A row with both `bam` and `bed` extracts the BAM and ignores the BED, with a
warning in the log naming the sample.

A `bed` row is not extracted, so its tools correct for GC with the factor
tables `krewlyzer extract` wrote beside that BED; a linked BED is read with the
tables beside the file it links to. Without them each tool logs a warning and
runs without GC correction. `--gc_correct false` turns the correction off in
`fsc`, `fsr`, `ocf` and `wps`, as it does for a BAM row
([Outputs](outputs.md#tool-level-mode-use_runall-false)).

### Rows the pipeline refuses

The samplesheet is checked before any task starts. A row the pipeline cannot
run stops the run with one error that names every such row by its line:

- a header naming a column not listed above: a misspelled column (`methbam`)
  would be read as absent, and its tool would never run;
- a header naming a column twice, of which each row would keep only the
  last value;
- a second header line, as two samplesheets joined end to end would leave;
- a row with more or fewer fields than the header. Give every row all of
  the header's fields, empty ones included: a value could otherwise be read
  into the wrong column;
- a row with no `sample`, or a sample on a second row (give each sample one
  row, holding all its inputs);
- in run-all mode, a row without a `bam`. To run it, give `--use_runall false`;
- a row with nothing to run: no `bam`, `bed` or `meth_bam`, and no `mfsd_bam`
  with a `vcf` or `maf`;
- a row with a `vcf` or `maf` and neither a `bam` nor an `mfsd_bam` for mFSD
  to read;
- an `assay` other than `XS1`, `XS2` or `WGS`. Case is ignored (`xs1` is
  `XS1`); a row for another panel leaves `assay` empty and gives its `pon`
  and `targets`;
- a path the row reads that does not exist, or a BAM it reads with no index
  beside it (`x.bam.bai` or `x.bai`; make one with `samtools index`; a `.csi`
  is not used);
- a `--targets`, `--wps_anchors` or `--wps_background` that does not exist;
- a samplesheet with no rows.

A row reads its `bam`, `meth_bam` and `maf`; its `mfsd_bam` when it has a
`maf` or `vcf`; its `vcf` when it has no `maf`; its `bed` when it has no
`bam`; and its `pon` and `targets` when it has a `bam` or `bed`, unless
`--skip_pon` or `--skip_target_regions` skips them. A path it does not read
may be missing: a `vcf` beside a `maf`, a `bed` beside a `bam` and an
`mfsd_bam` with no `maf` or `vcf` are ignored, with a warning, and not
staged. Each path is looked up once, when the run starts, and each BAM's
index is staged beside it.

A header refused for its columns is reported alone: no row under it can be
read, so the rows are checked once the header is fixed. A row refused for
its shape or content is not checked for its paths, which may be misread.

A line whose first field starts with `#` is a comment, and a line of empty
fields is skipped; neither is a row, and either may come before the header,
which is the first line that is a row. Spaces around a value are removed, so
`XS1 ` is read as `XS1`.

### Variants for mFSD

mFSD reads one variant file per sample, in both `--use_runall true` and
tool-level mode:

- **`maf`**: filtered to the sample's `Tumor_Sample_Barcode` rows, unless
  `single_sample_maf` is `true`.
- **`vcf`**: used as given, every record. The pipeline does not filter a VCF
  by sample, so give each row a VCF of that sample's calls.
- **Both set**: the MAF is used and the VCF is ignored, with a warning in the
  log naming the sample.
- **Neither set**: run-all receives a header-only placeholder MAF and records
  `mfsd_status=no_variants` in `{sample}.metadata`; tool-level mode skips the
  mFSD process.

The file type is detected from the extension: `.vcf` or `.vcf.gz` is read as
VCF, anything else as MAF. Either may be gzipped (bgzip included); compression
is recognised from the file's contents.

## Assay Resolution

A row's PON is its `pon`, else `--pon_model`. With neither, krewlyzer uses its bundled PON for
the row's assay, `--pon_variant` and `--genome`. One is bundled only for `XS1` and `XS2` on
GRCh37 (`--genome hg19` or `GRCh37`), so any other row with neither runs unscored if its targets
resolve: a `WGS` row is checked only when it has targets, its own or `--targets`, and then for
those alone, and an `XS1` or `XS2` row on hg38, where no targets are bundled either, needs its
own `targets` or `--targets`, or its check stops the run; with them it runs unscored, which its
check says only in the check task's output.
A row's targets are its `targets`, else `--targets`. With neither, an `XS1` or `XS2` row uses
krewlyzer's bundled targets for `--genome`, and stops the run at its check on hg38, where none are
bundled; a `WGS` row, or one with no assay, runs without targets. Each
setting a row with a `bam` or a `bed` runs with, its assay, its PON and its targets, is checked
once before any sample starts, under `--skip_pon` too, and a PON built on other targets than the
row's, or targets that cannot be resolved, stop the run.

| Assay | Bundled PON (GRCh37, `--pon_variant all_unique`) | Bundled targets (GRCh37) | Genes |
|-------|-----|---------|:-----:|
| `XS1` | `xs1.all_unique.pon.parquet` | `xs1.targets.bed.gz` | 128 |
| `XS2` | `xs2.all_unique.pon.parquet` | `xs2.targets.bed.gz` | 146 |
| `WGS` | None | None | - |

The bundled PONs record no targets digest, so until they are rebuilt each is refused, and a row
that resolves one (an `XS1` or `XS2` row on GRCh37 with no `pon` of its own and no `--pon_model`)
stops the run at its check, before any sample starts. Meanwhile, `--skip_pon` writes its features
unscored; to score them, name a PON built with this version on the row's targets. Container runs
use the last release's image, which has no `check-pon`, so until the next release a container run
with a PON, an assay or targets stops at the check, under `--skip_pon` too.

## Example

```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
# MSK-ACCESS V1 samples (auto-resolve PON/targets)
ACCESS_001,/data/sample1.bam,,,,,,,XS1,,
ACCESS_002,/data/sample2.bam,,,,,/data/cohort.maf,false,XS2,,

# MSK-ACCESS V2 with duplex BAM for mFSD
ACCESS_V2,/data/sample.all_unique.bam,/data/sample.duplex.bam,,,,maf.tsv,true,XS2,,

# WGS (no targets)
WGS_001,/data/wgs.bam,,,/data/wgs.vcf,,,,WGS,,

# Custom PON/targets
CUSTOM,/data/custom.bam,,,,,,,,/data/custom.pon.parquet,/data/custom.bed
```

---

# FILE: docs/reference/architecture.md

# Architecture

Krewlyzer uses a hybrid Python/Rust architecture for optimal performance and usability.

## Overview

```mermaid
flowchart TB
    subgraph CLI["Python CLI (Typer)"]
        cli[krewlyzer CLI]
        wrapper[wrapper.py]
    end
    
    subgraph Python["Python Layer"]
        extract[extract.py]
        motif[motif.py]
        fsc[fsc.py]
        fsr[fsr.py]
        wps[wps.py]
        ocf[ocf.py]
        mfsd[mfsd.py]
        uxm[uxm.py]
        region_mds[region_mds.py]
    end
    
    subgraph Rust["Rust Core (_core)"]
        lib[lib.rs]
        extract_motif[extract_motif.rs]
        motif_utils[motif_utils.rs]
        region_mds_rs[region_mds.rs]
        pipeline[pipeline.rs]
        gc[gc_correction.rs]
        pon[pon_model.rs]
        engine[engine.rs]
    end
    
    cli --> wrapper
    wrapper --> Python
    Python --> Rust
```

---

## Rust Core (`krewlyzer._core`)

The performance-critical functions are implemented in Rust and exposed to Python via [PyO3](https://pyo3.rs/).

### Module Structure

| Module | Size | Purpose |
|--------|------|---------|
| `lib.rs` | 4KB | PyO3 module definition, thread config |
| `bed.rs` | 4KB | **BGZF-first file reader** - auto-detects BGZF vs gzip |
| `fragment.rs` | 17KB | One fragment, joined from both its reads, and where a read places it: the span rule, and the 3 bases Marianas trims, which extraction, region MDS and mFSD share |
| `intervals.rs` | 5KB | The one overlap rule, a sorted search, for the targets and the blacklist |
| `region_file.rs` | 10KB | The one reader of a targets file and a blacklist, and what one read of it gave: path, bytes and intervals |
| `targets.rs` | 8KB | `Targets`: the one on-target check every route uses, and a digest of the intervals |
| `blacklist.rs` | 3KB | `Blacklist`: the regions a run leaves out, and the digest of the file |
| `extract_motif.rs` | 37KB | BAM parsing, fragment extraction and motif counting from `fragment.rs`'s records |
| `motif_utils.rs` | 4KB | Shared 4-mer encoding and MDS calculation |
| `region_mds.rs` | 18KB | Per-region MDS analysis (Helzer et al.) |
| `region_entropy.rs` | 15KB | TFBS/ATAC region entropy with panel support |
| `pipeline.rs` | 10KB | Unified FSC/FSD/WPS/OCF pipeline |
| `fsc.rs` | 11KB | Fragment size coverage by bins |
| `fsd.rs` | 7KB | Size distribution per arm |
| `wps.rs` | 18KB | Windowed protection score |
| `ocf.rs` | 10KB | Orientation-aware fragmentation |
| `mfsd.rs` | 35KB | Mutant fragment size analysis |
| `gc_correction.rs` | 20KB | LOESS-based GC bias correction |
| `pon_model.rs` | 7KB | PON model loading and hybrid correction |
| `gc_reference.rs` | 20KB | Pre-computed GC reference generation |
| `filters.rs` | 3KB | Which reads extraction uses |
| `pon_builder.rs` | 15KB | PON model construction |
| `uxm.rs` | 12KB | Fragment-level methylation (UXM) |

### One Reader for Every Input File (`bed.rs`)

`get_reader()` opens every BED, fragment file, GC correction factor table, GC reference regions
file and mFSD variant file the Rust core reads:

```mermaid
flowchart LR
    A["input file"] --> B{"First bytes"}
    B -->|"BGZF"| C{"End-of-file marker?"}
    C -->|Yes| D["noodles::bgzf::Reader"]
    C -->|No| X["Error: cut short"]
    B -->|"other gzip"| E["flate2::MultiGzDecoder"]
    B -->|"not gzip, named .gz"| Y["Error: not gzip"]
    B -->|"not gzip"| F["plain text"]
    D --> G["BufReader"]
    E --> G
    F --> G
```

- **Compression from the content, not the name**: Nextflow stages an input under the name a
  samplesheet gives it.
- **BGZF must be whole**: a file cut between two blocks decompresses without an error, so its
  missing end-of-file marker is the only sign the rest is gone (`bgzip -t` only warns).
- **Every gzip member**: `MultiGzDecoder`, not `GzDecoder`, which stops after the first member and
  would drop the rest of a bgzip file.
- **A `.gz` that is not gzip** (0 bytes, or an unfetched Git LFS pointer) is an error, not a file
  of no lines.
- **Errors name the file by its name alone**: its folders are named for the sample.
- **Damage further in** (a block that cannot be decoded, a line that is not UTF-8) is an error
  from the reader when it is reached; every caller passes it on.

The file must be seekable: a pipe or FIFO is an error.

The targets file and the blacklist are read whole, once, by `region_file.rs`, which decodes what it
read with the same rules (`reader_over()`).

### Shared Utilities: `motif_utils.rs`

The `motif_utils.rs` module provides shared DNA sequence manipulation functions used across multiple feature modules:

| Function | Signature | Description |
|----------|-----------|-------------|
| `reverse_complement` | `fn(seq: &[u8]) -> Vec<u8>` | Reverses and complements DNA sequence (A↔T, G↔C) |
| `kmer4_to_index` | `fn(kmer: &[u8]) -> Option<usize>` | Converts 4-mer to index 0-255 using 2-bit encoding |
| `calculate_mds` | `fn(counts: &[u64; 256]) -> f64` | Shannon entropy of 4-mer histogram, normalized to [0,1] |
| `calculate_gc` | `fn(seq: &[u8]) -> f64` | GC content as fraction of valid ACGT bases |

**Used by:**
- `extract_motif.rs` - Global MDS calculation from BAM
- `region_mds.rs` - Per-gene MDS at exon boundaries

**Example usage (Rust):**
```rust
use crate::motif_utils::{kmer4_to_index, calculate_mds};

// Count 4-mers
let mut counts = [0u64; 256];
if let Some(idx) = kmer4_to_index(b"ACGT") {
    counts[idx] += 1;
}

// Calculate MDS
let mds = calculate_mds(&counts);  // Range: 0.0 (uniform) to 1.0 (max diversity)
```

### Key Functions Exposed

```python
from krewlyzer import _core

# Thread configuration
_core.configure_threads(num_threads=8)

# Fragment extraction
_core.extract_motif.process_bam_parallel(
    bam_path, reference_path, filters, ...
)

# Unified pipeline
_core.run_unified_pipeline(
    bed_path, correction_input_path,
    fsc_bins, fsc_output,
    wps_regions, wps_output, wps_panel_output,
    wps_background_regions, wps_background_output, wps_empty,
    fsd_arms, fsd_output,
    ocf_regions, ocf_output,
    targets,
    output_format, compress, silent
)

# GC correction
_core.gc.compute_and_write_gc_factors(...)
```

### run_unified_pipeline Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `bed_path` | PathBuf | Input .bed.gz file path |
| `correction_input_path` | Option<PathBuf> | The GC factor table extraction wrote beside the BED, any format (`None`: uncorrected; the pipeline fits none) |
| `fsc_bins` | Option<PathBuf> | FSC/FSR bins BED |
| `fsc_output` | Option<PathBuf> | FSC output TSV path |
| `wps_regions` | Option<PathBuf> | WPS foreground anchors BED |
| `wps_output` | Option<PathBuf> | WPS foreground output parquet: with targets, the off-target fragments over the anchors no target is within reach of |
| `wps_panel_output` | Option<PathBuf> | With targets, the on-target fragments over the rest |
| `wps_background_regions` | Option<PathBuf> | WPS background (Alu) BED |
| `wps_background_output` | Option<PathBuf> | WPS background output parquet |
| `wps_empty` | bool | Include empty WPS regions |
| `fsd_arms` | Option<PathBuf> | Chromosome arms BED for FSD |
| `fsd_output` | Option<PathBuf> | FSD output TSV path |
| `ocf_regions` | Option<PathBuf> | Open chromatin regions for OCF |
| `ocf_output` | Option<PathBuf> | OCF output directory |
| `targets` | Option<Targets> | The panel's targets, as `_core.Targets.read(path)` gives them (on/off split; `None`: WGS) |
| `silent` | bool | Suppress progress output |

---

## Python Layer

The Python layer provides:

1. **CLI Interface** (`cli.py`) - Typer-based commands
2. **Orchestration** (`wrapper.py`) - run-all coordination
3. **Asset Management** (`assets.py`) - Bundled data files
4. **Feature Modules** - Per-tool logic (`fsc.py`, `fsr.py`, etc.)
5. **PON Integration** (`pon/`) - Model loading and building
6. **Core Utilities** (`core/`) - Shared helpers

### Core Module (`core/`)

| File | Purpose |
|------|---------|
| `sample_processor.py` | **Unified BAM extraction** - `extract_sample()`, `write_motif_tables()`, `write_extraction_outputs()` |
| `unified_processor.py` | **Central feature runner** - single-pass FSC/FSR/FSD/WPS/OCF via `run_features()` |
| `asset_resolution.py` | **Centralized asset resolution** - `resolve_target_regions()`, `resolve_pon_model()` for auto-loading |
| `logging.py` | **Logging utilities** - `log_startup_banner()`, `ResolvedAsset` dataclass |
| `gc_assets.py` | Centralized GC asset resolution |
| `fsc_processor.py` | FSC z-score computation |
| `fsr_processor.py` | FSR ratio calculation |
| `wps_processor.py` | WPS post-processing |
| `motif_processor.py` | Motif file writing (EDM, BPM, MDS) |
| `gene_bed.py` | Gene BED parsing for FSC gene aggregation |
| `feature_serializer.py` | Unified JSON output generation |

> **Architecture Note**: 
> - `sample_processor.py` provides `extract_sample()` for unified BAM extraction used by `extract.py`, `motif.py`, `wrapper.py`, and `build-pon`. It takes the targets and the blacklist its caller read (`resolve_target_regions`, `resolve_exclude_regions`), never a path; `blacklist=None` means none applied, recorded as `filters_blacklist_sha256=""`
> - `unified_processor.py` provides `run_features()` for unified feature extraction used by all CLI tools and `wrapper.py`

### Recent Improvements (2024-2025)

| Change | Files | Benefit |
|--------|-------|---------|
| **Unified Extraction** | `core/sample_processor.py` | Single `extract_sample()` for all BAM extraction, ~150 lines reduced |
| **Unified Processor** | `core/unified_processor.py` | Single entry point for all features, ~350 lines reduced |
| **GC Asset Helper** | `core/gc_assets.py` | Eliminated 100+ lines duplication |
| **Dual WPS Output** | `wps.py`, `wrapper.py` | Panel + genome-wide WPS |
| **JSON Serializer** | `core/feature_serializer.py` | Unified ML output |
| **Assay Support** | `assets.py`, `wrapper.py` | MSK-ACCESS v1/v2 auto-resolution |

---

## Asset Management

The `AssetManager` class in `assets.py` provides centralized resolution of bundled data files based on genome build.

### Initialization

```python
from krewlyzer.assets import AssetManager

assets = AssetManager("hg19")  # or "hg38", "GRCh37", "GRCh38"
print(assets.genome_dir)       # "GRCh37"
print(assets.file_prefix)      # "hg19"
```

### Asset Properties

| Property | Path Pattern | Used By |
|----------|--------------|---------|
| `bins_100kb` | `ChromosomeBins/{genome}/{prefix}_window_100kb.bed.gz` | FSC, FSR |
| `arms` | `ChromosomeArms/{genome}/{prefix}.arms.bed.gz` | FSD |
| `wps_anchors` | `WpsAnchors/{genome}/{prefix}.wps_anchors.bed.gz` | WPS |
| `wps_background` | `WpsBackground/{genome}/{prefix}.alu_consensus.bed.gz` | WPS |
| `ocf_regions` | `OpenChromatinRegion/{genome}/7specificTissue.all.OC.bed.gz` | OCF |
| `gc_ref` | `gc/{genome}/ref_genome_GC_{prefix}.parquet` | GC correction |
| `valid_regions` | `gc/{genome}/valid_regions_{prefix}.bed.gz` | Building the GC reference (`gc_ref` is built from it); correction does not read it |
| `not_unique` | `gc/{genome}/{prefix}.not_unique.bed.gz` | GC model, off target: left out of a whole genome |
| `gc_mask(assay)` | `gc/{genome}/{assay}.gc_mask.bed.gz` | GC model, off target: left out of a panel (XS1 and XS2, hg19) |
| `gc_expected(assay)` | `gc/{genome}/{prefix}.{assay}.gc_expected.parquet` | GC model, off target: the counted windows, `wgs` for a whole genome (hg19) |
| `exclude_regions` | `exclude-regions/{genome}/{prefix}-blacklist.v2.bed.gz` | Extract |

### Assay-Specific Assets

For MSK-ACCESS panels, `AssetManager` provides assay-aware resolution:

```python
# Get panel targets
xs2_targets = assets.get_targets("xs2")
# → targets/GRCh37/xs2.targets.bed

# Get panel PON
xs2_pon = assets.get_pon("xs2")
# → pon/GRCh37/xs2.all_unique.pon.parquet
```

### Auto-Loading with `--assay`

All CLI tools support auto-loading bundled assets via `--assay`:

```bash
# Auto-loads PON and target regions for xs2
krewlyzer run-all -i sample.bam -o out/ --assay xs2
```

Asset resolution follows this priority:
1. **Explicit path** (`--target-regions`, `--pon-model`) - highest
2. **Skip flag** (`--skip-target-regions`, `--skip-pon`)
3. **Bundled asset** (auto-loaded from `--assay`)
4. **None** - WGS mode (`--assay wgs`, or no `--assay`). A named assay whose
   bundled targets are missing is an error, not WGS

| Assay | Target Genes | PON |
|-------|:------------:|:---:|
| `xs1` (MSK-ACCESS v1) | 128 | ✓ |
| `xs2` (MSK-ACCESS v2) | 146 | ✓ |

### Data Folder Structure

```
data/
├── ChromosomeArms/{GRCh37,GRCh38}/
├── ChromosomeBins/{GRCh37,GRCh38}/
├── WpsAnchors/{GRCh37,GRCh38}/
│   └── {hg19,hg38}.wps_anchors.bed.gz    # Genome-wide
├── WpsBackground/{GRCh37,GRCh38}/
├── OpenChromatinRegion/{GRCh37}/          # hg19 only
├── gc/{GRCh37,GRCh38}/
├── genes/{GRCh37}/                         # Gene BEDs per assay
├── targets/{GRCh37}/                       # Target BEDs per assay
└── pon/{GRCh37}/                           # Pre-built PON models
```

---

## Python vs Rust Responsibilities

### By Feature

| Feature | Rust (Fast Path) | Python (Orchestration) |
|---------|------------------|------------------------|
| **Extract** | BAM parsing, fragment filtering, BED writing | File I/O orchestration |
| **Motif** | k-mer counting, GC observation | File writing, MDS calculation |
| **FSC** | Fragment counting per bin, GC correction | PON z-score overlay |
| **FSR** | Fragment ratio calculation | PON z-score overlay |
| **FSD** | Size histogram per arm, on/off-target split | PON log-ratio normalization |
| **WPS** | Protection score, Savitzky-Golay, FFT, NRL | PON z-score subtraction |
| **OCF** | Strand asymmetry calculation | PON z-score overlay |
| **mFSD** | Variant-level size profiles | Output formatting |
| **UXM** | Methylation state extraction | Output formatting |

### By Operation Type

| Operation | Language | File |
|-----------|----------|------|
| BAM reading | **Rust** | `extract_motif.rs` |
| Fragment extraction | **Rust** | `extract_motif.rs` |
| Target region intersection | **Rust** | `fsd.rs`, `extract_motif.rs` |
| GC observation collection | **Rust** | `extract_motif.rs` |
| GC LOESS fitting | **Rust** | `gc_correction.rs` |
| Correction factor application | **Rust** | Consumers in `pipeline.rs` |
| FSC/FSD/WPS/OCF counting | **Rust** | `pipeline.rs` |
| Savitzky-Golay smoothing | **Rust** | `wps.rs` |
| FFT periodicity (NRL) | **Rust** | `wps.rs` |
| PON z-score (FSD, WPS, OCF, TFBS/ATAC) | **Rust** | `fsd.rs`, `wps.rs`, `ocf.rs`, `region_entropy.rs` |
| Gene FSC aggregation | **Rust** | `fsc.rs` |
| PON baseline loading | **Rust** | via Parquet in z-score functions |
| PON building | **Python** | `pon/build.py` |
| File I/O coordination | **Python** | `wrapper.py`, feature modules |
| CLI parsing | **Python** | `cli.py`, Typer |

### Completed Rust Migrations ✅

| Component | Function | Speedup |
|-----------|----------|:-------:|
| FSD log-ratio normalization | `fsd.apply_pon_logratio` | 10-50x |
| WPS PON z-score subtraction | `wps.apply_pon_zscore` | 5-20x |
| GC bias aggregation | `pon_builder.compute_gc_bias_model` | 3-10x |
| FSD baseline aggregation | `pon_builder.compute_fsd_baseline` | 3-10x |
| WPS baseline aggregation | `pon_builder.compute_wps_baseline` | 3-10x |
| OCF PON z-score | `ocf.apply_pon_zscore` | 5-20x |
| TFBS/ATAC PON z-score | `region_entropy.apply_pon_zscore` | 5-20x |
| Gene FSC aggregation | `fsc.aggregate_by_gene` | 3-10x |

### Rust-First Fallback Strategy

All performance-critical functions use **Rust-first with Python fallback**:

```python
# Pattern used in fsd_processor.py, wps_processor.py, build.py
try:
    from krewlyzer import _core
    result = _core.module.function(args)  # Rust (10-50x faster)
    if result:
        return result
except Exception as e:
    logger.debug(f"Rust failed: {e}")

# Python fallback (slower but always available)
return python_implementation(args)
```

**Benefits**:
- ✅ **Performance**: Rust path is 3-50x faster
- ✅ **Reliability**: Python fallback if Rust extension fails
- ✅ **Debugging**: Python code is easier to step through
- ✅ **Accuracy**: Both paths produce identical results

### Execution Flow

```mermaid
flowchart TB
    subgraph "1. CLI Layer"
        CLI["krewlyzer run-all"]
        CLI --> WRAPPER["wrapper.py"]
    end
    
    subgraph "2. Asset Resolution"
        WRAPPER --> ASSETS["AssetManager(genome)"]
        ASSETS --> |"bins_100kb, arms, wps_anchors..."| CONFIG["Tool Configuration"]
    end
    
    subgraph "3. Extraction (Rust)"
        CONFIG --> EXTRACT["_core.extract_motif.process_bam_parallel()"]
        EXTRACT --> BED["sample.bed.gz"]
        EXTRACT --> MOTIF["EndMotif.tsv, MDS.tsv"]
        EXTRACT --> GC_OBS["GC observations"]
    end
    
    subgraph "4. GC Correction (Rust)"
        GC_OBS --> GC_LOESS["_core.gc.compute_gc_factors()"]
        GC_LOESS --> GC_FACTORS["correction_factors.tsv"]
    end
    
    subgraph "5. Unified Pipeline (Rust)"
        BED --> UNIFIED["_core.run_unified_pipeline()"]
        GC_FACTORS --> UNIFIED
        UNIFIED --> FSC_RAW["fsc_counts.tsv"]
        UNIFIED --> FSD_RAW["FSD.tsv"]
        UNIFIED --> WPS_RAW["WPS.parquet"]
        UNIFIED --> OCF_RAW["OCF.tsv"]
    end
    
    subgraph "6. Post-Processing (Python)"
        FSC_RAW --> FSC_PROC["fsc_processor.py"]
        FSC_RAW --> FSR_PROC["fsr_processor.py"]
        FSD_RAW --> FSD_PROC["fsd_processor.py"]
        WPS_RAW --> WPS_PROC["wps_processor.py"]
        
        PON["PON Model"] --> FSC_PROC & FSR_PROC & FSD_PROC & WPS_PROC
        
        FSC_PROC --> FSC_OUT["FSC.tsv (z-scores)"]
        FSR_PROC --> FSR_OUT["FSR.tsv (ratios)"]
        FSD_PROC --> FSD_OUT["FSD.tsv (logR)"]
        WPS_PROC --> WPS_OUT["WPS.parquet (smoothed)"]
    end
```

**Key Points:**

1. **Single BAM Read**: Extraction reads BAM once, outputs BED.gz + motifs
2. **GC Correction First**: LOESS-based correction computed before features
3. **Single BED Pass**: `run_unified_pipeline()` processes BED.gz once for all features
4. **Python Post-processing**: PON normalization and z-scores added in Python
5. **Parallel Features**: FSC, FSD, WPS, OCF computed simultaneously in Rust

---

## Performance Characteristics

| Operation | Engine | Parallelism |
|-----------|--------|-------------|
| BAM reading | Rust (htslib) | Multi-threaded |
| Fragment extraction | Rust | Rayon parallel |
| Motif counting | Rust | Rayon parallel |
| FSC/FSD/WPS/OCF | Rust pipeline | Single-pass I/O |
| GC correction | Rust LOESS | Per-fragment-type |
| mFSD | Rust | Per-variant parallel |
| UXM | Rust | Per-region parallel |

### Speedup vs Pure Python

- **3-4x faster** for large BAM files (>100M reads)
- **Single-pass I/O** for unified pipeline (vs 4 separate passes)
- **Rayon parallelism** scales with CPU cores

---

## Building from Source

### Requirements

- Python 3.10+
- Rust toolchain (via [rustup](https://rustup.rs/))
- C compiler (clang recommended)
- htslib development headers

### Build Steps

```bash
# Clone and enter
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer

# Create environment
uv venv .venv && source .venv/bin/activate

# Build Rust extension
cd rust && maturin develop --release
cd ..

# Install Python package
uv pip install -e ".[dev,test]"

# Verify
python -c "from krewlyzer import _core; print(_core.version())"
```

---

## Extending Krewlyzer

### Adding a New Rust Function

1. Add function in `rust/src/mymodule.rs`
2. Export via PyO3 in `rust/src/lib.rs`
3. Call from Python: `_core.mymodule.my_function(...)`

### Adding a New Feature Tool

1. Create `src/krewlyzer/myfeature.py`
2. Add CLI command in `src/krewlyzer/cli.py`
3. Optionally add to `wrapper.py` for run-all integration

---

# FILE: docs/reference/glossary.md

# Glossary

Quick reference for terminology used throughout Krewlyzer documentation.

---

## Biological Terms

### DNA & Chromatin

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **cfDNA** | DNA floating in blood | Cell-free DNA - short DNA fragments released from dying cells into the bloodstream |
| **ctDNA** | Tumor DNA in blood | Circulating tumor DNA - the fraction of cfDNA originating from cancer cells |
| **Nucleosome** | DNA packaging unit | Histone octamer with ~147bp of DNA wrapped around it; the fundamental unit of chromatin |
| **Chromatin** | DNA + proteins | The complex of DNA and histone proteins that makes up chromosomes |
| **Linker DNA** | DNA between spools | The ~20bp of DNA connecting adjacent nucleosomes |
| **Mono-nucleosomal** | One wrapped loop | Fragment derived from a single nucleosome (~145-180bp) |
| **Di-nucleosomal** | Two wrapped loops | Fragment spanning two nucleosomes (~300-340bp) |

### Fragment Characteristics

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **Fragment** | One piece of DNA | A single cfDNA molecule with defined start and end positions |
| **Fragment length** | DNA piece size | The number of base pairs from the 5' end to 3' end of a fragment |
| **End motif** | Cutting pattern | The 4-nucleotide sequence at the 5' end of a fragment |
| **Breakpoint motif** | Internal cut | The sequence context where a fragment was cut |

### Genomic Context

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **Chromosome arm** | Half of a chromosome | The p (short) or q (long) arm of a chromosome, separated by the centromere |
| **GC content** | Letter composition | The percentage of G (guanine) and C (cytosine) bases in a sequence |
| **Open chromatin** | Accessible DNA | Genomic regions not tightly wrapped, allowing transcription factor access |
| **TSS** | Gene start site | Transcription Start Site - where RNA polymerase begins transcribing |
| **CTCF site** | DNA organizer | CCCTC-binding factor sites that organize 3D chromatin structure |
| **Alu element** | Repeated sequence | A ~300bp repetitive element found ~1 million times in the human genome |

---

## Sequencing & Alignment Terms

### Read Processing

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **BAM file** | Aligned sequences | Binary Alignment Map - compressed file containing sequencing reads aligned to a reference genome |
| **Read** | Sequenced chunk | A single sequence generated by the sequencer (R1 = forward, R2 = reverse) |
| **Read pair** | Two matching reads | R1 and R2 reads from the same DNA fragment (paired-end sequencing) |
| **Proper pair** | Good alignment | Read pair where both reads align correctly in expected orientation and distance |
| **MAPQ** | Alignment confidence | Mapping quality - Phred-scaled probability that alignment position is wrong |
| **Duplicate** | PCR copy | Multiple reads from the same original molecule (amplification artifact) |

### Quality Thresholds

| Setting | Plain English | Krewlyzer Default |
|---------|---------------|-------------------|
| **MAPQ ≥ 20** | High confidence alignment | 99% probability alignment is correct |
| **Min length 65bp** | Not too short | Excludes fragments smaller than most cfDNA |
| **Max length 400bp** | Not too long | Excludes di-nucleosomal and larger fragments |
| **Skip duplicates** | Remove PCR copies | Ensures each molecule counted once |
| **Require proper pair** | Good read pairs only | May need to disable for duplex/consensus BAMs |

---

## Krewlyzer Feature Terms

### Fragment Size Features

| Feature | Measures | Higher Value Means |
|---------|----------|-------------------|
| **FSC** (Coverage) | Fragment count per genomic bin | More fragments in that region |
| **FSR** (Ratio) | Short ÷ Long fragment ratio | More tumor-derived DNA |
| **FSD** (Distribution) | Size histogram per arm | (Shape matters, not value) |

### Size Bin Definitions (Rust Backend)

| Bin Name | Size Range | Biological Meaning |
|----------|------------|-------------------|
| **ultra_short** | 65-99bp | Sub-nucleosomal, TF footprints |
| **core_short** | 100-149bp | Tumor-enriched (primary biomarker) |
| **mono_nucl** | 150-259bp | Standard mono-nucleosomal cfDNA |
| **di_nucl** | 260-399bp | Di-nucleosomal and larger |
| **long** | 400+bp | Very long fragments (rare) |

### Nucleosome Features

| Feature | Measures | Higher Value Means |
|---------|----------|-------------------|
| **WPS** | Protection score at each position | Nucleosome present (positive) or absent (negative) |
| **NRL** | Nucleosome Repeat Length | Expected ~190bp; deviation suggests abnormality |
| **nrl_quality** | Periodicity strength (0-1) | Clearer nucleosome spacing pattern |

### Other Features

| Feature | Measures | Higher Value Means |
|---------|----------|-------------------|
| **MDS** | Motif Diversity Score | More diverse (potentially tumor-related) end motifs |
| **OCF** | Orientation asymmetry | Tissue-specific fragmentation pattern |
| **mFSD** | Mutant vs wild-type sizes | ALT shorter than REF = ctDNA present |

---

## Normalization Terms

### GC Correction

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **GC bias** | Uneven amplification | PCR/capture preferentially amplifies certain GC contents |
| **LOESS** | Smoothing algorithm | Locally Estimated Scatterplot Smoothing - fits local regression curves |
| **Correction factor** | Adjustment weight | Multiplier to remove GC-related count biases |

### Panel of Normals (PON)

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **PON** | Healthy baseline | Panel of Normals - reference statistics from healthy samples |
| **Z-score** | Deviation from normal | (Sample - PON_mean) / PON_std; measures abnormality |
| **Log-ratio** | Relative change | log₂(Sample / PON_expected); positive = elevated |
| **PON stability** | Reliability weight | 1 / (variance + k); higher = more trustworthy comparison |

---

## Panel Sequencing Terms

### Target Capture

| Term | Plain English | Technical Definition |
|------|---------------|---------------------|
| **Panel** | Targeted genes | Capture probe set designed to sequence specific genomic regions |
| **On-target** | Captured regions | Fragments overlapping panel target regions |
| **Off-target** | Background DNA | Fragments not overlapping targets (unbiased background) |
| **Bait** | Capture probe | Oligonucleotide used to pull down target DNA in hybridization capture |
| **Reach** | How far capture acts | How far past a target an on-target fragment can change a WPS value: 239 bp (nucleosome), 87 bp (TF) |

### MSK-ACCESS Assay Codes

| Code | Description |
|------|-------------|
| **XS1** | MSK-ACCESS v1.0 panel |
| **XS2** | MSK-ACCESS v2.0 panel |
| **WGS** | Whole Genome Sequencing (no targets) |

---

## File Format Terms

| Extension | Description | Generated By |
|-----------|-------------|--------------|
| `.bam` | Aligned reads | External aligner (BWA, etc.) |
| `.bed.gz` | Fragment coordinates | `krewlyzer extract` |
| `.tsv` | Tab-separated features | All feature commands |
| `.parquet` | Columnar data format | WPS (efficient for large arrays) |
| `.pon.parquet` | PON model | `krewlyzer pon build` |

---

## See Also

- [What is Cell-Free DNA?](../getting-started/concepts.md) - Biological context
- [Getting Started](../getting-started/quickstart.md) - Quick start guide
- [Troubleshooting](../resources/troubleshooting.md) - Common issues

---

# FILE: docs/reference/input-formats.md

# Input File Formats

This page documents the expected formats for custom input files used as overrides. Krewlyzer validates these formats when you provide custom files.

## Quick Reference

| File Type | Columns | Used By | Example |
|-----------|---------|---------|---------|
| [Sample List](#sample-list) | paths | `build-pon` | `/path/to/sample.bam` |
| [BED3](#bed3) | chrom, start, end | `--bin-input`, `--target-regions` | `chr1\t0\t100000` |
| [Gene BED](#gene-bed) | chrom, start, end, gene, [name] | `--gene-bed` | `chr1\t100\t5000\tTP53\texon1` |
| [Transcript Overrides](#transcript-overrides) | gene, transcript_id | `build_gene_bed.py --transcript-overrides` | `TP53\tENST00000269305` |
| [Arms BED](#arms-bed) | chrom, start, end, arm | `--arms-file` | `chr1\t0\t125000000\t1p` |
| [WPS Anchors](#wps-anchors) | BED6 format | `--wps-anchors`, `--wps-background` | `chr1\t1000\t2000\tGene_TSS\t0\t+` |
| [Region BED](#region-bed) | chrom, start, end, label | `--ocr-file`, `--tfbs-regions`, `--atac-regions` | `chr1\t500\t800\tLiver` |
| [GC Factors table](#gc-factors-tsv) | length_bin_min, length_bin_max, gc_percent, observed, expected, correction_factor | `--correction-factors`, `validate --gc-factors` | `170\t175\t50\t100\t90\t1.25` |

---

## Sample List {#sample-list}

Plain text file with one sample path per line for PON building.

### Format

```
/path/to/sample1.bam
/path/to/sample2.bam
/path/to/sample3.bed.gz
```

| Input Type | Description |
|------------|-------------|
| `.bam` / `.cram` | Full processing including MDS baseline |
| `.bed.gz` | Pre-extracted fragments (faster, no MDS) |

### Notes

- One path per line
- No header row
- Paths can be absolute or relative to working directory
- Mixing BAM and BED.gz inputs is allowed

### Used By

- `build-pon SAMPLE_LIST` - First positional argument

---

<a id="bins"></a>
## BED3 {#bed3}

Standard 3-column BED format for genomic intervals.

### Format

```
chrom    start    end
```

| Column | Type | Description |
|--------|------|-------------|
| chrom | string | Chromosome (e.g., `chr1`, `chrX`) |
| start | int | 0-based start position |
| end | int | 1-based end position (exclusive) |

### Example

```tsv
chr1	0	100000
chr1	100000	200000
chr2	0	100000
```

### Used By

- `--bin-input` / `-b` - Custom bins for FSC/FSR
- `--target-regions` / `-T` - Panel capture regions
- `--mark-input` / `-m` - UXM methylation markers

---

## Gene BED {#gene-bed}

Extended BED format for gene annotations with 4-5 columns.

### Format

```
chrom    start    end    gene    [name]
```

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| chrom | string | ✅ | Chromosome |
| start | int | ✅ | 0-based start |
| end | int | ✅ | 1-based end |
| gene | string | ✅ | Gene symbol (e.g., `TP53`) |
| name | string | Optional | Exon/region name |

### Example

```tsv
chr17	7676594	7676707	TP53	exon1
chr17	7676707	7676863	TP53	exon2
chr7	140719327	140724764	BRAF	exon15
```

### Bundled assets carry four extra columns

The gene BEDs shipped in `src/krewlyzer/data/genes/` are generated from a
GENCODE GTF by `scripts/build_gene_bed.py` and extend the format:

```
chrom  start  end  gene  name  transcript_id  exon_number  strand  is_e1  is_first_captured
```

| Column | Description |
|--------|-------------|
| `transcript_id` | Canonical transcript: MANE Select → Ensembl canonical → longest CDS |
| `exon_number` | **Transcription** order from the GTF, not coordinate order |
| `strand` | `+` / `-`; absent from the panel assets before 0.9.0 |
| `is_e1` | Row overlaps the canonical transcript's exon 1 |
| `is_alt_e1` | Row overlaps *another* basic protein-coding transcript's exon 1 |
| `is_first_captured` | Most 5′ row for this gene, in transcription order |

The first five columns are unchanged, so a custom 4- or 5-column file still
works and readers indexing `gene`/`name` are unaffected.

!!! note "The three `first` columns are not interchangeable"
    Genes have several annotated first exons — a median of 13 — because
    alternative promoters are common. On `xs1`, 25 of 128 genes have a tile on
    the canonical exon 1, 15 more on another basic protein-coding transcript's
    first exon, and 88 on neither. `is_first_captured` always exists but is
    frequently an internal exon, which is not a promoter proxy.

    Use `is_e1` when the promoter-proximal interpretation matters, `is_alt_e1`
    to include alternative promoters, and `is_first_captured` only as a
    positional anchor.

    The canonical transcript is configurable per gene via
    `--transcript-overrides`, so a panel built around specific clinical
    transcripts can say so rather than inherit MANE.

    `exon_number` deserves the same caution when reading *older* assets: the
    pre-0.9.0 WGS BED numbered exons by coordinate, so its `exon_num 0` was the
    last exon for every minus-strand gene.

### Used By

- Custom gene files for panel FSC

---

## Transcript Overrides {#transcript-overrides}

Two-column TSV naming the transcript to treat as canonical for specific genes,
consumed at **build time** by `scripts/build_gene_bed.py`. Not a runtime input:
its effect is baked into the generated gene BED.

### Format

```
gene    transcript_id
```

| Column | Type | Description |
|--------|------|-------------|
| gene | string | Gene symbol, matching the panel BED (`TP53`) |
| transcript_id | string | Ensembl/GENCODE id, with or without version |

Blank lines and `#` comments are ignored.

### Example

```tsv
# Panel was designed around these transcripts, not MANE Select
TP53	ENST00000269305
MTOR	ENST00000361445
H3F3A	ENST00000366813
```

### Why it exists

A capture panel is designed around particular transcripts. Imposing MANE Select
on it annotates a gene structure the assay was not built for — which decides
where `is_e1` lands, and therefore what any promoter-proximal feature measures.

An override takes precedence over every other tier of the
[canonical-transcript policy](../features/core/fsc.md).

### Errors

These are fatal by design. A silent fall back to MANE would produce an asset
that disagrees with the file you wrote, with nothing to indicate it:

| Condition | Result |
|-----------|--------|
| Transcript absent from the GTF | Error; the message lists what *is* present for that gene |
| Transcript belongs to a different gene | Error |
| Malformed line, or a gene listed twice with different transcripts | Error |
| A gene listed twice with the *same* transcript | Accepted |
| Gene absent from this build | Warning — one file may serve several assays |

Version suffixes are optional: `ENST00000269305` matches
`ENST00000269305.9_9`, so a file need not track GENCODE releases. An
unversioned id matching two transcripts is an error rather than a guess.

---

## Arms BED {#arms-bed}

Chromosome arm annotations for FSD analysis.

### Format

```
chrom    start    end    arm
```

| Column | Type | Description |
|--------|------|-------------|
| chrom | string | Chromosome (e.g., `chr1`) |
| start | int | 0-based start position |
| end | int | 1-based end position |
| arm | string | Arm identifier (must match pattern: `Np` or `Nq`) |

### Arm Pattern

The arm column **must** match the regex pattern: `^\d{1,2}[pq]$`

Valid examples: `1p`, `1q`, `22p`, `22q`  
Invalid: `Arm1`, `chr1p`, `p`

### Example

```tsv
chr1	0	125000000	1p
chr1	125000000	249250621	1q
chr2	0	93300000	2p
chr2	93300000	243199373	2q
```

### Used By

- `--arms-file` / `-a` - Custom chromosome arms for FSD

---

## WPS Anchors {#wps-anchors}

BED6 format for WPS anchor regions (TSS, CTCF sites, etc.).

### Format

```
chrom    start    end    name    score    strand
```

| Column | Type | Description |
|--------|------|-------------|
| chrom | string | Chromosome |
| start | int | 0-based start |
| end | int | 1-based end |
| name | string | Anchor name (e.g., `TP53_TSS`) |
| score | int | Score (typically 0) |
| strand | string | Strand: `+`, `-`, or `.` |

### Example

```tsv
chr1	11873	14409	DDX11L1_TSS	0	+
chr1	29553	31109	MIR1302-2_TSS	0	+
chr17	7676594	7676707	TP53_TSS	0	-
```

On a panel, give a genome-wide file: the run splits it between `WPS.parquet` and
`WPS.panel.parquet` by the targets
([how](../features/core/wps.md#on-a-panel-one-population-per-table)). A file of the panel's own
anchors, all with a target within reach, stops the run.

### Used By

- `--wps-anchors` - Custom WPS anchor regions
- `--wps-background` / `-B` - Background normalization regions

---

## Region BED {#region-bed}

Labeled genomic regions for OCF, TFBS, and ATAC analysis.

### Format

```
chrom    start    end    label
```

| Column | Type | Description |
|--------|------|-------------|
| chrom | string | Chromosome |
| start | int | 0-based start |
| end | int | 1-based end |
| label | string | Region label (tissue, TF name, cancer type) |

### Example

```tsv
chr1	100	500	Liver
chr1	600	900	Lung
chr2	1000	1500	Blood
```

### Used By

- `--ocr-file` / `-r` - Open chromatin regions for OCF
- `--tfbs-regions` - Transcription factor binding sites
- `--atac-regions` - ATAC-seq peaks

---

## GC Factors table {#gc-factors-tsv}

The GC correction factors `extract` and `run-all` write as `{sample}.correction_factors.*`
(and `.ontarget.*` in panel mode): `.parquet`, `.tsv.gz` or `.tsv`, per `--output-format` and
`--compress`. Any of the three is accepted wherever a factor table is read.

### Format

| Column | Type | Description |
|--------|------|-------------|
| `length_bin_min` | int | Fragment-length bin start (bp); bins are 5 bp, 60-999 |
| `length_bin_max` | int | Bin end, exclusive |
| `gc_percent` | int | Fragment GC, rounded to a whole percent (0-100) |
| `observed` | int | The sample's fragment count in this cell |
| `expected` | int | The reference count for this cell (`gc_reference` asset) |
| `correction_factor` | float | The weight a fragment in this cell contributes |

Columns are matched by name. A table that has no factor rows, misses a column or carries a
non-finite factor is refused, not silently treated as "no correction".

### Example

```tsv
length_bin_min	length_bin_max	gc_percent	observed	expected	correction_factor
170	175	45	1532	1490	0.9731
170	175	50	1688	1520	0.9004
```

### Used By

- Every feature step that corrects (`run-all`, the tools on the unified pipeline, and
  `region-entropy`): the tables `extract` wrote beside the BED. No option names another.
- `--correction-factors` and `--correction-factors-ontarget` (`mfsd`).
- `--gc-factors` (`validate`): checks a table.

---

## Compression Support

All BED files can be gzip-compressed (`.bed.gz`). Krewlyzer automatically detects and handles compression.

```bash
# Both work
krewlyzer validate --arms-bed my_arms.bed
krewlyzer validate --arms-bed my_arms.bed.gz
```

---

## Validation

Validate your files before analysis:

```bash
# Validate specific files
krewlyzer validate --gene-bed my_genes.bed
krewlyzer validate --arms-bed my_arms.bed --wps-anchors my_anchors.bed

# Validate bundled assets
krewlyzer validate --genome hg19
```

If validation fails, you'll see:
- Expected format and columns
- Line number of the first error
- Example of correct format

See [Troubleshooting > Asset Validation](../resources/troubleshooting.md#asset-validation) for common errors.

---

# FILE: docs/reference/output-files.md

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

---

# FILE: docs/reference/pon-models.md

# Panel of Normals (PON)

The Panel of Normals (PON) is a unified model built from healthy plasma samples that enables:

1. **GC bias correction** - Per-fragment correction for GC content bias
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

**A sample's GC tables are held to the same floor.** A GC factor table says nothing of how it
was fitted, and a PON's donors were corrected as the extraction of its release fits GC models.
So a run scored against a PON reads the release that extracted the sample, recorded beside its
BED (`extraction_krewlyzer_version`), and refuses tables from an extraction older than the floor,
or from one that recorded none: every extraction before the release was recorded there, which on
a panel fitted the on-target model against the genome. Re-extract the sample, or pass `--skip-pon` to
write its features unscored.

```bash
# Deliberately score against an older model anyway
KREWLYZER_ALLOW_OLD_PON=1 krewlyzer run-all ...
```

It lifts both version checks, the PON's and its tables', and nothing else: tables whose record
cannot be read are still refused, and a panel PON built before the targets digest is still
refused by the [targets check](#targets-compatibility) below.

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

---

# FILE: docs/resources/citation.md

# Citation & Scientific Background

If you use Krewlyzer in your work, please cite this repository and the relevant methods papers below.

## Primary Literature

Krewlyzer implements or adapts methods from the following foundational papers in cfDNA fragmentomics:

---

### OCF — Orientation-aware Fragmentation {#ocf}

> **Sun K, Jiang P, Chan KC, et al.** Orientation-aware plasma cell-free DNA fragmentation analysis in open chromatin regions informs tissue of origin. *Genome Res.* 2019;29(3):418-427. [DOI](https://doi.org/10.1101/gr.242719.118)

**Key Concept:** OCF measures differentially phased fragment ends (Upstream/Downstream) at tissue-specific open chromatin regions to infer tissue-of-origin.

**Mechanism:**
- In open chromatin → nucleosomes are evicted → longer linker DNA exposed
- During apoptosis → endonuclease cuts exposed linker DNA  
- Creates characteristic pattern: **U ends peak ~60bp right, D ends peak ~60bp left** of OCR center

**Healthy Baseline:**
- **T-cells:** Highest OCF (dominant cfDNA source)
- **Liver:** Second highest
- **Other tissues:** Near zero

**Cancer Pattern:**

| Cancer Type | OCF Change |
|-------------|------------|
| HCC (liver) | ↑ Liver OCF, correlates with tumor fraction (R=0.36) |
| Colorectal | ↑ Intestine OCF (R=0.89), ↓ T-cell OCF |
| Lung | ↑ Lung OCF, ↓ T-cell OCF |

---

### WPS — Windowed Protection Score {#wps}

> **Snyder MW, Kircher M, Hill AJ, Daza RM, Shendure J.** Cell-free DNA Comprises an In Vivo Nucleosome Footprint that Informs Its Tissues-Of-Origin. *Cell.* 2016;164(1-2):57-68. [DOI](https://doi.org/10.1016/j.cell.2015.11.050)

**Key Concept:** WPS quantifies nucleosome occupancy by comparing fragments that span a protection window vs those ending within it.

**Formula:**
```
WPS(k) = N_spanning(k) - N_ends(k)
```

**Interpretation:**

| WPS Value | Meaning |
|-----------|---------|
| **Positive** | Nucleosome present (DNA protected) |
| **~Zero** | Transitional region |
| **Negative** | Open chromatin (nucleosome-free) |

**Healthy vs Cancer:**
- Nucleosome patterns are cell-type specific → infer tissue-of-origin
- Cancer: Aberrant nucleosome positioning at oncogene/TSG promoters
- Loss of 10bp periodicity at dysregulated genes

---

<a id="fsc"></a>
### FSC/FSR — Fragment Size Coverage & Ratio (DELFI) {#fsr}

> **Cristiano S, et al.** Genome-wide cell-free DNA fragmentation in patients with cancer. *Nature.* 2019;570(7761):385-389. [DOI](https://doi.org/10.1038/s41586-019-1272-6)

> **Mouliere F, Chandrananda D, et al.** Enhanced detection of circulating tumor DNA by fragment size analysis. *Sci Transl Med.* 2018;10(466):eaat4921. [DOI](https://doi.org/10.1126/scitranslmed.aat4921)

**Key Concept:** DELFI (DNA Evaluation of Fragments for earLy Interception) analyzes short/long fragment ratios genome-wide for cancer detection.

**Fragment Classes:**

| Class | Size Range | Origin |
|-------|------------|--------|
| Short | 100-150bp | Enriched in tumor cfDNA |
| Long | 151-220bp | Healthy/mono-nucleosomal |

**Healthy vs Cancer:**

| Metric | Healthy | Cancer |
|--------|---------|--------|
| Modal peak | ~166bp | Left-shifted (~145bp) |
| Short/Long ratio | Low (baseline) | **Elevated** |
| Genome-wide variability | Minimal | Increased aberrations |

**Performance:** 57-99% sensitivity across 7 cancer types at 98% specificity (AUC=0.94)

---

### UXM — Fragment-level Methylation {#uxm}

> **Loyfer N, et al.** A DNA methylation atlas of normal human cell types. *Nature.* 2022;613(7943):355-364. [DOI](https://doi.org/10.1038/s41586-022-05580-6)

**Key Concept:** Classify each cfDNA fragment as Unmethylated (U), Mixed (X), or Methylated (M) to deconvolve cell-type contributions.

**Classification Thresholds:**
- **U:** ≤25% methylated CpGs
- **M:** ≥75% methylated CpGs  
- **X:** Between 25-75%

**Healthy cfDNA Composition:**

| Cell Type | Contribution |
|-----------|--------------|
| Megakaryocytes | ~31% |
| Granulocytes | ~30% |
| Monocytes/Macrophages | ~20% |
| Endothelial | ~6% |
| Hepatocytes | ~3% |

**Resolution:** Achieves ~0.1% detection (10x better than array-based methods)

---

### Motif / Jagged Ends {#motif}

> **Zhou Q, et al.** Detection and characterization of jagged ends of double-stranded DNA in plasma. *Genome Res.* 2020;30(8):1144-1153. [DOI](https://doi.org/10.1101/gr.261396.120)

**Key Concept:** cfDNA fragments have single-stranded "jagged" ends that vary by tissue origin and health status.

**Key Findings:**
- **87.8%** of cfDNA molecules have jagged ends
- Jaggedness relates to nuclease activity (DNASE1/DNASE1L3)
- End motif diversity reflects fragmentation patterns

**Healthy vs Cancer:**

| Metric | Healthy | Cancer (ctDNA) |
|--------|---------|----------------|
| Jaggedness | Lower | **Higher** |
| Fetal vs Maternal | Fetal has higher jaggedness | — |
| Tumor vs Wild-type | — | Tumor-derived has higher jaggedness |

**MDS (Motif Diversity Score):**
- **High (~1.0):** Random/diverse fragmentation (healthy-like)
- **Low:** Stereotyped fragmentation (possible tumor signal)

---

### mFSD — Variant-centric Fragment Size {#mfsd}

> **Mouliere F, Chandrananda D, et al.** Enhanced detection of circulating tumor DNA by fragment size analysis. *Sci Transl Med.* 2018;10(466):eaat4921. [DOI](https://doi.org/10.1126/scitranslmed.aat4921)

**Key Concept:** mFSD analyzes fragment size distributions specifically at variant loci, enabling mutation-level fragmentation profiling.

**Methodology:**
- Extract fragments overlapping known variant positions
- Compare size distributions of variant-supporting vs wild-type fragments
- Tumor-derived fragments tend to be shorter

**Clinical Application:**
- Enhanced variant calling specificity
- Fragment-level evidence for somatic mutations
- Integration with VAF for confident detection

---

### Region Entropy — TFBS/ATAC Size Entropy {#region-entropy}

> **Helzer KT, Sharifi MN, Sperger JM, et al.** Analysis of cfDNA fragmentomics metrics and commercial targeted sequencing panels. *Nat Commun* **16**, 9122 (2025). [DOI](https://doi.org/10.1038/s41467-025-64153-z)

**Key Concept:** Shannon entropy of fragment size distributions at transcription factor binding sites (TFBS) and open chromatin regions enables cancer phenotyping.

**Data Sources:**
- **TFBS:** [GTRD v19.10](https://gtrd.biouml.org/) — 808 transcription factors, top 5000 experimentally-supported sites per TF
- **ATAC:** [TCGA ATAC-seq](https://gdc.cancer.gov/about-data/publications/ATACseq-AWG) — 23 cancer-type-specific open chromatin regions

**Methodology:**
From Helzer et al.: "Shannon entropy was calculated on the frequency of the fragment lengths... This yielded a single entropy value for each TF [or cancer type] in each sample."

**Key Findings:**
- TFBS/ATAC entropy works well for **cancer detection and subtyping**
- Can be applied to **commercial targeted sequencing panels** without WGS
- Diversity metrics measure the **spread of fragment sizes** at regulatory regions

**GitHub Data:** [Zhao-Lab-UW-DHO/fragmentomics_metrics](https://github.com/Zhao-Lab-UW-DHO/fragmentomics_metrics/)

---

### Region MDS — Per-Gene Motif Diversity Score {#region-mds}

> **Helzer KT, Sharifi MN, Sperger JM, et al.** Analysis of cfDNA fragmentomics metrics and commercial targeted sequencing panels. *Nat Commun* **16**, 9122 (2025). [DOI](https://doi.org/10.1038/s41467-025-64153-z)

**Key Concept:** Region MDS applies Motif Diversity Score (Shannon entropy of 4-mer end motifs) at the gene/exon level rather than globally, enabling detection of localized aberrant fragmentation patterns.

**Methodology:**
- Calculate MDS independently for each exon/target region
- Identify E1 (first exon) of each gene by genomic position
- Aggregate to gene-level statistics (mean, E1, std)

**Key Findings (from Helzer et al.):**
- Per-region fragmentomics metrics work effectively on commercial panels
- E1 (first exon) closest to promoter shows most pronounced cancer-associated changes
- MDS changes correlate with aberrant gene regulation in cancer

**Interpretation:**

| MDS Value | Meaning |
|-----------|---------|
| Higher (~7.5-8.0) | Diverse motif usage (healthy) |
| Lower (~6.0-7.0) | Restricted motifs (potentially aberrant) |

**Clinical Application:**
- Detect genes with aberrant fragmentation patterns
- Z-score normalization against PON enables per-gene anomaly detection
- E1 focus for promoter-proximal signal

---

## Acknowledgements

Krewlyzer was developed by **Ronak Shah** at Memorial Sloan Kettering Cancer Center.

The fragmentomics methods implemented here build upon foundational work from laboratories worldwide including Dennis Lo (CUHK), Jay Shendure (UW), Victor Velculescu (JHU), and others.

---

# FILE: docs/resources/overview.md

# Fragmentomics Overview

A comprehensive visual guide to Krewlyzer's fragmentomics features and analysis capabilities.

![Krewlyzer Fragmentomics Toolkit](./Krewlyzer_Fragmentomics_Toolkit.pdf){ type=application/pdf style="min-height:75vh;width:100%" }

---

## Learn More

| Topic | Link |
|-------|------|
| **Getting Started** | [Quickstart Guide](../getting-started/quickstart.md) |
| **Key Concepts** | [cfDNA & Fragmentomics](../getting-started/concepts.md) |
| **Features** | [Feature Documentation](../features/index.md) |
| **CLI Reference** | [run-all Command](../cli/run-all.md) |

---

# FILE: docs/resources/troubleshooting.md

# Troubleshooting

## Common Issues

### File Not Found Error
**Error**: `FileNotFoundError: [Errno 2] No such file or directory`

**Solution**: Ensure all input files (BAM, FASTA, BED) exist and paths are correct. Use absolute paths.

---

### BAM is empty, truncated or cannot be read
**Error**: `BAM sample.bam is empty (0 bytes)`, `BAM sample.bam is truncated: it has no
end-of-file marker ...`, `BAM sample.bam has no index htslib can read ...`, or
`BAM sample.bam: a read in chr1:0-10000000 cannot be decoded ...`

**Cause**: Every BAM is checked before it is read: the file is not empty, htslib can read it,
its index and its header, and it ends with the BGZF end-of-file marker. extract, motif, run-all,
mfsd, uxm and region-mds check their input BAM before they write their outputs. run-all's
`--mfsd-bam` and `--bisulfite-bam` fail their own stage instead, which the sample's record shows
as `failed`, and build-pon refuses the donor. A BAM without that marker was cut short, usually by
an interrupted copy or write. Most commands used to read it up to the cut and featurise it as if
it were whole. A BAM that is whole but has a damaged block passes the check, and fails when the
extraction reaches the block ("cannot be decoded"); those reads used to be skipped.

**Solution**: Copy or regenerate the BAM and its index again. `samtools quickcheck -v sample.bam`
makes the same end-of-file check. Outputs an earlier version wrote from such a BAM hold only part
of the sample, and run-all reuses its cached `.bed.gz` when rerun into the same folder: rerun into
a new folder, or delete the sample's outputs first.

---

### Reference FASTA is empty, cut short or cannot be indexed
**Error**: `reference FASTA hg19.fa is empty (0 bytes)`, `... is cut short: its index says ...`,
or `... cannot be indexed by htslib`

**Solution**: Point `--reference` at the genome FASTA, and keep its `.fai` beside it (or let
htslib write one: the folder must then be writable). A FASTA is cut short when it ends before
its `.fai` says it does: copy it again, or rebuild the `.fai` if it came from another file. An
empty or cut-short reference used to crash with a segmentation fault (exit 139).

---

### Fragment file (`.bed.gz`) is cut short or damaged
**Error**: `S.bed.gz is cut short: it has no BGZF end-of-file marker ...`, `S.bed.gz is empty
(0 bytes) ...`, or `S.bed.gz cannot be read past its first N fragments (InvalidData) ...`

**Cause**: The fragment file extract writes ends with the BGZF end-of-file marker. One without it
was cut short, usually by an interrupted copy; one with a block that cannot be decoded was damaged
there. fsc, fsr, fsd, wps, ocf, region-entropy and run-all (reusing its `.bed.gz`) stop before
writing a table. They used to count the fragments before the damage and write every table, exit
0. The same check refuses a bin, region, target or marker `.bed.gz`, a GC correction factor table
and an mfsd variant file (`-V`) cut short.

**Solution**: Run extract again from the BAM, into a new folder or after deleting the sample's
outputs. `bgzip -t S.bed.gz` fails on a damaged block, but on a file cut between two blocks it
exits 0 with only the warning `EOF marker is absent`. Tables an earlier version wrote from such a
file hold only part of the sample.

---

### Permission Error
**Error**: `PermissionError: [Errno 13] Permission denied`

**Solution**: Check write permissions for the output directory.

---

### Missing Dependencies
**Error**: `ModuleNotFoundError: No module named '...'`

**Solution**: Ensure Krewlyzer is installed correctly:
```bash
uv pip install krewlyzer
```
Or use the Docker image for a complete environment.

---

### Reference Mismatch
**Issue**: Results look wrong or empty.

**Solution**: Ensure BAM files and reference FASTA are from the **same genome build** (both hg19 or both hg38). Krewlyzer defaults to hg19 for bundled data files.

---

### Memory Errors
**Issue**: Process crashes on large BAM files.

**Solutions**:
1. Increase available RAM (≥16GB recommended)
2. Reduce thread count: `--threads 4`
```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --threads 4
```

---

### Nextflow run on Slurm never ends
**Issue**: The console shows `NOTE: Error submitting process ... -- Error is ignored`, then nothing more.

**Solution**: Nextflow 26.04 and 26.10 wait for good once Slurm refuses a task that is then
ignored. Run the pipeline on 26.11.0-edge or later, and check that every sample ran, since such a
run then ends with exit status 0: see
[On a Slurm cluster](../nextflow/index.md#refused-submissions).

---

## Duplex/Consensus BAM Issues {#duplex-bam}

### "FILTER COMPATIBILITY WARNING: 0% of reads pass"

**Cause**: Duplex or consensus BAMs don't have proper pair flags set correctly. The default `--require-proper-pair` filter removes all reads.

**What's happening**:
- Standard BAMs: R1+R2 reads are flagged as "proper pairs"
- Duplex BAMs: Consensus reads are often single-ended or unpaired
- Result: `--require-proper-pair` (default) filters out everything

**Solution**: Disable proper pair requirement:
```bash
krewlyzer extract -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair

krewlyzer run-all -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair
```

### Auto-detection in run-all

`run-all`, `extract`, `motif` and `mfsd` sample the BAM first and detect this situation, naming
the BAM (for run-all, the main BAM or the `--mfsd-bam`):

```
⚠️ FILTER COMPATIBILITY WARNING: sample.duplex.bam
   Only 0.00% of the reads sampled from sample.duplex.bam would pass current filters.
   • Only 0.0% of reads are marked as proper pairs. This is common for duplex/consensus BAMs.

   Rerun the same command with: --no-require-proper-pair
```

If you see this warning, rerun the same command with `--no-require-proper-pair`.

### Which BAM types need --no-require-proper-pair?

| BAM Type | Proper Pairs? | Need Flag? |
|----------|---------------|------------|
| Standard WGS | ✅ Yes | No |
| Standard Panel | ✅ Yes | No |
| Duplex/UMI | ❌ No | **Yes** |
| Consensus | ❌ No | **Yes** |
| Single-end | ❌ No | **Yes** |

---

## GC Correction Issues {#gc-correction}

### "Asset 'gc_reference' not found", "GC reference ... is a Git LFS pointer", "GC reference ... cannot be read" or "Failed to load GC reference"
**Cause**: Extraction (`extract`, run-all, `build-pon`) fits GC correction factors with the
genome's GC reference, and the data folder has none for that genome, has only its unfetched Git
LFS pointer, has one this user may not read, or has a file the fit cannot use ("Failed to load
GC reference", then the reason: a download cut short, say, "gc_percent ... is outside 0-100", or
"has no entries in the length bins the fit uses"). The extraction
fails before its pass over the BAM, rather than writing no factor table.

**Solutions**:
1. Point `KREWLYZER_DATA_DIR` at a data clone with the LFS files fetched (a pip install carries
   no data folder), and check the genome build:
   ```bash
   krewlyzer extract -i sample.bam -r hg19.fa -o output/ -G hg19
   ```
2. Use `--no-gc-correct` to extract without GC correction (`extract` and `run-all` only: a PON
   is built from GC-corrected features, so `build-pon` needs the reference):
   ```bash
   krewlyzer extract -i sample.bam -r hg19.fa -o output/ --no-gc-correct
   ```

### Correction factors look wrong
**Cause**: Insufficient coverage or extreme GC bias.

**Diagnosis**: Check `correction_factors.tsv`:
- Factors should be ~0.5-2.0 for most bins
- Extreme factors (>10 or <0.1) indicate problems

**Solutions**:
1. Increase coverage (>1M fragments recommended)
2. Check BAM for quality issues (duplicates, low MAPQ)

---

## hg38 / GRCh38 Issues {#hg38}

### "OCF regions not available for hg38"
**Cause**: Bundled OCF regions only exist for hg19/GRCh37.

**Solutions**:
1. Provide a custom OCR file:
   ```bash
   krewlyzer ocf -i sample.bed.gz -o output/ -G hg38 \
       -r custom_ocr_regions.bed.gz
   ```
2. In `run-all`, OCF is automatically skipped for hg38 with a warning

### Missing assets for hg38
**Cause**: Some bundled assets only exist for hg19.

**Affected**:
- OCF regions (hg19 only)
- Some methylation markers

**Solution**: Use `-G hg19` if your data supports both, or provide custom files.

---

## Asset Validation {#asset-validation}

### Validating custom files before running

If you're using custom override files (e.g., `--arms-file`, `--wps-anchors`), validate their format first:

```bash
# Validate specific files
krewlyzer validate --gene-bed my_genes.bed
krewlyzer validate --arms-bed my_arms.bed --wps-anchors my_anchors.bed
```

Validation checks column counts, data types, and format requirements. If a file fails validation, you'll see a detailed error with:
- Expected format and columns
- Line number of the first error
- Example of correct format
- Link to documentation

See [Input File Formats](../reference/input-formats.md) for complete format specifications.

### Validating bundled assets

After updating krewlyzer or modifying data files, validate bundled assets:

```bash
# Validate all bundled assets for a genome
krewlyzer validate --genome hg19

# Also validate assay-specific assets
krewlyzer validate --genome hg19 --assay xs2
```

### Validation during analysis

For production pipelines, use `--validate-assets` to verify bundled files before each run:

```bash
# Recommended: validate once when setting up a new environment
krewlyzer run-all -i sample.bam -r hg19.fa -o output/ \
    --validate-assets

# Or with build-pon
krewlyzer build-pon samples.txt -a xs2 -r hg19.fa -o pon.parquet \
    --validate-assets
```

!!! tip
    Use `--validate-assets` after krewlyzer updates or when debugging unexpected errors.
    For routine processing, validation overhead (~100ms) can be skipped.

### Common format errors

| Error | Cause | Solution |
|-------|-------|----------|
| "Expected at least N columns" | Missing columns | Ensure file is tab-delimited with all required columns |
| "Invalid arm format" | Wrong arm name | Use patterns like `1p`, `1q`, `22p` (not `Arm1`) |
| "Expected numeric" | Non-numeric coordinates | Check start/end columns are integers |

---

## PON Model Issues {#pon}

### "PON ... was built for assay 'xs1', and this run is 'xs2'"
**Cause**: The PON was built from donors of another assay. Its baselines are fitted to the
regions those donors were measured on, so z-scores against it would compare the sample with
regions it was not measured on.

**Impact**: run-all and every feature tool stop before any work and write nothing. Assays
compare without case; a run without `--assay`, or a PON that records no assay, is not compared.

**Solution**: Pass the PON built for the run's assay (with `--assay` and no `-P`, krewlyzer uses
the bundled one), or `--skip-pon` to write the features unscored:
```bash
krewlyzer fsc -i sample.bed.gz -o output/ --assay xs2 \
    -P xs2.all_unique.pon.parquet
```

### PON normalization looks wrong
**Diagnosis**: Check log-ratio columns:
- `*_logR` should be centered around 0 for healthy samples
- Extreme values (>5 or <-5) indicate mismatch

**Solutions**:
1. Verify PON matches assay and genome build
2. Run without PON to get raw values:
   ```bash
   krewlyzer fsc -i sample.bed.gz -o output/
   ```

---

## Panel Data Issues {#panel}

### FSC/FSR output is all zeros
**Cause**: Default 100kb bins don't overlap panel targets.

**Solution**: Provide custom bins matching your panel:
```bash
krewlyzer fsc -i sample.bed.gz -o output/ \
    --bin-input panel_targets.bed
```

### On-target vs off-target confusion
**Solution**: Use `--target-regions` to generate separate outputs:
```bash
krewlyzer run-all -i sample.bam -r ref.fa -o output/ \
    --target-regions panel_targets.bed
```
- `.tsv` files = off-target (unbiased)
- `.ontarget.tsv` files = on-target (capture-biased)

---

## Getting Help

If your issue isn't listed:

1. Check [GitHub Issues](https://github.com/msk-access/krewlyzer/issues)
2. Run with `--verbose` for detailed logging
3. Open a new issue with:
   - Command used
   - Error message
   - Krewlyzer version (`krewlyzer --version`)
