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
| [`validate`](#validate) | Check input **assets** before a run — BEDs, anchors, GC models |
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
| `--gc-model` | A [GC model](../reference/output-files.md#gc-models) `extract` wrote |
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
table, and is reported missing them all the same. Ten tables have no
column rules yet and are only listed: `mFSD`, `FSC.regions.e1only`, `fsc_counts`,
`fsc_counts.ontarget`, the two GC models, and the TFBS and ATAC `.sync` tables
and their on-target copies. All but `fsc_counts`, its copy and the GC models belong to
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
for another assay, one built on other targets than the run's, or one that does not name the GC
models its donors were corrected with
([GC model compatibility](../reference/pon-models.md#gc-model-compatibility)). `check-pon` takes
run-all's PON and targets options, resolves them and loads the PON by the same code, and makes that
refusal once, so a pipeline can make it before any sample starts. It cannot compare a sample's own
GC models, which extraction fits: each sample is held to them once it is extracted. The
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
