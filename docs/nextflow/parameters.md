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
- A number parameter (`--mapq`, `--minlen`, `--maxlen`, `--min_baseq`, `--bait_padding`,
  `--threads`, `--queue_size`, `--validate_min_samples`) takes a whole number; anything else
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
| `--asset_dir` | | Base directory for an assay's WPS anchors (enables their assay resolution); a PON or targets are not read from it. One that does not exist stops the run at launch |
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
| `--bait_padding` | `50` | Bait edge padding for WPS (bp) |
| `--wps_anchors` | | Custom WPS anchors BED (auto-loaded from assay if not set). One that does not exist stops the run at launch |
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
