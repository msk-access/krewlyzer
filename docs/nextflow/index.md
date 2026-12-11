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

