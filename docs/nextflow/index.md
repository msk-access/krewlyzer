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
    formats as `FORMAT.MIXED`; another assay or targets it cannot see.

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

Run it with `NXF_VER=26.04.6 nextflow run ...`, or install Nextflow 26.04.0 or later.

A site that sets `NXF_SYNTAX_PARSER=v1`, which brings back the older parser, stops every launch
too, since that parser cannot read the types:

```
Unknown method invocation `params`
```

Unset it for this pipeline (`unset NXF_SYNTAX_PARSER`); 26.04's default parser is the one the
types need.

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

