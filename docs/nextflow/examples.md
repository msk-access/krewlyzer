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
    --asset_dir /path/to/krewlyzer/data/ \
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
`results/`. It runs the Nextflow its `nf-env` micromamba environment installs, which must be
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
