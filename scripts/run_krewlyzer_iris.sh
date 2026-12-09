#!/bin/bash
#SBATCH --job-name=krewlyzer
#SBATCH --partition=cmobic_cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=7-00:00:00
#SBATCH --output=krewlyzer_%j.log
#SBATCH --error=krewlyzer_%j.err

# ============================================================================
# Krewlyzer Nextflow Pipeline - IRIS SLURM Submission Script
# ============================================================================
# Usage:  sbatch run_krewlyzer_iris.sh
# Resume: sbatch run_krewlyzer_iris.sh --resume
#
# Set first, in the shell you submit from (sbatch's default --export=ALL
# passes them to the job):
#   export KREWLYZER_PIPELINE=/path/to/krewlyzer/nextflow/main.nf
#   export KREWLYZER_REF=/path/to/hg19.fa
# A missing one stops the job before Nextflow starts; the message is in
# krewlyzer_<jobid>.err.
#
# Resource math (14K+ samples):
#   - Head process: 4 CPUs + 32GB (Nextflow JVM tracking all tasks)
#   - Per-sample jobs: 8 CPUs + 32GB (submitted by Nextflow to SLURM)
#   - -qs 200: up to 200 concurrent sample jobs (--queue_size 200 caps FILTER_MAF at 100)
#   - Estimated: 14350 samples / 200 concurrent × ~1.5h each ≈ 3-4 days
# ============================================================================

set -euo pipefail

# Site paths come from the operator: this script is public and names none.
: "${KREWLYZER_PIPELINE:?is unset or empty. Set it to the pipeline main.nf, e.g. export KREWLYZER_PIPELINE=/path/to/krewlyzer/nextflow/main.nf}"
: "${KREWLYZER_REF:?is unset or empty. Set it to the reference FASTA, e.g. export KREWLYZER_REF=/path/to/hg19.fa}"

# Activate Nextflow environment
eval "$(micromamba shell hook --shell bash)"
micromamba activate nf-env

# The pipeline requires Nextflow 26.04.0 or later (manifest.nextflowVersion), and an older one
# stops at launch, as does NXF_SYNTAX_PARSER=v1 ("Unknown method invocation `params`"): see
# docs/nextflow/index.md. The version is the one nf-env runs: the release it installs, or the
# NXF_VER set in it (on a Slurm cluster, 26.11.0-edge: see that page). Nothing here sets another.

# Optional: pass -resume if provided as argument
RESUME_FLAG=""
if [[ "${1:-}" == "--resume" ]]; then
    RESUME_FLAG="-resume"
    echo ">>> Resuming previous run..."
fi

echo ">>> Starting Krewlyzer pipeline at $(date)"
echo ">>> Working directory: $PWD"

nextflow run "${KREWLYZER_PIPELINE}" \
    -profile iris \
    --partition cmobic_cpu \
    --isolated true \
    --samplesheet $PWD/samplesheet.csv \
    --ref "${KREWLYZER_REF}" \
    --outdir $PWD/results/ \
    --output_format both \
    --compress_tsv true \
    --generate_json true \
    --verbose true \
    --queue_size 200 \
    -qs 200 \
    ${RESUME_FLAG}

echo ">>> Pipeline completed at $(date)"
