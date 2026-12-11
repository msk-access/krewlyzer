/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_VALIDATE_COHORT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Gather half of the output-contract gate: the checks that need more than
    one sample.

    A single sample cannot distinguish "this metric is a constant" from "this
    is its value here", which is exactly how four of the five WPS_background
    columns reached production carrying no information at all. This step
    compares fingerprints across the cohort and reports a metric that never
    varies. Given the samples that were meant to run (`expected`, one id per
    line), it also reports each one with no fingerprint: its run-all did not
    finish, finished without its output check, or wrote a fingerprint that
    could not be read. Nothing else names the samples the cohort lacks.

    It reports; it never fails the run (--exit-zero here, and a retry-then-
    ignore policy in nextflow.config). The workflow prints what it found as
    WARNs, from the lines --warnings-out writes, and the report is published
    to pipeline_info.

    Reads the ~20 KB fingerprints, never the outputs, so a 14k-sample cohort
    reduces from megabytes rather than terabytes.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_VALIDATE_COHORT {
    tag "cohort"
    label 'process_single'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"
    publishDir path: { "${params.outdir}/pipeline_info" }, mode: 'copy', saveAs: { filename -> filename == 'cohort.validation.json' ? filename : null }

    input:
    path fingerprints, stageAs: "fingerprints/*"
    path expected

    output:
    path "cohort.validation.json"        , emit: report
    path "cohort.validation.warnings.txt", emit: warnings
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def min_samples = params.validate_min_samples ?: 3
    // An empty fingerprint list stages nothing and creates no folder: every
    // run-all failed, and the check must still run, to name every sample.
    """
    mkdir -p fingerprints
    krewlyzer validate-cohort \\
        fingerprints/ \\
        --expect ${expected} \\
        --min-samples ${min_samples} \\
        --json-report cohort.validation.json \\
        --warnings-out cohort.validation.warnings.txt \\
        --exit-zero \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer version: //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"schema_version": "1", "findings": [], "exit_code": 0}' \\
        > cohort.validation.json
    touch cohort.validation.warnings.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
