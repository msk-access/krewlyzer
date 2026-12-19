/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_CHECK_PON
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Refuse, once and before any sample starts, a PON every sample would refuse.

    Each sample loads its PON before any work and stops on one it cannot score
    against: one it cannot load, or one older than the version floor. Refused
    by every sample, the institutional retry-then-ignore policy turned that
    into a run that finished with no samples and exited 0. `check-pon` makes
    the same refusal, by the same code, once per PON; INPUT_CHECK holds every
    sample until each check passes, and nextflow.config sets this process to
    `terminate`, so a refusal stops the run with its reason.

    KREWLYZER_VALIDATE_PON is a different check: how a PON was built, reported
    and never stopping the run.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_CHECK_PON {
    tag "${pon_model.name}"
    label 'process_single'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    input:
    path pon_model

    output:
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    krewlyzer check-pon --pon-model ${pon_model}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer version: //')
    END_VERSIONS
    """

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
