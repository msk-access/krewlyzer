/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_CHECK_PON
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Refuse, once and before any sample starts, a PON the samples would refuse.

    Each sample resolves and loads its PON before any work, and stops on one it
    cannot score against: a --pon-model that is not there, one it cannot load,
    one older than the version floor, one built for another assay. Refused by
    every sample, the institutional retry-then-ignore policy turned that into a
    run that finished with no samples and exited 0. `check-pon` makes the same
    refusal, by the same code, once per setting a scored row runs with: its
    assay argument and its PON, given here as the scoring modules give them,
    with their variant and genome, so krewlyzer resolves the PON each sample
    will, an assay's bundled PON included. INPUT_CHECK holds every sample until
    each check passes, and nextflow.config sets this process to `terminate`, so
    a refusal of any one setting stops the whole run with its reason, the
    samples with other settings included.

    KREWLYZER_VALIDATE_PON is a different check: how a PON was built, reported
    and never stopping the run.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_CHECK_PON {
    tag "${assay ?: 'no assay'}, ${pon ? pon.name : 'no PON named'}"
    label 'process_single'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    input:
    tuple val(assay), path(pon)  // assay: INPUT_CHECK's scoringAssay, '' for none; pon: [] for none

    output:
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The scoring modules' own words for these four.
    def pon_arg = pon ? "--pon-model ${pon}" : ""
    def assay_arg = assay ? "--assay ${assay}" : ""
    def pon_variant_arg = params.pon_variant != 'all_unique' ? "--pon-variant ${params.pon_variant}" : ""
    def genome_arg = params.genome ? "--genome ${params.genome}" : ""
    """
    krewlyzer check-pon $pon_arg $assay_arg $pon_variant_arg $genome_arg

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
