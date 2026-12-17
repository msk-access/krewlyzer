/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_WPS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Windowed Protection Score - nucleosome/TF profiling at TSS/CTCF anchors.
    Dual-stream: WPS-Nuc (150-180bp) and WPS-TF (35-80bp) fragments.
    Includes FFT periodicity extraction for Nucleosome Repeat Length (NRL).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_WPS {
    tag "$meta.id"
    label 'process_medium'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    // Into the sample's folder, as run-all publishes. `{sample}.metadata.*` is never among a
    // tool's outputs: it is downstream's completion marker.
    publishDir path: { "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    // The sample's PON, targets and WPS anchors, resolved once by INPUT_CHECK as run-all's are
    // ([] if none). gc_factors: extract's tables, staged beside the BED ([] if none). No FASTA:
    // `krewlyzer wps` takes no reference; extract's tables are the only GC correction it uses.
    tuple val(meta), path(bed), path(gc_factors), path(pon), path(targets), path(wps_anchors)
    path wps_background

    output:
    // Always Parquet, whatever params.output_format: WPS writes ML-ready vectors.
    tuple val(meta), path("*.WPS.parquet")           , emit: parquet
    tuple val(meta), path("*.WPS_background.parquet"), emit: background, optional: true
    tuple val(meta), path("*.WPS.panel.parquet")     , emit: panel, optional: true
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genome_arg = params.genome ? "--genome ${params.genome}" : ""
    def gc_arg = params.gc_correct == false ? "--no-gc-correct" : ""
    def anchors_arg = wps_anchors ? "--wps-anchors ${wps_anchors}" : ""
    def background_arg = wps_background ? "--background ${wps_background}" : ""
    def targets_arg = targets ? "--target-regions ${targets}" : ""
    def bait_arg = params.bait_padding != 50 ? "--bait-padding ${params.bait_padding}" : ""
    def pon_arg = pon ? "--pon-model ${pon}" : ""
    def assay_arg = meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? "--assay ${meta.assay.toLowerCase()}" : ""
    def skip_pon_arg = params.skip_pon ? "--skip-pon" : ""
    def pon_variant_arg = params.pon_variant != 'all_unique' ? "--pon-variant ${params.pon_variant}" : ""
    def verbose_arg = params.verbose ? "--verbose" : ""
    def output_format_arg = params.output_format && params.output_format != 'tsv' ? "--output-format ${params.output_format}" : ""
    def compress_arg = params.compress_tsv ? "--compress" : ""
    def skip_targets_arg = params.skip_target_regions ? "--skip-target-regions" : ""

    """
    krewlyzer wps \\
        -i $bed \\
        --output ./ \\
        --sample-name $prefix \\
        --threads $task.cpus \\
        $genome_arg \\
        $gc_arg \\
        $anchors_arg \\
        $background_arg \\
        $targets_arg \\
        $bait_arg \\
        $pon_arg \\
        $assay_arg \\
        $skip_pon_arg \\
        $pon_variant_arg \\
        $verbose_arg \\
        $output_format_arg \\
        $compress_arg \\
        $skip_targets_arg \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.WPS.parquet
    touch ${prefix}.WPS_background.parquet

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
