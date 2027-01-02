/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_REGION_ENTROPY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Region Entropy - Shannon entropy of fragment sizes at regulatory regions.
    Features: TFBS (808 TFs) and ATAC (23 cancer types) size entropy.
    Used for tissue-of-origin and epigenetic signal detection.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_REGION_ENTROPY {
    tag "$meta.id"
    label 'process_medium'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    // Into the sample's folder, as run-all publishes. `{sample}.metadata.*` is never among a
    // tool's outputs: it is downstream's completion marker.
    publishDir path: { "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    // The sample's PON and targets, resolved once by INPUT_CHECK as run-all's are ([] if none).
    // gc_models: extract's GC models, staged beside the BED ([] if none).
    tuple val(meta), path(bed), path(gc_models), path(pon), path(targets)

    output:
    // In params.output_format, as run-all writes them. Optional: --no-tfbs / --no-atac;
    // on-target only in panel mode; a table no fragment reached is not written (its stage is
    // recorded `unavailable`).
    tuple val(meta), path("*.TFBS.{parquet,tsv,tsv.gz}")              , emit: tfbs, optional: true
    tuple val(meta), path("*.TFBS.sync.{parquet,tsv,tsv.gz}")         , emit: tfbs_sync, optional: true
    tuple val(meta), path("*.ATAC.{parquet,tsv,tsv.gz}")              , emit: atac, optional: true
    tuple val(meta), path("*.ATAC.sync.{parquet,tsv,tsv.gz}")         , emit: atac_sync, optional: true
    tuple val(meta), path("*.TFBS.ontarget.{parquet,tsv,tsv.gz}")     , emit: tfbs_ontarget, optional: true
    tuple val(meta), path("*.TFBS.ontarget.sync.{parquet,tsv,tsv.gz}"), emit: tfbs_ontarget_sync, optional: true
    tuple val(meta), path("*.ATAC.ontarget.{parquet,tsv,tsv.gz}")     , emit: atac_ontarget, optional: true
    tuple val(meta), path("*.ATAC.ontarget.sync.{parquet,tsv,tsv.gz}"), emit: atac_ontarget_sync, optional: true
    path "versions.yml"                                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genome_arg = params.genome ? "--genome ${params.genome}" : ""
    def pon_arg = pon ? "--pon-model ${pon}" : ""
    def assay_arg = meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? "--assay ${meta.assay.toLowerCase()}" : ""
    def pon_variant_arg = params.pon_variant != 'all_unique' ? "--pon-variant ${params.pon_variant}" : ""
    def skip_pon_arg = params.skip_pon ? "--skip-pon" : ""
    def targets_arg = targets ? "--target-regions ${targets}" : ""
    def tfbs_arg = params.no_tfbs ? "--no-tfbs" : ""
    def atac_arg = params.no_atac ? "--no-atac" : ""
    def verbose_arg = params.verbose ? "--verbose" : ""
    def output_format_arg = params.output_format && params.output_format != 'tsv' ? "--output-format ${params.output_format}" : ""
    def compress_arg = params.compress_tsv ? "--compress" : ""
    def skip_targets_arg = params.skip_target_regions ? "--skip-target-regions" : ""
    def gc_arg = params.gc_correct == false ? "--no-gc-correct" : ""

    """
    krewlyzer region-entropy \\
        -i $bed \\
        --output ./ \\
        --sample-name $prefix \\
        --threads $task.cpus \\
        $genome_arg \\
        $pon_arg \\
        $skip_pon_arg \\
        $assay_arg \\
        $pon_variant_arg \\
        $targets_arg \\
        $tfbs_arg \\
        $atac_arg \\
        $verbose_arg \\
        $output_format_arg \\
        $compress_arg \\
        $skip_targets_arg \\
        $gc_arg \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer version: //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "label\\tentropy\\tz_score" > ${prefix}.TFBS.tsv
    touch ${prefix}.TFBS.sync.tsv
    echo -e "label\\tentropy\\tz_score" > ${prefix}.ATAC.tsv
    touch ${prefix}.ATAC.sync.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
