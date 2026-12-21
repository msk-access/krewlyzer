/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_REGION_MDS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Per-Region Motif Diversity Score (MDS) at exon/gene level.
    Calculates MDS for each gene's exons, with E1 (first exon) tracking.
    Based on Helzer et al. (2025) methodology.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_REGION_MDS {
    tag "$meta.id"
    label 'process_high'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    // Into the sample's folder, as run-all publishes. `{sample}.metadata.*` is never among a
    // tool's outputs: it is downstream's completion marker.
    publishDir path: { "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    // The sample's PON and targets, resolved once by INPUT_CHECK as run-all's are ([] if none):
    // only fragments on the targets are counted, and the PON is compared with them. The assay,
    // which picks the bundled gene BED, comes from meta as it does for run-all.
    tuple val(meta), path(bam), path(bai), path(pon), path(targets)
    path fasta

    output:
    // In params.output_format.
    tuple val(meta), path("*.MDS.exon.{parquet,tsv,tsv.gz}"), emit: mds_exon
    tuple val(meta), path("*.MDS.gene.{parquet,tsv,tsv.gz}"), emit: mds_gene
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genome_arg = params.genome ? "--genome ${params.genome}" : "--genome hg19"
    def assay_arg = meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? "--assay ${meta.assay.toLowerCase()}" : ""
    def pon_arg = pon ? "--pon-model ${pon}" : ""
    def targets_arg = targets ? "--target-regions ${targets}" : ""
    def skip_targets_arg = params.skip_target_regions ? "--skip-target-regions" : ""
    def pon_variant_arg = params.pon_variant != 'all_unique' ? "--pon-variant ${params.pon_variant}" : ""
    // run-all's read filters, which it applies to Region-MDS.
    def mapq_arg = params.mapq != 20 ? "--mapq ${params.mapq}" : ""
    def minlen_arg = params.minlen != 65 ? "--minlen ${params.minlen}" : ""
    def maxlen_arg = params.maxlen != 1000 ? "--maxlen ${params.maxlen}" : ""
    def skip_pon_arg = params.skip_pon ? "--skip-pon" : ""
    def verbose_arg = params.verbose ? "--verbose" : ""
    def output_format_arg = params.output_format && params.output_format != 'tsv' ? "--output-format ${params.output_format}" : ""
    def compress_arg = params.compress_tsv ? "--compress" : ""
    def silent_arg = params.silent ? "--silent" : ""

    """
    krewlyzer region-mds \\
        $bam \\
        $fasta \\
        ./ \\
        --sample-name $prefix \\
        --threads $task.cpus \\
        $genome_arg \\
        $assay_arg \\
        $targets_arg \\
        $skip_targets_arg \\
        $pon_arg \\
        $skip_pon_arg \\
        $pon_variant_arg \\
        $mapq_arg \\
        $minlen_arg \\
        $maxlen_arg \\
        $verbose_arg \\
        $output_format_arg \\
        $compress_arg \\
        $silent_arg \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer version: //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "gene\\tname\\tchrom\\tstart\\tend\\tstrand\\tn_fragments\\tmds" > ${prefix}.MDS.exon.tsv
    echo -e "gene\\tn_exons\\tn_fragments\\tmds_mean\\tmds_e1\\tmds_std" > ${prefix}.MDS.gene.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
