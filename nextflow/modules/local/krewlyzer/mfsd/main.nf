/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_MFSD
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Mutant Fragment Size Distribution - variant-level fragment profiles.
    Compares fragment sizes near somatic variants vs. background.
    
    GC correction: each fragment is weighted by its own population's model from extract, an
    on-target fragment by the on-target table and any other by the off-target one, as run-all's
    mFSD is. Supports duplex weighting for consensus BAMs.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_MFSD {
    tag "$meta.id"
    label 'process_medium'
    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    // Into the sample's folder, as run-all publishes. `{sample}.metadata.*` is never among a
    // tool's outputs: it is downstream's completion marker.
    publishDir path: { "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    // extract's factor tables ([] if none) and the sample's targets, resolved once by INPUT_CHECK
    // as run-all's are ([] if none).
    tuple val(meta), path(bam), path(bai), path(variants), path(correction_factors), path(targets)
    path fasta                    // Reference FASTA: each fragment's GC, for GC correction

    output:
    // In params.output_format: krewlyzer leaves only the run's formats, not Rust's raw TSV.
    tuple val(meta), path("*.mFSD.{parquet,tsv,tsv.gz}")              , emit: mfsd
    // Only when asked for through task.ext.args (`--output-distributions`); run-all writes none.
    tuple val(meta), path("*.mFSD.distributions.{parquet,tsv,tsv.gz}"), emit: distributions, optional: true
    tuple val(meta), path("*.filtered.maf")          , emit: filtered_maf, optional: true
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    // GC correction: factors are looked up by each fragment's GC, which mFSD computes from the
    // reference, so the reference goes with them (without it, factors were silently ignored).
    // extract names each population's table (gc_assets.factor_table_base); in more than one
    // format, the Parquet is read first, as the resolver reads it (FACTOR_KINDS). Each is told by
    // how its name ends: a sample ID may hold `.correction_factors.ontarget.` itself.
    def tables = (correction_factors instanceof Collection ? correction_factors : [correction_factors])
        .findAll { it }
        .sort { it.name.endsWith('.parquet') ? 0 : 1 }
    def ontarget = tables.find { it.name ==~ /.*\.correction_factors\.ontarget\.(parquet|tsv\.gz|tsv)/ }
    def offtarget = tables.find { it.name ==~ /.*\.correction_factors\.(parquet|tsv\.gz|tsv)/ }
    def gc_factors_arg = offtarget ? "--correction-factors ${offtarget}" : ""
    def gc_ontarget_arg = ontarget ? "--correction-factors-ontarget ${ontarget}" : ""
    def ref_arg = fasta ? "--reference ${fasta}" : ""
    // The targets decide which fragments are on target, as for MOTIF.
    def assay_arg = meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? "--assay ${meta.assay.toLowerCase()}" : ""
    def genome_arg = params.genome ? "--genome ${params.genome}" : ""
    def targets_arg = targets ? "--target-regions ${targets}" : ""
    def skip_targets_arg = params.skip_target_regions ? "--skip-target-regions" : ""
    
    // Filter and algorithm settings (use pipeline params with defaults)
    def mapq_arg = params.mapq != 20 ? "--mapq ${params.mapq}" : ""
    def minlen_arg = params.minlen != 65 ? "--minlen ${params.minlen}" : ""
    def maxlen_arg = params.maxlen != 1000 ? "--maxlen ${params.maxlen}" : ""
    def min_baseq_arg = params.min_baseq != 20 ? "--min-baseq ${params.min_baseq}" : ""
    def skip_dup_arg = params.skip_duplicates == false ? "--no-skip-duplicates" : ""
    def proper_pair_arg = params.require_proper_pair == false ? "--no-require-proper-pair" : ""
    // Duplex weighting for the samplesheet's duplex `mfsd_bam`, as run-all switches it on.
    def duplex_arg = params.duplex || meta.mfsd_duplex ? "--duplex" : ""
    def verbose_arg = params.verbose ? "--verbose" : ""
    def output_format_arg = params.output_format && params.output_format != 'tsv' ? "--output-format ${params.output_format}" : ""
    def compress_arg = params.compress_tsv ? "--compress" : ""

    """
    krewlyzer mfsd \\
        -i $bam \\
        -V $variants \\
        --output ./ \\
        --sample-name $prefix \\
        --threads $task.cpus \\
        $gc_factors_arg \\
        $gc_ontarget_arg \\
        $ref_arg \\
        $assay_arg \\
        $genome_arg \\
        $targets_arg \\
        $skip_targets_arg \\
        $mapq_arg \\
        $minlen_arg \\
        $maxlen_arg \\
        $min_baseq_arg \\
        $skip_dup_arg \\
        $proper_pair_arg \\
        $duplex_arg \\
        $verbose_arg \\
        $output_format_arg \\
        $compress_arg \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "variant_id\\tmean_size\\tmedian_size" > ${prefix}.mFSD.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
