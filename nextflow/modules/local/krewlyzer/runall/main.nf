/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER_RUNALL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Run all krewlyzer fragmentomics feature extraction tools on a single BAM.
    
    Outputs: Extract, Motif, FSC, FSR, FSD, WPS, OCF, Region Entropy, Region MDS
    Optional: mFSD (with --variants), UXM (with --bisulfite-bam)
    
    Panel mode: Use meta.assay (xs1/xs2) for gene-centric FSC and dual WPS output
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process KREWLYZER_RUNALL {
    tag "$meta.id"
    label 'process_high'

    container "ghcr.io/msk-access/krewlyzer:0.9.2"

    // `path: { ... }`, not a bare string. A directive string is evaluated when
    // the process is DEFINED, and `meta` only exists once a task is created --
    // 26 says "No such variable: meta" and refuses to load the module. 25
    // tolerated it. A closure defers evaluation to task time, and both accept
    // it; `saveAs` beside it was already in that form.
    publishDir path: { "${params.outdir}/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    input:
    // Each BAM with its index: htslib looks for the index beside the staged link, so an index
    // not staged is not found. Without the meth_bam's, UXM counted nothing and exited 0.
    tuple val(meta), path(bam), path(bai), path(mfsd_bam), path(mfsd_bai), path(bisulfite_bam), path(bisulfite_bai), path(variants), path(pon), path(targets), path(wps_anchors), path(wps_background)
    path fasta

    output:
    // Core outputs
    tuple val(meta), path("*.bed.gz"),               emit: bed
    tuple val(meta), path("*.bed.gz.tbi"),           emit: bed_index, optional: true
    tuple val(meta), path("*.metadata.tsv"),          emit: metadata, optional: true
    tuple val(meta), path("*.metadata.tsv.gz"),       emit: metadata_gz, optional: true
    tuple val(meta), path("*.metadata.parquet"),      emit: metadata_parquet, optional: true
    tuple val(meta), path("*.features.json"),        emit: features_json, optional: true

    // Written by run-all on Parquet runs. `optional` because a tsv-only run
    // skips validation entirely -- the contract describes the Parquet surface.
    // These were produced and then discarded: the module did not emit them, so
    // the fingerprint that makes cohort validation affordable never left the
    // work directory and KREWLYZER_VALIDATE_COHORT had nothing to gather.
    tuple val(meta), path("*.validation.json"),      emit: validation, optional: true
    tuple val(meta), path("*.fingerprint.json"),     emit: fingerprint, optional: true
    
    // FSC outputs — TSV/TSV.gz/Parquet (controlled by --output-format and --compress)
    tuple val(meta), path("*.FSC.tsv"),              emit: fsc, optional: true
    tuple val(meta), path("*.FSC.tsv.gz"),           emit: fsc_gz, optional: true
    tuple val(meta), path("*.FSC.parquet"),          emit: fsc_parquet, optional: true
    tuple val(meta), path("*.FSC.ontarget.tsv"),     emit: fsc_ontarget, optional: true
    tuple val(meta), path("*.FSC.ontarget.tsv.gz"),  emit: fsc_ontarget_gz, optional: true
    tuple val(meta), path("*.FSC.ontarget.parquet"), emit: fsc_ontarget_parquet, optional: true
    tuple val(meta), path("*.FSC.gene.tsv"),         emit: fsc_gene, optional: true
    tuple val(meta), path("*.FSC.gene.tsv.gz"),      emit: fsc_gene_gz, optional: true
    tuple val(meta), path("*.FSC.gene.parquet"),     emit: fsc_gene_parquet, optional: true
    tuple val(meta), path("*.FSC.regions.tsv"),      emit: fsc_regions, optional: true
    tuple val(meta), path("*.FSC.regions.tsv.gz"),   emit: fsc_regions_gz, optional: true
    tuple val(meta), path("*.FSC.regions.parquet"),  emit: fsc_regions_parquet, optional: true
    tuple val(meta), path("*.FSC.regions.e1only.tsv"), emit: fsc_e1, optional: true
    tuple val(meta), path("*.FSC.regions.e1only.tsv.gz"), emit: fsc_e1_gz, optional: true
    tuple val(meta), path("*.FSC.regions.e1only.parquet"), emit: fsc_e1_parquet, optional: true
    tuple val(meta), path("*.fsc_counts.tsv"),       emit: fsc_counts, optional: true
    tuple val(meta), path("*.fsc_counts.tsv.gz"),    emit: fsc_counts_gz, optional: true
    tuple val(meta), path("*.fsc_counts.parquet"),    emit: fsc_counts_parquet, optional: true
    tuple val(meta), path("*.fsc_counts.ontarget.tsv"), emit: fsc_counts_ontarget, optional: true
    tuple val(meta), path("*.fsc_counts.ontarget.tsv.gz"), emit: fsc_counts_ontarget_gz, optional: true
    tuple val(meta), path("*.fsc_counts.ontarget.parquet"), emit: fsc_counts_ontarget_parquet, optional: true
    
    // FSR outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.FSR.tsv"),              emit: fsr, optional: true
    tuple val(meta), path("*.FSR.tsv.gz"),           emit: fsr_gz, optional: true
    tuple val(meta), path("*.FSR.parquet"),          emit: fsr_parquet, optional: true
    tuple val(meta), path("*.FSR.ontarget.tsv"),     emit: fsr_ontarget, optional: true
    tuple val(meta), path("*.FSR.ontarget.tsv.gz"),  emit: fsr_ontarget_gz, optional: true
    tuple val(meta), path("*.FSR.ontarget.parquet"), emit: fsr_ontarget_parquet, optional: true
    
    // FSD outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.FSD.tsv"),              emit: fsd, optional: true
    tuple val(meta), path("*.FSD.tsv.gz"),           emit: fsd_gz, optional: true
    tuple val(meta), path("*.FSD.parquet"),          emit: fsd_parquet, optional: true
    tuple val(meta), path("*.FSD.ontarget.tsv"),     emit: fsd_ontarget, optional: true
    tuple val(meta), path("*.FSD.ontarget.tsv.gz"),  emit: fsd_ontarget_gz, optional: true
    tuple val(meta), path("*.FSD.ontarget.parquet"), emit: fsd_ontarget_parquet, optional: true
    
    // WPS outputs — always Parquet (ML-ready vectors)
    tuple val(meta), path("*.WPS.parquet"),          emit: wps, optional: true
    tuple val(meta), path("*.WPS.panel.parquet"),    emit: wps_panel, optional: true
    tuple val(meta), path("*.WPS_background.parquet"), emit: wps_background, optional: true
    
    // OCF outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.OCF.tsv"),              emit: ocf, optional: true
    tuple val(meta), path("*.OCF.tsv.gz"),           emit: ocf_gz, optional: true
    tuple val(meta), path("*.OCF.parquet"),          emit: ocf_parquet, optional: true
    tuple val(meta), path("*.OCF.sync.tsv"),         emit: ocf_sync, optional: true
    tuple val(meta), path("*.OCF.sync.tsv.gz"),      emit: ocf_sync_gz, optional: true
    tuple val(meta), path("*.OCF.sync.parquet"),     emit: ocf_sync_parquet, optional: true
    tuple val(meta), path("*.OCF.ontarget.tsv"),     emit: ocf_ontarget, optional: true
    tuple val(meta), path("*.OCF.ontarget.tsv.gz"),  emit: ocf_ontarget_gz, optional: true
    tuple val(meta), path("*.OCF.ontarget.parquet"), emit: ocf_ontarget_parquet, optional: true
    tuple val(meta), path("*.OCF.ontarget.sync.tsv"), emit: ocf_ontarget_sync, optional: true
    tuple val(meta), path("*.OCF.ontarget.sync.tsv.gz"), emit: ocf_ontarget_sync_gz, optional: true
    tuple val(meta), path("*.OCF.ontarget.sync.parquet"), emit: ocf_ontarget_sync_parquet, optional: true
    tuple val(meta), path("*.OCF.offtarget.tsv"),    emit: ocf_offtarget, optional: true
    tuple val(meta), path("*.OCF.offtarget.tsv.gz"), emit: ocf_offtarget_gz, optional: true
    tuple val(meta), path("*.OCF.offtarget.parquet"), emit: ocf_offtarget_parquet, optional: true
    tuple val(meta), path("*.OCF.offtarget.sync.tsv"), emit: ocf_offtarget_sync, optional: true
    tuple val(meta), path("*.OCF.offtarget.sync.tsv.gz"), emit: ocf_offtarget_sync_gz, optional: true
    tuple val(meta), path("*.OCF.offtarget.sync.parquet"), emit: ocf_offtarget_sync_parquet, optional: true
    
    // Motif outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.EndMotif.tsv"),         emit: end_motif, optional: true
    tuple val(meta), path("*.EndMotif.tsv.gz"),      emit: end_motif_gz, optional: true
    tuple val(meta), path("*.EndMotif.parquet"),     emit: end_motif_parquet, optional: true
    tuple val(meta), path("*.EndMotif.ontarget.tsv"), emit: end_motif_ontarget, optional: true
    tuple val(meta), path("*.EndMotif.ontarget.tsv.gz"), emit: end_motif_ontarget_gz, optional: true
    tuple val(meta), path("*.EndMotif.ontarget.parquet"), emit: end_motif_ontarget_parquet, optional: true
    tuple val(meta), path("*.EndMotif1mer.tsv"),     emit: end_motif_1mer, optional: true
    tuple val(meta), path("*.EndMotif1mer.tsv.gz"),  emit: end_motif_1mer_gz, optional: true
    tuple val(meta), path("*.EndMotif1mer.parquet"), emit: end_motif_1mer_parquet, optional: true
    tuple val(meta), path("*.BreakPointMotif.tsv"),  emit: bp_motif, optional: true
    tuple val(meta), path("*.BreakPointMotif.tsv.gz"), emit: bp_motif_gz, optional: true
    tuple val(meta), path("*.BreakPointMotif.parquet"), emit: bp_motif_parquet, optional: true
    tuple val(meta), path("*.BreakPointMotif.ontarget.tsv"), emit: bp_motif_ontarget, optional: true
    tuple val(meta), path("*.BreakPointMotif.ontarget.tsv.gz"), emit: bp_motif_ontarget_gz, optional: true
    tuple val(meta), path("*.BreakPointMotif.ontarget.parquet"), emit: bp_motif_ontarget_parquet, optional: true
    tuple val(meta), path("*.MDS.tsv"),              emit: mds, optional: true
    tuple val(meta), path("*.MDS.tsv.gz"),           emit: mds_gz, optional: true
    tuple val(meta), path("*.MDS.parquet"),          emit: mds_parquet, optional: true
    tuple val(meta), path("*.MDS.ontarget.tsv"),     emit: mds_ontarget, optional: true
    tuple val(meta), path("*.MDS.ontarget.tsv.gz"),  emit: mds_ontarget_gz, optional: true
    tuple val(meta), path("*.MDS.ontarget.parquet"), emit: mds_ontarget_parquet, optional: true
    
    // TFBS/ATAC outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.TFBS.tsv"),             emit: tfbs, optional: true
    tuple val(meta), path("*.TFBS.tsv.gz"),          emit: tfbs_gz, optional: true
    tuple val(meta), path("*.TFBS.parquet"),         emit: tfbs_parquet, optional: true
    tuple val(meta), path("*.TFBS.sync.tsv"),        emit: tfbs_sync, optional: true
    tuple val(meta), path("*.TFBS.sync.tsv.gz"),     emit: tfbs_sync_gz, optional: true
    tuple val(meta), path("*.TFBS.sync.parquet"),     emit: tfbs_sync_parquet, optional: true
    tuple val(meta), path("*.TFBS.ontarget.tsv"),    emit: tfbs_ontarget, optional: true
    tuple val(meta), path("*.TFBS.ontarget.tsv.gz"), emit: tfbs_ontarget_gz, optional: true
    tuple val(meta), path("*.TFBS.ontarget.parquet"), emit: tfbs_ontarget_parquet, optional: true
    tuple val(meta), path("*.TFBS.ontarget.sync.tsv"), emit: tfbs_ontarget_sync, optional: true
    tuple val(meta), path("*.TFBS.ontarget.sync.tsv.gz"), emit: tfbs_ontarget_sync_gz, optional: true
    tuple val(meta), path("*.TFBS.ontarget.sync.parquet"), emit: tfbs_ontarget_sync_parquet, optional: true
    tuple val(meta), path("*.ATAC.tsv"),             emit: atac, optional: true
    tuple val(meta), path("*.ATAC.tsv.gz"),          emit: atac_gz, optional: true
    tuple val(meta), path("*.ATAC.parquet"),         emit: atac_parquet, optional: true
    tuple val(meta), path("*.ATAC.sync.tsv"),        emit: atac_sync, optional: true
    tuple val(meta), path("*.ATAC.sync.tsv.gz"),     emit: atac_sync_gz, optional: true
    tuple val(meta), path("*.ATAC.sync.parquet"),     emit: atac_sync_parquet, optional: true
    tuple val(meta), path("*.ATAC.ontarget.tsv"),    emit: atac_ontarget, optional: true
    tuple val(meta), path("*.ATAC.ontarget.tsv.gz"), emit: atac_ontarget_gz, optional: true
    tuple val(meta), path("*.ATAC.ontarget.parquet"), emit: atac_ontarget_parquet, optional: true
    tuple val(meta), path("*.ATAC.ontarget.sync.tsv"), emit: atac_ontarget_sync, optional: true
    tuple val(meta), path("*.ATAC.ontarget.sync.tsv.gz"), emit: atac_ontarget_sync_gz, optional: true
    tuple val(meta), path("*.ATAC.ontarget.sync.parquet"), emit: atac_ontarget_sync_parquet, optional: true
    
    // Region MDS outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.MDS.exon.tsv"),         emit: mds_exon, optional: true
    tuple val(meta), path("*.MDS.exon.tsv.gz"),      emit: mds_exon_gz, optional: true
    tuple val(meta), path("*.MDS.exon.parquet"),     emit: mds_exon_parquet, optional: true
    tuple val(meta), path("*.MDS.gene.tsv"),         emit: mds_gene, optional: true
    tuple val(meta), path("*.MDS.gene.tsv.gz"),      emit: mds_gene_gz, optional: true
    tuple val(meta), path("*.MDS.gene.parquet"),     emit: mds_gene_parquet, optional: true
    
    
    // mFSD outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.mFSD.tsv"),             emit: mfsd, optional: true
    tuple val(meta), path("*.mFSD.tsv.gz"),          emit: mfsd_gz, optional: true
    tuple val(meta), path("*.mFSD.parquet"),         emit: mfsd_parquet, optional: true
    tuple val(meta), path("*.mFSD.distributions.tsv"), emit: mfsd_dist, optional: true
    tuple val(meta), path("*.mFSD.distributions.tsv.gz"), emit: mfsd_dist_gz, optional: true
    tuple val(meta), path("*.mFSD.distributions.parquet"), emit: mfsd_dist_parquet, optional: true
    
    // UXM outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.UXM.tsv"),              emit: uxm, optional: true
    tuple val(meta), path("*.UXM.tsv.gz"),           emit: uxm_gz, optional: true
    tuple val(meta), path("*.UXM.parquet"),          emit: uxm_parquet, optional: true
    
    // GC correction outputs — TSV/TSV.gz/Parquet
    tuple val(meta), path("*.correction_factors.tsv"), emit: gc_factors, optional: true
    tuple val(meta), path("*.correction_factors.tsv.gz"), emit: gc_factors_gz, optional: true
    tuple val(meta), path("*.correction_factors.parquet"), emit: gc_factors_parquet, optional: true
    tuple val(meta), path("*.correction_factors.ontarget.tsv"), emit: gc_factors_ontarget, optional: true
    tuple val(meta), path("*.correction_factors.ontarget.tsv.gz"), emit: gc_factors_ontarget_gz, optional: true
    tuple val(meta), path("*.correction_factors.ontarget.parquet"), emit: gc_factors_ontarget_parquet, optional: true
    
    // Versions
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    // Input file arguments
    def mfsd_bam_arg = mfsd_bam ? "--mfsd-bam ${mfsd_bam}" : ""
    def bisulfite_arg = bisulfite_bam ? "--bisulfite-bam ${bisulfite_bam}" : ""
    def variant_arg = variants ? "--variants ${variants}" : ""
    def targets_arg = targets ? "--target-regions ${targets}" : ""
    def pon_arg = pon ? "--pon-model ${pon}" : ""
    def wps_anchors_arg = wps_anchors ? "--wps-anchors ${wps_anchors}" : ""
    def wps_bg_arg = wps_background ? "--wps-background ${wps_background}" : ""
    
    // Meta-based arguments
    def assay_arg = meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? "--assay ${meta.assay.toLowerCase()}" : ""
    
    // Params-based arguments
    def strict_validation_arg = params.strict_validation ? "--strict-validation" : ""
    def genome_arg = params.genome ? "--genome ${params.genome}" : ""
    def mapq_arg = params.mapq != 20 ? "--mapq ${params.mapq}" : ""
    def minlen_arg = params.minlen != 65 ? "--minlen ${params.minlen}" : ""
    def maxlen_arg = params.maxlen != 1000 ? "--maxlen ${params.maxlen}" : ""
    def skip_dup_arg = params.skip_duplicates == false ? "--no-skip-duplicates" : ""
    def proper_pair_arg = params.require_proper_pair == false ? "--no-require-proper-pair" : ""
    def duplex_arg = params.duplex ? "--duplex" : ""
    def min_baseq_arg = params.min_baseq != 20 ? "--min-baseq ${params.min_baseq}" : ""
    def bait_padding_arg = params.bait_padding != 50 ? "--bait-padding ${params.bait_padding}" : ""
    def gc_arg = params.gc_correct == false ? "--no-gc-correct" : ""
    
    // Skip/disable flags
    def skip_pon_arg = params.skip_pon ? "--skip-pon" : ""
    def pon_variant_arg = params.pon_variant != 'all_unique' ? "--pon-variant ${params.pon_variant}" : ""
    def skip_targets_arg = params.skip_target_regions ? "--skip-target-regions" : ""
    def no_tfbs_arg = params.no_tfbs ? "--no-tfbs" : ""
    def no_atac_arg = params.no_atac ? "--no-atac" : ""
    def e1_disable_arg = params.disable_e1_aggregation ? "--disable-e1-aggregation" : ""
    def e1_mds_arg = params.region_mds_e1_only ? "--region-mds-e1-only" : ""
    
    // Output flags
    def json_arg = params.generate_json ? "--generate-json" : ""
    def debug_arg = params.verbose ? "--debug" : ""
    def output_format_arg = params.output_format && params.output_format != 'tsv' ? "--output-format ${params.output_format}" : ""
    def compress_arg = params.compress_tsv ? "--compress" : ""

    """
    krewlyzer run-all \\
        -i $bam \\
        -r $fasta \\
        --output ./ \\
        --threads $task.cpus \\
        --sample-name $prefix \\
        $mfsd_bam_arg \\
        $bisulfite_arg \\
        $variant_arg \\
        $targets_arg \\
        $pon_arg \\
        $wps_anchors_arg \\
        $wps_bg_arg \\
        $assay_arg \\
        $genome_arg \\
        $mapq_arg \\
        $minlen_arg \\
        $maxlen_arg \\
        $skip_dup_arg \\
        $proper_pair_arg \\
        $duplex_arg \\
        $min_baseq_arg \\
        $bait_padding_arg \\
        $gc_arg \\
        $skip_pon_arg \\
        $pon_variant_arg \\
        $skip_targets_arg \\
        $no_tfbs_arg \\
        $no_atac_arg \\
        $e1_disable_arg \\
        $e1_mds_arg \\
        $json_arg \\
        $output_format_arg \\
        $compress_arg \\
        $strict_validation_arg \\
        $debug_arg \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: \$(krewlyzer --version | sed 's/krewlyzer //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed.gz
    touch ${prefix}.bed.gz.tbi
    touch ${prefix}.FSC.tsv
    touch ${prefix}.FSR.tsv
    touch ${prefix}.FSD.tsv
    touch ${prefix}.WPS.parquet
    touch ${prefix}.WPS_background.parquet
    touch ${prefix}.OCF.tsv
    touch ${prefix}.OCF.sync.tsv
    touch ${prefix}.EndMotif.tsv
    touch ${prefix}.EndMotif1mer.tsv
    touch ${prefix}.BreakPointMotif.tsv
    touch ${prefix}.MDS.tsv
    touch ${prefix}.TFBS.tsv
    touch ${prefix}.TFBS.sync.tsv
    touch ${prefix}.ATAC.tsv
    touch ${prefix}.ATAC.sync.tsv
    touch ${prefix}.correction_factors.tsv
    touch ${prefix}.fsc_counts.tsv
    touch ${prefix}.mFSD.tsv
    touch ${prefix}.MDS.exon.tsv
    touch ${prefix}.MDS.gene.tsv
    echo -e "sample_id\ttotal_fragments" > ${prefix}.metadata.tsv
    echo -e "${prefix}\t0" >> ${prefix}.metadata.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        krewlyzer: 0.9.2
    END_VERSIONS
    """
}
