/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TOOL_LEVEL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Individual tool-level subworkflow for krewlyzer pipeline.
    
    Runs each fragmentomics tool as a separate process.
    Supports pre-extracted BED files (skips extraction).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { KREWLYZER_EXTRACT } from '../../../modules/local/krewlyzer/extract/main'
include { KREWLYZER_FSC } from '../../../modules/local/krewlyzer/fsc/main'
include { KREWLYZER_FSR } from '../../../modules/local/krewlyzer/fsr/main'
include { KREWLYZER_FSD } from '../../../modules/local/krewlyzer/fsd/main'
include { KREWLYZER_WPS } from '../../../modules/local/krewlyzer/wps/main'
include { KREWLYZER_OCF } from '../../../modules/local/krewlyzer/ocf/main'
include { KREWLYZER_MOTIF } from '../../../modules/local/krewlyzer/motif/main'
include { KREWLYZER_MFSD } from '../../../modules/local/krewlyzer/mfsd/main'
include { KREWLYZER_REGION_ENTROPY } from '../../../modules/local/krewlyzer/region_entropy/main'
include { KREWLYZER_REGION_MDS } from '../../../modules/local/krewlyzer/region_mds/main'
include { KREWLYZER_UXM } from '../../../modules/local/krewlyzer/uxm/main'

workflow TOOL_LEVEL {
    take:
    ch_extract_in // [meta, bam, bai, pon, targets, wps_anchors]
    ch_beds_in    // [meta, bed, pon, targets, wps_anchors] - pre-extracted
    ch_methyl_in  // [meta, mbam, mbai]
    ch_mfsd_in    // [meta, bam, bai, maf] - already filtered; the mFSD BAM (meta.mfsd_duplex)
    fasta

    main:
    ch_versions = Channel.empty()

    // =====================================================
    // 0. REFUSE A SAMPLE RUN-ALL PUBLISHED
    // =====================================================
    // `{sample}.metadata.*` is downstream's completion marker, and only run-all publishes it
    // (extract's is held back). Every module here publishes into the same `{outdir}/{sample}/`:
    // over a run-all sample, a new BED, new GC factor tables and new feature tables replaced
    // run-all's while its record still said `ran`, and a factor table the new extract did not fit
    // was left as it was. The CLI refuses such a rerun, but each task starts in an empty work
    // folder and never sees the published one, so each sample is checked here, before any of its
    // tool-level tasks: other samples' tasks may already have published when one is refused.
    // Tool-level mode publishes no record, so `-resume` of a tool-level run is not refused.
    //
    // Any record in the folder, by suffix rather than by `meta.id`: run-all names it by its
    // `task.ext.prefix`. `glob: false`, since `publishDir` takes the path literally and a `[` in
    // a sample id would otherwise make `file()` a pattern. `eachFile`, because 26.04 deprecates
    // `listFiles()`.
    def refuse_a_published_record = { row ->
        def meta = row[0]
        def folder = file("${params.outdir}/${meta.id}", glob: false)
        def records = []
        if (folder.isDirectory()) {
            folder.eachFile { f ->
                if (f.name ==~ /.*\.metadata\.(parquet|tsv|tsv\.gz)/) {
                    records.add(f)
                }
            }
        }
        if (records) {
            error "Sample '${meta.id}': ${folder} holds ${records.collect { f -> f.name }.join(', ')}, " +
                "the record a run-all published. Tool-level mode would publish a new BED and new " +
                "tables beside that record, which would go on describing the earlier run. " +
                "Use a fresh --outdir."
        }
        return row
    }
    ch_extract = ch_extract_in.map(refuse_a_published_record)
    ch_beds    = ch_beds_in.map(refuse_a_published_record)
    ch_methyl  = ch_methyl_in.map(refuse_a_published_record)
    ch_mfsd    = ch_mfsd_in.map(refuse_a_published_record)

    // Every tool is given the sample's PON, targets and WPS anchors, as INPUT_CHECK resolved them
    // for run-all. They came from the pipeline-wide params for five tools, so a sample whose row
    // or assay named another PON or BED was computed against the wrong one.

    // =====================================================
    // 1. EXTRACTION (BAM → BED.gz)
    // =====================================================
    KREWLYZER_EXTRACT(
        ch_extract.map { meta, bam, bai, pon, targets, anchors -> [meta, bam, bai, targets] },
        fasta
    )
    ch_versions = ch_versions.mix(KREWLYZER_EXTRACT.out.versions)

    // Combine extracted BEDs with extract's GC factor tables and the sample's settings.
    // A tool looks for the tables beside the BED (`gc_assets.resolve_gc_factors`), as run-all's
    // feature pass does, and follows a linked BED to where extraction wrote it (`bed_as_extracted`).
    // Nextflow stages inputs as links by default, so that is extract's work folder: the tool reads
    // the tables extraction wrote there, and the staged ones go unread. Staged as copies
    // (`stageInMode 'copy'`), the staged tables are the only ones beside the BED, and without them
    // every tool would run without GC correction: only extraction fits a table.
    ch_extracted = KREWLYZER_EXTRACT.out.bed
        .join(KREWLYZER_EXTRACT.out.gc_factors, remainder: true)
        .join(ch_extract.map { meta, bam, bai, pon, targets, anchors -> [meta, pon, targets, anchors] })
        .map { meta, bed, gc, pon, targets, anchors -> [meta, bed, gc ?: [], pon, targets, anchors] }

    // Merge with pre-extracted BEDs, which come with no tables staged: staged as a link, a BED is
    // read with any tables beside the file it links to; staged as a copy, with none.
    ch_all_beds = ch_extracted.mix(
        ch_beds.map { meta, bed, pon, targets, anchors -> [meta, bed, [], pon, targets, anchors] }
    )

    // =====================================================
    // 2. PARALLEL FEATURE EXTRACTION
    // =====================================================

    // [meta, bed, gc_factors, pon, targets]: what every BED-reading tool but WPS takes
    ch_bed_settings = ch_all_beds.map { meta, bed, gc, pon, targets, anchors -> [meta, bed, gc, pon, targets] }

    // FSC - Fragment Size Coverage
    KREWLYZER_FSC(ch_bed_settings)
    ch_versions = ch_versions.mix(KREWLYZER_FSC.out.versions)

    // FSR - Fragment Size Ratio
    KREWLYZER_FSR(ch_bed_settings)
    ch_versions = ch_versions.mix(KREWLYZER_FSR.out.versions)

    // FSD - Fragment Size Distribution
    KREWLYZER_FSD(ch_bed_settings)
    ch_versions = ch_versions.mix(KREWLYZER_FSD.out.versions)

    // WPS - Windowed Protection Score (also takes the sample's anchors)
    KREWLYZER_WPS(
        ch_all_beds,
        params.wps_background ? file(params.wps_background, glob: false) : []
    )
    ch_versions = ch_versions.mix(KREWLYZER_WPS.out.versions)

    // OCF - Orientation-aware cfDNA Fragmentation
    KREWLYZER_OCF(ch_bed_settings)
    ch_versions = ch_versions.mix(KREWLYZER_OCF.out.versions)

    // REGION_ENTROPY - TFBS/ATAC size entropy
    KREWLYZER_REGION_ENTROPY(ch_bed_settings)
    ch_versions = ch_versions.mix(KREWLYZER_REGION_ENTROPY.out.versions)

    // MOTIF - End motif and MDS, read from the BAM as run-all reads them during extraction.
    // It was handed the BED, in a tuple one item short of its input, so it could not run.
    ch_bam_settings = ch_extract.map { meta, bam, bai, pon, targets, anchors -> [meta, bam, bai, pon, targets] }
    KREWLYZER_MOTIF(ch_bam_settings, fasta)
    ch_versions = ch_versions.mix(KREWLYZER_MOTIF.out.versions)

    // REGION_MDS - Per-gene/exon Motif Diversity Score (BAM-based; the assay comes from meta).
    // Only for a sample with an assay, as run-all: its gene BED is the assay's. Without one the
    // tool falls back to the WGS gene BED and wrote tables run-all never writes. Given the
    // sample's targets as MOTIF is: it counts the fragments on them, and its PON is compared
    // with them, as the PON check compares it.
    KREWLYZER_REGION_MDS(
        ch_bam_settings
            .filter { meta, bam, bai, pon, targets -> meta.assay && !(meta.assay in ['UNKNOWN', 'WGS']) },
        fasta
    )
    ch_versions = ch_versions.mix(KREWLYZER_REGION_MDS.out.versions)

    // =====================================================
    // 3. METHYLATION (UXM)
    // =====================================================
    KREWLYZER_UXM(ch_methyl)
    ch_versions = ch_versions.mix(KREWLYZER_UXM.out.versions)

    // =====================================================
    // 4. mFSD (Mutant Fragment Size Distribution)
    // =====================================================
    // mFSD reads the BAM, as run-all's does, and weights each fragment by its own population's
    // GC model: extract's tables and the sample's targets, from its BED's settings. Joined by
    // sample ID, since mFSD's meta carries `mfsd_duplex`. `remainder` keeps an mFSD row with no
    // BED (an `mfsd_bam`-only row), which pads the settings with one null: no extraction, so no
    // tables. A BED sample with no mFSD row comes back with a null meta and is dropped.
    ch_mfsd_settings = ch_mfsd
        .map { meta, bam, bai, variants -> [meta.id, meta, bam, bai, variants] }
        .join(
            ch_all_beds.map { meta, bed, gc, pon, targets, anchors -> [meta.id, [gc, targets]] },
            remainder: true
        )
        .filter { row -> row[1] != null }
        .map { id, meta, bam, bai, variants, settings -> [meta, bam, bai, variants, settings ? settings[0] : [], settings ? settings[1] : []] }
    KREWLYZER_MFSD(ch_mfsd_settings, fasta)
    ch_versions = ch_versions.mix(KREWLYZER_MFSD.out.versions)

    emit:
    fsc      = KREWLYZER_FSC.out.table
    fsr      = KREWLYZER_FSR.out.table
    fsd      = KREWLYZER_FSD.out.table
    wps      = KREWLYZER_WPS.out.parquet
    ocf      = KREWLYZER_OCF.out.table
    mds      = KREWLYZER_MOTIF.out.mds
    mfsd     = KREWLYZER_MFSD.out.mfsd
    uxm      = KREWLYZER_UXM.out.table
    versions = ch_versions
}
