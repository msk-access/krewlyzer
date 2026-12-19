/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Main workflow for krewlyzer fragmentomics pipeline.
    
    Modes:
    - use_runall = true:  Unified run-all command per sample
    - use_runall = false: Individual tool-level modules (legacy)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { INPUT_CHECK } from '../../subworkflows/local/input_check/main'
include { TOOL_LEVEL } from '../../subworkflows/local/tool_level/main'
include { KREWLYZER_RUNALL } from '../../modules/local/krewlyzer/runall/main'
include { FILTER_MAF } from '../../modules/local/krewlyzer/filter_maf/main'
include { SPLIT_MAF }  from '../../modules/local/krewlyzer/split_maf/main'
include { KREWLYZER_VALIDATE_PON    } from '../../modules/local/krewlyzer/validate_pon/main'
include { KREWLYZER_VALIDATE_COHORT } from '../../modules/local/krewlyzer/validate_cohort/main'

workflow KREWLYZER {
    take:
    rows   // the samplesheet's rows, read and checked by samplesheetRows before any channel ran
    fasta

    main:
    ch_versions = Channel.empty()

    // run-all writes Parquet, and with it the fingerprint the cohort check
    // reads, only for these two values; it treats any other as 'tsv'.
    def writes_parquet = params.output_format in ['parquet', 'both']

    // Parquet is the default as of 0.9.0, so this only fires when someone has
    // deliberately excluded it, or misspelled it. Both consequences are silent
    // downstream -- every reader there swallows exceptions and yields an empty
    // feature dict -- so they are worth saying once, where they can still be
    // changed.
    if (!writes_parquet) {
        log.warn "output_format is '${params.output_format}': run-all writes Parquet only for " +
                 "'parquet' or 'both', so this cohort will contain no Parquet, which is the " +
                 "only format the downstream consumer reads, and output validation, per " +
                 "sample and across the cohort, will be skipped. Use 'parquet' or 'both' " +
                 "for data destined for modelling."
    }

    // =====================================================
    // 1. PARSE AND VALIDATE SAMPLESHEET
    // =====================================================
    INPUT_CHECK(rows)
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions.first())

    // =====================================================
    // 2. MODE SELECTION
    // =====================================================
    
    if (params.use_runall) {
        // =====================================================
        // RUN-ALL MODE: FILTER_MAF → map → RUNALL (join-free)
        // File paths ride through FILTER_MAF as meta fields,
        // then .map() reconstructs the RUNALL tuple.
        // Guaranteed streaming — no join operator blocking.
        // =====================================================

        // --- MAF preparation -------------------------------------------
        //
        // Samples that share a MAF are split in ONE pass instead of one job
        // each. FILTER_MAF re-scanned the whole cohort MAF per sample, so a
        // 16,552-sample run did 16,552 full scans of one file, each a separate
        // SLURM job, while holding half the queue upstream of RUNALL.
        //
        // Grouped on (maf, single_sample) so only samples that would have done
        // identical work are batched. Per-sample MAFs yield one task each and
        // behave exactly as before. A VCF-only sample bypasses both: SPLIT_MAF
        // and FILTER_MAF only read MAF, and a VCF is not filtered by sample.
        // Samples with neither keep FILTER_MAF, whose Mode 3 writes the
        // header-only placeholder.
        //
        // Order is precedence: `branch` takes the first match, so a MAF wins
        // over a VCF (INPUT_CHECK warns when a row has both).
        ch_maf_split = INPUT_CHECK.out.maf_for_filter
            .branch { meta, maf ->
                has_maf    : maf
                has_vcf    : meta._vcf
                no_variants: true
            }

        // groupTuple is a barrier, and deliberately so: this channel comes
        // straight from the samplesheet, so it completes in seconds, and
        // nothing downstream could start before the MAFs existed anyway.
        // The sample ids go to SPLIT_MAF as a FILE, never interpolated into its
        // script. Injecting them cost a 16,552-sample run: Nextflow strips a
        // script block's common indentation *after* interpolation, so 16,552
        // zero-indent id lines left no common prefix, the Python kept its block
        // indent, and the task died on line 2 with IndentationError.
        //
        // The filename is derived from the group key, so it is stable across
        // runs and `-resume` still hits. Written here rather than in a process
        // because it is one small text file per distinct MAF, not work.
        ch_grouped = ch_maf_split.has_maf
            .map { meta, maf -> [ [maf, meta.single_sample ?: false], meta ] }
            .groupTuple()
            .map { key, metas ->
                def dir = file("${workflow.workDir}/split-maf-ids")
                dir.mkdirs()
                def ids = file("${dir}/${Math.abs(key.toString().hashCode())}.ids.txt")
                ids.text = metas.collect { it.id }.join('\n') + '\n'
                [ metas, key[1], key[0], ids ]
            }

        SPLIT_MAF(ch_grouped)
        ch_versions = ch_versions.mix(SPLIT_MAF.out.versions.first())

        // The metas ride through SPLIT_MAF, so re-pairing is a map and not a
        // join -- this workflow is deliberately join-free so RUNALL streams.
        // SPLIT_MAF guarantees one file per requested sample, so a null here is
        // a bug in that contract, not an expected absence: fail loudly rather
        // than drop the sample and shorten the cohort in silence.
        ch_split_paired = SPLIT_MAF.out.maf
            .flatMap { metas, files ->
                def as_list = files instanceof List ? files : [files]
                def by_id = as_list.collectEntries { f ->
                    [ (f.name - '.filtered.maf'): f ]
                }
                metas.collect { meta ->
                    def f = by_id[meta.id]
                    if (f == null) {
                        error "SPLIT_MAF emitted no file for '${meta.id}'. One " +
                              "file per requested sample is its contract; a " +
                              "missing file would silently drop the sample."
                    }
                    [meta, f]
                }
            }

        // --- FILTER_MAF: only samples with no variants (header-only placeholder) ---
        FILTER_MAF(ch_maf_split.no_variants)
        ch_versions = ch_versions.mix(FILTER_MAF.out.versions.first())

        // --- Reconstruct RUNALL tuple from meta fields + variant file ---
        // The variants slot is the filtered MAF, the placeholder, or the VCF.
        ch_runall = ch_split_paired
            .mix(FILTER_MAF.out.maf)
            .mix(ch_maf_split.has_vcf.map { meta, _maf -> [meta, meta._vcf] })
            .map { meta, variants ->
                [meta, meta._bam, meta._bai,
                 meta._mfsd_bam ?: [], meta._mfsd_bai ?: [],
                 meta._bisulfite ?: [], meta._bisulfite_bai ?: [],
                 variants,
                 meta._pon ?: [], meta._targets ?: [],
                 meta._wps_anchors ?: [], meta._wps_bg ?: []]
            }

        KREWLYZER_RUNALL(ch_runall, fasta)
        ch_versions = ch_versions.mix(KREWLYZER_RUNALL.out.versions.first())
        
        // Map outputs
        ch_fsc = KREWLYZER_RUNALL.out.fsc
        ch_fsr = KREWLYZER_RUNALL.out.fsr
        ch_fsd = KREWLYZER_RUNALL.out.fsd
        ch_wps = KREWLYZER_RUNALL.out.wps
        ch_ocf = KREWLYZER_RUNALL.out.ocf
        ch_mds = KREWLYZER_RUNALL.out.mds
        ch_features_json = KREWLYZER_RUNALL.out.features_json
        ch_fingerprints  = KREWLYZER_RUNALL.out.fingerprint.map { _meta, fp -> fp }
        
    } else {
        // =====================================================
        // TOOL-LEVEL MODE: Individual modules
        // =====================================================
        
        // Filter multi-sample MAFs (only needed for tool-level mode)
        FILTER_MAF(INPUT_CHECK.out.maf_multi.map { meta, bam, bai, maf -> [meta, maf] })
        ch_versions = ch_versions.mix(FILTER_MAF.out.versions.first())
        
        // Filter out empty MAFs (header-only files < 100 bytes)
        ch_filtered_valid = FILTER_MAF.out.maf
            .filter { meta, filtered_maf -> filtered_maf.size() > 100 }
        
        ch_mfsd_filtered = INPUT_CHECK.out.maf_multi
            .map { meta, bam, bai, maf -> [meta.id, meta, bam, bai] }
            .join(ch_filtered_valid.map { meta, filtered_maf -> [meta.id, filtered_maf] })
            .map { id, meta, bam, bai, filtered_maf -> [meta, bam, bai, filtered_maf] }
        
        // VCFs need no filtering; a MAF on the same row takes precedence.
        ch_mfsd_all = ch_mfsd_filtered
            .mix(INPUT_CHECK.out.maf_single)
            .mix(INPUT_CHECK.out.vcf_only)
        
        TOOL_LEVEL(
            INPUT_CHECK.out.extract,
            INPUT_CHECK.out.beds,
            INPUT_CHECK.out.methyl,
            ch_mfsd_all,
            fasta
        )
        ch_versions = ch_versions.mix(TOOL_LEVEL.out.versions)
        
        // Map outputs
        ch_fsc = TOOL_LEVEL.out.fsc
        ch_fsr = TOOL_LEVEL.out.fsr
        ch_fsd = TOOL_LEVEL.out.fsd
        ch_wps = TOOL_LEVEL.out.wps
        ch_ocf = TOOL_LEVEL.out.ocf
        ch_mds = TOOL_LEVEL.out.mds
        ch_features_json = Channel.empty()
        // Tool-level mode has no run-all step to emit fingerprints. Cohort
        // validation is skipped rather than run on a partial set, which would
        // report degeneracy findings that are artefacts of the missing samples.
        // That also leaves a sample that produced nothing unreported, so say so.
        ch_fingerprints = Channel.empty()
        log.warn "use_runall is false: tool-level mode runs no cohort validation, so a sample " +
                 "that produced nothing is not reported. After the run, " +
                 "`krewlyzer validate-output ${params.outdir} --expect ${params.samplesheet}` " +
                 "names each one."
    }

    // =====================================================
    // PON VALIDATION
    // =====================================================
    // Check the reference before anything is measured against it. Runs once
    // per pipeline rather than once per sample -- the PON is the same file for
    // all of them.
    //
    // Wired here rather than added as a module and left to be called later:
    // an unwired module is exactly the defect #34 fixed, and it looks like
    // coverage while providing none.
    //
    // Not under --skip_pon: the run will not use the PON, so a missing or
    // invalid one must not stop it (`checkIfExists` would).
    ch_pon_report = Channel.empty()
    if (params.pon_model && !params.skip_pon) {
        KREWLYZER_VALIDATE_PON(Channel.fromPath(params.pon_model, checkIfExists: true, glob: false))
        ch_versions   = ch_versions.mix(KREWLYZER_VALIDATE_PON.out.versions)
        ch_pon_report = KREWLYZER_VALIDATE_PON.out.report
    }

    // =====================================================
    // COHORT VALIDATION (gather)
    // =====================================================
    // Degeneracy is inherently cross-sample: every sample can pass on its own
    // while a metric is constant across all of them. This is the gather half
    // of that check, and it was never wired up -- the module existed and
    // nothing called it.
    //
    // It is also the one place that sees the whole cohort, so it is given the
    // samples meant to run and names each one with no fingerprint: a sample
    // whose failed run-all was ignored (as the institutional profile does), or
    // whose run-all finished without its output check, otherwise leaves the
    // cohort short, with exit status 0 and nothing to say so. The ids are the rows'
    // own `sample` values, which run-all is given as --sample-name.
    //
    // It reports; it never fails the run (--exit-zero, and its retry-then-
    // ignore policy in nextflow.config). What it found is printed below as
    // WARNs, and every finding is in pipeline_info/cohort.validation.json.
    //
    // Only where run-all writes fingerprints: run-all mode, Parquet output.
    ch_cohort_report = Channel.empty()
    if (params.use_runall && writes_parquet) {
        ch_expected = rows
            .map { row -> row.sample }
            .collectFile(name: 'expected_samples.txt', newLine: true, sort: true)
        // ifEmpty: with no fingerprint at all the step still runs, to name every sample.
        KREWLYZER_VALIDATE_COHORT(ch_fingerprints.collect(sort: true).ifEmpty([]), ch_expected)
        ch_versions      = ch_versions.mix(KREWLYZER_VALIDATE_COHORT.out.versions)
        ch_cohort_report = KREWLYZER_VALIDATE_COHORT.out.report

        // The lines are made by validate-cohort (--warnings-out), capped and
        // ready to print, rather than parsed from the report here: an exception
        // in a subscribe closure ends the run, which this step must not do.
        KREWLYZER_VALIDATE_COHORT.out.warnings.subscribe { lines ->
            try {
                lines.readLines().findAll { line -> line.trim() }.each { line ->
                    log.warn "Cohort validation: ${line}"
                }
            } catch (Exception e) {
                log.warn "Cohort validation: could not read its findings " +
                         "(${e.getClass().getSimpleName()}); every one is in " +
                         "${params.outdir}/pipeline_info/cohort.validation.json"
            }
        }
        // An ignored task emits nothing at all; say so rather than nothing.
        ch_cohort_report.count().subscribe { n ->
            if (n == 0) {
                log.warn "Cohort validation wrote no report in this run (its task failed; see " +
                         "the execution trace). Any cohort.validation.json in pipeline_info is " +
                         "from an earlier run."
            }
        }
    }

    emit:
    fsc           = ch_fsc
    fsr           = ch_fsr
    fsd           = ch_fsd
    wps           = ch_wps
    ocf           = ch_ocf
    mds           = ch_mds
    features_json = ch_features_json
    fingerprints  = ch_fingerprints
    cohort_report = ch_cohort_report
    pon_report    = ch_pon_report
    versions      = ch_versions
}
