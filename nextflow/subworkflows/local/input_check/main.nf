/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INPUT_CHECK
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Samplesheet validation and asset resolution for krewlyzer pipeline.
    
    Features:
    - Read and check the samplesheet while the workflow is built (samplesheetRows)
    - Parse each row; route it by the columns it names
    - Auto-detect BAM indexes
    - Resolve PON, targets, WPS anchors from assay codes
    - Handle single_sample_maf bypass
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Auto-detect BAM index.
//
// A function, not a closure assigned to a variable. Nextflow 26 rejects the
// latter at the top level of a script -- "Statements cannot be mixed with
// script declarations" -- and the file will not compile. A function
// declaration IS a script declaration, so it is allowed in both 25 and 26.
//
// Safe to change because every call site invokes it as `get_index(bam)`; it is
// never passed around as a value, which is the one usage a function could not
// serve.
def get_index(bam) {
    def bai = file("${bam}.bai")
    if (!bai.exists()) bai = file("${bam.toString().replace('.bam', '.bai')}")
    return bai
}

// Asset resolution, as top-level FUNCTIONS.
//
// These were closures assigned inside the workflow body. Nextflow 26 parses
// that but cannot resolve the names from inside the nested `.map { }` that
// calls them -- "`resolvePon` is not defined". Placement was not the only
// thing 26 tightened; closure scoping was too.
//
// Each lookup table moves into the function that uses it. Each was used by
// exactly one, so nothing is duplicated -- and leaving them at the top level
// as `def x = [...]` would just be the statement-vs-declaration error again.
//
// A skip flag is checked first and wins over every source, the samplesheet
// included. The modules pass `--skip-pon` / `--skip-target-regions` from params
// on their own; a resolved file alongside that flag is a pair
// asset_resolution rejects with ValueError, so the task fails (and under a
// retry-then-ignore profile the run reports complete without those tables).
def resolvePon(row) {
    def assayToPon = [
        'XS1': 'GRCh37/xs1.pon.parquet',
        'XS2': 'GRCh37/xs2.pon.parquet',
        'WGS': 'GRCh37/wgs.pon.parquet'
    ]
    if (params.skip_pon) return []
    if (row.pon) return file(row.pon)
    if (row.assay && params.asset_dir && assayToPon[row.assay]) {
        def assay_pon = file("${params.asset_dir}/pon/${assayToPon[row.assay]}")
        if (assay_pon.exists()) return assay_pon
        log.warn "PON not found for assay ${row.assay}: ${assay_pon}"
    }
    if (params.pon_model) return file(params.pon_model)
    return []
}

def resolveTargets(row) {
    def assayToTargets = [
        'XS1': 'GRCh37/xs1.targets.bed',
        'XS2': 'GRCh37/xs2.targets.bed'
    ]
    if (params.skip_target_regions) return []
    if (row.targets) return file(row.targets)
    if (row.assay && params.asset_dir && assayToTargets[row.assay]) {
        def assay_targets = file("${params.asset_dir}/targets/${assayToTargets[row.assay]}")
        if (assay_targets.exists()) return assay_targets
        log.warn "Targets not found for assay ${row.assay}: ${assay_targets}"
    }
    if (params.targets) return file(params.targets)
    return []
}

def resolveWpsAnchors(row) {
    def assayToWpsAnchors = [
        'XS1': 'GRCh37/xs1.wps_anchors.bed.gz',
        'XS2': 'GRCh37/xs2.wps_anchors.bed.gz'
    ]
    if (params.wps_anchors) return file(params.wps_anchors)
    if (row.assay && params.asset_dir && assayToWpsAnchors[row.assay]) {
        def assay_anchors = file("${params.asset_dir}/WpsAnchors/${assayToWpsAnchors[row.assay]}")
        if (assay_anchors.exists()) return assay_anchors
    }
    return []
}

// Not a row: a line whose first field starts with `#` (a comment; the documented example has
// them, and one holding a comma crashed the parse) or a line of blank fields (spreadsheet exports
// add them). A function, not a closure: Nextflow 26 cannot call a closure assigned to a name
// (tests/unit/test_nextflow_toplevel_declarations.py).
def notARow(fields) {
    return fields[0]?.trim()?.startsWith('#') || fields.every { f -> !f?.trim() }
}

// The samplesheet's rows, read and checked while the workflow is built, before any channel
// exists: a row the pipeline cannot run stops the run before any task starts, and the rows reach
// the tools only through this check (the entry builds INPUT_CHECK's channel from its return).
//
// Nothing checked them. A BED-only row, a row with no inputs, and in run-all mode every row
// without a BAM ran nothing and exited 0; a row with a meth_bam, or variants, and no BAM crashed a
// task on a null path; a row wider or narrower than the header was misread, since `splitCsv`
// drops extra fields and fills missing ones (a MAF landed in `single_sample_maf`, so mFSD was
// skipped); two rows of one sample wrote into one folder. Each refused row is named by its line,
// as it may have no sample name, and all of them are reported in one error.
//
// The header is the first line that is a row (see notARow), so comments and blank lines may come
// before it. It may name only the documented columns, each once: a misspelled one (`methbam`) was
// read as absent, and UXM never ran, with no message; of a column named twice, only the last
// value was read. A second header line, as two samplesheets joined end to end would leave, is
// refused rather than run as a sample named "sample". `splitCsv` skips only empty lines, so the
// k-th record it returns is the k-th non-empty line.
//
// Every value is trimmed here, once, and the rows hand on trimmed values: a space around a path
// or an assay code (`XS1 `) no longer reaches `file()` or the assay lookups.
//
// The mode is read exactly as the workflow's `if` reads it, so the two agree. On 26.04 a
// command-line `--use_runall false` arrives as the String "false", which is true; hence the advice
// to set it in a -params-file, which works on every version.
def samplesheetRows(sheet) {
    def columns = ['sample', 'bam', 'mfsd_bam', 'meth_bam', 'vcf', 'bed', 'maf', 'single_sample_maf', 'assay', 'pon', 'targets']
    def line_of = []
    sheet.readLines().eachWithIndex { line, i -> if (line != '') line_of << i + 1 }
    def records = sheet.splitCsv(header: false)
    def rows = []
    def problems = []
    def first_line_of = [:]
    def at_header = records.findIndexOf { fields -> !notARow(fields) }
    def header = at_header < 0 ? [] : records[at_header]*.trim()
    // A trailing comma on the header is a column with no name, and its values would be ignored too.
    def unknown = header.findAll { column -> !(column in columns) }.unique()
        .collect { column -> column ? "'${column}'" : 'a column with no name' }
    if (unknown) {
        problems << "line ${line_of[at_header]}: the header names ${unknown.join(', ')}, which the pipeline does not read and would ignore; the columns are ${columns.join(', ')}"
    }
    // A column named twice: each row would keep only the last one's value.
    def twice = columns.findAll { column -> header.count(column) > 1 }
        .collect { column -> "'${column}'" }
    if (twice) {
        problems << "line ${line_of[at_header]}: the header names ${twice.join(', ')} more than once, and only the last of each would be read; give each column once"
    }
    // Under a header refused above no row can be read, and a row's refusals would only follow from
    // the header's (a BAM under the first of two `bam` columns reads as "nothing to run").
    def readable = !problems
    records.eachWithIndex { fields, k ->
        if (!readable) return
        if (k <= at_header || notARow(fields)) return
        def at = "line ${line_of[k]}"
        if (fields*.trim() == header) {
            problems << "${at}: repeats the header, as two samplesheets joined end to end would; give the header once"
            return
        }
        if (fields.size() != header.size()) {
            problems << "${at}: ${fields.size()} fields under a header of ${header.size()}; give every row the header's ${header.size()} fields, empty ones included, or a value may be read into the wrong column"
            return
        }
        def row = [:]
        header.eachWithIndex { column, i -> row[column] = fields[i]?.trim() }
        def variants = row.maf || row.vcf
        def sample = row.sample
        if (!sample) {
            problems << "${at}: no sample name"
        } else if (first_line_of[sample]) {
            problems << "${at}: sample '${sample}' is also on line ${first_line_of[sample]}; give each sample one row, holding all its inputs"
        } else if (!row.bam && !row.bed && !row.meth_bam && !(row.mfsd_bam && variants)) {
            problems << "${at}: sample '${sample}' has nothing to run; a row needs a bam, a bed, a meth_bam, or an mfsd_bam with a maf or vcf"
        } else if (params.use_runall && !row.bam) {
            problems << "${at}: sample '${sample}' has no bam, and run-all reads every feature from a BAM; to run it in tool-level mode, set use_runall to false in a -params-file"
        } else if (variants && !row.bam && !row.mfsd_bam) {
            problems << "${at}: sample '${sample}' has a maf or vcf, and neither a bam nor an mfsd_bam for mFSD to read"
        }
        if (sample && !first_line_of[sample]) first_line_of[sample] = line_of[k]
        rows << row
    }
    if (!rows && !problems) problems << "no sample rows"
    if (problems) {
        error "The samplesheet ${sheet.name} has rows the pipeline cannot run:\n  " +
            problems.join('\n  ')
    }
    return rows
}


workflow INPUT_CHECK {
    take:
    rows  // the samplesheet's rows, as samplesheetRows read and checked them

    main:
    // =====================================================
    // ASSAY RESOLUTION MAPS
    // =====================================================
    // =====================================================
    // PARSE SAMPLESHEET
    // =====================================================
    rows
        .map { row ->
            def meta = [id: row.sample, assay: row.assay ?: 'UNKNOWN']
            
            // Debug logging
            if (params.verbose) {
                log.info "Processing ${row.sample}: ASSAY=${row.assay ?: 'N/A'}, BAM=${row.bam}, BED=${row.bed}"
            }

            // Auto-detect BAM indexes
            def bam = row.bam ? file(row.bam) : null
            def bai = (bam && get_index(bam).exists()) ? get_index(bam) : []
            
            // mFSD-specific BAM (duplex consensus for mFSD, falls back to main BAM)
            def mfsd_bam = row.mfsd_bam ? file(row.mfsd_bam) : null
            def mfsd_bai = (mfsd_bam && get_index(mfsd_bam).exists()) ? get_index(mfsd_bam) : []
            
            def mbam = row.meth_bam ? file(row.meth_bam) : null
            def mbai = (mbam && get_index(mbam).exists()) ? get_index(mbam) : []
            
            def bed = row.bed ? file(row.bed) : null
            def vcf = row.vcf ? file(row.vcf) : []
            def maf = row.maf ? file(row.maf) : null
            def single = row.single_sample_maf?.toLowerCase() in ['true', 'yes', '1']

            // mFSD reads one variant file. A MAF wins over a VCF, and since the
            // VCF is then ignored, say so once rather than leave no trace.
            if (maf && vcf) {
                log.warn "${row.sample}: both maf and vcf are set; mFSD uses the MAF and ignores the VCF"
            }
            // A BAM is extracted, so a BED beside it is never read.
            if (bam && bed) {
                log.warn "${row.sample}: both bam and bed are set; the BAM is extracted and the BED ignored"
            }

            // Resolve assets
            def pon = resolvePon(row)
            def targets = resolveTargets(row)
            def wps_anchors = resolveWpsAnchors(row)
            def wps_bg = params.wps_background ? file(params.wps_background) : []

            [meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg]
        }
        .set { ch_parsed }

    // =====================================================
    // BRANCH INTO CHANNELS
    // =====================================================
    // Every closure over the parsed rows names the 15 slots, in the order above. A row was picked
    // by slot number, and when `mfsd_bam` was added the branch kept reading slot 5, now `meth_bam`,
    // as the BED: a BED-only row was dropped and a `meth_bam`-only row sent a null BED to the BED
    // tools. A row with neither a BAM nor a BED (`meth_bam` only, or `mfsd_bam` with variants)
    // matches no label and reaches UXM and mFSD through their own filters below.
    ch_parsed
        .branch {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            // A BAM is extracted, for run-all or tool-level mode
            bam_samples: bam != null
            // A pre-extracted BED and no BAM (tool-level mode only)
            bed_samples: bed != null
        }
        .set { ch_branched }

    // =====================================================
    // MULTIMAP: Send every bam_sample to ALL output channels
    // (Using separate .map() calls on a queue channel would
    //  round-robin items, splitting them across consumers)
    // =====================================================
    ch_branched.bam_samples
        .multiMap {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->

            // tool-level: extract path, with the sample's settings for every tool
            extract:
                [meta, bam, bai, pon ?: [], targets ?: [], wps_anchors ?: []]

            // run-all: meta carries ALL paths so join is unnecessary. The VCF
            // rides in meta too: the main workflow routes a VCF-only sample
            // around FILTER_MAF/SPLIT_MAF, which only read MAF.
            maf_for_filter:
                def new_meta = meta + [
                    single_sample: single ?: false,
                    _bam: bam, _bai: bai,
                    _mfsd_bam: mfsd_bam, _mfsd_bai: mfsd_bai,
                    _bisulfite: mbam,
                    _pon: pon, _targets: targets,
                    _wps_anchors: wps_anchors, _wps_bg: wps_bg
                ] + (vcf ? [_vcf: vcf] : [:])  // only when set: meta is hashed, so a key on every sample would void -resume for all of them
                [new_meta, maf ?: []]
        }
        .set { ch_bam_outputs }

    // Pre-extracted BEDs (tool_level only — uses bed_samples, not bam_samples)
    ch_beds = ch_branched.bed_samples.map {
        meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
        [meta, bed, pon ?: [], targets ?: [], wps_anchors ?: []]
    }

    // Methylation samples (from ch_parsed, not affected by multiMap)
    ch_methyl = ch_parsed
        .filter {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            mbam != null
        }
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            [meta, mbam, mbai]
        }

    // MAF samples for filtering (multi-sample, not single_sample_maf) — tool-level mode
    ch_maf_multi = ch_parsed
        .filter {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            maf != null && !single
        }
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            // run-all's mFSD BAM: the samplesheet's duplex `mfsd_bam` when given, with duplex
            // weighting on (wrapper.py); else the main BAM.
            [meta + [mfsd_duplex: mfsd_bam != null], mfsd_bam ?: bam, mfsd_bam ? mfsd_bai : bai, maf]
        }

    // MAF samples bypass (single_sample_maf = true) — tool-level mode
    ch_maf_single = ch_parsed
        .filter {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            maf != null && single
        }
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            // run-all's mFSD BAM: the samplesheet's duplex `mfsd_bam` when given, with duplex
            // weighting on (wrapper.py); else the main BAM.
            [meta + [mfsd_duplex: mfsd_bam != null], mfsd_bam ?: bam, mfsd_bam ? mfsd_bai : bai, maf]
        }

    // VCF samples (no MAF) — tool-level mode. A VCF is not filtered by
    // sample: mFSD reads every record, as run-all does. A MAF wins when
    // both are set, hence `maf == null`. The BAM is picked as the MAF
    // channels pick theirs, so mFSD's input does not depend on the format.
    ch_vcf_only = ch_parsed
        .filter {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            vcf && maf == null
        }
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            [meta + [mfsd_duplex: mfsd_bam != null], mfsd_bam ?: bam, mfsd_bam ? mfsd_bai : bai, vcf]
        }

    ch_extract        = ch_bam_outputs.extract
    ch_maf_for_filter = ch_bam_outputs.maf_for_filter

    emit:
    extract        = ch_extract         // For tool_level extract
    beds           = ch_beds            // Pre-extracted BEDs (tool_level only)
    methyl         = ch_methyl          // Methylation samples
    maf_multi      = ch_maf_multi       // MAFs needing filtering (tool-level mode)
    maf_single     = ch_maf_single      // MAFs bypassing filter (tool-level mode)
    vcf_only       = ch_vcf_only        // VCFs, no MAF (tool-level mode)
    maf_for_filter = ch_maf_for_filter  // ALL samples for run-all (MAF or VCF in meta)
}
