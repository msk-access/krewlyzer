/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    INPUT_CHECK
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Samplesheet validation and asset resolution for krewlyzer pipeline.
    
    Features:
    - Read and check the samplesheet while the workflow is built (samplesheetRows): its shape,
      its assays, and that what each row reads exists, each BAM with an index
    - Parse each row; route it by the columns it names
    - Pass on each row's PON and targets (its own, or --pon_model and --targets); resolve
      WPS anchors from assay codes
    - Check each setting a row with a BAM or a BED runs with once, before any sample starts
      (KREWLYZER_CHECK_PON)
    - Handle single_sample_maf bypass
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { KREWLYZER_CHECK_PON } from '../../../modules/local/krewlyzer/check_pon/main'

// Every input path, from the samplesheet or a parameter, as both the check and the staging read
// it. `file()` reads `[`, `*`, `?` and `{` as a glob and returns a list, on which `.exists()`
// throws instead of refusing; and the check and the staging must resolve one path to one file.
//
// A function, not a closure assigned to a variable. Nextflow 26 rejects the
// latter at the top level of a script -- "Statements cannot be mixed with
// script declarations" -- and the file will not compile. A function
// declaration IS a script declaration, so it is allowed in both 25 and 26.
def inputFile(path) {
    return file(path, glob: false)
}

// The names a BAM's index is looked for under, in order: `x.bam.bai`, then `x.bai`. The tools open
// every BAM through its index, and only a `.bai` is staged, so a `.csi` is not looked for. Only a
// trailing `.bam` is replaced: replacing every one sent a BAM in a folder named `x.bam/` to look in
// `x.bai/`, and a BAM whose name holds no `.bam` to the BAM itself.
def indexNames(bam) {
    def path = bam.toString()
    return [path + '.bai'] + (path.endsWith('.bam') ? [path[0..-5] + '.bai'] : [])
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
//
// A PON is the row's own or --pon_model. An assay's bundled PON is krewlyzer's to resolve, in the
// task, from the `--assay`, `--pon-variant` and `--genome` the modules give it, as every run does
// (`resolve_pon_model`). The pipeline resolved it here too, from an assay map that looked for
// `<asset_dir>/pon/GRCh37/<assay>.pon.parquet`, a name the shipped PONs do not have, and ignored
// --pon_variant.
def resolvePon(row) {
    if (params.skip_pon) return []
    if (row.pon) return inputFile(row.pon)
    if (params.pon_model) return inputFile(params.pon_model)
    return []
}

// The assay a scoring module gives krewlyzer, '' for none: each module's `assay_arg` passes the
// row's assay lower-cased, and none for UNKNOWN (a row with no assay) or WGS. The PON check gives
// krewlyzer the same, or it would check another PON than the samples load. Ten modules each
// carry their own copy of this rule (`assay_arg`).
def scoringAssay(meta) {
    return meta.assay && meta.assay != 'UNKNOWN' && meta.assay != 'WGS' ? meta.assay.toLowerCase() : ''
}

// A row's targets are its own or --targets, as its PON is its own or --pon_model. An assay's
// bundled targets are krewlyzer's to resolve, in the task, from the `--assay` and `--genome` the
// modules give it (`resolve_target_regions`), which refuses an assay it has none for. The pipeline
// resolved them here too, from an assay map that looked for
// `<asset_dir>/targets/GRCh37/<assay>.targets.bed`, a name the shipped targets (`.bed.gz`) do not
// have: it found none, warned, and fell through to --targets.
def resolveTargets(row) {
    if (params.skip_target_regions) return []
    if (row.targets) return inputFile(row.targets)
    if (params.targets) return inputFile(params.targets)
    return []
}

def resolveWpsAnchors(row) {
    def assayToWpsAnchors = [
        'XS1': 'GRCh37/xs1.wps_anchors.bed.gz',
        'XS2': 'GRCh37/xs2.wps_anchors.bed.gz'
    ]
    if (params.wps_anchors) return inputFile(params.wps_anchors)
    if (row.assay && params.asset_dir && assayToWpsAnchors[row.assay]) {
        def assay_anchors = inputFile("${params.asset_dir}/WpsAnchors/${assayToWpsAnchors[row.assay]}")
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
// The assay is handed on in upper case, the form the asset lookups and the modules' `WGS` test
// read: a `wgs` row ran region-MDS and recorded `assay=wgs`, which a `WGS` row does not. An assay
// the pipeline does not know is refused: `xs3` failed every task, or, given targets, ran with no
// PON, genome-wide WPS anchors and no gene tables, and exited 0.
//
// A row that passed those checks is checked for what its route reads (`reads`): each path must
// exist, and each BAM have an index. A missing BAM or index failed its task, and under a
// retry-then-ignore profile the sample was dropped and the run reported complete; a meth_bam with
// no index made UXM count nothing, exit 0. What the route does not read is not looked
// at: a vcf beside a maf and a bed beside a bam are ignored (with a warning), an mfsd_bam is read
// only for variants (and staged only then), and a pon or targets only by the BAM and BED tools,
// and not under its skip flag. The index found here is handed on in the row, so the file checked
// is the file staged. The run's own paths are checked too, in the same error: a missing
// `--targets` failed every task.
//
// The mode is read exactly as the workflow's `if` reads it, so the two agree. `use_runall` is
// typed in main.nf, so a command-line `--use_runall false` is false here too.
def samplesheetRows(sheet) {
    def columns = ['sample', 'bam', 'mfsd_bam', 'meth_bam', 'vcf', 'bed', 'maf', 'single_sample_maf', 'assay', 'pon', 'targets']
    def assays = ['XS1', 'XS2', 'WGS']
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
        if (row.assay) row.assay = row.assay.toUpperCase()
        def variants = row.maf || row.vcf
        def sample = row.sample
        def before = problems.size()
        if (!sample) {
            problems << "${at}: no sample name"
        } else if (first_line_of[sample]) {
            problems << "${at}: sample '${sample}' is also on line ${first_line_of[sample]}; give each sample one row, holding all its inputs"
        } else if (!row.bam && !row.bed && !row.meth_bam && !(row.mfsd_bam && variants)) {
            problems << "${at}: sample '${sample}' has nothing to run; a row needs a bam, a bed, a meth_bam, or an mfsd_bam with a maf or vcf"
        } else if (params.use_runall && !row.bam) {
            problems << "${at}: sample '${sample}' has no bam, and run-all reads every feature from a BAM; to run it in tool-level mode, give --use_runall false"
        } else if (variants && !row.bam && !row.mfsd_bam) {
            problems << "${at}: sample '${sample}' has a maf or vcf, and neither a bam nor an mfsd_bam for mFSD to read"
        } else if (row.assay && !(row.assay in assays)) {
            problems << "${at}: sample '${sample}' has assay '${row.assay}'; the assays are ${assays.join(', ')}, in any case, and a row for another panel leaves assay empty and gives its pon and targets"
        }
        // A row refused above may be misread, a value in the wrong column, so only a row that passed
        // is checked for its paths.
        if (problems.size() == before) {
            def tools = row.bam || row.bed
            def reads = [
                bam: true, mfsd_bam: variants, meth_bam: true, maf: true, vcf: !row.maf, bed: !row.bam,
                pon: tools && !params.skip_pon, targets: tools && !params.skip_target_regions
            ]
            reads.each { column, read ->
                if (!read || !row[column]) return
                def path = inputFile(row[column])
                if (!path.exists()) {
                    problems << "${at}: sample '${sample}': ${column} does not exist: ${path}"
                    return
                }
                if (!column.endsWith('bam')) return
                def names = indexNames(path)
                row[column + '_index'] = names.collect { name -> inputFile(name) }.find { index -> index.exists() }
                if (!row[column + '_index']) problems << "${at}: sample '${sample}': ${column} has no index; looked for ${names.join(' and ')}; make one with samtools index (a .csi is not used)"
            }
        }
        if (sample && !first_line_of[sample]) first_line_of[sample] = line_of[k]
        rows << row
    }
    if (!rows && !problems) problems << "no sample rows"
    // The run's own paths: each reaches every task that reads it, so a missing one failed them all.
    def run_paths = [
        targets: params.skip_target_regions ? null : params.targets,
        wps_anchors: params.wps_anchors, wps_background: params.wps_background, asset_dir: params.asset_dir
    ]
    run_paths.each { name, path -> if (path && !inputFile(path).exists()) problems << "--${name} does not exist: ${path}" }
    if (problems) {
        error "The pipeline cannot run the samplesheet ${sheet.name}:\n  " +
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

            // Each BAM's index as the check found it, [] if none: a BAM the row's route reads
            // always has one here, as the check refuses the row otherwise.
            def bam = row.bam ? inputFile(row.bam) : null
            def bai = row.bam_index ?: []

            // mFSD-specific BAM (duplex consensus for mFSD, falls back to main BAM). Only beside a
            // maf or vcf, as the check's `reads` has it: mFSD is its only reader, and a missing one
            // staged anyway failed a run that copies its inputs.
            def mfsd_bam = row.mfsd_bam && (row.maf || row.vcf) ? inputFile(row.mfsd_bam) : null
            def mfsd_bai = row.mfsd_bam_index ?: []

            def mbam = row.meth_bam ? inputFile(row.meth_bam) : null
            def mbai = row.meth_bam_index ?: []

            def bed = row.bed ? inputFile(row.bed) : null
            def vcf = row.vcf ? inputFile(row.vcf) : []
            def maf = row.maf ? inputFile(row.maf) : null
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
            if (row.mfsd_bam && !mfsd_bam) {
                log.warn "${row.sample}: mfsd_bam is set with no maf or vcf; mFSD does not run and the mfsd_bam is ignored"
            }

            // Resolve assets
            def pon = resolvePon(row)
            def targets = resolveTargets(row)
            def wps_anchors = resolveWpsAnchors(row)
            def wps_bg = params.wps_background ? inputFile(params.wps_background) : []

            [meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg]
        }
        .set { ch_resolved }

    // =====================================================
    // CHECK EACH PON SETTING ONCE, BEFORE ANY SAMPLE
    // =====================================================
    // Each sample resolves and loads its PON before any work, and stops on one it cannot score
    // against: a --pon-model that is not there, one it cannot load, one older than the version
    // floor, one built for another assay or on other targets than the sample's. Refused by every
    // sample, the retry-then-ignore policy made that a run that finished with no samples and
    // exited 0. So `krewlyzer check-pon` runs once for each setting a row with a BAM or a BED runs
    // with, its assay argument, its PON and its targets, and resolves them and loads the PON as
    // the samples will, an assay's bundled PON and targets included. No row goes on until every
    // check has finished.
    //
    // Only a row with a BAM or a BED is scored; a meth_bam-only row runs UXM, which reads no PON.
    // Under --skip_pon no row is given a PON (resolvePon), and each still resolves its targets,
    // scored or not, and stops on ones it cannot: its setting is checked with --skip-pon. A
    // setting with no assay, PON or targets resolves none, and is not checked.
    //
    // A refusal stops the run with its reason (KREWLYZER_CHECK_PON is `terminate` in
    // nextflow.config). The count is for a policy that outranks that: a check ignored after its
    // retries would otherwise let the samples go on to the refusal it exists to make once.
    ch_pon_settings = ch_resolved
        .filter {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            bam || bed
        }
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg ->
            [scoringAssay(meta), pon, targets]
        }
        .filter { assay, pon, targets -> assay || pon || targets }
        .unique()
    KREWLYZER_CHECK_PON(ch_pon_settings)
    ch_pons_checked = ch_pon_settings.count()
        .combine(KREWLYZER_CHECK_PON.out.versions.count())  // one versions.yml per finished check
        .map { n, done ->
            if (done != n) {
                error "${n - done} of ${n} PON checks failed, so no sample starts; " +
                      "KREWLYZER_CHECK_PON's error says why"
            }
            'pons-checked'
        }
    ch_resolved
        .combine(ch_pons_checked)
        .map {
            meta, bam, bai, mfsd_bam, mfsd_bai, mbam, mbai, bed, vcf, maf, single, pon, targets, wps_anchors, wps_bg, _checked ->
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
                ] + (vcf ? [_vcf: vcf] : [:]) + (mbam ? [_bisulfite_bai: mbai] : [:])  // only when set: meta is hashed, so a key on every sample would void -resume for all of them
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
    versions       = KREWLYZER_CHECK_PON.out.versions  // one per PON check
}
