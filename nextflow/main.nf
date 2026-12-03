#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    KREWLYZER PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Fragmentomics feature extraction for liquid biopsy cfDNA analysis.
    
    Modes:
    - use_runall = true:  Unified run-all command per sample (default, recommended)
    - use_runall = false: Individual tool-level modules (legacy)
    
    https://github.com/msk-access/krewlyzer
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { KREWLYZER } from './workflows/krewlyzer/main'
include { samplesheetRows } from './subworkflows/local/input_check/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELP MESSAGE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def helpMessage() {
    log.info """
    ================================================================
     K R E W L Y Z E R   P I P E L I N E  (v${workflow.manifest.version ?: '0.8.3'})
    ================================================================
     Usage:
     nextflow run main.nf --samplesheet samples.csv --ref hg19.fa [options]

     Required:
     --samplesheet     CSV with columns: sample, bam, mfsd_bam, meth_bam, vcf, bed, maf, single_sample_maf, assay, pon, targets
     --ref             Reference genome FASTA

     Mode Selection:
     --use_runall      Run unified run-all command (default: true)
                       Set to false for tool-level individual modules

     Options:
     --outdir          Output directory (default: ./results)
     --genome          Genome build: hg19, GRCh37, hg38, GRCh38 (default: hg19)
     --mapq            Min MAPQ (default: 20; not applied to UXM)
     --minlen          Min fragment length (default: 65; not applied to UXM)
     --maxlen          Max fragment length (default: 1000; not applied to UXM)
     --generate_json   Generate unified sample.features.json (default: true)
     --min_baseq       Minimum base quality for mFSD (default: 20)
     
     Panel Mode:
     --skip_pon        Skip PON z-score normalization
     --skip_target_regions  Force WGS mode (ignore bundled targets)
     --bait_padding    Bait edge padding in bp (default: 50)
     
     Feature Control:
     --no_tfbs         Disable TFBS entropy analysis
     --no_atac         Disable ATAC entropy analysis
     --disable_e1_aggregation  Skip E1-only FSC aggregation
     --region_mds_e1_only      Run region-MDS on E1 only

     Assay Codes (samplesheet 'assay' column, in any case; empty for another panel):
     XS1               MSK-ACCESS v1 (128 genes)
     XS2               MSK-ACCESS v2 (146 genes)
     WGS               Whole Genome Sequencing
     
     Profiles:
     -profile docker   Run with Docker
     -profile slurm    Run on Slurm cluster
    ================================================================
    """.stripIndent()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NFCORE_KREWLYZER {
    main:
    
    // Check required parameters
    if (!params.samplesheet) {
        log.error "ERROR: --samplesheet is required"
        helpMessage()
        System.exit(1)
    }
    if (!params.ref) {
        log.error "ERROR: --ref is required"
        helpMessage()
        System.exit(1)
    }

    // The genome builds the CLI has assets for, listed once, in the schema. An
    // unknown one failed every extract task instead, and the institutional
    // retry-then-ignore policy turned that into a run that "finished" with no
    // samples. Nothing validates params against the schema, so check it here.
    def genomes = new groovy.json.JsonSlurper()
        .parseText(file("${projectDir}/nextflow_schema.json").text)['properties']['genome']['enum']
    if (!(params.genome in genomes)) {
        log.error "ERROR: --genome '${params.genome}' is not one of: ${genomes.join(', ')}"
        System.exit(1)
    }

    // Every PON's baselines are GC-corrected, so the CLI refuses --no-gc-correct with a PON, and
    // an assay loads its bundled PON without one being named. Refused per sample, that became a
    // run that "finished" with no samples, as an unknown genome did. Refused here for every run,
    // one without a PON included: --skip_pon then skips nothing.
    if (params.gc_correct == false && !params.skip_pon) {
        log.error "ERROR: --gc_correct false needs --skip_pon: every PON's baselines are " +
            "GC-corrected, so uncorrected features cannot be z-scored against them"
        System.exit(1)
    }

    // Read and checked now, while the workflow is built: a row the pipeline cannot run stops the
    // run before any task starts, and the rows reach the tools only through the check.
    ch_rows = Channel.fromList(samplesheetRows(file(params.samplesheet, checkIfExists: true, glob: false)))
    ch_fasta = file(params.ref, checkIfExists: true, glob: false)

    KREWLYZER(
        ch_rows,
        ch_fasta
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ENTRY POINT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    // Show help if requested
    if (params.help) {
        helpMessage()
        System.exit(0)
    }
    
    NFCORE_KREWLYZER()
}
