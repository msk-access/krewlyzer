"""
Fragment extraction from BAM files.

Extracts cfDNA fragments with configurable read filters (MAPQ, length, proper pair).
First step in the pipeline - generates .bed.gz for downstream feature extraction.

Uses Rust backend for accelerated extraction.

Output Files:
    - {sample}.bed.gz: Fragments (chrom, start, end, GC fraction, GC count)
    - {sample}.fragments.parquet: With --fragment-export, a row for each of them with what its
      two reads say of it
    - {sample}.correction_factors.{parquet,tsv.gz,tsv}: LOESS-based GC correction factors
    - {sample}.metadata.{tsv,tsv.gz,parquet}: The sample's record (filters, GC status)

GC Correction: Fits the factors every downstream tool corrects its fragments with.
Panel Mode: on- and off-target fragments are each corrected with their own GC model.

BAM Compatibility: Auto-detects duplex BAMs and warns to use --no-require-proper-pair.
"""

import typer
from pathlib import Path
from typing import Optional
import logging

from rich.console import Console
from .core.logging import configure_logging

console = Console(stderr=True)
configure_logging()
logger = logging.getLogger("extract")

# Rust backend is required
from krewlyzer import _core

# Shared BAM utilities
from .core.bam_utils import refuse_filters_the_bam_cannot_pass

# Asset resolution for --assay auto-loading
from .core.asset_resolution import resolve_exclude_regions, resolve_target_regions
from .core.gc_assets import factor_table_base


def extract(
    bam_input: Path = typer.Option(
        ..., "--input", "-i", help="Input BAM file (sorted, indexed)"
    ),
    genome_reference: Path = typer.Option(
        ..., "-r", "--reference", help="Reference genome FASTA (indexed)"
    ),
    output: Path = typer.Option(..., "-o", "--output", help="Output directory"),
    # GC correction options
    genome: str = typer.Option(
        "hg19",
        "-G",
        "--genome",
        help="Genome build for bundled assets: targets, blacklist, GC reference (hg19/GRCh37/hg38/GRCh38)",
    ),
    gc_correct: bool = typer.Option(
        True, "--gc-correct/--no-gc-correct", help="Compute GC correction factors"
    ),
    # Configurable filters
    exclude_regions: Optional[Path] = typer.Option(
        None, "-x", "--exclude-regions", help="Exclude regions BED file"
    ),
    target_regions: Optional[Path] = typer.Option(
        None,
        "-T",
        "--target-regions",
        help="Target regions BED (panel data: on- and off-target fragments each get their own GC model)",
    ),
    assay: Optional[str] = typer.Option(
        None,
        "--assay",
        "-A",
        help="Assay code (xs1/xs2) for auto-loading bundled targets",
    ),
    skip_target_regions: bool = typer.Option(
        False,
        "--skip-target-regions",
        help="Disable panel mode even when --assay has bundled targets",
    ),
    mapq: int = typer.Option(20, "--mapq", "-q", help="Minimum mapping quality"),
    minlen: int = typer.Option(65, "--minlen", help="Minimum fragment length"),
    maxlen: int = typer.Option(
        1000,
        "--maxlen",
        help="Maximum fragment length (default: 1000 for extended FSD range)",
    ),
    skip_duplicates: bool = typer.Option(
        True, "--skip-duplicates/--no-skip-duplicates", help="Skip duplicate reads"
    ),
    require_proper_pair: bool = typer.Option(
        True,
        "--require-proper-pair/--no-require-proper-pair",
        help="Require proper pairs",
    ),
    fragment_export: bool = typer.Option(
        False,
        "--fragment-export",
        help="Also write {sample}.fragments.parquet: a row for each fragment of the BED, with "
        "what its two reads say of it. As sensitive as the BAM",
    ),
    # Other options. (`--chromosomes` was removed: it was parsed and ignored, so a "chr1 only"
    # run wrote a whole-genome BED under a complete-looking record.)
    sample_name: Optional[str] = typer.Option(
        None,
        "--sample-name",
        "-s",
        help="Sample name for output files (default: derived from BAM filename)",
    ),
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Enable verbose logging"
    ),
    output_format: str = typer.Option(
        "tsv",
        "--output-format",
        "-F",
        help="Output format: tsv | parquet | both (default: tsv)",
    ),
    compress: bool = typer.Option(
        False,
        "--compress",
        help="Gzip-compress TSV output (only when format is tsv or both)",
    ),
    threads: int = typer.Option(
        0, "--threads", "-t", help="Number of threads (0=all cores)"
    ),
):
    """
    Extract cfDNA fragments from BAM to BED.gz with full filter control.

    Filters applied (always on):
    - Skip unmapped reads
    - Skip secondary alignments
    - Skip supplementary alignments
    - Skip failed QC reads

    Filters applied (configurable):
    - Mapping quality threshold
    - Fragment length range
    - Skip duplicates
    - Require proper pairs
    - Exclude genomic regions

    Output:
    - {sample}.bed.gz: Fragment coordinates with GC content
    - {sample}.bed.gz.tbi: Tabix index
    - {sample}.metadata.{tsv,tsv.gz,parquet}: The sample's record, which extract refuses
      to replace once run-all or a single tool has written into it
    - {sample}.correction_factors.{parquet,tsv.gz,tsv}: GC correction factors (if --gc-correct)
    - {sample}.fragments.parquet: One row a fragment (if --fragment-export)
    """
    from .assets import AssetManager

    # Configure verbose logging
    if verbose:
        logger.setLevel(logging.DEBUG)
        logger.debug("Verbose logging enabled")

    # Configure Rust thread pool
    if threads > 0:
        try:
            _core.configure_threads(threads)
            logger.info(f"Configured {threads} threads")
        except Exception as e:
            logger.warning(f"Could not configure threads: {e}")

    # Input validation
    if not bam_input.exists():
        logger.error(f"BAM file not found: {bam_input}")
        raise typer.Exit(1)

    if not str(bam_input).endswith(".bam"):
        logger.error(f"Input must be a .bam file: {bam_input}")
        raise typer.Exit(1)

    # Before anything is written: a BAM htslib cannot read (empty, cut short, no index) is
    # refused here, by the check every BAM open in the Rust core makes.
    try:
        _core.check_bam(str(bam_input))
    except OSError as e:
        logger.error(str(e))
        raise typer.Exit(1)

    if not genome_reference.exists():
        logger.error(f"Reference genome not found: {genome_reference}")
        raise typer.Exit(1)

    # The genome's assets: the assay's targets and the blacklist come from them whatever
    # --gc-correct says, as in run-all; the flag decides only whether factors are computed.
    # A genome AssetManager does not know is an error, as in run-all: carrying on would mean
    # no targets and no blacklist, not just no GC correction. A missing or unfetched (LFS
    # pointer) target set or blacklist is an error in the two resolvers below.
    try:
        assets = AssetManager(genome)
        logger.info(f"Genome: {assets.raw_genome} -> {assets.genome_dir}")
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # Resolve target regions (auto-load from --assay if not explicit)
    try:
        targets, target_source = resolve_target_regions(
            explicit_path=target_regions,
            assay=assay,
            skip_target_regions=skip_target_regions,
            assets=assets,
            log=logger,
        )
        if targets is not None and target_source == "bundled":
            logger.info(
                f"Auto-loaded target regions for assay '{assay}': {Path(targets.path).name}"
            )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # The blacklist, by the rule run-all and motif use.
    try:
        blacklist, _ = resolve_exclude_regions(exclude_regions, assets, logger)
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # Create output directory
    output.mkdir(parents=True, exist_ok=True)

    # Derive sample name (use provided or derive from BAM filename)
    if sample_name is None:
        sample_name = bam_input.stem.replace(".bam", "")

    # Before anything is written: `extract` writes the sample's record from scratch, so with other
    # settings than the folder's it would replace them, and a later rerun would pass the check.
    from .core.output_provenance import (
        ConfigurationMismatch,
        RecordInUse,
        filter_settings,
        refuse_a_different_configuration,
        refuse_links_where_extraction_writes,
        refuse_to_replace_a_later_record,
        target_settings,
    )

    try:
        # First: every check below reads the folder, and would read a linked record as its own.
        refuse_links_where_extraction_writes(output, sample_name)
        refuse_a_different_configuration(
            output,
            sample_name,
            {
                "genome": genome,
                "assay": assay,
                **target_settings(targets),
                **filter_settings(
                    mapq=mapq,
                    minlen=minlen,
                    maxlen=maxlen,
                    skip_duplicates=skip_duplicates,
                    require_proper_pair=require_proper_pair,
                    blacklist=blacklist,
                ),
            },
            output_format=output_format,
            compress=compress,
            creates_the_record=True,
        )
        # Then even with the same settings: a record run-all or a single tool wrote into is
        # theirs. Second, so a run with other settings is told which setting differs.
        refuse_to_replace_a_later_record(output, sample_name)
    except (ConfigurationMismatch, RecordInUse) as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    try:
        # Pre-check BAM compatibility with current filters
        logger.info("Checking BAM read compatibility with filters...")
        refuse_filters_the_bam_cannot_pass(
            bam_input,
            require_proper_pair,
            skip_duplicates,
            mapq,
            console=console,
        )

        logger.info(f"Extracting fragments from {bam_input.name}")
        logger.info(
            f"Filters: mapq>={mapq}, length=[{minlen},{maxlen}], skip_dup={skip_duplicates}, proper_pair={require_proper_pair}"
        )

        if targets is not None:
            logger.info(
                "Panel mode: one GC model per population "
                f"(targets: {Path(targets.path).name})"
            )

        # The BED, its index, the record, the GC factor tables (on-target ones too, for a panel)
        # and the fragments file, all or none: a failure leaves an earlier run's in this folder as they were.
        from .core.sample_processor import extract_to_folder

        result, written = extract_to_folder(
            bam_input,
            genome_reference,
            output,
            sample_name,
            mapq=mapq,
            minlen=minlen,
            maxlen=maxlen,
            kmer=4,
            threads=threads,
            skip_duplicates=skip_duplicates,
            require_proper_pair=require_proper_pair,
            targets=targets,
            blacklist=blacklist,
            genome=genome,
            assay=assay,
            compute_gc_factors=gc_correct,
            fragment_export=fragment_export,
            output_format=output_format,
            compress=compress,
        )

        logger.info(f"Extracted {result.fragment_count:,} fragments")

        # Name only what was written: `written` holds a factor table only when one exists.
        logger.info(f"Output: {result.bed_path}")
        logger.info(f"Metadata: {written['metadata']}")
        if result.fragments_path is not None:
            logger.info(f"Fragments file: {result.fragments_path}")
        for kind in ("gc_model", "gc_model_ontarget"):
            if kind in written:
                logger.info(f"GC model: {written[kind]}")
        if "gc_factors" in written:
            logger.info(
                f"Correction factors: {factor_table_base(output, sample_name, 'off_target')}.*"
            )

    except Exception as e:
        logger.error(f"Fragment extraction failed: {e}")
        if verbose:
            import traceback

            traceback.print_exc()
        raise typer.Exit(1)
