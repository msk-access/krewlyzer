"""
Mutant Fragment Size Distribution (mFSD) calculation.

Calculates mFSD features for a single sample.
Uses Rust backend for accelerated computation with optional GC correction.

Supports all small variant types: SNV, MNV, Insertion, Deletion, Complex.
4-way fragment classification: REF, ALT, NonREF, N.
"""

import typer
from pathlib import Path
from typing import Optional
import logging

from rich.console import Console
from rich.markup import escape
from .core.logging import configure_logging

from .core.output_utils import (
    convert_rust_tsv,
    table_paths,
)  # Unified I/O for Parquet support

console = Console(stderr=True)
configure_logging()
logger = logging.getLogger("mfsd")

# Rust backend is required
from krewlyzer import _core


def _sample_name(bam_input: Path, sample_name: Optional[str]) -> str:
    """The name given, else the BAM's: one rule for the stage and the folder check."""
    return sample_name or bam_input.stem.replace(".bam", "")


def _input_type(input_file: Path) -> str:
    """`vcf` for a `.vcf` or `.vcf.gz`, otherwise `maf`."""
    return "vcf" if str(input_file).endswith((".vcf", ".vcf.gz")) else "maf"


def count_variants(input_file: Path) -> int:
    """How many variants mFSD would score in a VCF or MAF.

    Read by mFSD's own parser, so a file it cannot read to the end raises (OSError) rather than
    counting as none, and rows it would skip are not counted.
    """
    return _core.mfsd.count_variants(str(input_file), _input_type(input_file))


def mfsd_stage(
    bam_input: Path,
    input_file: Path,
    output: Path,
    sample_name: Optional[str] = None,
    reference: Optional[Path] = None,
    gc_model: Optional[Path] = None,
    gc_model_ontarget: Optional[Path] = None,
    targets: Optional[_core.Targets] = None,
    captured: Optional[_core.Blacklist] = None,
    mapq: int = 20,
    minlen: int = 65,
    maxlen: int = 1000,
    skip_duplicates: bool = True,
    require_proper_pair: bool = True,
    duplex: bool = False,
    output_distributions: bool = False,
    min_baseq: int = 20,
    verbose: bool = False,
    threads: int = 0,
    *,
    output_format: str,
    compress: bool,
) -> Path:
    """Compute mFSD for one sample and return the table written. Raises on failure.

    The body of the `mfsd` command, with plain arguments. The command converts every failure to
    `typer.Exit`, so a caller recording what went wrong would only ever see `Exit`; run-all calls
    this instead, and so can record the real class.

    ``skip_duplicates`` and ``require_proper_pair`` are the run's, as the record holds them.

    Each fragment is weighted by its own population's GC model: one sharing a base with a target
    in ``targets`` by ``gc_model_ontarget``, any other by ``gc_model`` (the off-target, genome-wide
    one). A population without its model runs uncorrected, never with the other's. Off target, one
    sharing a base with a repeat in ``captured`` counts as 1 (`gc_assets.captured_repeats`). An
    on-target model without targets is refused: it would correct nothing.
    """
    # Set log level based on verbose flag
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)
        logger.setLevel(logging.DEBUG)
        logger.debug("Verbose logging enabled")

    # Configure Rust thread pool
    if threads > 0:
        try:
            _core.configure_threads(threads)
            logger.info(f"Configured {threads} threads for parallel processing")
        except Exception as e:
            logger.warning(f"Could not configure threads: {e}")

    # Input validation
    if not bam_input.exists():
        raise FileNotFoundError(f"BAM file not found: {bam_input}")

    if not str(bam_input).endswith(".bam"):
        raise ValueError(f"Input must be a .bam file: {bam_input}")

    # Before anything is written: a BAM htslib cannot read (empty, cut short, no index) raises
    # OSError here, from the check every BAM open in the Rust core makes.
    _core.check_bam(str(bam_input))

    if not input_file.exists():
        raise FileNotFoundError(f"Variant file not found: {input_file}")

    # Validate optional paths
    if reference and not reference.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference}")

    for model in (gc_model, gc_model_ontarget):
        if model and not model.exists():
            raise FileNotFoundError(f"GC model not found: {model}")
    if gc_model_ontarget and targets is None:
        raise ValueError(
            f"an on-target GC model ({gc_model_ontarget.name}) was given without targets: no "
            "fragment would be on target, so it would correct nothing"
        )

    # Create output directory
    output.mkdir(parents=True, exist_ok=True)

    sample_name = _sample_name(bam_input, sample_name)

    output_file = output / f"{sample_name}.mFSD.tsv"

    logger.info(f"Processing {bam_input.name}")

    input_type = _input_type(input_file)
    logger.info(f"Detected input type: {input_type}")

    # Which model weights which fragments: any missing one was warned about by the caller
    # (run-all's feature pass, or the command).
    if not (gc_model or gc_model_ontarget):
        logger.info("GC correction disabled (no GC model given)")
    else:
        populations = (
            ("off-target", "on-target") if targets is not None else ("off-target",)
        )
        models = (gc_model, gc_model_ontarget)
        logger.info(
            "GC models: "
            + ", ".join(
                f"{population} {model.name if model else 'none (uncorrected)'}"
                for population, model in zip(populations, models)
            )
            + (
                ""
                if targets is not None
                else " (no targets: every fragment is off-target)"
            )
        )

    # Log duplex mode
    if duplex:
        logger.info(
            "Duplex mode enabled: using fgbio cD tag or Marianas read names for family size weighting"
        )

    # Call Rust backend with optional reference and GC models
    _core.mfsd.calculate_mfsd(
        str(bam_input),
        str(input_file),
        str(output_file),
        input_type,
        mapq,
        minlen,
        maxlen,
        output_distributions,
        str(reference) if reference else None,
        gc_model=gc_model,
        gc_model_ontarget=gc_model_ontarget,
        targets=targets,
        captured=captured,
        require_proper_pair=require_proper_pair,
        duplex_mode=duplex,
        min_baseq=min_baseq,
        skip_duplicates=skip_duplicates,
    )

    # Rust always writes TSV; it becomes exactly the run's formats here (Parquet, gzip), and the
    # raw TSV goes unless it is one of them. This two-step approach avoids re-implementing the
    # Arrow schema in Rust for mFSD.
    logger.info(f"mFSD complete: {output_file} (raw TSV from Rust)")
    logger.debug(
        f"mFSD post-process: output_format={output_format!r}, compress={compress}"
    )
    convert_rust_tsv(output_file, output_format=output_format, compress=compress)

    if output_distributions:
        dist_file = output_file.with_suffix(".distributions.tsv")
        logger.info(f"Distributions: {dist_file}")
        convert_rust_tsv(dist_file, output_format=output_format, compress=compress)
    return table_paths(
        output_file.with_suffix(""), output_format=output_format, compress=compress
    )[0]


def mfsd(
    bam_input: Path = typer.Option(..., "--input", "-i", help="Input BAM file"),
    input_file: Path = typer.Option(
        ..., "--input-file", "-V", help="VCF or MAF file with variants"
    ),
    output: Path = typer.Option(..., "--output", "-o", help="Output directory"),
    sample_name: Optional[str] = typer.Option(
        None,
        "--sample-name",
        "-s",
        help="Sample name for output file (default: derived from input filename)",
    ),
    reference: Optional[Path] = typer.Option(
        None, "--reference", "-g", help="Reference genome FASTA (for GC correction)"
    ),
    gc_model: Optional[Path] = typer.Option(
        None,
        "--gc-model",
        help=(
            "extract's off-target (genome-wide) GC model: weights every fragment not on a "
            "target (needs --reference)"
        ),
    ),
    gc_model_ontarget: Optional[Path] = typer.Option(
        None,
        "--gc-model-ontarget",
        help=(
            "extract's on-target GC model on a panel: weights the fragments on a target "
            "(needs targets and --reference)"
        ),
    ),
    genome: str = typer.Option(
        "hg19", "--genome", "-G", help="Genome build (hg19/GRCh37/hg38/GRCh38)"
    ),
    target_regions: Optional[Path] = typer.Option(
        None,
        "-T",
        "--target-regions",
        help=(
            "Target regions BED (panel data): a fragment sharing a base with a target is "
            "weighted by the on-target GC model"
        ),
    ),
    skip_target_regions: bool = typer.Option(
        False,
        "--skip-target-regions",
        help="Disable panel mode even when --assay has bundled targets",
    ),
    assay: Optional[str] = typer.Option(
        None,
        "--assay",
        "-A",
        help="Assay code (xs1/xs2) for auto-loading bundled targets",
    ),
    mapq: int = typer.Option(20, "--mapq", "-q", help="Minimum mapping quality"),
    minlen: int = typer.Option(
        65, "--minlen", help="Minimum fragment length (filters discordant reads)"
    ),
    maxlen: int = typer.Option(
        1000,
        "--maxlen",
        help="Maximum fragment length (default: 1000 for extended FSD range)",
    ),
    skip_duplicates: bool = typer.Option(
        True,
        "--skip-duplicates/--no-skip-duplicates",
        help=(
            "Skip reads flagged duplicate (0x400). Consensus BAMs (duplex ACCESS) carry no such "
            "flag, so there it changes nothing"
        ),
    ),
    require_proper_pair: bool = typer.Option(
        True,
        "--require-proper-pair/--no-require-proper-pair",
        help=(
            "Require proper pairs, as run-all does by default. Consensus BAMs (duplex ACCESS) "
            "carry no proper-pair flag: use --no-require-proper-pair"
        ),
    ),
    duplex: bool = typer.Option(
        False,
        "--duplex",
        "-D",
        help="Enable duplex weighting (fgbio cD tag or Marianas read names). Only use for duplex consensus BAMs.",
    ),
    output_distributions: bool = typer.Option(
        False,
        "--output-distributions",
        "-d",
        help="Output per-variant size distributions",
    ),
    min_baseq: int = typer.Option(
        20,
        "--min-baseq",
        "-Q",
        help="Minimum base quality at variant position (filters low-quality evidence)",
    ),
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Enable verbose/debug logging"
    ),
    threads: int = typer.Option(
        0, "--threads", "-t", help="Number of threads (0=all cores)"
    ),
    output_format: str = typer.Option(
        "tsv",
        "--output-format",
        help="Output format: tsv | parquet | both (default: tsv)",
    ),
    compress: bool = typer.Option(
        False,
        "--compress",
        help="Gzip-compress TSV output (only when format is tsv or both)",
    ),
):
    """
    Calculate Mutant Fragment Size Distribution (mFSD) features for a single sample.

    Supports all small variant types: SNV, MNV, Insertion, Deletion, Complex.

    Fragment classification:
    - REF: Supports reference allele (healthy cfDNA baseline)
    - ALT: Supports alternate allele (tumor signal)
    - NonREF: Non-REF, non-ALT (sequencing errors, subclones)
    - N: Contains N at variant position (low quality)

    GC Correction:
    - Each fragment's weighted counts use its own population's model from extract: a fragment
      on a target (--target-regions or --assay) the on-target one (--gc-model-ontarget), any
      other the off-target one (--gc-model)
    - Off target, a fragment on a repeat the assay's probes also capture counts as 1 (--assay)
    - A population without its model runs uncorrected, never with the other's
    - A fragment its model has no weight for (its length is none of the model's, or its GC is not
      known) is in the raw counts only

    Input: BAM file and VCF/MAF file with variants
    Output:
    - {sample}.mFSD.tsv: Summary statistics (46 columns)
    - {sample}.mFSD.distributions.tsv: Per-size fragment counts (optional, with -d)
    """
    # Before any work: mFSD's weights depend on the targets (each fragment by its population's
    # GC model), and a run in another format than the folder's leaves its earlier tables beside
    # the new ones, and downstream reads the Parquet. The filters too: mFSD reads the BAM, and
    # run-all gives it the sample's five read filters (`--mfsd-bam` included), so other ones would
    # put a second fragment set under the record. run-all checks its own folder; it calls
    # `mfsd_stage`, not this command.
    from .assets import AssetManager
    from .core.asset_resolution import resolve_target_regions
    from .core.gc_assets import captured_repeats
    from .core.output_provenance import (
        ConfigurationMismatch,
        filter_settings,
        refuse_a_different_configuration,
        refuse_tables_of_unrecorded_filters,
        target_settings,
    )
    from .validate.contract import STAGE_TABLES

    try:  # ValueError: an unknown genome, or targets or repeats the reader refuses
        assets = AssetManager(genome)
        targets, _ = resolve_target_regions(
            explicit_path=target_regions,
            assay=assay,
            skip_target_regions=skip_target_regions,
            assets=assets,
            log=logger,
        )
        captured = captured_repeats(assets, assay, targets) if gc_model else None
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)

    try:
        refuse_a_different_configuration(
            output,
            _sample_name(bam_input, sample_name),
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
                ),
            },
            output_format=output_format,
            compress=compress,
        )
        # Nor beside tables another step made with filters the record does not name.
        refuse_tables_of_unrecorded_filters(
            output,
            _sample_name(bam_input, sample_name),
            own=STAGE_TABLES["mfsd"],
            creates_the_record=False,
            output_format=output_format,
            compress=compress,
        )
    except ConfigurationMismatch as e:  # `UnrecordedFilters` is one
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # The check run-all gives its BAMs: a consensus BAM under the proper-pair filter counts nothing.
    from .core.bam_utils import refuse_filters_the_bam_cannot_pass

    refuse_filters_the_bam_cannot_pass(
        bam_input,
        require_proper_pair,
        skip_duplicates,
        mapq,
        console=console,
    )

    # A panel's population without its model runs uncorrected, never with the other's: say so.
    # run-all's feature pass says it for run-all, with the remedy.
    if targets is not None and (gc_model or gc_model_ontarget):
        for population, model, option in (
            ("off-target", gc_model, "--gc-model"),
            ("on-target", gc_model_ontarget, "--gc-model-ontarget"),
        ):
            if not model:
                logger.warning(
                    f"mFSD: no {population} GC model ({option}): {population} fragments run "
                    "without GC correction, never with the other population's model"
                )
        if gc_model and captured is None:
            logger.warning(
                f"mFSD: no list of captured repeats for {assay or 'these targets'} (--assay): an "
                "off-target fragment on one is weighed by the off-target model, where it should "
                "count as 1"
            )

    try:
        mfsd_stage(
            bam_input,
            input_file,
            output,
            sample_name,
            reference=reference,
            gc_model=gc_model,
            gc_model_ontarget=gc_model_ontarget,
            targets=targets,
            captured=captured,
            mapq=mapq,
            minlen=minlen,
            maxlen=maxlen,
            skip_duplicates=skip_duplicates,
            require_proper_pair=require_proper_pair,
            duplex=duplex,
            output_distributions=output_distributions,
            min_baseq=min_baseq,
            verbose=verbose,
            threads=threads,
            output_format=output_format,
            compress=compress,
        )
    except Exception as e:
        logger.error(f"mFSD calculation failed: {e}")
        raise typer.Exit(1)
    # Into the sample's record, if it has one: rerunning this command (at run-all's --output-format) is how a stage that failed
    # under run-all gets fixed. Success only -- a failure here exits non-zero, and may not have
    # touched the table a good earlier run left.
    from .core.output_provenance import Outcome, record_stage_outcomes

    record_stage_outcomes(
        output,
        _sample_name(bam_input, sample_name),
        {"mfsd": Outcome("ran")},
        output_format=output_format,
        compress=compress,
        owns_record=False,
    )
