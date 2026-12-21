"""
Run all krewlyzer feature extraction tools for a single sample.

Pipeline Overview:
    1. **Extract + Motif**: Fragment extraction, GC correction, end/breakpoint motifs
    2. **Unified Engine**: FSC, FSR, FSD, WPS, OCF (parallel via Rust backend)
    3. **Post-processing**: WPS smoothing (Rust), periodicity extraction (Rust), PoN z-scores
    4. **Optional**: UXM (bisulfite), mFSD (variants)

Key Features:
    - **BAM filter auto-detection**: Warns if duplex BAMs need --no-require-proper-pair
    - **Panel mode**: Off-target GC model, on/off-target split for all tools
    - **GC correction**: Per-fragment LOESS-based correction via Rust
    - **WPS periodicity**: FFT-based NRL extraction with deviation scoring (Rust)

Uses shared utilities from core/bam_utils.py for filter compatibility checking.
"""

import typer
from pathlib import Path
import logging
from typing import Optional

from rich.console import Console
from rich.markup import escape
from .core.logging import configure_logging
from rich.progress import (
    Progress,
    SpinnerColumn,
    TextColumn,
    BarColumn,
    TaskProgressColumn,
)

# Note: FSC/FSR processing is now handled by unified_processor, not called directly from here
from .assets import AssetManager

# Rust backend
from krewlyzer import _core

# Initialize logging globally, but level will be set in run_all
console = Console(stderr=True)
configure_logging()
logger = logging.getLogger("krewlyzer")

# Import shared resolver functions (typer OptionInfo handling)
from .core.utils import resolve_path as _resolve_path
from .core.utils import resolve_int as _resolve_int
from .core.utils import resolve_str as _resolve_str
from .core.utils import resolve_bool as _resolve_bool

# Import asset resolution functions (PON/target auto-loading)
from .core.asset_resolution import (
    resolve_exclude_regions,
    resolve_pon_model,
    resolve_target_regions,
)
from .core.fsc_processor import default_continue_n

# Import startup banner logging
from .core.logging import log_startup_banner, ResolvedAsset
from . import __version__


def run_all(
    bam_input: Path = typer.Option(
        ..., "--input", "-i", help="Input BAM file (sorted, indexed)"
    ),
    reference: Path = typer.Option(
        ..., "--reference", "-r", help="Reference genome FASTA (indexed)"
    ),
    genome: str = typer.Option(
        "hg19", "--genome", "-G", help="Genome build (hg19/GRCh37/hg38/GRCh38)"
    ),
    output: Path = typer.Option(
        ..., "--output", "-o", help="Output directory for all results"
    ),
    # Configurable filters (exposed from filters.rs)
    # None of these read filters reaches UXM, which reads the bisulfite BAM with its own fixed
    # filters (`uxm.MAP_QUALITY`; docs/features/methylation/uxm.md).
    mapq: int = typer.Option(
        20, "--mapq", "-q", help="Minimum mapping quality (not applied to UXM)"
    ),
    minlen: int = typer.Option(
        65, "--minlen", help="Minimum fragment length (not applied to UXM)"
    ),
    maxlen: int = typer.Option(
        1000,
        "--maxlen",
        help="Maximum fragment length (default: 1000 for extended FSD range; not applied to UXM)",
    ),
    skip_duplicates: bool = typer.Option(
        True,
        "--skip-duplicates/--no-skip-duplicates",
        help="Skip duplicate reads (UXM always skips them)",
    ),
    require_proper_pair: bool = typer.Option(
        True,
        "--require-proper-pair/--no-require-proper-pair",
        help="Require proper pairs (not applied to UXM)",
    ),
    exclude_regions: Optional[Path] = typer.Option(
        None,
        "--exclude-regions",
        "-x",
        help="Exclude regions BED file (not applied to UXM)",
    ),
    target_regions: Optional[Path] = typer.Option(
        None,
        "--target-regions",
        "-T",
        help="Target regions BED (panel data: on- and off-target fragments each get their own GC model)",
    ),
    assay: Optional[str] = typer.Option(
        None,
        "--assay",
        "-A",
        help="Assay code (xs1, xs2) for panel-specific assets and gene-centric FSC",
    ),
    # Optional inputs for specific tools
    bisulfite_bam: Optional[Path] = typer.Option(
        None, "--bisulfite-bam", help="Bisulfite BAM for UXM (optional)"
    ),
    variants: Optional[Path] = typer.Option(
        None, "--variants", "-v", help="VCF/MAF file for mFSD (optional)"
    ),
    mfsd_bam: Optional[Path] = typer.Option(
        None,
        "--mfsd-bam",
        help=(
            "Separate BAM for mFSD (e.g., duplex consensus), read with the run's filters: a "
            "consensus BAM needs --no-require-proper-pair. Uses main input BAM if not specified."
        ),
    ),
    duplex: bool = typer.Option(
        False,
        "--duplex",
        "-D",
        help="Enable duplex weighting for mFSD (fgbio cD tag or Marianas read names)",
    ),
    min_baseq: int = typer.Option(
        20,
        "--min-baseq",
        "-Q",
        help="Minimum base quality at variant position for mFSD (filters low-quality evidence)",
    ),
    # Other options
    sample_name: Optional[str] = typer.Option(
        None,
        "--sample-name",
        "-s",
        help="Sample name for output files (default: derived from BAM filename)",
    ),
    # (`--chromosomes` was removed: it was parsed and ignored, so a "chr1 only" run wrote a
    # whole-genome sample under a complete-looking record.)
    threads: int = typer.Option(
        0, "--threads", "-t", help="Number of threads (0=all cores)"
    ),
    # Optional overrides
    arms_file: Optional[Path] = typer.Option(
        None, "--arms-file", "-a", help="Custom arms file for FSD"
    ),
    bin_input: Optional[Path] = typer.Option(
        None, "--bin-input", "-b", help="Custom bin file for FSC/FSR"
    ),
    ocr_file: Optional[Path] = typer.Option(
        None, "--ocr-file", help="Custom OCR file for OCF"
    ),
    wps_anchors: Optional[Path] = typer.Option(
        None,
        "--wps-anchors",
        help="WPS anchors BED (merged TSS+CTCF) for dual-stream profiling",
    ),
    wps_background: Optional[Path] = typer.Option(
        None,
        "--wps-background",
        help="WPS background Alu BED for hierarchical stacking (auto-loaded if not specified)",
    ),
    bait_padding: int = typer.Option(
        50,
        "--bait-padding",
        help="Bait edge padding in bp (default 50, use 15-20 for small exon panels)",
    ),
    pon_model: Optional[Path] = typer.Option(
        None,
        "--pon-model",
        "-P",
        help="PON model to normalise against and z-score with",
    ),
    pon_variant: str = typer.Option(
        "all_unique",
        "--pon-variant",
        help="PON variant: 'all_unique' (default, max coverage) or 'duplex' (highest accuracy)",
    ),
    skip_pon: bool = typer.Option(
        False,
        "--skip-pon",
        help="Skip PON z-score normalization for all tools (for PON samples used as ML negatives)",
    ),
    skip_target_regions: bool = typer.Option(
        False,
        "--skip-target-regions",
        help="Disable panel mode even when --assay is specified (run as WGS)",
    ),
    no_tfbs: bool = typer.Option(
        False, "--no-tfbs", help="Skip TFBS region entropy analysis"
    ),
    no_atac: bool = typer.Option(
        False, "--no-atac", help="Skip ATAC region entropy analysis"
    ),
    disable_e1_aggregation: bool = typer.Option(
        False,
        "--disable-e1-aggregation",
        help="Skip E1-only FSC region filtering (first exon per gene)",
    ),
    region_mds_e1_only: bool = typer.Option(
        False,
        "--region-mds-e1-only",
        help="Run region-MDS on E1 (first exon) only for promoter-focused analysis",
    ),
    gc_correct: bool = typer.Option(
        True,
        "--gc-correct/--no-gc-correct",
        help="Apply GC bias correction. --no-gc-correct fits no factor tables and corrects no "
        "stage, mFSD included",
    ),
    # JSON output option
    generate_json: bool = typer.Option(
        False,
        "--generate-json",
        help="Generate unified sample.features.json with ALL data for ML pipelines",
    ),
    strict_validation: bool = typer.Option(
        False,
        "--strict-validation",
        help="Fail the run if the outputs violate the downstream contract. "
        "Off by default: the validation report and fingerprint are always "
        "written for Parquet runs, but a violation does not change the exit "
        "code unless you ask for it.",
    ),
    # Output format options
    output_format: str = typer.Option(
        "tsv",
        "--output-format",
        "-F",
        help="Output format for all feature tables: tsv, parquet, or both",
    ),
    compress: bool = typer.Option(
        False,
        "--compress",
        help="Gzip-compress all TSV outputs (produces .tsv.gz files). Only applies when output-format is 'tsv' or 'both'.",
    ),
    # Observability
    debug: bool = typer.Option(False, "--debug", help="Enable debug logging"),
    validate_assets: bool = typer.Option(
        False,
        "--validate-assets",
        help="Validate bundled asset file formats before running (recommended after updates)",
    ),
):
    """
    Run all feature extraction tools for a single sample.

    Pipeline: extract → motif → [Unified Engine: FSC/FSR, FSD, WPS, OCF]
    Optional: uxm, mfsd
    """
    # ═══════════════════════════════════════════════════════════════════
    # RESOLVE TYPER PARAMETERS (handle direct function calls vs CLI)
    # ═══════════════════════════════════════════════════════════════════
    # When called directly (not via CLI), typer.Option defaults remain as
    # OptionInfo objects. Resolve them to their intended values.
    resolved_target_regions = _resolve_path(target_regions)
    resolved_exclude_regions = _resolve_path(exclude_regions)
    resolved_bisulfite_bam = _resolve_path(bisulfite_bam)
    resolved_variants = _resolve_path(variants)
    resolved_mfsd_bam = _resolve_path(mfsd_bam)
    resolved_arms_file = _resolve_path(arms_file)
    resolved_ocr_file = _resolve_path(ocr_file)
    resolved_pon_model = _resolve_path(pon_model)
    resolved_bait_padding = _resolve_int(bait_padding, 50)
    resolved_assay = _resolve_str(assay)
    # Validate output format; default to 'tsv' for unknown values
    _valid_formats = {"tsv", "parquet", "both"}
    resolved_output_format = _resolve_str(output_format) or "tsv"
    if resolved_output_format not in _valid_formats:
        logger.warning(
            f"Unknown --output-format '{resolved_output_format}'; defaulting to 'tsv'. "
            f"Valid: {_valid_formats}"
        )
        resolved_output_format = "tsv"
    resolved_compress = _resolve_bool(compress, False)
    resolved_gc_correct = _resolve_bool(gc_correct, True)
    # Parquet doesn't benefit from gzip (it compresses internally with Snappy)
    if resolved_output_format == "parquet" and resolved_compress:
        logger.warning(
            "--compress is ignored when --output-format=parquet (Parquet uses Snappy internally)."
        )
        resolved_compress = False
    logger.info(
        f"Output format: {resolved_output_format}"
        + (" (gzip compressed)" if resolved_compress else "")
    )

    # Configure Logging
    if debug:
        logger.setLevel(logging.DEBUG)
        logging.getLogger().setLevel(logging.DEBUG)
        logger.debug("Debug logging enabled")
    else:
        logger.setLevel(logging.INFO)
        logging.getLogger().setLevel(logging.INFO)

    # Configure threads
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

    # Before anything is written: a BAM htslib cannot read (empty, cut short, no index) is
    # refused here, by the check every BAM open in the Rust core makes.
    try:
        _core.check_bam(str(bam_input))
    except OSError as e:
        logger.error(str(e))
        raise typer.Exit(1)

    if not reference.exists():
        logger.error(f"Reference not found: {reference}")
        raise typer.Exit(1)

    # ═══════════════════════════════════════════════════════════════════
    # VALIDATE USER-PROVIDED OVERRIDE FILES
    # ═══════════════════════════════════════════════════════════════════
    # Validate format of any user-provided files before processing.
    # Bundled assets (from data/) are NOT validated - they are known-good.
    from .core.asset_validation import validate_file, FileSchema

    if resolved_arms_file and resolved_arms_file.exists():
        logger.debug(f"Validating user-provided arms file: {resolved_arms_file}")
        validate_file(resolved_arms_file, FileSchema.ARMS_BED)

    if bin_input and Path(bin_input).exists():
        logger.debug(f"Validating user-provided bin file: {bin_input}")
        validate_file(Path(bin_input), FileSchema.BED3)

    if resolved_ocr_file and resolved_ocr_file.exists():
        logger.debug(f"Validating user-provided OCR file: {resolved_ocr_file}")
        validate_file(resolved_ocr_file, FileSchema.REGION_BED)

    if wps_anchors and Path(wps_anchors).exists():
        logger.debug(f"Validating user-provided WPS anchors: {wps_anchors}")
        validate_file(Path(wps_anchors), FileSchema.WPS_ANCHORS)

    if wps_background and Path(wps_background).exists():
        logger.debug(f"Validating user-provided WPS background: {wps_background}")
        validate_file(Path(wps_background), FileSchema.WPS_ANCHORS)

    # Derive sample name (use provided or derive from BAM filename)
    if sample_name is None:
        sample = bam_input.stem.replace(".bam", "")
    else:
        sample = sample_name

    # Initialize Asset Manager
    try:
        assets = AssetManager(genome)

        # Optionally validate bundled assets (for debugging after updates)
        if validate_assets:
            logger.info("Validating bundled assets (--validate-assets)...")
            assets.validate(assay=resolved_assay)
        logger.info(f"Genome: {assets.raw_genome} -> {assets.genome_dir}")
    except ValueError as e:
        logger.error(str(e))
        raise typer.Exit(1)

    # Create output directory
    output.mkdir(parents=True, exist_ok=True)

    # ═══════════════════════════════════════════════════════════════════
    # ASSET RESOLUTION: Unified PON and Target Regions
    # ═══════════════════════════════════════════════════════════════════
    # Use shared resolution functions for consistent behavior.
    # Priority: 1. Explicit CLI path, 2. Skip flag, 3. Bundled for assay, 4. None

    # Resolve PON model
    try:
        resolved_pon_path, pon_source = resolve_pon_model(
            explicit_path=resolved_pon_model,
            assay=resolved_assay,
            skip_pon=skip_pon,
            assets=assets,
            variant=pon_variant,
            log=logger,
        )
    except ValueError as e:
        # Mutual exclusivity error (--pon-model + --skip-pon)
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # Resolve target regions
    resolved_skip_target = _resolve_bool(skip_target_regions, False)
    try:
        resolved_target_path, target_source = resolve_target_regions(
            explicit_path=resolved_target_regions,
            assay=resolved_assay,
            skip_target_regions=resolved_skip_target,
            assets=assets,
            log=logger,
        )
    except ValueError as e:
        # --target-regions with --skip-target-regions, or a named assay without its targets
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # The blacklist, by the rule extract and motif use
    try:
        resolved_exclude_regions, _ = resolve_exclude_regions(
            resolved_exclude_regions, assets, logger
        )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # Panel mode detection (based on resolved targets, not raw CLI arg)
    is_panel_mode = resolved_target_path is not None and resolved_target_path.exists()

    # Before anything is written: a rerun with other settings than the folder's record would
    # leave the first run's extra tables looking current (Greptile on #98).
    from .core.output_provenance import (
        ConfigurationMismatch,
        filter_settings,
        refuse_a_different_configuration,
        refuse_links_where_extraction_writes,
        target_regions_digest,
    )

    try:
        # First: every check below reads the folder, and would read a linked record as its own.
        refuse_links_where_extraction_writes(output, sample)
        refuse_a_different_configuration(
            output,
            sample,
            {
                "genome": genome,
                "assay": resolved_assay,
                "target_regions": resolved_target_path,
                "target_regions_sha256": target_regions_digest(resolved_target_path),
                # The filters and the blacklist, so a BED another run extracted is reused only
                # if it holds the fragments this run's would.
                **filter_settings(
                    mapq=mapq,
                    minlen=minlen,
                    maxlen=maxlen,
                    skip_duplicates=skip_duplicates,
                    require_proper_pair=require_proper_pair,
                    blacklist=resolved_exclude_regions,
                ),
                # E1 decides a table only gene FSC writes, which needs an assay: as run_features.
                **(
                    {
                        "fsc_e1_aggregation": not _resolve_bool(
                            disable_e1_aggregation, False
                        )
                    }
                    if resolved_assay
                    else {}
                ),
            },
            output_format=resolved_output_format,
            compress=resolved_compress,
            creates_the_record=True,
        )
    except ConfigurationMismatch as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # ═══════════════════════════════════════════════════════════════════
    # STARTUP BANNER: Log comprehensive configuration
    # ═══════════════════════════════════════════════════════════════════
    # Build list of enabled features
    enabled_features = ["Extract", "Motif", "FSC", "FSR", "FSD", "WPS", "OCF"]
    if not no_tfbs:
        enabled_features.append("TFBS Entropy")
    if not no_atac:
        enabled_features.append("ATAC Entropy")
    if resolved_variants and resolved_variants.exists():
        enabled_features.append("mFSD")
    if resolved_bisulfite_bam and resolved_bisulfite_bam.exists():
        enabled_features.append("UXM")

    # The targets' interval count for the banner, by the reader the resolver checked them with
    target_count_detail = ""
    if resolved_target_path:
        from .core.asset_validation import validate_targets

        target_count_detail = f"{validate_targets(resolved_target_path)} intervals"

    # Log startup banner
    inputs_dict = {
        "BAM/CRAM": str(bam_input),
        "Reference": str(reference.name),
        "Output": str(output),
    }
    if resolved_mfsd_bam and resolved_mfsd_bam.exists():
        inputs_dict["mFSD BAM"] = str(resolved_mfsd_bam.name)

    log_startup_banner(
        tool_name="run-all",
        version=__version__,
        inputs=inputs_dict,
        config={
            "Genome": f"{assets.raw_genome} → {assets.genome_dir}",
            "Assay": resolved_assay or "None (WGS)",
            "Mode": "Panel" if is_panel_mode else "WGS",
        },
        assets=[
            ResolvedAsset("PON", resolved_pon_path, pon_source),
            ResolvedAsset(
                "Targets", resolved_target_path, target_source, target_count_detail
            ),
        ],
        features=enabled_features,
        logger=logger,
    )

    # ═══════════════════════════════════════════════════════════════════
    # LOAD PON MODEL (if resolved)
    # ═══════════════════════════════════════════════════════════════════
    pon = None
    if resolved_pon_path and resolved_pon_path.exists():
        from .core.output_provenance import ConfigurationMismatch
        from .core.pon_integration import (
            UnusablePonError,
            load_pon_model,
            refuse_uncorrected_scoring,
        )

        try:  # before any work, as run_features checks again after extraction
            pon = load_pon_model(
                resolved_pon_path, assay=resolved_assay, targets=resolved_target_path
            )
            refuse_uncorrected_scoring(
                pon,
                gc_correct=resolved_gc_correct,
                skip_pon=_resolve_bool(skip_pon, False),
            )
        except (UnusablePonError, ConfigurationMismatch) as e:
            console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
            raise typer.Exit(1)
        logger.debug(f"PON model loaded: {pon.assay} (n={pon.n_samples})")
        # Log component availability
        components = []
        if pon.gc_bias:
            components.append("GC-bias")
        if pon.fsd_baseline:
            components.append("FSD")
        if pon.wps_baseline:
            components.append("WPS")
        if pon.ocf_baseline:
            components.append("OCF")
        if pon.mds_baseline:
            components.append("MDS")
        logger.debug(f"  Components: {', '.join(components) if components else 'none'}")

        # PON/sample panel mode validation
        from .pon.validation import validate_panel_config, print_validation_warnings

        validation = validate_panel_config(
            pon_model=pon, target_regions=resolved_target_path
        )
        if validation.warnings:
            print_validation_warnings(validation, console)

    # Window settings for FSC/FSR
    # fsc_windows: bin size in bp — must match the bundled bin BED (100kb)
    # fsc_continue_n: bins per aggregated output row, by mode (core.fsc_processor, the rule
    #   `krewlyzer fsc`/`fsr` also use)
    fsc_windows = 100000  # Always matches bundled 100kb bin file
    fsc_continue_n = default_continue_n(is_panel_mode)
    logger.info(f"FSC/FSR: {fsc_continue_n} bin(s) per row")
    if bin_input:
        logger.info(f"Using custom bin file: {bin_input}")

    logger.info(f"Processing sample: {sample}")
    logger.info(
        f"Filters: mapq>={mapq}, length=[{minlen},{maxlen}], skip_dup={skip_duplicates}, proper_pair={require_proper_pair}"
    )

    # Pre-check BAM compatibility with current filters (avoid 0 fragment issue)
    from .core.bam_utils import refuse_filters_the_bam_cannot_pass

    refuse_filters_the_bam_cannot_pass(
        bam_input,
        require_proper_pair,
        skip_duplicates,
        mapq,
        console=console,
    )

    if not resolved_gc_correct:
        logger.info(
            "GC correction off (--no-gc-correct): no factor tables, no stage corrected"
        )
    elif is_panel_mode:
        # resolved_target_path is guaranteed non-None when is_panel_mode=True
        assert resolved_target_path is not None
        logger.info(
            f"Panel mode: one GC model per population (targets: {resolved_target_path.name})"
        )

    # Determine which optional tools will run, and record what each optional stage did.
    #
    # run-all carries on past any of them failing, by design, so the record in
    # `{sample}.metadata` is the only place a reader can tell "not requested" from
    # "requested and failed". Written once, after Region-MDS (`record_stage_outcomes`).
    from .core.output_provenance import (
        Outcome,
        earlier_stage_tables,
        record_stage_outcomes,
        remove_tables_of_stages_not_run,
    )

    stage_outcomes = {
        "uxm": Outcome("not_requested"),
        "mfsd": Outcome("not_requested"),
    }
    has_uxm = resolved_bisulfite_bam is not None and resolved_bisulfite_bam.exists()
    if resolved_bisulfite_bam is not None and not has_uxm:
        logger.warning(
            f"--bisulfite-bam {resolved_bisulfite_bam.name} does not exist; UXM not run"
        )
        stage_outcomes["uxm"] = Outcome("unavailable")

    # mFSD: check file exists AND has data lines (not just header/comments)
    has_mfsd = False
    if resolved_variants is not None and not resolved_variants.exists():
        # Skipped with no log line at all, before.
        logger.warning(
            f"--variants {resolved_variants.name} does not exist; mFSD not run"
        )
        stage_outcomes["mfsd"] = Outcome("unavailable")
    if resolved_variants is not None and resolved_variants.exists():
        # Counted by mFSD's own parser, so a file it cannot read is recorded as mFSD failing (the
        # gate warns), not as a sample with no variants (the gate says nothing).
        from .mfsd import count_variants

        try:
            variant_count = count_variants(resolved_variants)
        except (OSError, ValueError) as e:
            logger.warning(f"mFSD not run: {e}")
            stage_outcomes["mfsd"] = Outcome.failed(e)
        else:
            if variant_count > 0:
                has_mfsd = True
                logger.info(
                    f"mFSD: {variant_count} variants in {resolved_variants.name}"
                )
            else:
                logger.info(
                    f"mFSD: 0 variants in {resolved_variants.name} — skipping mFSD"
                )
                stage_outcomes["mfsd"] = Outcome("no_variants")
    # mFSD reads `--mfsd-bam` with the run's filters too, so it gets the check the main BAM got:
    # a consensus mFSD BAM under the proper-pair filter would count no fragment.
    if has_mfsd and resolved_mfsd_bam is not None and resolved_mfsd_bam.exists():
        refuse_filters_the_bam_cannot_pass(
            resolved_mfsd_bam,
            require_proper_pair,
            skip_duplicates,
            mapq,
            console=console,
        )

    # Before anything is written: the stage tables an earlier run left here, so that a stage this
    # run does not run keeps none of them (`remove_tables_of_stages_not_run`).
    earlier_tables = earlier_stage_tables(output, sample)

    # Multi-step progress display
    with Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        TaskProgressColumn(),
        console=console,
        transient=False,  # Keep progress visible after completion
    ) as progress:
        # Create all task placeholders
        task_extract = progress.add_task("[1/5] Extract + Motif", total=100)
        task_pipeline = progress.add_task(
            "[2/5] Unified Pipeline", total=100, start=False
        )
        task_postproc = progress.add_task(
            "[3/5] Post-processing", total=100, start=False
        )
        task_uxm = progress.add_task(
            "[4/5] UXM", total=100, start=False, visible=has_uxm
        )
        task_mfsd = progress.add_task(
            "[5/5] mFSD", total=100, start=False, visible=has_mfsd
        )

        # ═══════════════════════════════════════════════════════════════════
        # 1. EXTRACT + MOTIF (Using unified extract_sample)
        # ═══════════════════════════════════════════════════════════════════
        from .core.sample_processor import (
            ONTARGET_MOTIF_STAGES,
            extract_sample,
            extract_to_folder,
            write_motif_tables,
            ExtractionResult,
        )

        bedgz_file = output / f"{sample}.bed.gz"

        # The motif cache: reuse only if every motif table this run would write is there, in
        # every format it writes. Hard-coded `.tsv` names meant a Parquet run-all after a TSV run
        # reused the TSV tables and wrote no Parquet ones -- the only ones downstream reads -- and
        # a Parquet run never reused anything.
        from .core.output_provenance import recorded_status
        from .core.output_utils import TABLE_EXTENSIONS, table_paths

        from .validate.contract import MOTIF_TABLES, STAGE_TABLES

        # In panel mode the on-target motif tables are the motif step's or absent (#143). Where
        # the record says it wrote none, the cache needs none of them, and one in the folder, in
        # any format, is another run's: the step runs again, and removes it.
        motif_on_target = STAGE_TABLES["motif_ontarget"]
        no_motif_on_target = (
            is_panel_mode
            and recorded_status(
                output,
                sample,
                "motif_ontarget",
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
            == "unavailable"
        )
        cached_motif_tables = [
            path
            for suffix in MOTIF_TABLES
            if suffix not in motif_on_target
            or (is_panel_mode and not no_motif_on_target)
            for path in table_paths(
                output / f"{sample}{suffix.removesuffix('.parquet')}",
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
        ]
        stray_motif_on_target = [
            path.name
            for suffix in motif_on_target
            for ext in TABLE_EXTENSIONS
            if no_motif_on_target
            and (
                path := output / f"{sample}{suffix.removesuffix('.parquet')}{ext}"
            ).exists()
        ]

        # Caching logic: determine what needs to run. A BED is reused only when the record says
        # which filters made it, and which target BED split it: the configuration guard has then
        # refused any other than this run's. A BED with no record, or one from before the filters
        # were recorded truthfully, was made with filters nobody knows, and is extracted again --
        # unless tables were made from it (whether or not it is still here), which a new BED and a
        # fresh record would leave looking current: then the run is refused, as `extract` is. A
        # BED whose record names a target BED by name only (from before its digest) is extracted
        # again: each stage this run runs writes its split tables or, where no fragment reached
        # that side, removes them; an earlier split table of a stage it does not run (TFBS under
        # --no-tfbs) goes once the record is written (`remove_tables_of_stages_not_run`).
        from .core.output_provenance import (
            UnrecordedFilters,
            cache_code_reason,
            extracted_without_gc,
            record_vouches_for_filters,
            record_vouches_for_targets,
            refuse_tables_of_unrecorded_filters,
        )

        try:
            refuse_tables_of_unrecorded_filters(
                output,
                sample,
                creates_the_record=True,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
        except UnrecordedFilters as e:
            console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
            raise typer.Exit(1)
        vouched = record_vouches_for_filters(
            output,
            sample,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        # A BED extracted without GC correction has no factor table: a run that corrects
        # extracts it again, under the filters the guard has held to the record's.
        without_gc = resolved_gc_correct and extracted_without_gc(
            output,
            sample,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        targets_vouched = record_vouches_for_targets(
            output,
            sample,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        # And made by this run's code: the BED, and the GC factor and motif tables made with it, of
        # an earlier commit would otherwise stand under a record naming this one (#99).
        other_code = cache_code_reason(
            output,
            sample,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        should_run_extract = (
            not bedgz_file.exists()
            or not vouched
            or not targets_vouched
            or other_code is not None
            or without_gc
        )
        if bedgz_file.exists() and should_run_extract:
            # The first reason that holds, in the order they are checked.
            if not vouched:
                why = "has no record of the filters it was extracted with"
            elif not targets_vouched:
                why = (
                    "has a record that predates the target BED's digest, so it cannot show "
                    "which target BED split it"
                )
            elif other_code is not None:
                why = f"cannot be shown to be this run's code's ({other_code})"
            else:
                why = "has no GC factor table to correct with"
            logger.info(f"{bedgz_file.name} {why}; extracting it again")
        should_run_engine = should_run_extract or not all(
            path.exists() for path in cached_motif_tables
        )
        if not should_run_engine and stray_motif_on_target:
            logger.info(
                f"{', '.join(stray_motif_on_target)} present though the record says the motif "
                "step wrote no on-target table; re-running the motif step"
            )
            should_run_engine = True
        # Cached motif tables were scored (or not) against the PON of the run that made them.
        # Reusing them under another PON -- or with one after a run without -- ships the old
        # scoring under this run's record (`pon_applied=True` beside an MDS with no `mds_z`).
        if not should_run_engine:
            from .core.output_provenance import record_names_pon, recorded_status

            if not record_names_pon(
                output,
                sample,
                pon,
                resolved_pon_path if pon is not None else None,
                output_format=resolved_output_format,
                compress=resolved_compress,
            ):
                logger.info(
                    "Cached motif tables were made against another PON (or none); "
                    "re-running the motif step"
                )
                should_run_engine = True
            elif (
                pon is not None
                and getattr(pon, "mds_baseline", None)
                and recorded_status(
                    output,
                    sample,
                    "mds_z",
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                != "ran"
            ):
                # The record can name this PON because a single tool scored its own tables
                # with it, while the cached MDS was never scored: do not reuse it.
                logger.info(
                    "Cached MDS was not z-scored against this PON; re-running the motif step"
                )
                should_run_engine = True

        # extraction_result is initially None; set below if engine runs or cache is valid
        extraction_result: Optional[ExtractionResult] = None
        # The MDS z-score outcomes, when the motif step runs. A rerun that reuses the motif
        # tables leaves their record as it was, failures included.
        motif_outcomes: dict = {}

        if not should_run_engine:
            progress.update(
                task_extract,
                description="[1/5] Extract + Motif  ✓ (cached)",
                completed=100,
            )
        else:
            progress.update(task_extract, description="[1/5] Extract + Motif  ...")

            try:
                if should_run_extract:
                    # The BED, its index, the record and the GC factor tables, all or none: a
                    # failure leaves an earlier extraction in this folder as it was. The BED
                    # ends up at `bedgz_file`, where the feature pass below reads it.
                    extraction_result, _ = extract_to_folder(
                        bam_input,
                        reference,
                        output,
                        sample,
                        mapq=mapq,
                        minlen=minlen,
                        maxlen=maxlen,
                        kmer=4,
                        threads=threads,
                        skip_duplicates=skip_duplicates,
                        require_proper_pair=require_proper_pair,
                        target_regions=resolved_target_path,
                        exclude_regions=resolved_exclude_regions,
                        genome=genome,
                        assay=assay if isinstance(assay, str) else None,
                        compute_gc_factors=resolved_gc_correct,
                        output_format=resolved_output_format,
                        compress=resolved_compress,
                    )
                else:
                    # The BED is reused: the engine runs for the motif tables only.
                    extraction_result = extract_sample(
                        input_path=bam_input,
                        reference=reference,
                        mapq=mapq,
                        minlen=minlen,
                        maxlen=maxlen,
                        kmer=4,
                        threads=threads,
                        skip_duplicates=skip_duplicates,
                        require_proper_pair=require_proper_pair,
                        target_regions=resolved_target_path,
                        exclude_regions=resolved_exclude_regions,
                        write_bed=False,
                        sample_name=sample,
                        genome=genome,
                    )

                if pon is not None:
                    # Before any table is scored: a population without a model (too few of its
                    # fragments to fit one) runs uncorrected, and is not z-scored against the
                    # PON's corrected baselines. Only now are the models known; the feature pass
                    # checks again, but after the motif tables would be scored.
                    from .core.gc_assets import (
                        gc_populations_needed,
                        resolve_feature_gc_tables,
                    )
                    from .core.pon_integration import refuse_uncorrected_scoring

                    gc_off, gc_on = resolve_feature_gc_tables(
                        bedgz_file,
                        gc_correct=resolved_gc_correct,
                        panel_mode=is_panel_mode,
                    )
                    refuse_uncorrected_scoring(
                        pon,
                        gc_correct=resolved_gc_correct,
                        skip_pon=_resolve_bool(skip_pon, False),
                        choices={"off_target": gc_off, "on_target": gc_on},
                        populations=gc_populations_needed(is_panel_mode),
                        bed_path=bedgz_file,
                    )

                # Write motif outputs (EDM, BPM, MDS with z-score)
                _, motif_outcomes = write_motif_tables(
                    result=extraction_result,
                    output_dir=output,
                    pon=pon,
                    include_ontarget=is_panel_mode,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )

                fragment_count = extraction_result.fragment_count
                progress.update(
                    task_extract,
                    description=f"[1/5] Extract + Motif  ✓ ({fragment_count:,} frags)",
                    completed=100,
                )

            except (
                ConfigurationMismatch
            ) as e:  # a refusal, not a failure: say it as one
                progress.update(
                    task_extract,
                    description="[1/5] Extract + Motif  ✗ Refused",
                    completed=100,
                )
                console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
                raise typer.Exit(1)
            except Exception as e:
                progress.update(
                    task_extract,
                    description="[1/5] Extract + Motif  ✗ Error",
                    completed=100,
                )
                logger.error(f"Unified Extract+Motif failed: {e}")
                if debug:
                    import traceback

                    traceback.print_exc()
                raise typer.Exit(1)

        # ═══════════════════════════════════════════════════════════════════
        # 2. UNIFIED FEATURE PIPELINE (FSC, FSR, FSD, WPS, OCF)
        # Using consolidated unified_processor for all feature extraction
        # ═══════════════════════════════════════════════════════════════════
        progress.start_task(task_pipeline)
        progress.update(task_pipeline, description="[2/5] Unified Pipeline ...")

        # Resolve optional paths for unified processor
        resolved_wps_anchors = _resolve_path(wps_anchors)
        resolved_wps_background = _resolve_path(wps_background)
        resolved_assay = assay if isinstance(assay, str) else None

        try:
            from .core.unified_processor import run_features

            # Call unified processor for FSC, FSR, FSD, WPS, OCF
            # This handles all Rust pipeline calls and Python post-processing
            feature_outputs = run_features(
                bed_path=bedgz_file,
                output_dir=output,
                sample_name=sample,
                owns_sample_record=True,  # run-all writes the whole sample
                genome=genome,
                enable_fsc=True,
                enable_fsr=True,
                enable_fsd=True,
                enable_wps=True,
                enable_ocf=assets.ocf_available,  # Skip OCF if not available for genome
                # Asked for unless disabled; run_features checks the assets, so a missing
                # one is recorded as unavailable rather than as not requested.
                enable_tfbs=not no_tfbs,  # TFBS size entropy (--no-tfbs to disable)
                enable_atac=not no_atac,  # ATAC size entropy (--no-atac to disable)
                target_regions=resolved_target_path,
                assay=resolved_assay,
                pon_model=resolved_pon_path,
                skip_pon_zscore=skip_pon,  # --skip-pon: skip PON z-score normalization
                fsc_bins=bin_input,
                fsc_windows=fsc_windows,
                fsc_continue_n=fsc_continue_n,
                disable_e1_aggregation=disable_e1_aggregation,
                fsd_arms=resolved_arms_file,
                wps_anchors=resolved_wps_anchors,
                wps_background=resolved_wps_background,
                wps_bait_padding=resolved_bait_padding,
                ocf_regions=resolved_ocr_file,
                gc_correct=resolved_gc_correct,
                threads=threads,
                verbose=debug,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

            # Report WPS periodicity if available
            if feature_outputs.wps and feature_outputs.wps.exists():
                from .core.wps_processor import post_process_wps

                wps_result = post_process_wps(
                    wps_parquet=feature_outputs.wps,
                    wps_background_parquet=(
                        feature_outputs.wps_background
                        if feature_outputs.wps_background
                        and feature_outputs.wps_background.exists()
                        else None
                    ),
                    extract_periodicity=True,
                )
                if wps_result.get("periodicity_score"):
                    logger.info(
                        f"WPS periodicity score: {wps_result['periodicity_score']:.3f}"
                    )

            progress.update(
                task_pipeline, description="[2/5] Unified Pipeline ✓", completed=100
            )

            # ═══════════════════════════════════════════════════════════════════
            # 3. POST-PROCESSING (already done by unified processor)
            # ═══════════════════════════════════════════════════════════════════
            progress.start_task(task_postproc)
            progress.update(
                task_postproc,
                description="[3/5] Post-processing ✓ (included)",
                completed=100,
            )

        except Exception as e:
            progress.update(
                task_pipeline,
                description="[2/5] Unified Pipeline ✗ Error",
                completed=100,
            )
            logger.error(f"Unified Pipeline failed: {e}")
            if debug:
                import traceback

                traceback.print_exc()
            raise typer.Exit(1)

        # ═══════════════════════════════════════════════════════════════════
        # 4. OPTIONAL TOOLS (UXM and mFSD)
        # ═══════════════════════════════════════════════════════════════════

        # 4a. UXM
        if has_uxm:
            progress.start_task(task_uxm)
            progress.update(task_uxm, description="[4/5] UXM ...")
            try:
                from .uxm import uxm_stage

                # resolved_bisulfite_bam is guaranteed non-None: has_uxm checks it above
                assert resolved_bisulfite_bam is not None
                uxm_stage(
                    resolved_bisulfite_bam,
                    output,
                    sample,
                    None,
                    genome,
                    threads=threads,
                    verbose=debug,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                progress.update(task_uxm, description="[4/5] UXM ✓", completed=100)
                stage_outcomes["uxm"] = Outcome("ran")
            except Exception as e:
                progress.update(
                    task_uxm, description="[4/5] UXM ✗ Error", completed=100
                )
                logger.warning(f"UXM failed: {e}")
                stage_outcomes["uxm"] = Outcome.failed(e)

        # 4b. mFSD
        if has_mfsd:
            progress.start_task(task_mfsd)
            progress.update(task_mfsd, description="[5/5] mFSD ...")
            try:
                from .mfsd import mfsd_stage

                # The tables the feature pass found, checked, reported and recorded for this BED,
                # both of them, with the run's targets: each fragment is weighted by its own
                # population's model, as in every other table, and a population without one runs
                # uncorrected (the feature pass warned, with the remedy). Looking again here
                # skipped the check and repeated those warnings without the remedy. mfsd_stage
                # logs which model weights which fragments.
                tables = feature_outputs.gc_factors_choice
                # Set by run_features before any feature runs; its failure ended run-all above.
                assert tables is not None, "the feature pass chose no GC factor tables"

                # Resolve which BAM to use for mFSD. A --mfsd-bam that does not exist fails
                # the stage (mfsd_stage raises FileNotFoundError): it used to fall back to the
                # main BAM with duplex weighting off, silently.
                mfsd_bam_path = (
                    resolved_mfsd_bam if resolved_mfsd_bam is not None else bam_input
                )

                # Auto-enable duplex if dedicated mfsd_bam provided (Option A per implementation plan)
                duplex_enabled = duplex or resolved_mfsd_bam is not None

                if resolved_mfsd_bam is not None:
                    logger.info(f"mFSD using dedicated BAM: {resolved_mfsd_bam.name}")
                    if duplex_enabled and not duplex:
                        logger.info(
                            "Duplex weighting auto-enabled for dedicated mFSD BAM"
                        )

                # resolved_variants may be None only if no variant file provided.
                # mfsd requires it — guard here matches the outer has_mfsd check.
                assert (
                    resolved_variants is not None
                ), "mfsd called without resolved_variants — check has_mfsd guard"
                mfsd_stage(
                    bam_input=mfsd_bam_path,
                    input_file=resolved_variants,
                    output=output,
                    sample_name=sample,
                    reference=reference,
                    correction_factors=tables["off_target"].path,
                    correction_factors_ontarget=tables["on_target"].path,
                    target_regions=resolved_target_path,
                    mapq=mapq,
                    minlen=minlen,
                    maxlen=maxlen,
                    skip_duplicates=skip_duplicates,  # what the record holds
                    require_proper_pair=require_proper_pair,  # likewise
                    duplex=duplex_enabled,
                    output_distributions=False,
                    min_baseq=min_baseq,
                    verbose=debug,
                    threads=threads,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                progress.update(task_mfsd, description="[5/5] mFSD ✓", completed=100)
                stage_outcomes["mfsd"] = Outcome("ran")
            except Exception as e:
                progress.update(
                    task_mfsd, description="[5/5] mFSD ✗ Error", completed=100
                )
                logger.warning(f"mFSD failed: {e}")
                stage_outcomes["mfsd"] = Outcome.failed(e)

    # ═══════════════════════════════════════════════════════════════════
    # REGION MDS (Per-exon/target Motif Diversity Score)
    # Only runs when assay is specified (implies gene annotations available)
    # ═══════════════════════════════════════════════════════════════════
    # Its PON z-scoring is a stage of its own (`region_mds_z`): without a PON it was not
    # requested; with one, a Region-MDS that produced no gene table left nothing to score.
    z_if_no_table = Outcome(
        "not_requested" if resolved_pon_path is None else "unavailable"
    )
    stage_outcomes["region_mds"] = Outcome("not_requested")
    stage_outcomes["region_mds_z"] = Outcome("not_requested")
    if resolved_assay:
        try:
            from .region_mds import region_mds_stage

            # Resolve gene BED for the assay
            gene_bed = assets.get_gene_bed_for_mode(resolved_assay)
            if gene_bed and gene_bed.exists():
                logger.info(f"Running region-MDS for assay '{resolved_assay}'...")
                n_regions, n_genes, z_outcome = region_mds_stage(
                    owns_sample_record=True,  # run-all writes the whole sample's record
                    bam_input=bam_input,
                    reference=reference,
                    output=output,
                    sample_name=sample,
                    gene_bed=gene_bed,
                    genome=genome,
                    assay=resolved_assay,
                    e1_only=region_mds_e1_only,
                    mapq=mapq,
                    minlen=minlen,
                    maxlen=maxlen,
                    pon_model=resolved_pon_path,
                    pon_variant=pon_variant,
                    skip_pon=skip_pon,
                    threads=threads,
                    verbose=debug,
                    silent=not debug,
                    target_regions=resolved_target_path,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                logger.info(
                    f"Region-MDS complete: {n_regions} regions, {n_genes} genes"
                )
                stage_outcomes["region_mds"] = Outcome("ran")
                stage_outcomes["region_mds_z"] = z_outcome
            else:
                logger.warning(
                    f"Skipping region-MDS: gene BED not available for assay '{resolved_assay}'"
                )
                stage_outcomes["region_mds"] = Outcome("unavailable")
                stage_outcomes["region_mds_z"] = z_if_no_table
        except Exception as e:
            logger.warning(f"Region-MDS failed: {e}")
            if debug:
                import traceback

                traceback.print_exc()
            stage_outcomes["region_mds"] = Outcome.failed(e)
            stage_outcomes["region_mds_z"] = z_if_no_table

    # Before the JSON step (the serializer reads the metadata) and the contract check (which
    # reads these statuses), so both see this run's outcomes.
    stage_outcomes.update(motif_outcomes)
    # run-all, owning the record, says which stages were not requested, as `run_features` does for
    # the other target splits; the motif tool never does. On every run, cached motif tables or
    # not: without targets these depend on the configuration alone, which the guard has held to
    # the record's.
    if not is_panel_mode:
        for stage in ONTARGET_MOTIF_STAGES:
            stage_outcomes.setdefault(stage, Outcome("not_requested"))
    record_stage_outcomes(
        output,
        sample,
        stage_outcomes,
        output_format=resolved_output_format,
        compress=resolved_compress,
        owns_record=True,  # run-all writes the whole sample
    )
    # Once the whole record is written, and before the JSON step and the contract check read the
    # folder: no stage the record says did not run keeps a table an earlier run left.
    try:
        remove_tables_of_stages_not_run(
            output,
            sample,
            earlier_tables,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
    except RuntimeError as e:  # a table it could not remove, named
        logger.error(str(e))
        raise typer.Exit(1)

    # ═══════════════════════════════════════════════════════════════════
    # UNIFIED JSON OUTPUT (if requested)
    # ═══════════════════════════════════════════════════════════════════
    if generate_json:
        try:
            from .core.feature_serializer import FeatureSerializer

            logger.info("Generating unified features JSON...")
            # Version deliberately not passed: the default is the package
            # version. Restating it here is what let the stamp fall a release
            # behind, since the release bump does not touch call sites.
            serializer = FeatureSerializer.from_outputs(sample, output)

            # Add runtime metadata
            serializer.add_metadata("bam_path", str(bam_input))
            serializer.add_metadata("genome", genome)
            serializer.add_metadata("panel_mode", is_panel_mode)
            if pon:
                serializer.add_metadata("pon_assay", pon.assay)
                serializer.add_metadata("pon_n_samples", pon.n_samples)

            json_path = output / sample
            serializer.save(json_path)
            logger.info(f"Unified JSON saved: {json_path}.features.json")
        except Exception as e:
            logger.warning(f"JSON generation failed: {e}")

    # ═══════════════════════════════════════════════════════════════════
    # OUTPUT CONTRACT CHECK
    # ═══════════════════════════════════════════════════════════════════
    # Always run for Parquet output, and always non-fatal unless asked. The
    # fingerprint is the point: it is a cheap byproduct here (the tables are
    # already written) and it is what lets `krewlyzer validate-cohort` find
    # metrics that never vary without re-reading the whole cohort. Degeneracy
    # cannot be judged from one sample, so if this did not run by default the
    # cross-sample check would be impractical at cohort scale.
    #
    # Skipped for tsv-only runs: the contract describes what downstream reads,
    # which is Parquet, so a tsv run would report every table as absent.
    if resolved_output_format in ("parquet", "both"):
        try:
            from .validate.gate import Result, check_sample
            from .validate.findings import Severity
            from .validate.report import to_json as _validation_json

            findings, fingerprint = check_sample(sample, output)
            fingerprint.save(output / f"{sample}.fingerprint.json")

            result = Result(
                findings=findings, samples=[sample], fingerprints=[fingerprint]
            )
            _validation_json(result, output / f"{sample}.validation.json", __version__)

            errors = [f for f in findings if f.severity is Severity.ERROR]
            if errors:
                for finding in errors[:5]:
                    logger.warning(f"contract: {finding.message}")
                if len(errors) > 5:
                    logger.warning(f"contract: ...and {len(errors) - 5} more")
                if strict_validation:
                    logger.error(
                        f"{len(errors)} output-contract violation(s); failing "
                        "because --strict-validation is set"
                    )
                    raise typer.Exit(1)
            else:
                logger.info("✓ Output contract satisfied")
        except typer.Exit:
            raise
        except Exception as e:
            # A broken checker must never lose a completed run.
            logger.warning(f"Output validation failed to run: {e}")

    logger.info(f"✅ All feature extraction complete: {output}")
