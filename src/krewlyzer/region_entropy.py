"""
Region Entropy (TFBS/ATAC Size Entropy) calculation.

Calculates Shannon entropy of fragment size distributions at regulatory regions:
- TFBS: Transcription factor binding sites (808 factors from GTRD)
- ATAC: Cancer-specific ATAC-seq peaks (23 cancer types from TCGA)

Output Files:
    Genome-wide (WGS-comparable, all fragments):
    - {sample}.TFBS.tsv: TFBS entropy scores
    - {sample}.ATAC.tsv: ATAC entropy scores

    Panel-specific (uses pre-intersected regions overlapping targets):
    - {sample}.TFBS.ontarget.tsv: TFBS entropy for panel-specific regions
    - {sample}.ATAC.ontarget.tsv: ATAC entropy for panel-specific regions
"""

import typer
from pathlib import Path
from typing import Optional
import logging

from rich.console import Console
from rich.markup import escape
from .core.logging import configure_logging

console = Console(stderr=True)
configure_logging()
logger = logging.getLogger("region_entropy")

# Import asset resolution and startup banner
from .core.asset_resolution import resolve_target_regions, resolve_pon_model
from .core.gc_assets import (
    gc_populations_needed,
    report_gc_tables,
    resolve_feature_gc_tables,
)
from .core.logging import log_startup_banner, ResolvedAsset
from .core.output_provenance import (
    Outcome,
    record_stage_outcomes,
    refuse_a_different_gc_choice,
)
from . import __version__


def region_entropy(
    bedgz_input: Path = typer.Option(
        ..., "--input", "-i", help="Input .bed.gz file (output from extract)"
    ),
    output: Path = typer.Option(..., "--output", "-o", help="Output directory"),
    sample_name: Optional[str] = typer.Option(
        None, "--sample-name", "-s", help="Sample name for output files"
    ),
    # Feature toggles
    tfbs: bool = typer.Option(True, "--tfbs/--no-tfbs", help="Enable TFBS entropy"),
    atac: bool = typer.Option(True, "--atac/--no-atac", help="Enable ATAC entropy"),
    # Region overrides
    tfbs_regions: Optional[Path] = typer.Option(
        None, "--tfbs-regions", help="Custom TFBS regions BED.gz"
    ),
    atac_regions: Optional[Path] = typer.Option(
        None, "--atac-regions", help="Custom ATAC regions BED.gz"
    ),
    # Optional settings
    genome: str = typer.Option(
        "hg19", "--genome", "-G", help="Genome build (hg19/GRCh37/hg38/GRCh38)"
    ),
    gc_correct: bool = typer.Option(
        True, "--gc-correct/--no-gc-correct", help="Apply GC bias correction"
    ),
    pon_model: Optional[Path] = typer.Option(
        None, "--pon-model", "-P", help="PON model for z-score computation"
    ),
    pon_variant: str = typer.Option(
        "all_unique",
        "--pon-variant",
        help="PON variant: 'all_unique' (default, max coverage) or 'duplex' (highest accuracy)",
    ),
    skip_pon: bool = typer.Option(
        False,
        "--skip-pon",
        help="Skip PON z-score normalization (for PON samples used as ML negatives)",
    ),
    target_regions: Optional[Path] = typer.Option(
        None, "--target-regions", "-T", help="Target regions BED (for panel data)"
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
        help="Assay code (xs1/xs2) for auto-loading bundled assets",
    ),
    threads: int = typer.Option(
        0, "--threads", "-t", help="Number of threads (0 = use all available cores)"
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
):
    """
    Calculate Region Entropy features (TFBS/ATAC size entropy) for a single sample.

    Input: .bed.gz file from extract step
    Output: {sample}.TFBS.tsv and/or {sample}.ATAC.tsv
    """
    from . import _core
    from .assets import AssetManager
    from .core.region_entropy_processor import process_region_entropy

    # Configure verbose logging
    if verbose:
        logger.setLevel(logging.DEBUG)
        logging.getLogger("krewlyzer.core.region_entropy_processor").setLevel(
            logging.DEBUG
        )

    # Input validation
    if not bedgz_input.exists():
        logger.error(f"Input file not found: {bedgz_input}")
        raise typer.Exit(1)

    # Validate user-provided override files
    from .core.asset_validation import validate_file, FileSchema

    if tfbs_regions and tfbs_regions.exists():
        logger.debug(f"Validating user-provided TFBS regions: {tfbs_regions}")
        validate_file(tfbs_regions, FileSchema.REGION_BED)
    if atac_regions and atac_regions.exists():
        logger.debug(f"Validating user-provided ATAC regions: {atac_regions}")
        validate_file(atac_regions, FileSchema.REGION_BED)

    # Derive sample name
    if sample_name is None:
        sample_name = bedgz_input.name.replace(".bed.gz", "").replace(".bed", "")

    # Create output directory
    output.mkdir(parents=True, exist_ok=True)

    # Load assets
    assets = AssetManager(genome)

    # ═══════════════════════════════════════════════════════════════════
    # ASSET RESOLUTION
    # ═══════════════════════════════════════════════════════════════════
    try:
        resolved_pon_path, pon_source = resolve_pon_model(
            explicit_path=pon_model,
            assay=assay,
            skip_pon=skip_pon,
            assets=assets,
            variant=pon_variant,
            log=logger,
        )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)

    try:
        resolved_target_path, target_source = resolve_target_regions(
            explicit_path=target_regions,
            assay=assay,
            skip_target_regions=skip_target_regions,
            assets=assets,
            log=logger,
        )
        # Before any work: an unusable PON, one other than the PON this sample's record names,
        # or one built on other targets stops the run before a table is written. Rust reads the
        # PON path itself and never checks the version, so without this a refused model still
        # z-scored TFBS/ATAC.
        from .core.pon_integration import load_requested_pon

        requested_pon = load_requested_pon(
            resolved_pon_path,
            record_dir=output,
            sample=sample_name,
            targets=resolved_target_path,
            assay=assay,
            output_format=output_format,
            compress=compress,
        )
        # Before any work: other settings than the folder's record would leave the first run's
        # extra tables looking current, and a BED from another folder may hold other fragments.
        # A `ConfigurationMismatch` is a ValueError.
        from .core.output_provenance import (
            refuse_a_bed_the_record_does_not_describe,
            refuse_a_different_configuration,
            target_regions_digest,
        )

        refuse_a_different_configuration(
            output,
            sample_name,
            {
                "genome": genome,
                "assay": assay,
                "target_regions": resolved_target_path,
                "target_regions_sha256": target_regions_digest(resolved_target_path),
            },
            output_format=output_format,
            compress=compress,
        )
        refuse_a_bed_the_record_does_not_describe(
            bedgz_input,
            output,
            sample_name,
            output_format=output_format,
            compress=compress,
        )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)

    is_panel_mode = resolved_target_path is not None and resolved_target_path.exists()
    target_regions_str = str(resolved_target_path) if is_panel_mode else None

    # GC factor tables, found, checked and reported as run-all's feature pass does: the tables
    # extract wrote beside the BED, and no other (a table from elsewhere may be another
    # extraction's, and the sample's record holds one choice). Before any work, so an unreadable
    # table, or tables other than the ones the record names, stop the run before a table is
    # written.
    # The populations this run corrects: genome-wide TFBS and ATAC with the off-target table, and
    # a panel's split its on-target half with the on-target one.
    gc_populations = gc_populations_needed(is_panel_mode) if (tfbs or atac) else ()
    try:
        gc_off, gc_on = resolve_feature_gc_tables(
            bedgz_input, gc_correct=gc_correct, panel_mode=is_panel_mode
        )
        # The record names the tables this sample's features correct with.
        refuse_a_different_gc_choice(
            output,
            sample_name,
            {"off_target": gc_off, "on_target": gc_on},
            populations=gc_populations,
            output_format=output_format,
            compress=compress,
        )
    except (RuntimeError, ValueError) as e:  # a `GcChoiceMismatch` is a ValueError
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)
    report_gc_tables(
        gc_off,
        gc_on,
        gc_correct=gc_correct,
        panel_mode=is_panel_mode,
        off_effect="Genome-wide TFBS and ATAC run without GC correction.",
        on_effect=(
            "the on-target half of the target split, and with --assay the panel TFBS and "
            "ATAC, run without GC correction, never with the off-target table."
        ),
        log=logger,
    )
    # Before any work: uncorrected fragments, every one under --no-gc-correct or a population's
    # without its model, are not z-scored against corrected baselines.
    from .core.pon_integration import refuse_uncorrected_scoring

    try:
        refuse_uncorrected_scoring(
            requested_pon,
            gc_correct=gc_correct,
            skip_pon=skip_pon,
            choices={"off_target": gc_off, "on_target": gc_on},
            populations=gc_populations,
            bed_path=bedgz_input,
        )
    except ValueError as e:  # a `ConfigurationMismatch` is a ValueError
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)
    gc_str = str(gc_off.path) if gc_off.found else None
    gc_ontarget_str = str(gc_on.path) if gc_on.found else None

    # Use PON parquet directly for Z-score normalization (Rust implementation)
    entropy_pon_parquet = (
        resolved_pon_path
        if (resolved_pon_path and resolved_pon_path.exists())
        else None
    )

    n_scored = 0  # labels z-scored against the PON, across TFBS and ATAC
    ran = {}  # the stages this run wrote tables for, for the sample's record

    # Build list of enabled features
    features = []
    if tfbs:
        features.append("TFBS Entropy")
    if atac:
        features.append("ATAC Entropy")

    # ═══════════════════════════════════════════════════════════════════
    # STARTUP BANNER
    # ═══════════════════════════════════════════════════════════════════
    log_startup_banner(
        tool_name="region-entropy",
        version=__version__,
        inputs={"Fragments": str(bedgz_input.name), "Output": str(output)},
        config={
            "Genome": f"{assets.raw_genome} → {assets.genome_dir}",
            "Assay": assay or "None",
            "Mode": "Panel" if is_panel_mode else "WGS",
        },
        assets=[
            ResolvedAsset("PON", resolved_pon_path, pon_source),
            ResolvedAsset("Targets", resolved_target_path, target_source),
        ],
        features=features,
        logger=logger,
    )

    # Configure thread pool for Rayon parallelization
    if threads > 0:
        try:
            _core.configure_threads(threads)
            logger.debug(f"Configured {threads} threads for parallel processing")
        except RuntimeError:
            # Thread pool already configured (can only be set once per process)
            pass

    try:
        # TFBS
        if tfbs:
            # Always use genome-wide regions for primary output (WGS-comparable)
            tfbs_path_gw = (
                tfbs_regions
                if tfbs_regions
                else (assets.tfbs_regions if assets.tfbs_available else None)
            )

            if tfbs_path_gw and Path(tfbs_path_gw).exists():
                logger.info("Computing TFBS entropy (genome-wide)...")
                out_raw = output / f"{sample_name}.TFBS.raw.tsv"
                out_final = output / f"{sample_name}.TFBS.tsv"

                # Call Rust with optional target_regions for on/off-target split
                n_off, n_on = _core.region_entropy.run_region_entropy(
                    str(bedgz_input),
                    str(tfbs_path_gw),
                    str(out_raw),
                    gc_str,
                    gc_ontarget_str,  # on-target fragments of the split
                    target_regions_str,
                    not verbose,
                )

                # Process off-target output (primary)
                n_scored += process_region_entropy(
                    out_raw,
                    out_final,
                    entropy_pon_parquet,
                    "tfbs_baseline",
                    output_format=output_format,
                    compress=compress,
                )
                out_raw.unlink(missing_ok=True)
                logger.info(f"✅ TFBS: {out_final} ({n_off} TFs)")
                ran["tfbs"] = Outcome("ran")

            else:
                logger.warning("TFBS regions not available for this genome")

            # Panel-specific TFBS (using panel-intersection regions)
            # Output renamed to .ontarget.tsv for consistency with other features
            if is_panel_mode and assay:
                tfbs_path_panel = assets.get_tfbs_regions(assay)
                if (
                    tfbs_path_panel
                    and tfbs_path_panel.exists()
                    and tfbs_path_panel != tfbs_path_gw
                ):
                    logger.info(f"Computing TFBS entropy (panel-specific: {assay})...")
                    out_raw_ont = output / f"{sample_name}.TFBS.ontarget.raw.tsv"
                    out_final_ont = output / f"{sample_name}.TFBS.ontarget.tsv"

                    n_ont, _ = _core.region_entropy.run_region_entropy(
                        str(bedgz_input),
                        str(tfbs_path_panel),
                        str(out_raw_ont),
                        gc_ontarget_str,  # on-target model, as run-all; none: uncorrected
                        None,  # gc_correction_ontarget_path
                        None,  # target_regions_path (no split for panel-specific)
                        not verbose,
                    )

                    n_scored += process_region_entropy(
                        out_raw_ont,
                        out_final_ont,
                        entropy_pon_parquet,
                        "tfbs_baseline_ontarget",
                        output_format=output_format,
                        compress=compress,
                    )
                    out_raw_ont.unlink(missing_ok=True)
                    logger.info(f"✅ TFBS on-target: {out_final_ont} ({n_ont} TFs)")

        # ATAC
        if atac:
            # Always use genome-wide regions for primary output (WGS-comparable)
            atac_path_gw = (
                atac_regions
                if atac_regions
                else (assets.atac_regions if assets.atac_available else None)
            )

            if atac_path_gw and Path(atac_path_gw).exists():
                logger.info("Computing ATAC entropy (genome-wide)...")
                out_raw = output / f"{sample_name}.ATAC.raw.tsv"
                out_final = output / f"{sample_name}.ATAC.tsv"

                # Call Rust with optional target_regions for on/off-target split
                n_off, n_on = _core.region_entropy.run_region_entropy(
                    str(bedgz_input),
                    str(atac_path_gw),
                    str(out_raw),
                    gc_str,
                    gc_ontarget_str,  # on-target fragments of the split
                    target_regions_str,
                    not verbose,
                )

                # Process off-target output (primary)
                n_scored += process_region_entropy(
                    out_raw,
                    out_final,
                    entropy_pon_parquet,
                    "atac_baseline",
                    output_format=output_format,
                    compress=compress,
                )
                out_raw.unlink(missing_ok=True)
                logger.info(f"✅ ATAC: {out_final} ({n_off} cancer types)")
                ran["atac"] = Outcome("ran")

            else:
                logger.warning("ATAC regions not available for this genome")

            # Panel-specific ATAC (using panel-intersection regions)
            # Output renamed to .ontarget.tsv for consistency with other features
            if is_panel_mode and assay:
                atac_path_panel = assets.get_atac_regions(assay)
                if (
                    atac_path_panel
                    and atac_path_panel.exists()
                    and atac_path_panel != atac_path_gw
                ):
                    logger.info(f"Computing ATAC entropy (panel-specific: {assay})...")
                    out_raw_ont = output / f"{sample_name}.ATAC.ontarget.raw.tsv"
                    out_final_ont = output / f"{sample_name}.ATAC.ontarget.tsv"

                    n_ont, _ = _core.region_entropy.run_region_entropy(
                        str(bedgz_input),
                        str(atac_path_panel),
                        str(out_raw_ont),
                        gc_ontarget_str,  # on-target model, as run-all; none: uncorrected
                        None,  # gc_correction_ontarget_path
                        None,  # target_regions_path (no split for panel-specific)
                        not verbose,
                    )

                    n_scored += process_region_entropy(
                        out_raw_ont,
                        out_final_ont,
                        entropy_pon_parquet,
                        "atac_baseline_ontarget",
                        output_format=output_format,
                        compress=compress,
                    )
                    out_raw_ont.unlink(missing_ok=True)
                    logger.info(
                        f"✅ ATAC on-target: {out_final_ont} ({n_ont} cancer types)"
                    )

        from .core.output_provenance import record_pon_used

        # As run-all records them: rerunning this command (at run-all's --output-format) is how a TFBS or ATAC stage that
        # failed under run-all gets fixed. What it wrote, and nothing else.
        record_stage_outcomes(
            output,
            sample_name,
            ran,
            output_format=output_format,
            compress=compress,
            owns_record=False,
        )
        record_pon_used(
            output,
            sample_name,
            (
                requested_pon if n_scored else None
            ),  # recorded as scored only if something was
            entropy_pon_parquet,
            output_format=output_format,
            compress=compress,
        )
    except FileNotFoundError as e:
        logger.error(str(e))
        raise typer.Exit(1)
    except RuntimeError as e:
        logger.error(f"Region entropy calculation failed: {e}")
        if verbose:
            import traceback

            traceback.print_exc()
        raise typer.Exit(1)
