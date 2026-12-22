"""
Region Entropy (TFBS/ATAC Size Entropy) calculation.

Calculates Shannon entropy of fragment size distributions at regulatory sites:
- TFBS: Transcription factor binding sites (808 factors from GTRD)
- ATAC: Cancer-specific ATAC-seq peaks (23 cancer types from TCGA)

This CLI is a thin wrapper around the unified processor, so it writes the tables run-all does.

Output Files (each with a `.sync` table beside it):
    - {sample}.TFBS / {sample}.ATAC: every fragment (in panel mode, the off-target ones) at
      every site of the genome-wide set
    - {sample}.TFBS.ontarget / {sample}.ATAC.ontarget (panel mode): the on-target fragments
      at the sites a target overlaps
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
from .core.logging import log_startup_banner, ResolvedAsset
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
    Output: {sample}.TFBS and/or {sample}.ATAC tables, and in panel mode their .ontarget tables
    """
    from .core.unified_processor import run_features
    from .assets import AssetManager

    # Configure verbose logging
    if verbose:
        logger.setLevel(logging.DEBUG)
        logging.getLogger("krewlyzer.core.unified_processor").setLevel(logging.DEBUG)

    # Input validation
    if not bedgz_input.exists():
        logger.error(f"Input file not found: {bedgz_input}")
        raise typer.Exit(1)

    # A sites file given that is missing or malformed stops the run: the bundled sites are not
    # a substitute for the ones asked for.
    from .core.asset_validation import validate_file, FileSchema

    try:
        for override in (tfbs_regions, atac_regions):
            if override is not None:
                validate_file(override, FileSchema.REGION_BED)
    except (FileNotFoundError, ValueError) as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)

    # Derive sample name
    if sample_name is None:
        sample_name = bedgz_input.name.replace(".bed.gz", "").replace(".bed", "")

    # Initialize AssetManager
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
        resolved_target_path, target_source = resolve_target_regions(
            explicit_path=target_regions,
            assay=assay,
            skip_target_regions=skip_target_regions,
            assets=assets,
            log=logger,
        )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)

    is_panel_mode = resolved_target_path is not None and resolved_target_path.exists()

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
        features=[
            f for f, on in (("TFBS Entropy", tfbs), ("ATAC Entropy", atac)) if on
        ],
        logger=logger,
    )

    try:
        run_features(
            bed_path=bedgz_input,
            output_dir=output,
            sample_name=sample_name,
            genome=genome,
            enable_tfbs=tfbs,
            enable_atac=atac,
            target_regions=resolved_target_path,
            assay=assay,
            pon_model=resolved_pon_path,
            skip_pon_zscore=skip_pon,
            tfbs_regions=tfbs_regions,
            atac_regions=atac_regions,
            gc_correct=gc_correct,
            threads=threads,
            verbose=verbose,
            output_format=output_format,
            compress=compress,
        )
    except ValueError as e:
        # Before any work: a PON refused, or settings or GC tables other than the folder's.
        console.print(f"[bold red]❌ ERROR:[/bold red] {escape(str(e))}")
        raise typer.Exit(1)
    except FileNotFoundError as e:
        logger.error(str(e))
        raise typer.Exit(1)
    except RuntimeError as e:
        logger.error(f"Region entropy calculation failed: {e}")
        if verbose:
            import traceback

            traceback.print_exc()
        raise typer.Exit(1)
