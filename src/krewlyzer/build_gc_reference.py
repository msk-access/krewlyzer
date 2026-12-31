"""
Build the GC reference of a genome or a panel.

The off-target GC model compares a sample's fragments with every fragment its territory could give:
at each length, how many windows have each number of G and C bases. Counting them takes minutes on
many cores, so krewlyzer ships the counts for its assays, and this command makes them for others. A
run that finds none, or finds some counted over another territory, counts its own.
"""

import typer
from pathlib import Path
from typing import Optional
import logging

from .core.logging import configure_logging

configure_logging()
logger = logging.getLogger("build_gc_reference")

# Rust backend is required
from krewlyzer import _core
from krewlyzer.assets import AssetManager
from krewlyzer.core.asset_resolution import (
    is_wgs_assay,
    resolve_exclude_regions,
    resolve_target_regions,
)
from krewlyzer.core.gc_assets import resolve_off_target_territory


def build_gc_reference(
    reference: Path = typer.Argument(..., help="Path to reference FASTA file"),
    output_dir: Path = typer.Option(
        ..., "--output", "-o", help="Output directory for the table"
    ),
    genome: str = typer.Option(
        "hg19", "--genome", "-G", help="Genome build (hg19/GRCh37/hg38/GRCh38)"
    ),
    assay: Optional[str] = typer.Option(
        None,
        "--assay",
        "-A",
        help="Assay the table is for, as runs name it: xs1, xs2, or your own with "
        "--target-regions (default: whole genome)",
    ),
    target_regions: Optional[Path] = typer.Option(
        None,
        "--target-regions",
        "-T",
        help="Targets BED (default: the assay's bundled one)",
    ),
    exclude_regions: Optional[Path] = typer.Option(
        None,
        "--exclude-regions",
        "-e",
        help="Blacklist BED (default: the genome's bundled one)",
    ),
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Enable verbose/debug logging"
    ),
):
    """
    Count what the off-target GC model is fitted against, for one genome or panel.

    Writes {genome}.{assay}.gc_expected.parquet ({genome}.wgs.gc_expected.parquet without targets):
    for each fragment length and number of G and C bases, how many windows of the reference have
    them, on chromosomes 1-22, without the blacklist and, for a whole genome, the places a 100-base
    read cannot be placed in, or, for a panel, 20,000 bases round each target and the repeats its
    probes also capture.

    A run uses the table only when its reference and regions are the ones it was counted for.

    Example:
        krewlyzer build-gc-reference hg19.fa -o gc/ --assay mypanel -T mypanel.targets.bed
    """
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)
        logger.setLevel(logging.DEBUG)

    try:
        if target_regions is not None and (assay is None or is_wgs_assay(assay)):
            raise ValueError(
                "--target-regions needs --assay with the panel's name: runs look for the table by it"
            )
        assets = AssetManager(genome)
        blacklist, _ = resolve_exclude_regions(exclude_regions, assets, log=logger)
        targets, _ = resolve_target_regions(
            target_regions, assay, False, assets, log=logger
        )
        territory = resolve_off_target_territory(assets, assay, targets)
        assert territory.saved is not None  # targets came with an assay
        output_dir.mkdir(parents=True, exist_ok=True)
        out = output_dir / territory.saved.name
        windows = _core.gc.write_expected_counts(
            str(reference),
            assets.file_prefix,
            targets,
            [blacklist, *([territory.mask] if territory.mask else [])],
            str(out),
        )
    except (ValueError, OSError, RuntimeError) as e:
        logger.error(f"No GC reference written: {e}")
        raise typer.Exit(1) from None
    logger.info(f"Counted {windows:,} windows: {out}")
