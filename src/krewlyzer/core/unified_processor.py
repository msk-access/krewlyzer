"""
Unified Feature Processor for krewlyzer.

This module provides a single entry point for running FSC, FSR, FSD, WPS, and OCF
feature extraction on BED.gz fragment files. It consolidates duplicated code
across standalone CLI tools and wrapper.py into a single source of truth.

Architecture:
    CLI tools (fsc.py, fsd.py, etc.) → run_features() → Rust backend
    wrapper.py (run-all)             → run_features() → Rust backend

The Rust backend `run_unified_pipeline` processes all enabled features in a
single pass over the BED.gz file for maximum efficiency.

Usage:
    from krewlyzer.core.unified_processor import run_features

    # Single feature
    outputs = run_features(bed_path, output_dir, sample, enable_fsc=True)

    # All features (like run-all)
    outputs = run_features(
        bed_path, output_dir, sample,
        enable_fsc=True, enable_fsr=True, enable_fsd=True,
        enable_wps=True, enable_ocf=True
    )
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional
import logging
import time

from ..assets import AssetManager
from .asset_resolution import is_wgs_assay
from .gc_assets import (
    gc_populations_needed,
    report_gc_tables,
    resolve_feature_gc_tables,
)
from .fsc_processor import process_fsc, read_fsc_counts
from .fsr_processor import process_fsr
from .fsd_processor import process_fsd
from .wps_processor import post_process_wps
from .pon_integration import load_requested_pon, refuse_uncorrected_scoring
from .gene_bed import load_gene_bed
from .output_provenance import Outcome

# Rust backend
from krewlyzer import _core

# Import shared resolver functions
from .utils import resolve_int as _resolve_int
from .utils import resolve_path as _resolve_path
from .utils import resolve_bool as _resolve_bool
from .utils import resolve_str as _resolve_str
from .output_utils import (
    drop_tables,
    read_exact_table,
    write_table,
    written_table,
    cleanup_intermediate_tsv,
)

logger = logging.getLogger("krewlyzer.core.unified_processor")


@dataclass
class FeatureOutputs:
    """Container for all feature output paths."""

    fsc_counts: Optional[Path] = None  # Raw FSC bin counts
    fsc_counts_ontarget: Optional[Path] = None  # Raw on-target FSC bin counts (panel)
    fsc: Optional[Path] = None  # Processed FSC
    fsc_ontarget: Optional[Path] = None  # On-target FSC (panel)
    fsc_gene: Optional[Path] = None  # Gene-centric FSC
    fsc_region: Optional[Path] = None  # Per-region FSC (exon/probe level)
    fsc_region_e1: Optional[Path] = None  # E1-only FSC (first exon per gene)
    fsr: Optional[Path] = None  # FSR ratios
    fsr_ontarget: Optional[Path] = None  # On-target FSR (panel)
    fsd: Optional[Path] = None  # FSD per arm
    fsd_ontarget: Optional[Path] = None  # On-target FSD (panel)
    wps: Optional[Path] = None  # WPS parquet
    wps_background: Optional[Path] = None  # WPS Alu stacking
    wps_panel: Optional[Path] = None  # Panel WPS (assay-specific)
    ocf: Optional[Path] = None  # OCF scores (all fragments - WGS-comparable)
    ocf_sync: Optional[Path] = None  # OCF sync data (all fragments)
    ocf_ontarget: Optional[Path] = None  # On-target OCF (panel mode)
    ocf_ontarget_sync: Optional[Path] = None  # On-target OCF sync data
    ocf_offtarget: Optional[Path] = None  # Off-target OCF (panel mode)
    ocf_sync_offtarget: Optional[Path] = None  # Off-target OCF sync data
    # Which factor table each population used, or why none (recorded in metadata)
    gc_factors_choice: Optional[dict] = None
    panel_mode: bool = (
        False  # on/off-target split active (targets given or resolved from assay)
    )
    # Region Entropy (TFBS/ATAC size entropy)
    tfbs: Optional[Path] = None  # TFBS entropy (all fragments - genome-wide)
    tfbs_ontarget: Optional[Path] = None  # TFBS entropy (panel-specific regions)
    tfbs_sync: Optional[Path] = None  # TFBS sync (all fragments)
    tfbs_sync_ontarget: Optional[Path] = None  # TFBS sync (panel-specific regions)
    atac: Optional[Path] = None  # ATAC entropy (all fragments - genome-wide)
    atac_ontarget: Optional[Path] = None  # ATAC entropy (panel-specific regions)
    atac_sync: Optional[Path] = None  # ATAC sync (all fragments)
    atac_sync_ontarget: Optional[Path] = None  # ATAC sync (panel-specific regions)


def run_features(
    bed_path: Path,
    output_dir: Path,
    sample_name: str,
    *,
    # Genome and asset resolution
    genome: str = "hg19",
    # Feature toggles
    enable_fsc: bool = False,
    enable_fsr: bool = False,
    enable_fsd: bool = False,
    enable_wps: bool = False,
    enable_ocf: bool = False,
    enable_tfbs: bool = False,
    enable_atac: bool = False,
    # Panel mode
    target_regions: Optional[Path] = None,
    assay: Optional[str] = None,
    # PON normalization
    pon_model: Optional[Path] = None,
    skip_pon_zscore: bool = False,  # Output raw features without z-score normalization
    # FSC/FSR-specific options
    fsc_bins: Optional[Path] = None,
    fsc_windows: int = 100000,
    fsc_continue_n: int = 50,
    disable_e1_aggregation: bool = False,  # Skip E1-only FSC region filtering
    # FSD-specific options
    fsd_arms: Optional[Path] = None,
    # WPS-specific options
    wps_anchors: Optional[Path] = None,
    wps_tsv: Optional[Path] = None,  # Legacy transcript file
    wps_background: Optional[Path] = None,  # Alu BED for stacking
    wps_bait_padding: int = 50,
    wps_empty: bool = False,
    # OCF-specific options
    ocf_regions: Optional[Path] = None,
    # Shared options
    gc_correct: bool = True,
    threads: int = 0,
    verbose: bool = False,
    # Output format control
    output_format: str,
    compress: bool,
    owns_sample_record: bool = False,  # run-all and the PON build: rewrite the sample's record
) -> FeatureOutputs:
    """
    Run unified feature extraction pipeline.

    This is the single entry point for FSC/FSR/FSD/WPS/OCF feature extraction.
    Features are extracted in a single pass over the BED.gz file using the
    Rust `run_unified_pipeline` backend.

    Args:
        bed_path: Input .bed.gz file (from extract step)
        output_dir: Output directory for feature files
        sample_name: Sample identifier for output filenames
        genome: Genome build (hg19/GRCh37/hg38/GRCh38)
        enable_fsc: Enable Fragment Size Coverage
        enable_fsr: Enable Fragment Size Ratio (uses FSC bins)
        enable_fsd: Enable Fragment Size Distribution per arm
        enable_wps: Enable Windowed Protection Score
        enable_ocf: Enable Orientation-aware cfDNA Fragmentation
        target_regions: BED file for panel on/off-target split
        assay: Assay code (xs1/xs2) for gene-centric and panel features
        pon_model: Path to PON parquet for z-score normalization
        fsc_bins: Custom bin file for FSC/FSR (default: bundled 100kb bins)
        fsc_windows: Window aggregation size (default: 100000)
        fsc_continue_n: Bins per window (default: 50)
        fsd_arms: Custom arms file for FSD (default: bundled)
        wps_anchors: WPS anchors BED (merged TSS+CTCF)
        wps_tsv: Legacy transcript TSV for WPS
        wps_background: Alu BED for WPS background stacking
        wps_bait_padding: Bait edge padding for panel WPS (default: 50)
        wps_empty: Include regions with no coverage
        ocf_regions: Custom OCF regions file (default: bundled)
        gc_correct: Apply GC bias correction
        threads: Number of threads (0=all cores)
        verbose: Enable debug logging
        output_format: Output format for feature tables ("tsv", "parquet", or "both").
            TSV is the default for broad compatibility. Parquet is preferred for
            ML pipelines (faster IO, typed columns, ~5x smaller). "both" writes both.
        compress: When True and writing TSV, gzip-compress the output (`.tsv.gz`).
            Has no effect when output_format="parquet" (Parquet uses Snappy internally).

    Returns:
        FeatureOutputs dataclass with paths to all generated files

    Raises:
        FileNotFoundError: If input file or required assets not found
        RuntimeError: If Rust pipeline fails
    """
    start_time = time.time()
    outputs = FeatureOutputs()

    # Resolve and validate output format
    _valid_formats = {"tsv", "parquet", "both"}
    resolved_output_format = output_format if output_format in _valid_formats else "tsv"
    resolved_compress = bool(compress)
    if resolved_output_format == "parquet" and resolved_compress:
        # Parquet compresses internally; gzip flag is irrelevant but harmless
        logger.debug("compress flag ignored for parquet output_format")
        resolved_compress = False

    # =========================================================================
    # 1. SETUP AND VALIDATION
    # =========================================================================

    # Configure logging
    if verbose:
        logger.setLevel(logging.DEBUG)
        logging.getLogger("krewlyzer").setLevel(logging.DEBUG)

    logger.info("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
    logger.info(f"Unified Feature Processor: {sample_name}")
    logger.info("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")

    # Input validation
    if not bed_path.exists():
        raise FileNotFoundError(f"Input BED.gz not found: {bed_path}")

    if not str(bed_path).endswith(".bed.gz"):
        logger.warning(f"Input may not be .bed.gz format: {bed_path}")

    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)

    # Resolve optional int parameters (handles typer.OptionInfo when called directly)
    resolved_threads = _resolve_int(threads, 0)
    resolved_fsc_windows = _resolve_int(fsc_windows, 100000)
    resolved_fsc_continue_n = _resolve_int(fsc_continue_n, 50)
    resolved_wps_bait_padding = _resolve_int(wps_bait_padding, 50)

    # Resolve optional Path parameters (handles typer.OptionInfo when called directly)
    resolved_target_regions = _resolve_path(target_regions)
    resolved_pon_model = _resolve_path(pon_model)
    resolved_assay = _resolve_str(assay)
    gene_fsc_requested = bool(enable_fsc and resolved_assay)
    # Before any work: a single tool with other settings than the folder's record would leave the
    # first run's extra tables looking current. run-all and the PON build own the record.
    if not owns_sample_record:
        from .output_provenance import (
            refuse_a_bed_the_record_does_not_describe,
            refuse_a_different_configuration,
            target_regions_digest,
        )

        settings: Dict[str, Any] = {
            "genome": genome,
            "assay": resolved_assay,
            "target_regions": resolved_target_regions,
            "target_regions_sha256": target_regions_digest(resolved_target_regions),
        }
        if gene_fsc_requested:  # E1 decides a table only gene FSC writes
            settings["fsc_e1_aggregation"] = not disable_e1_aggregation
        refuse_a_different_configuration(
            output_dir,
            sample_name,
            settings,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        # A BED from another folder: its tables would be made from fragments other filters chose.
        refuse_a_bed_the_record_does_not_describe(
            bed_path,
            output_dir,
            sample_name,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
    # Before any work: an unusable PON stops the run before a table is written.
    loaded_pon = load_requested_pon(
        resolved_pon_model,
        record_dir=None if owns_sample_record else output_dir,
        sample=sample_name,
        targets=resolved_target_regions,
        assay=resolved_assay,
        output_format=resolved_output_format,
        compress=resolved_compress,
    )
    resolved_fsc_bins = _resolve_path(fsc_bins)
    resolved_fsd_arms = _resolve_path(fsd_arms)
    resolved_wps_anchors = _resolve_path(wps_anchors)
    resolved_wps_tsv = _resolve_path(wps_tsv)
    resolved_wps_background = _resolve_path(wps_background)
    resolved_ocf_regions = _resolve_path(ocf_regions)

    # Resolve optional bool and string parameters
    resolved_wps_empty = _resolve_bool(wps_empty, False)

    # Configure thread pool (may fail if already configured by parent process)
    if resolved_threads > 0:
        try:
            _core.configure_threads(resolved_threads)
            logger.debug(f"Configured {resolved_threads} threads")
        except Exception as e:
            logger.debug(f"Thread pool already configured: {e}")

    # Log enabled features
    features = []
    if enable_fsc:
        features.append("FSC")
    if enable_fsr:
        features.append("FSR")
    if enable_fsd:
        features.append("FSD")
    if enable_wps:
        features.append("WPS")
    if enable_ocf:
        features.append("OCF")
    logger.info(f"Features: {', '.join(features) or 'None enabled'}")

    # Panel mode detection
    is_panel_mode = (
        resolved_target_regions is not None and resolved_target_regions.exists()
    )
    if is_panel_mode:
        # resolved_target_regions is guaranteed non-None: is_panel_mode checks it above
        assert resolved_target_regions is not None
        logger.info("Panel mode: on/off-target split enabled")
        logger.info(f"  Target regions: {resolved_target_regions.name}")

    if resolved_assay:
        enables = (
            ""
            if is_wgs_assay(resolved_assay)
            else " (enables gene-centric FSC, panel WPS)"
        )
        logger.info(f"Assay: {resolved_assay}{enables}")

    # =========================================================================
    # 2. ASSET RESOLUTION
    # =========================================================================

    logger.debug("Resolving assets...")

    try:
        assets = AssetManager(genome)
        logger.info(f"Genome: {assets.raw_genome} → {assets.genome_dir}")
    except ValueError as e:
        raise FileNotFoundError(f"Invalid genome: {e}")

    # GC factor tables: the ones extraction fitted beside the BED, or none -- no feature step fits
    # one. One resolver (core.gc_assets.resolve_gc_factors) for the Rust pass and for gene FSC,
    # panel WPS, TFBS and ATAC. Each Python call site used to build its own
    # `.correction_factors[.ontarget].tsv` path; production (`--output-format both --compress`)
    # writes only `.tsv.gz` and `.parquet`, so those features ran uncorrected against PON donors
    # that were corrected (TSV is forced for PON builds).
    gc_off, gc_on = resolve_feature_gc_tables(
        bed_path, gc_correct=gc_correct, panel_mode=bool(is_panel_mode)
    )
    if not owns_sample_record:
        from .output_provenance import refuse_a_different_gc_choice

        # Before any work: the record names the tables this sample's features correct with. Over
        # a panel's targets the unified pass corrects on-target fragments with the on-target
        # table, so both are compared; a WGS run has the off-target (genome-wide) one only.
        refuse_a_different_gc_choice(
            output_dir,
            sample_name,
            {"off_target": gc_off, "on_target": gc_on},
            populations=gc_populations_needed(bool(is_panel_mode)),
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
    gc_str = str(gc_off.path) if gc_off.found else None
    gc_ontarget_str = str(gc_on.path) if gc_on.found else None
    report_gc_tables(
        gc_off,
        gc_on,
        gc_correct=gc_correct,
        panel_mode=bool(is_panel_mode),
        off_effect="Every feature that corrects with it runs without GC correction.",
        on_effect=(
            "on-target fragments run without GC correction in every table, never with the "
            "off-target table."
        ),
        log=logger,
    )
    # run-all's mFSD corrects with these too, so it neither looks again nor warns again.
    outputs.gc_factors_choice = {"off_target": gc_off, "on_target": gc_on}
    # Before any work: uncorrected fragments, every one under --no-gc-correct or a population's
    # without its model, are not z-scored against corrected baselines.
    refuse_uncorrected_scoring(
        loaded_pon,
        gc_correct=gc_correct,
        skip_pon=skip_pon_zscore,
        choices=outputs.gc_factors_choice,
        populations=gc_populations_needed(bool(is_panel_mode)),
        bed_path=bed_path,
    )
    outputs.panel_mode = bool(is_panel_mode)

    # FSC/FSR bins (shared - only load if either enabled)
    need_fsc_bins = enable_fsc or enable_fsr
    if need_fsc_bins:
        res_bins = resolved_fsc_bins or assets.bins_100kb
        if not res_bins.exists():
            raise FileNotFoundError(f"Bin file not found: {res_bins}")
        logger.debug(f"FSC/FSR bins: {res_bins}")
    else:
        res_bins = None

    # FSD arms
    if enable_fsd:
        res_arms = resolved_fsd_arms or assets.arms
        if not res_arms.exists():
            raise FileNotFoundError(f"Arms file not found: {res_arms}")
        logger.debug(f"FSD arms: {res_arms}")
    else:
        res_arms = None

    # WPS anchors
    if enable_wps:
        if resolved_wps_anchors and resolved_wps_anchors.exists():
            res_wps = resolved_wps_anchors
        elif resolved_wps_tsv and resolved_wps_tsv.exists():
            res_wps = resolved_wps_tsv  # Legacy
        else:
            res_wps = assets.wps_anchors
        if not res_wps.exists():
            raise FileNotFoundError(f"WPS regions not found: {res_wps}")
        logger.debug(f"WPS regions: {res_wps}")

        # WPS background (Alu stacking)
        if resolved_wps_background and resolved_wps_background.exists():
            res_wps_bg = resolved_wps_background
        elif hasattr(assets, "wps_background") and assets.wps_background.exists():
            res_wps_bg = assets.wps_background
        else:
            res_wps_bg = None

        if res_wps_bg:
            logger.debug(f"WPS background: {res_wps_bg}")
    else:
        res_wps = None
        res_wps_bg = None

    # OCF regions - resolve from user input or bundled assets
    if enable_ocf:
        if resolved_ocf_regions and resolved_ocf_regions.exists():
            res_ocf = resolved_ocf_regions
        elif hasattr(assets, "ocf_available") and assets.ocf_available:
            res_ocf = assets.ocf_regions
        else:
            logger.warning(f"OCF regions not available for {genome}, skipping OCF")
            enable_ocf = False
            res_ocf = None

        if res_ocf:
            logger.debug(f"OCF regions: {res_ocf}")
    else:
        res_ocf = None

    # =========================================================================
    # 3. DEFINE OUTPUT PATHS
    # =========================================================================

    # FSC/FSR outputs (share raw counts)
    if need_fsc_bins:
        out_fsc_counts = output_dir / f"{sample_name}.fsc_counts.tsv"
        outputs.fsc_counts = out_fsc_counts

        if enable_fsc:
            outputs.fsc = output_dir / f"{sample_name}.FSC.tsv"
        if enable_fsr:
            outputs.fsr = output_dir / f"{sample_name}.FSR.tsv"
            if is_panel_mode:
                outputs.fsr_ontarget = output_dir / f"{sample_name}.FSR.ontarget.tsv"
    else:
        out_fsc_counts = None

    # FSD output
    if enable_fsd:
        outputs.fsd = output_dir / f"{sample_name}.FSD.tsv"

    # WPS outputs
    if enable_wps:
        outputs.wps = output_dir / f"{sample_name}.WPS.parquet"
        if res_wps_bg:
            outputs.wps_background = (
                output_dir / f"{sample_name}.WPS_background.parquet"
            )

    # OCF outputs (uses temp subdir due to Rust hardcoded names)
    # Triple-output: Rust produces all/on-target/off-target with sync files
    if enable_ocf:
        ocf_tmp_dir = output_dir / f"{sample_name}_ocf_tmp"
        ocf_tmp_dir.mkdir(parents=True, exist_ok=True)
        outputs.ocf = output_dir / f"{sample_name}.OCF.tsv"
        outputs.ocf_sync = output_dir / f"{sample_name}.OCF.sync.tsv"
    else:
        ocf_tmp_dir = None

    # =========================================================================
    # 4. RUN RUST UNIFIED PIPELINE
    # =========================================================================

    logger.info("Running Rust unified pipeline...")
    rust_start = time.time()

    try:
        _core.run_unified_pipeline(
            str(bed_path),
            # GC models: extraction's off-target and on-target tables. Each fragment is weighted
            # by its own population's; a population without a table runs uncorrected.
            gc_str,
            gc_ontarget_str,
            # FSC
            str(res_bins) if need_fsc_bins else None,
            str(out_fsc_counts) if need_fsc_bins else None,
            # WPS foreground
            str(res_wps) if enable_wps else None,
            str(outputs.wps) if enable_wps else None,
            # WPS background
            str(res_wps_bg) if res_wps_bg else None,
            str(outputs.wps_background) if res_wps_bg else None,
            resolved_wps_empty,
            # FSD
            str(res_arms) if enable_fsd else None,
            str(outputs.fsd) if enable_fsd else None,
            # OCF
            str(res_ocf) if enable_ocf else None,
            str(ocf_tmp_dir) if enable_ocf else None,
            # Target regions for on/off-target split
            str(resolved_target_regions) if is_panel_mode else None,
            # Bait edge padding
            resolved_wps_bait_padding,
            # Output format control — MUST come before silent
            resolved_output_format,
            resolved_compress,
            # Progress control
            not verbose,  # silent = not verbose
        )
    except Exception as e:
        raise RuntimeError(f"Rust pipeline failed: {e}")

    rust_duration = time.time() - rust_start
    logger.info(f"Rust pipeline complete in {rust_duration:.2f}s")

    # =========================================================================
    # 5. POST-PROCESSING (PON normalization, format conversion)
    # =========================================================================

    logger.info("Post-processing outputs...")

    # Load PON model if provided
    pon = None
    pon_parquet = None
    pon_for_zscore = None  # Separate variable for z-score normalization
    if resolved_pon_model:
        pon = loaded_pon
        # Only after the load succeeded.
        #
        # `pon_parquet` is handed to the Rust scorers as a *path* -- FSD, WPS,
        # OCF and region-entropy each read the parquet themselves. Setting it
        # unconditionally meant a PON the version guard had just refused was
        # still normalised against by every one of them: the Python half
        # stopped and the Rust half carried on.
        # load_requested_pon raised on an unusable model, so a refused PON never reaches here; the
        # conditional stays so the Rust scorers can only ever see a model that loaded.
        pon_parquet = resolved_pon_model if pon else None
        if pon:
            logger.info(f"PON loaded: {pon.assay} (n={pon.n_samples})")
            # When skip_pon_zscore is True (--skip-pon mode), don't pass PON for z-scores
            if not skip_pon_zscore:
                pon_for_zscore = pon
            else:
                logger.info(
                    "  ⚠️ --skip-pon: skipping PON z-score normalization for all tools"
                )

    # What each optional stage below did, recorded once at the end (`record_stage_outcomes`).
    # Each one carries on past its own failure, so this is the only place it is visible.
    stage_outcomes: Dict[str, Outcome] = {}

    from krewlyzer.validate.contract import STAGE_UNAVAILABLE

    def no_split_table(stages, stems) -> None:
        """A panel run wrote none of ``stems`` (#143): say why, remove an earlier run's copies,
        and record ``stages`` as unavailable. Their reasons are one string."""
        drop_tables(output_dir, sample_name, stems, STAGE_UNAVAILABLE[stages[0]])
        for stage in stages:
            stage_outcomes[stage] = Outcome("unavailable")

    # The on-target FSC counts. In panel mode the Rust pass wrote them only when it counted some
    # on-target fragment, and otherwise removed an earlier run's (#143), so the TSV is this run's
    # or absent; outside it, or when this run made no FSC counts, it is not this run's to read.
    fsc_counts_on = output_dir / f"{sample_name}.fsc_counts.ontarget.tsv"
    fsc_counts_on_written = need_fsc_bins and is_panel_mode and fsc_counts_on.exists()
    if fsc_counts_on_written:
        outputs.fsc_counts_ontarget = fsc_counts_on

    # Process FSC
    if enable_fsc and out_fsc_counts and out_fsc_counts.exists():
        # Exactly the TSV the Rust pass just wrote. Parquet-first (`read_table`) took the
        # `.parquet` an earlier run converted it to, so a rerun into the folder computed FSC and
        # FSR from that run's counts.
        df_counts = read_fsc_counts(out_fsc_counts)
        assert df_counts is not None, "fsc_counts file missing after existence check"
        if skip_pon_zscore and pon:
            logger.info("  FSC: --skip-pon active, outputting raw values (no z-scores)")
        # outputs.fsc is always set before this block (assigned earlier in run_features)
        assert (
            outputs.fsc is not None
        ), "outputs.fsc must be set before process_fsc call"
        process_fsc(
            df_counts,
            outputs.fsc,
            resolved_fsc_windows,
            resolved_fsc_continue_n,
            pon=pon_for_zscore,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        logger.info(f"✓ FSC: {outputs.fsc.name}")

        # On-target FSC (panel mode)
        if fsc_counts_on_written:
            outputs.fsc_ontarget = output_dir / f"{sample_name}.FSC.ontarget.tsv"
            df_counts_on = read_fsc_counts(fsc_counts_on)
            assert (
                df_counts_on is not None
            ), "fsc_counts_on file missing after existence check"
            process_fsc(
                df_counts_on,
                outputs.fsc_ontarget,
                resolved_fsc_windows,
                resolved_fsc_continue_n,
                pon=pon_for_zscore,
                output_format=resolved_output_format,
                compress=resolved_compress,
                # Normalise against the on-target GC curves, not the
                # genome-wide ones. `gc_bias_ontarget` exists precisely
                # because capture enrichment shifts the GC profile, and it
                # was stored by every panel PON and read by nothing.
                ontarget=True,
            )
            logger.info(f"✓ FSC on-target: {outputs.fsc_ontarget.name}")
            stage_outcomes["fsc_ontarget"] = Outcome("ran")

    # Process FSR (same fsc_counts input, different normalization → ratio output)
    if enable_fsr and out_fsc_counts and out_fsc_counts.exists():
        # Exactly the TSV the Rust pass wrote, as for FSC above.
        df_counts = read_fsc_counts(out_fsc_counts)
        assert df_counts is not None, "fsc_counts file missing after existence check"
        if skip_pon_zscore and pon:
            logger.info("  FSR: --skip-pon active, outputting raw values (no z-scores)")
        # outputs.fsr is always set before this block
        assert (
            outputs.fsr is not None
        ), "outputs.fsr must be set before process_fsr call"
        process_fsr(
            df_counts,
            outputs.fsr,
            resolved_fsc_windows,
            resolved_fsc_continue_n,
            pon=pon_for_zscore,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        logger.info(f"✓ FSR: {outputs.fsr.name}")

        # On-target FSR (panel mode) — mirrors FSC on-target block above.
        # Reads fsc_counts.ontarget.tsv and produces FSR.ontarget.tsv.
        # feature_serializer.from_outputs() already reads this file (L343-352).
        if fsc_counts_on_written and outputs.fsr_ontarget:
            df_counts_on = read_fsc_counts(fsc_counts_on)
            assert (
                df_counts_on is not None
            ), "fsc_counts_on file missing after existence check"
            process_fsr(
                df_counts_on,
                outputs.fsr_ontarget,
                resolved_fsc_windows,
                resolved_fsc_continue_n,
                pon=pon_for_zscore,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
            logger.info(f"✓ FSR on-target: {outputs.fsr_ontarget.name}")
            stage_outcomes["fsr_ontarget"] = Outcome("ran")

    if need_fsc_bins and is_panel_mode and not fsc_counts_on_written:
        no_split_table(
            [
                s
                for s, on in (
                    ("fsc_ontarget", enable_fsc),
                    ("fsr_ontarget", enable_fsr),
                )
                if on
            ],
            ["fsc_counts.ontarget"]
            + (["FSC.ontarget"] if enable_fsc else [])
            + (["FSR.ontarget"] if enable_fsr else []),
        )

    # Convert fsc_counts to requested output format.
    # FSC and FSR have already consumed the raw TSV above;
    # now re-write to produce .parquet / .tsv.gz as requested.
    if out_fsc_counts and out_fsc_counts.exists():
        df_counts_fmt = read_fsc_counts(out_fsc_counts)
        if df_counts_fmt is not None:
            write_table(
                df_counts_fmt,
                out_fsc_counts,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
            cleanup_intermediate_tsv(
                out_fsc_counts, resolved_output_format, resolved_compress
            )
            logger.debug(f"fsc_counts format conversion: {out_fsc_counts.name}")

    # Convert the on-target fsc_counts this run wrote (panel mode). Only those: one an earlier
    # run left was converted, in this run's format, by a tool that computes no FSC (#110 L014).
    if fsc_counts_on_written:
        df_counts_on_fmt = read_fsc_counts(fsc_counts_on)
        if df_counts_on_fmt is not None:
            write_table(
                df_counts_on_fmt,
                fsc_counts_on,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )
            cleanup_intermediate_tsv(
                fsc_counts_on, resolved_output_format, resolved_compress
            )
            logger.debug(f"fsc_counts.ontarget format conversion: {fsc_counts_on.name}")

    # Gene-centric FSC (if assay provided)
    # Uses on-target GC correction factors for accurate copy number analysis
    if resolved_assay and enable_fsc:
        try:
            from .fsc_processor import (
                aggregate_by_gene,
                apply_fsc_gene_pon,
                apply_fsc_region_pon,
            )

            genome_map = {
                "hg19": "GRCh37",
                "grch37": "GRCh37",
                "hg38": "GRCh38",
                "grch38": "GRCh38",
            }
            gene_genome = genome_map.get(genome.lower(), "GRCh37")
            genes = load_gene_bed(assay=resolved_assay, genome=gene_genome)
            outputs.fsc_gene = output_dir / f"{sample_name}.FSC.gene.tsv"

            # Gene regions are on-target: use the on-target table (resolved in section 2). Rust
            # loads it from the path; the Python dict path it replaces loaded zero factors.
            gene_fsc_factors = gc_ontarget_str
            if gene_fsc_factors:
                logger.info(
                    f"Gene FSC: on-target GC factors ({Path(gene_fsc_factors).name})"
                )

            outputs.fsc_gene = aggregate_by_gene(
                bed_path,
                genes,
                outputs.fsc_gene,
                pon=pon_for_zscore,
                correction_factors=gene_fsc_factors,
                aggregate_by="gene",
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

            # Apply FSC gene PON z-score normalization (unless --skip-pon)
            if (
                pon
                and hasattr(pon, "fsc_gene_baseline")
                and pon.fsc_gene_baseline
                and not skip_pon_zscore
            ):
                zscored = apply_fsc_gene_pon(
                    outputs.fsc_gene,
                    pon,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                if zscored is None:
                    logger.warning(
                        f"FSC gene: {outputs.fsc_gene.name} written, but PON "
                        "z-scoring was skipped (file not found)"
                    )
                else:
                    logger.info(
                        f"✓ FSC gene: {outputs.fsc_gene.name} ({len(genes)} genes, with PON z-scores)"
                    )
            elif skip_pon_zscore and pon:
                logger.info(
                    f"✓ FSC gene: {outputs.fsc_gene.name} ({len(genes)} genes, --skip-pon active)"
                )
            else:
                logger.info(f"✓ FSC gene: {outputs.fsc_gene.name} ({len(genes)} genes)")

            # Also generate per-region FSC (exon/probe level).
            # Take the path from aggregate_by_gene rather than guessing it:
            # writers honour --output-format/--compress, so the file may be
            # .tsv, .tsv.gz or .parquet. Resolving beforehand cannot work — on a
            # fresh run nothing exists yet — which left the E1 guard below
            # pointing at a .tsv that was never written.
            outputs.fsc_region = aggregate_by_gene(
                bed_path,
                genes,
                output_dir / f"{sample_name}.FSC.regions.tsv",
                pon=pon_for_zscore,
                correction_factors=gene_fsc_factors,
                aggregate_by="region",
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

            # Apply FSC region PON z-score normalization (unless --skip-pon)
            if (
                pon
                and hasattr(pon, "fsc_region_baseline")
                and pon.fsc_region_baseline
                and not skip_pon_zscore
            ):
                zscored = apply_fsc_region_pon(
                    outputs.fsc_region,
                    pon,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                if zscored is None:
                    logger.warning(
                        f"FSC regions: {outputs.fsc_region.name} written, but PON "
                        "z-scoring was skipped (file not found)"
                    )
                else:
                    logger.info(
                        f"✓ FSC regions: {outputs.fsc_region.name} (with PON z-scores)"
                    )
            elif skip_pon_zscore and pon:
                logger.info(
                    f"✓ FSC regions: {outputs.fsc_region.name} (--skip-pon active)"
                )
            else:
                logger.info(f"✓ FSC regions: {outputs.fsc_region.name}")

            # Generate E1-only FSC regions (first exon per gene)
            # E1 (promoter-proximal) has stronger cancer signal per Helzer et al. (2025)
            if (
                not disable_e1_aggregation
                and outputs.fsc_region
                and outputs.fsc_region.exists()
            ):
                from .fsc_processor import filter_fsc_to_e1

                outputs.fsc_region_e1 = filter_fsc_to_e1(
                    outputs.fsc_region,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                if outputs.fsc_region_e1:
                    logger.info(f"✓ FSC E1-only: {outputs.fsc_region_e1.name}")
                else:
                    # E1 was absent from every 0.8.3 output directory and no log
                    # said why. Silence here is what made that hard to notice.
                    logger.warning(
                        f"FSC E1-only not produced from "
                        f"{outputs.fsc_region.name}; downstream E1 features "
                        "will be missing"
                    )
            elif not disable_e1_aggregation:
                logger.warning("FSC E1-only skipped: no FSC regions file to filter")
            stage_outcomes["gene_fsc"] = Outcome("ran")
        except Exception as e:
            logger.warning(f"Gene FSC aggregation failed: {e}")
            stage_outcomes["gene_fsc"] = Outcome.failed(e)

    # Process FSD
    # Use pon_parquet only when skip_pon_zscore is False, consistent with
    # how FSC/FSR/WPS/OCF/TFBS/ATAC all respect the --skip-pon flag.
    fsd_pon_path = pon_parquet if (pon_parquet and not skip_pon_zscore) else None
    # `written_table`, not .exists(): `outputs.fsd` names the .tsv, but
    # the Rust writer honours --output-format and may have written only
    # .parquet or .tsv.gz. The bare exists() check silently skipped FSD
    # post-processing -- PON normalisation included -- under parquet. Exactly
    # this run's format, not any that exists, which can be an earlier run's.
    if (
        enable_fsd
        and outputs.fsd
        and written_table(
            outputs.fsd,
            output_format=resolved_output_format,
            compress=resolved_compress,
        ).exists()
    ):
        if skip_pon_zscore and pon:
            logger.info(
                "  FSD: --skip-pon active, outputting raw values (no log-ratios)"
            )
        process_fsd(
            outputs.fsd,
            pon_parquet_path=fsd_pon_path,
            output_format=resolved_output_format,
            compress=resolved_compress,
        )
        logger.info(f"✓ FSD: {outputs.fsd.name}")

        # On-target FSD: use fsd_baseline_ontarget table from PON
        #
        # `written_table`, not `.exists()` on the `.tsv` -- the same fix
        # already applied to the genome-wide branch above, and once
        # missed here. The FSD writer honours --output-format, so under
        # `parquet` this `.tsv` never exists, the whole block was skipped, and
        # the on-target table shipped unscored: 69 columns and zero `_logR`
        # against the genome-wide table's 137. Confirmed on a real XS1 and XS2
        # plasma sample before the fix.
        out_fsd_on = output_dir / f"{sample_name}.FSD.ontarget.tsv"
        fsd_on_written = written_table(
            out_fsd_on, output_format=resolved_output_format, compress=resolved_compress
        ).exists()
        if is_panel_mode and fsd_on_written:
            outputs.fsd_ontarget = out_fsd_on
            process_fsd(
                out_fsd_on,
                pon_parquet_path=fsd_pon_path,
                output_format=resolved_output_format,
                compress=resolved_compress,
                baseline_table="fsd_baseline_ontarget",
            )
            logger.info(
                f"✓ FSD on-target: {outputs.fsd_ontarget.name} (using fsd_baseline_ontarget)"
            )
            stage_outcomes["fsd_ontarget"] = Outcome("ran")
        elif is_panel_mode:
            no_split_table(["fsd_ontarget"], ["FSD.ontarget"])

    # Process WPS
    if enable_wps and outputs.wps and outputs.wps.exists():
        # Say so rather than ignoring the flag.
        #
        # WPS is Parquet-only by contract, because of size: the 200-element
        # vectors measure 928 MB as text against 144 MB as Parquet for the
        # same 89k anchors. Honouring `--output-format tsv` here previously
        # wrote the z-scores to a `.WPS.tsv` and left the `.WPS.parquet` the
        # Rust step had written as the raw profile -- and downstream reads
        # Parquet, so the scoring never reached the product. Silently
        # disregarding a flag is its own defect, so it is logged.
        if resolved_output_format != "parquet":
            logger.info(
                f"WPS ignores --output-format {resolved_output_format}: the "
                "WPS tables are Parquet-only (200-element vectors are ~6x "
                "larger as text). Every other feature honours the flag."
            )
        if skip_pon_zscore and pon:
            logger.info("  WPS: --skip-pon active, outputting raw values (no z-scores)")
        post_process_wps(outputs.wps, outputs.wps_background, pon=pon_for_zscore)
        if pon_for_zscore is not None and pon_parquet:
            # The largest baseline in the PON, and until 0.9.0 read by nothing.
            from .wps_pon import apply_wps_pon

            # The path, not the loaded model: the scoring runs in Rust and
            # reads the parquet itself. `pon_for_zscore` still gates the call
            # because it is what --skip-pon clears.
            #
            # No output_format: WPS is Parquet by contract, and the writer
            # enforces it rather than taking the caller's word.
            apply_wps_pon(
                outputs.wps,
                pon_parquet,
                output_base=outputs.wps.with_suffix(""),
            )
        logger.info(f"✓ WPS: {outputs.wps.name}")

    # Panel WPS: WPS over the assay's own anchors, beside the genome-wide `{sample}.WPS`.
    # Not for WGS, which has no panel: run-all records it as not requested. A panel assay
    # with no anchors on this genome is unavailable, never measured over the genome-wide
    # ones: by default that wrote `{sample}.WPS` again as `{sample}.WPS.panel`.
    if resolved_assay and enable_wps and not is_wgs_assay(resolved_assay):
        try:
            panel_anchors = assets.get_wps_anchors(resolved_assay)
            if panel_anchors is not None:
                outputs.wps_panel = output_dir / f"{sample_name}.WPS.panel.parquet"
                logger.info(f"Running panel WPS ({resolved_assay})...")
                _core.run_unified_pipeline(
                    str(bed_path),
                    # GC models, as the main pass: each fragment by its own population's
                    gc_str,
                    gc_ontarget_str,
                    None,
                    None,  # No FSC
                    str(panel_anchors),
                    str(outputs.wps_panel),
                    None,
                    None,
                    False,  # No background
                    None,
                    None,  # No FSD
                    None,
                    None,  # No OCF
                    str(resolved_target_regions) if is_panel_mode else None,
                    resolved_wps_bait_padding,
                    # Output format control — consistent with primary pipeline call
                    resolved_output_format,
                    resolved_compress,
                    True,  # silent
                )
                # Score the panel anchors against the panel baseline.
                #
                # `wps_baseline_panel` was built by every panel-mode PON,
                # written to the parquet, read back into the model -- and
                # consumed by nothing. `apply_wps_pon` ran only on the
                # genome-wide file, so the anchors nearest the targeted
                # regions were the one WPS output with no comparison to a
                # healthy cohort.
                if pon_for_zscore is not None and pon_parquet:
                    from .wps_pon import apply_wps_pon

                    n_panel = apply_wps_pon(
                        outputs.wps_panel,
                        pon_parquet,
                        output_base=outputs.wps_panel.with_suffix(""),
                        baseline_table="wps_baseline_panel",
                    )
                    logger.info(f"✓ WPS panel: {n_panel} anchors scored vs PON")
                logger.info(f"✓ WPS panel: {outputs.wps_panel.name}")
                stage_outcomes["panel_wps"] = Outcome("ran")
            else:
                logger.warning(
                    f"Panel WPS skipped: no WPS anchors for assay '{resolved_assay}' "
                    f"on {assets.genome_dir}"
                )
                stage_outcomes["panel_wps"] = Outcome("unavailable")
        except Exception as e:
            # Warning, not debug: this stage failing used to leave no trace at the default level.
            logger.warning(f"Panel WPS failed: {e}")
            stage_outcomes["panel_wps"] = Outcome.failed(e)

    # Move OCF files from temp dir to final locations
    # Rust OCF now produces 6 files in panel mode:
    # - all.ocf.tsv, all.sync.tsv (ALL fragments)
    # - all.ocf.ontarget.tsv, all.sync.ontarget.tsv (on-target)
    # - all.ocf.offtarget.tsv, all.sync.offtarget.tsv (off-target)
    #
    # These are TSV whatever --output-format says: the temp directory is an
    # internal intermediate and Python owns OCF's conversion (see the comment
    # in rust/src/pipeline.rs). The checks below are `.exists()` on those exact
    # names, so if that ever stops being true the tables vanish silently --
    # which is precisely what happened under `parquet`, losing all six.
    if enable_ocf and ocf_tmp_dir:
        import shutil

        # Say so when the intermediates are not where they should be.
        #
        # Every `if rust_*.exists():` below treats an absent file as "this
        # split was not produced", which is legitimate for on/off-target in
        # WGS mode and a silent catastrophe for the primary table. One check
        # up front distinguishes them.
        wrote_nothing = not any(ocf_tmp_dir.glob("all.ocf*"))
        if wrote_nothing:
            logger.error(
                f"OCF ran but wrote no readable intermediate into "
                f"{ocf_tmp_dir.name}; every OCF table will be missing from "
                f"this sample. Found: {sorted(p.name for p in ocf_tmp_dir.glob('*')) or 'nothing'}. "
                "The mover expects plain TSV -- see rust/src/pipeline.rs."
            )

        # Primary output (ALL fragments - WGS-comparable)
        rust_ocf = ocf_tmp_dir / "all.ocf.tsv"
        rust_sync = ocf_tmp_dir / "all.sync.tsv"

        if rust_ocf.exists():
            shutil.move(str(rust_ocf), str(outputs.ocf))
            # outputs.ocf is always set before this block (assigned during output path setup)
            assert (
                outputs.ocf is not None
            ), "outputs.ocf must be set before OCF processing"
            logger.info(f"✓ OCF: {outputs.ocf.name}")

            # Apply OCF PON normalization (z-scores) if PON is available and not skipped
            if pon_parquet and not skip_pon_zscore:
                from .ocf_processor import process_ocf_with_pon

                process_ocf_with_pon(
                    outputs.ocf,
                    pon_parquet,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                logger.info(f"  OCF PON z-scores applied ({outputs.ocf.name})")
            else:
                # No PON or --skip-pon: still convert output format
                from .ocf_processor import convert_ocf_output

                convert_ocf_output(
                    outputs.ocf,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                if skip_pon_zscore and pon_parquet:
                    logger.info(
                        "  OCF: --skip-pon active, outputting raw values (no z-scores)"
                    )

        # Convert OCF sync file to requested output format
        if rust_sync.exists():
            assert outputs.ocf_sync is not None, "ocf_sync path must be set"
            shutil.move(str(rust_sync), str(outputs.ocf_sync))
            from .ocf_processor import convert_ocf_output as _convert_sync

            _convert_sync(
                outputs.ocf_sync,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

        # On-target output (panel mode only)
        rust_ocf_ontarget = ocf_tmp_dir / "all.ocf.ontarget.tsv"
        rust_sync_ontarget = ocf_tmp_dir / "all.sync.ontarget.tsv"

        if rust_ocf_ontarget.exists():
            outputs.ocf_ontarget = output_dir / f"{sample_name}.OCF.ontarget.tsv"
            shutil.move(str(rust_ocf_ontarget), str(outputs.ocf_ontarget))
            logger.info(f"✓ OCF on-target: {outputs.ocf_ontarget.name}")

            # OCF on-target: apply PON z-scores if on-target baseline exists,
            # otherwise format conversion only
            if (
                pon_for_zscore
                and hasattr(pon_for_zscore, "ocf_baseline_ontarget")
                and pon_for_zscore.ocf_baseline_ontarget
            ):
                from .ocf_processor import apply_ocf_python_pon

                apply_ocf_python_pon(
                    outputs.ocf_ontarget,
                    pon_for_zscore,
                    baseline_attr="ocf_baseline_ontarget",
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
            else:
                from .ocf_processor import convert_ocf_output

                convert_ocf_output(
                    outputs.ocf_ontarget,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )

        # Convert on-target sync to requested format
        if rust_sync_ontarget.exists():
            outputs.ocf_ontarget_sync = (
                output_dir / f"{sample_name}.OCF.ontarget.sync.tsv"
            )
            shutil.move(str(rust_sync_ontarget), str(outputs.ocf_ontarget_sync))
            from .ocf_processor import convert_ocf_output as _convert_sync_on

            _convert_sync_on(
                outputs.ocf_ontarget_sync,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

        # Off-target output (panel mode only)
        rust_ocf_offtarget = ocf_tmp_dir / "all.ocf.offtarget.tsv"
        rust_sync_offtarget = ocf_tmp_dir / "all.sync.offtarget.tsv"

        if rust_ocf_offtarget.exists():
            outputs.ocf_offtarget = output_dir / f"{sample_name}.OCF.offtarget.tsv"
            shutil.move(str(rust_ocf_offtarget), str(outputs.ocf_offtarget))
            logger.info(f"✓ OCF off-target: {outputs.ocf_offtarget.name}")

            # OCF off-target: apply PON z-scores if off-target baseline exists,
            # otherwise format conversion only
            if (
                pon_for_zscore
                and hasattr(pon_for_zscore, "ocf_baseline_offtarget")
                and pon_for_zscore.ocf_baseline_offtarget
            ):
                from .ocf_processor import apply_ocf_python_pon as _apply_off

                _apply_off(
                    outputs.ocf_offtarget,
                    pon_for_zscore,
                    baseline_attr="ocf_baseline_offtarget",
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
            else:
                from .ocf_processor import convert_ocf_output as _convert_off

                _convert_off(
                    outputs.ocf_offtarget,
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )

        # Convert off-target sync to requested format
        if rust_sync_offtarget.exists():
            outputs.ocf_sync_offtarget = (
                output_dir / f"{sample_name}.OCF.offtarget.sync.tsv"
            )
            shutil.move(str(rust_sync_offtarget), str(outputs.ocf_sync_offtarget))
            from .ocf_processor import convert_ocf_output as _convert_sync_off

            _convert_sync_off(
                outputs.ocf_sync_offtarget,
                output_format=resolved_output_format,
                compress=resolved_compress,
            )

        # Each split is this run's or absent (#143): the Rust pass removed the intermediates of
        # a side it wrote nothing for (for OCF, no fragment on it overlapped an OCF region), so
        # a side with no summary moved here wrote nothing. When the pass left no intermediate at
        # all (the ERROR above), that is a failure, not a side no fragment reached: both splits
        # are recorded `failed`, and an earlier run's copies are removed all the same.
        if is_panel_mode:
            for stage, moved, stems in (
                (
                    "ocf_ontarget",
                    outputs.ocf_ontarget,
                    ["OCF.ontarget", "OCF.ontarget.sync"],
                ),
                (
                    "ocf_offtarget",
                    outputs.ocf_offtarget,
                    ["OCF.offtarget", "OCF.offtarget.sync"],
                ),
            ):
                if moved is not None:
                    stage_outcomes[stage] = Outcome("ran")
                elif wrote_nothing:
                    drop_tables(
                        output_dir,
                        sample_name,
                        stems,
                        "OCF wrote no intermediate for this run to read",
                    )
                    stage_outcomes[stage] = Outcome.failed(
                        FileNotFoundError(f"no all.ocf* in {ocf_tmp_dir.name}")
                    )
                else:
                    no_split_table([stage], stems)

        # Cleanup temp dir
        try:
            for f in ocf_tmp_dir.glob("*"):
                f.unlink()
            ocf_tmp_dir.rmdir()
        except OSError:
            pass

        # Note: The panel OCF run with filtered regions is no longer needed
        # because the Rust triple-output now handles on/off-target splitting
        # automatically when target_regions is provided

    # =========================================================================
    # 6. TFBS/ATAC REGION ENTROPY
    # =========================================================================

    if enable_tfbs or enable_atac:
        from .region_entropy_processor import process_region_entropy

        # Note: gc_str and gc_ontarget_str are resolved above (section 2)

        # Use pon_parquet directly for Z-score normalization (Rust implementation)
        entropy_pon_parquet = (
            pon_parquet if (pon_parquet and not skip_pon_zscore) else None
        )

        if skip_pon_zscore and pon_parquet:
            if enable_tfbs:
                logger.info(
                    "  TFBS: --skip-pon active, outputting raw values (no z-scores)"
                )
            if enable_atac:
                logger.info(
                    "  ATAC: --skip-pon active, outputting raw values (no z-scores)"
                )

        # TFBS Entropy - Dual output architecture:
        # 1. Genome-wide: Uses all TFBS regions for WGS-comparable output
        # 2. Panel-specific: Uses pre-intersected TFBS regions that overlap with capture
        if enable_tfbs and assets.tfbs_available:
            try:
                # =========================================================
                # GENOME-WIDE TFBS (primary output - WGS-comparable)
                # =========================================================
                tfbs_regions_gw = str(assets.tfbs_regions)
                out_tfbs_raw = output_dir / f"{sample_name}.TFBS.raw.tsv"

                logger.info("Computing TFBS entropy (genome-wide)...")

                # Call Rust with genome-wide regions (no target filtering)
                n_all, _ = _core.region_entropy.run_region_entropy(
                    str(bed_path),  # Fragment BED.gz
                    tfbs_regions_gw,  # TFBS region BED (genome-wide)
                    str(out_tfbs_raw),  # Output path
                    gc_str,  # GC factors
                    None,  # No on-target GC (not splitting)
                    None,  # No target regions (no split)
                    True,  # Silent mode
                )

                # Process output with z-score normalization
                # Path base: write_table() will append .tsv/.parquet depending on format
                outputs.tfbs = output_dir / f"{sample_name}.TFBS.tsv"
                process_region_entropy(
                    out_tfbs_raw,
                    outputs.tfbs,
                    entropy_pon_parquet,
                    "tfbs_baseline",
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                out_tfbs_raw.unlink(missing_ok=True)
                logger.info(f"✓ TFBS entropy: {outputs.tfbs.name} ({n_all} TFs)")

                # Convert sync file to requested output format
                out_tfbs_sync_raw = output_dir / f"{sample_name}.TFBS.sync.raw.tsv"
                if out_tfbs_sync_raw.exists():
                    outputs.tfbs_sync = output_dir / f"{sample_name}.TFBS.sync.tsv"
                    out_tfbs_sync_raw.rename(outputs.tfbs_sync)
                    _df_sync = read_exact_table(outputs.tfbs_sync)
                    if _df_sync is not None:
                        write_table(
                            _df_sync,
                            outputs.tfbs_sync,
                            output_format=resolved_output_format,
                            compress=resolved_compress,
                        )
                        cleanup_intermediate_tsv(
                            outputs.tfbs_sync, resolved_output_format, resolved_compress
                        )
                    logger.debug(
                        f"TFBS sync format conversion: {outputs.tfbs_sync.name}"
                    )

                # =========================================================
                # PANEL-SPECIFIC TFBS (uses pre-intersected regions)
                # Only generated when assay is specified and panel regions exist
                # =========================================================
                if is_panel_mode and resolved_assay:
                    tfbs_regions_panel = assets.get_tfbs_regions(resolved_assay)
                    if (
                        tfbs_regions_panel
                        and tfbs_regions_panel.exists()
                        and tfbs_regions_panel != assets.tfbs_regions
                    ):
                        logger.info(
                            f"Computing TFBS entropy (panel-specific: {resolved_assay})..."
                        )
                        out_tfbs_ont_raw = (
                            output_dir / f"{sample_name}.TFBS.ontarget.raw.tsv"
                        )

                        # Call Rust with panel-specific regions
                        n_ont, _ = _core.region_entropy.run_region_entropy(
                            str(bed_path),  # Fragment BED.gz
                            str(tfbs_regions_panel),  # TFBS regions (panel-specific)
                            str(out_tfbs_ont_raw),  # Output path
                            gc_ontarget_str,  # on-target model; none: uncorrected
                            None,  # No split
                            None,  # No target filtering
                            True,  # Silent mode
                        )

                        # Process output with ontarget baseline
                        outputs.tfbs_ontarget = (
                            output_dir / f"{sample_name}.TFBS.ontarget.tsv"
                        )
                        process_region_entropy(
                            out_tfbs_ont_raw,
                            outputs.tfbs_ontarget,
                            entropy_pon_parquet,
                            "tfbs_baseline_ontarget",
                            output_format=resolved_output_format,
                            compress=resolved_compress,
                        )
                        out_tfbs_ont_raw.unlink(missing_ok=True)
                        logger.info(
                            f"✓ TFBS on-target: {outputs.tfbs_ontarget.name} ({n_ont} TFs)"
                        )

                        # Convert sync file for panel-specific to requested format
                        out_tfbs_ont_sync_raw = (
                            output_dir / f"{sample_name}.TFBS.ontarget.sync.raw.tsv"
                        )
                        if out_tfbs_ont_sync_raw.exists():
                            outputs.tfbs_sync_ontarget = (
                                output_dir / f"{sample_name}.TFBS.ontarget.sync.tsv"
                            )
                            out_tfbs_ont_sync_raw.rename(outputs.tfbs_sync_ontarget)
                            _df_sync = read_exact_table(outputs.tfbs_sync_ontarget)
                            if _df_sync is not None:
                                write_table(
                                    _df_sync,
                                    outputs.tfbs_sync_ontarget,
                                    output_format=resolved_output_format,
                                    compress=resolved_compress,
                                )
                                cleanup_intermediate_tsv(
                                    outputs.tfbs_sync_ontarget,
                                    resolved_output_format,
                                    resolved_compress,
                                )
                            logger.debug(
                                f"TFBS ontarget sync format conversion: "
                                f"{outputs.tfbs_sync_ontarget.name}"
                            )

                stage_outcomes["tfbs"] = Outcome("ran")
            except Exception as e:
                logger.warning(f"TFBS entropy failed: {e}")
                stage_outcomes["tfbs"] = Outcome.failed(e)
        elif enable_tfbs:
            logger.warning(f"TFBS entropy skipped: no TFBS regions for {genome}")
            stage_outcomes["tfbs"] = Outcome("unavailable")

        # ATAC Entropy - Dual output architecture:
        # 1. Genome-wide: Uses all ATAC regions for WGS-comparable output
        # 2. Panel-specific: Uses pre-intersected ATAC regions that overlap with capture
        if enable_atac and assets.atac_available:
            try:
                # =========================================================
                # GENOME-WIDE ATAC (primary output - WGS-comparable)
                # =========================================================
                atac_regions_gw = str(assets.atac_regions)
                out_atac_raw = output_dir / f"{sample_name}.ATAC.raw.tsv"

                logger.info("Computing ATAC entropy (genome-wide)...")

                # Call Rust with genome-wide regions (no target filtering)
                n_all, _ = _core.region_entropy.run_region_entropy(
                    str(bed_path),  # Fragment BED.gz
                    atac_regions_gw,  # ATAC region BED (genome-wide)
                    str(out_atac_raw),  # Output path
                    gc_str,  # GC factors
                    None,  # No on-target GC (not splitting)
                    None,  # No target regions (no split)
                    True,  # Silent mode
                )

                # Process output with z-score normalization
                # Path base: write_table() will append .tsv/.parquet depending on format
                outputs.atac = output_dir / f"{sample_name}.ATAC.tsv"
                process_region_entropy(
                    out_atac_raw,
                    outputs.atac,
                    entropy_pon_parquet,
                    "atac_baseline",
                    output_format=resolved_output_format,
                    compress=resolved_compress,
                )
                out_atac_raw.unlink(missing_ok=True)
                logger.info(
                    f"✓ ATAC entropy: {outputs.atac.name} ({n_all} cancer types)"
                )

                # Convert sync file to requested output format
                out_atac_sync_raw = output_dir / f"{sample_name}.ATAC.sync.raw.tsv"
                if out_atac_sync_raw.exists():
                    outputs.atac_sync = output_dir / f"{sample_name}.ATAC.sync.tsv"
                    out_atac_sync_raw.rename(outputs.atac_sync)
                    _df_sync = read_exact_table(outputs.atac_sync)
                    if _df_sync is not None:
                        write_table(
                            _df_sync,
                            outputs.atac_sync,
                            output_format=resolved_output_format,
                            compress=resolved_compress,
                        )
                        cleanup_intermediate_tsv(
                            outputs.atac_sync, resolved_output_format, resolved_compress
                        )
                    logger.debug(
                        f"ATAC sync format conversion: {outputs.atac_sync.name}"
                    )

                # =========================================================
                # PANEL-SPECIFIC ATAC (uses pre-intersected regions)
                # Only generated when assay is specified and panel regions exist
                # =========================================================
                if is_panel_mode and resolved_assay:
                    atac_regions_panel = assets.get_atac_regions(resolved_assay)
                    if (
                        atac_regions_panel
                        and atac_regions_panel.exists()
                        and atac_regions_panel != assets.atac_regions
                    ):
                        logger.info(
                            f"Computing ATAC entropy (panel-specific: {resolved_assay})..."
                        )
                        out_atac_ont_raw = (
                            output_dir / f"{sample_name}.ATAC.ontarget.raw.tsv"
                        )

                        # Call Rust with panel-specific regions
                        n_ont, _ = _core.region_entropy.run_region_entropy(
                            str(bed_path),  # Fragment BED.gz
                            str(atac_regions_panel),  # ATAC regions (panel-specific)
                            str(out_atac_ont_raw),  # Output path
                            gc_ontarget_str,  # on-target model; none: uncorrected
                            None,  # No split
                            None,  # No target filtering
                            True,  # Silent mode
                        )

                        # Process output with ontarget baseline
                        outputs.atac_ontarget = (
                            output_dir / f"{sample_name}.ATAC.ontarget.tsv"
                        )
                        process_region_entropy(
                            out_atac_ont_raw,
                            outputs.atac_ontarget,
                            entropy_pon_parquet,
                            "atac_baseline_ontarget",
                            output_format=resolved_output_format,
                            compress=resolved_compress,
                        )
                        out_atac_ont_raw.unlink(missing_ok=True)
                        logger.info(
                            f"✓ ATAC on-target: {outputs.atac_ontarget.name} ({n_ont} cancer types)"
                        )

                        # Convert sync file for panel-specific to requested format
                        out_atac_ont_sync_raw = (
                            output_dir / f"{sample_name}.ATAC.ontarget.sync.raw.tsv"
                        )
                        if out_atac_ont_sync_raw.exists():
                            outputs.atac_sync_ontarget = (
                                output_dir / f"{sample_name}.ATAC.ontarget.sync.tsv"
                            )
                            out_atac_ont_sync_raw.rename(outputs.atac_sync_ontarget)
                            _df_sync = read_exact_table(outputs.atac_sync_ontarget)
                            if _df_sync is not None:
                                write_table(
                                    _df_sync,
                                    outputs.atac_sync_ontarget,
                                    output_format=resolved_output_format,
                                    compress=resolved_compress,
                                )
                                cleanup_intermediate_tsv(
                                    outputs.atac_sync_ontarget,
                                    resolved_output_format,
                                    resolved_compress,
                                )
                            logger.debug(
                                f"ATAC ontarget sync format conversion: "
                                f"{outputs.atac_sync_ontarget.name}"
                            )

                stage_outcomes["atac"] = Outcome("ran")
            except Exception as e:
                logger.warning(f"ATAC entropy failed: {e}")
                stage_outcomes["atac"] = Outcome.failed(e)
        elif enable_atac:
            logger.warning(f"ATAC entropy skipped: no ATAC regions for {genome}")
            stage_outcomes["atac"] = Outcome("unavailable")

    # =========================================================================
    # 7. SUMMARY
    # =========================================================================

    total_duration = time.time() - start_time

    output_count = sum(
        1
        for p in [
            outputs.fsc,
            outputs.fsr,
            outputs.fsd,
            outputs.wps,
            outputs.ocf,
            outputs.fsc_ontarget,
            outputs.fsd_ontarget,
            outputs.wps_panel,
            outputs.ocf_ontarget,
            outputs.tfbs,
            outputs.atac,
            outputs.tfbs_ontarget,
            outputs.atac_ontarget,
        ]
        if p and p.exists()
    )

    # Record what produced this sample, and what it was scored against.
    #
    # Here rather than in `wrapper.py` so a single-feature CLI run gets the
    # same treatment as `run-all` (invariant #6), and here rather than at
    # extraction because the PON is not loaded yet at that point.
    #
    # `pon_for_zscore`, not `pon`: a model that loaded but was withheld by
    # --skip-pon scored nothing, and recording it as applied would be a lie
    # about the columns in this directory.
    from .output_provenance import record_stage_outcomes, stamp_metadata

    stamp_metadata(
        output_dir,
        sample_name,
        pon=pon_for_zscore,
        pon_path=pon_parquet if pon_for_zscore is not None else None,
        output_format=resolved_output_format,
        compress=resolved_compress,
        gc_factors=outputs.gc_factors_choice,
        owns_record=owns_sample_record,
        settings={"fsc_e1_aggregation": not disable_e1_aggregation},
    )
    # A separate call: the stamp returns early for a single tool that keeps the record, and a
    # single tool's own stages must still be recorded. Only what this run attempted: gene FSC
    # needs an assay, panel WPS one other than wgs, TFBS and ATAC need enabling. run-all,
    # owning the record, also says which were not requested; a single tool never does.
    if owns_sample_record:
        for stage in ("gene_fsc", "panel_wps", "tfbs", "atac"):
            stage_outcomes.setdefault(stage, Outcome("not_requested"))
        if (
            not is_panel_mode
        ):  # no targets, so no split was asked of any feature that ran
            for stage, enabled in (
                ("fsc_ontarget", enable_fsc),
                ("fsr_ontarget", enable_fsr),
                ("fsd_ontarget", enable_fsd),
                ("ocf_ontarget", enable_ocf),
                ("ocf_offtarget", enable_ocf),
            ):
                if enabled:
                    stage_outcomes.setdefault(stage, Outcome("not_requested"))
    record_stage_outcomes(
        output_dir,
        sample_name,
        stage_outcomes,
        output_format=resolved_output_format,
        compress=resolved_compress,
        owns_record=owns_sample_record,
    )

    logger.info("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
    logger.info(f"Complete: {output_count} files generated in {total_duration:.2f}s")
    logger.info("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")

    return outputs
