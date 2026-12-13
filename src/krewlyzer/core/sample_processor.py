"""
Unified sample extraction for krewlyzer.

This module provides the core extraction infrastructure used by all commands:
  - krewlyzer extract: Write BED.gz + GC factors
  - krewlyzer motif: Write motif files
  - krewlyzer run-all: Full pipeline
  - krewlyzer build-pon: Multi-sample PON building

Architecture:
    extract_to_folder()       - Extract into a sample's folder: BED, index, tables and record,
                                all or none (extract, run-all and the PON build)
    extract_sample()          - Core extraction, returns ExtractionResult
    write_motif_tables()      - Write motif files from ExtractionResult, and their stage outcomes
    write_extraction_outputs() - Write the record, BED index and GC factor tables (every path)
    process_sample()          - High-level orchestrator (backward compatible)

The separation allows each command to use exactly what it needs while
sharing the expensive extraction logic.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Dict, Any, Tuple
import logging
import os
import shutil
import tempfile
import time
from datetime import datetime

import pandas as pd

from .output_utils import (
    TABLE_EXTENSIONS,
    drop_tables,
    read_exact_table,
    remove_earlier_tables,
    strip_table_extension,
    table_extensions,
    table_formats,
    write_table,
    written_table,
)  # Unified TSV/Parquet reader + writer for metadata

from krewlyzer import _core
from krewlyzer.identity import identity_fields
from .unified_processor import run_features, FeatureOutputs
from .output_provenance import (
    TABLE_FORMATS,
    Outcome,
    adopt_extraction_record,
    blacklist_digest,
    feature_tables,
    gc_fields,
    record_stage_outcomes,
    target_regions_digest,
    uxm_tables_of_other_code,
)
from .motif_processor import compute_mds
from .asset_resolution import require_blacklist_file
from .gc_assets import (
    check_reference_contigs,
    factor_table_base,
    factor_table_path,
    remove_factor_tables,
    require_gc_for_pon,
    require_gc_reference,
    resolve_feature_gc_tables,
)

logger = logging.getLogger("krewlyzer.core.sample_processor")


def write_gc_factor_table(
    observations: Dict[Any, Any],
    assets: Any,
    output_dir: Path,
    sample: str,
    population: str,
    *,
    output_format: str,
    compress: bool,
) -> bool:
    """Fit one population's GC factors and write its table. True only if a table was written.

    The one place a factor table is written from extraction's observations (extract, run-all and
    the PON build, both populations), so the log names a table only when one was written: the tools
    reading the folder take the table they find beside the BED, and a line naming one that was not
    ("Wrote 0 on-target GC factors") sends a reader after a table that does not exist. A population
    with no observations, or none Rust can fit (it returns 0 and writes nothing), is warned about
    with that reason: the only two ways to write no table.

    Anything else raises, failing the extraction: ``assets`` (an `AssetManager` or a genome name)
    without a GC reference the fit can read (`require_gc_reference`, which `extract_to_folder`
    checks before its pass over the BAM), a table Rust cannot write (a full disk). Each was warned about and the run went on: a rerun exited 0
    without its tables, having removed the earlier run's, and every feature ran uncorrected. A
    failed extraction leaves the earlier run's files as they were (`extract_to_folder`).

    No other writer exists: the feature step only reads the table beside the BED, so with none
    written here every feature that corrects with it runs uncorrected, which run_features warns
    about and the record shows. Rust's `write_factor_tables` writes every format or none.
    """
    label = population.replace("_", "-")  # off_target -> off-target
    none_written = "no factor table written"
    if not observations:
        logger.warning(
            f"No {label} fragments to fit GC factors for {sample}; {none_written}"
        )
        return False
    n_factors = _core.gc.compute_and_write_gc_factors(
        observations,
        str(require_gc_reference(assets)),
        str(factor_table_path(output_dir, sample, population)),
        output_format=output_format,
        compress=compress,
    )
    if n_factors > 0:
        logger.info(
            f"Wrote {n_factors} {label} GC factors: "
            f"{factor_table_base(output_dir, sample, population).name}.*"
        )
        return True
    logger.warning(f"No {label} GC factor could be fitted for {sample}; {none_written}")
    return False


# =============================================================================
# DATA STRUCTURES
# =============================================================================


@dataclass
class ExtractionResult:
    """
    Results from BAM/CRAM extraction.

    Contains all data extracted in a single pass through the input file.
    This is the contract between extraction and downstream writers/processors.

    Attributes:
        sample_id: Sample identifier
        input_path: Original input file path
        fragment_count: Total fragments passing filters
        bed_path: Path to BED.gz (if write_bed was True)

        # Off-target data (unbiased - use for biomarkers)
        em_counts: End motif k-mer counts (256 values for k=4)
        bpm_counts: Breakpoint motif k-mer counts
        gc_observations: GC content observations per bin

        # On-target data (PCR-affected - for comparison only in panel mode)
        em_counts_ontarget: End motif counts from on-target fragments
        bpm_counts_ontarget: Breakpoint motif counts from on-target
        gc_observations_ontarget: On-target GC observations

        # Derived data (computed from em_counts)
        mds_score: Motif Diversity Score (Shannon entropy)
        kmer_frequencies: Dict of k-mer -> frequency

        # Metadata
        is_panel_mode: Whether target_regions was provided
        extraction_time_seconds: Performance metric
        kmer: K-mer size used for motif extraction
    """

    sample_id: str
    input_path: Path
    fragment_count: int = 0
    bed_path: Optional[Path] = None

    # Off-target data (primary, unbiased) - dicts map k-mer -> count or (len_bin, gc) -> count
    em_counts: Dict[str, int] = field(default_factory=dict)
    bpm_counts: Dict[str, int] = field(default_factory=dict)
    gc_observations: Dict[Any, Any] = field(default_factory=dict)

    # On-target data (panel mode only) - dicts map k-mer -> count or (len_bin, gc) -> count
    em_counts_ontarget: Dict[str, int] = field(default_factory=dict)
    bpm_counts_ontarget: Dict[str, int] = field(default_factory=dict)
    gc_observations_ontarget: Dict[Any, Any] = field(default_factory=dict)

    # Contig guard counts from extract (fragments_on_missing_contig, gc_fetch_failed)
    contig_guard: Dict[str, int] = field(default_factory=dict)

    # Derived data
    mds_score: float = 0.0
    kmer_frequencies: Dict[str, float] = field(default_factory=dict)

    # Metadata
    is_panel_mode: bool = False
    extraction_time_seconds: float = 0.0
    kmer: int = 4
    target_regions_path: Optional[str] = None  # For metadata output
    # The read filters this extraction applied, which the record repeats. No default: the record
    # once wrote 20/65/1000 whatever the run used (`write_extraction_outputs` refuses a None).
    mapq: Optional[int] = None
    minlen: Optional[int] = None
    maxlen: Optional[int] = None
    skip_duplicates: Optional[bool] = None
    require_proper_pair: Optional[bool] = None
    # The blacklist it applied, by `blacklist_digest` ("" for none).
    blacklist_sha256: Optional[str] = None


@dataclass
class SampleParams:
    """
    Parameters for sample processing.

    Encapsulates all extraction parameters to simplify function signatures.

    Attributes:
        genome: Genome build (hg19/GRCh37/hg38/GRCh38)
        mapq: Minimum mapping quality threshold
        minlen: Minimum fragment length (bp)
        maxlen: Maximum fragment length (bp)
        skip_duplicates: Skip PCR duplicate reads
        require_proper_pair: Require proper read pairs
        kmer: K-mer size for motif extraction
        threads: Number of threads (0=auto)

        # Asset overrides (None = use bundled defaults)
        bin_file: Custom bin file for FSC/FSR
        arms_file: Custom chromosome arms file for FSD
        wps_anchors: Custom WPS anchor regions
        wps_background: Custom WPS background (Alu) regions
        ocf_regions: Custom OCF regions
        exclude_regions: Custom exclusion regions
    """

    genome: str = "hg19"

    # Extraction parameters
    mapq: int = 20
    minlen: int = 65
    maxlen: int = 1000
    skip_duplicates: bool = True
    require_proper_pair: bool = True
    kmer: int = 4
    threads: int = 4

    # Asset overrides (None = use bundled)
    bin_file: Optional[Path] = None
    arms_file: Optional[Path] = None
    wps_anchors: Optional[Path] = None
    wps_background: Optional[Path] = None
    ocf_regions: Optional[Path] = None
    exclude_regions: Optional[Path] = None


@dataclass
class SampleOutputs:
    """
    All outputs from processing a single sample.

    Contains both file paths (from feature extraction) and in-memory
    data (for PON building). This is the return type of process_sample().

    Note: For extraction-only use cases, use ExtractionResult directly.
    """

    sample_id: str
    bed_path: Path
    fragment_count: int = 0

    # Feature outputs (paths from run_features)
    feature_outputs: Optional[FeatureOutputs] = None

    # Motif data (in-memory for PON building).
    # em_counts / bpm_counts: Dict[kmer_str, count] — e.g. {"ACGT": 1234, ...}
    # gc_observations: Dict[gc_pct_bin, obs_count] — e.g. {0.45: 982, ...}
    # These match the Dict types returned by the Rust ExtractionResult PyO3 object.
    mds_counts: Dict[str, float] = field(default_factory=dict)
    mds_score: float = 0.0
    em_counts: Dict[str, int] = field(default_factory=dict)
    bpm_counts: Dict[str, int] = field(default_factory=dict)
    gc_observations: Dict[Any, Any] = field(default_factory=dict)

    # On-target motif data (panel mode) — same structure as off-target
    em_counts_ontarget: Dict[str, int] = field(default_factory=dict)
    bpm_counts_ontarget: Dict[str, int] = field(default_factory=dict)
    gc_observations_ontarget: Dict[Any, Any] = field(default_factory=dict)

    # Region Entropy data (in-memory for PON building)
    # Dict[label, (count, mean_size, entropy)]
    tfbs_data: Optional[Dict[str, Any]] = None  # Genome-wide (.TFBS.tsv)
    tfbs_data_ontarget: Optional[Dict[str, Any]] = (
        None  # Panel-specific regions (.TFBS.ontarget.tsv)
    )
    atac_data: Optional[Dict[str, Any]] = None  # Genome-wide (.ATAC.tsv)
    atac_data_ontarget: Optional[Dict[str, Any]] = (
        None  # Panel-specific regions (.ATAC.ontarget.tsv)
    )


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Note: MDS and k-mer frequency computation now use compute_mds() from motif_processor


# =============================================================================
# CORE EXTRACTION FUNCTION
# =============================================================================


def extract_sample(
    input_path: Path,
    reference: Path,
    *,
    # Core params
    mapq: int = 20,
    minlen: int = 65,
    maxlen: int = 1000,
    kmer: int = 4,
    threads: int = 4,
    skip_duplicates: bool = True,
    require_proper_pair: bool = True,
    # Panel mode
    target_regions: Optional[Path] = None,
    exclude_regions: Optional[Path] = None,
    # Output control
    write_bed: bool = True,
    output_dir: Optional[Path] = None,
    sample_name: Optional[str] = None,
    # Genome for assets
    genome: str = "hg19",
) -> ExtractionResult:
    """
    Extract cfDNA fragments and motifs from BAM/CRAM in a single pass.

    This is the unified extraction entry point used by:
    - krewlyzer extract: Fragment extraction with GC correction
    - krewlyzer motif: Motif feature extraction
    - krewlyzer run-all: Full sample processing pipeline
    - krewlyzer build-pon: Multi-sample PON model building

    The function performs a single pass through the BAM file, extracting:
    - Fragment coordinates (optionally written to BED.gz)
    - End motif k-mer counts
    - Breakpoint motif k-mer counts
    - GC content observations for bias correction

    For panel data (when target_regions is provided), the function
    separates on-target and off-target data. Off-target GC observations
    are used for unbiased GC model training.

    Args:
        input_path: BAM or CRAM file (sorted, indexed)
        reference: Reference FASTA file (indexed with .fai)
        mapq: Minimum mapping quality threshold (default: 20)
        minlen: Minimum fragment length in bp (default: 65)
        maxlen: Maximum fragment length in bp (default: 400)
        kmer: K-mer size for motif extraction (default: 4)
        threads: Number of threads, 0=auto (default: 4)
        skip_duplicates: Skip PCR duplicate reads (default: True)
        require_proper_pair: Require proper read pairs (default: True)
        target_regions: BED file for panel mode (off-target GC only)
        exclude_regions: BED file for excluded regions (blacklist)
        write_bed: Whether to write BED.gz output (default: True)
        output_dir: Directory for BED.gz (required if write_bed=True). The engine writes
            `{sample}.bed.gz` there and nothing else, over any BED already there: a sample's
            folder gets its BED from `extract_to_folder`, which passes a staging folder here
        sample_name: Sample ID (derived from input filename if None)
        genome: Genome build for asset resolution (default: hg19)

    Returns:
        ExtractionResult containing all extraction data

    Raises:
        ValueError: If output_dir required but not provided, or if exclude_regions is given
            and fails `require_blacklist_file`: it does not exist, is a directory, is not a
            regular file other than `/dev/null` (a pipe, a socket or a device), or is a Git LFS
            pointer (None is no blacklist; a path is never quietly treated as one)
        FileNotFoundError: If input file doesn't exist
        OSError: If the BAM is empty, truncated or otherwise unreadable
        RuntimeError: If Rust extraction fails

    Example:
        >>> result = extract_sample(
        ...     Path("sample.bam"),
        ...     Path("hg19.fa"),
        ...     target_regions=Path("targets.bed"),
        ...     write_bed=True,
        ...     output_dir=Path("./output")
        ... )
        >>> print(f"Extracted {result.fragment_count:,} fragments")
        >>> print(f"MDS: {result.mds_score:.4f}")
    """
    start_time = time.time()

    # Validate inputs
    input_path = Path(input_path)
    reference = Path(reference)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    if not reference.exists():
        raise FileNotFoundError(f"Reference file not found: {reference}")

    # Before the output folder is touched: a BAM htslib cannot read (empty, cut short, no
    # index) raises OSError here, from the check every BAM open in the Rust core makes.
    _core.check_bam(str(input_path))

    if write_bed and output_dir is None:
        raise ValueError("output_dir required when write_bed=True")

    # A blacklist asked for and not there is an error, not "none applied": checked here, not only
    # in the CLI resolvers, because build-pon reaches this through process_sample without them.
    if exclude_regions is not None:
        exclude_regions = Path(exclude_regions)
        require_blacklist_file(exclude_regions)

    # Derive sample name
    if sample_name is None:
        sample_name = input_path.stem.replace(".bam", "").replace(".cram", "")

    # Determine panel mode
    is_panel_mode = target_regions is not None and target_regions.exists()

    # Log extraction start
    logger.info(f"Extracting: {input_path.name}")
    logger.debug(f"  Sample: {sample_name}")
    logger.debug(f"  Params: mapq>={mapq}, len=[{minlen},{maxlen}], k={kmer}")
    logger.debug(
        f"  Filters: skip_dup={skip_duplicates}, proper_pair={require_proper_pair}"
    )

    if is_panel_mode:
        # target_regions is guaranteed non-None when is_panel_mode=True:
        # is_panel_mode = target_regions is not None and target_regions.exists()
        assert target_regions is not None  # narrows Optional[Path] → Path for mypy
        logger.info(f"  Panel mode: off-target GC from {target_regions.name}")

    # Note: exclude_regions is NOT auto-resolved here.
    # The caller (wrapper.py, extract.py) should pass it explicitly.
    # This avoids issues with mismatched chromosome naming in tests.
    if exclude_regions:
        logger.debug(f"  Exclude regions: {exclude_regions.name}")

    # Prepare BED output path
    bed_path = None
    bed_output_arg = None
    if write_bed:
        assert output_dir is not None, "output_dir required when write_bed=True"
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        bed_path = output_dir / f"{sample_name}.bed.gz"
        bed_output_arg = str(bed_path)

    # The blacklist the engine applies, so the record names that one: the file given (refused
    # above if it is not there), or none.
    applied_blacklist = exclude_regions

    # Call Rust extraction engine
    try:
        result = _core.extract_motif.process_bam_parallel(
            str(input_path),
            str(reference),
            mapq,
            minlen,
            maxlen,
            kmer,
            threads,
            bed_output_arg,
            "enable",  # Enable motif counting
            str(applied_blacklist) if applied_blacklist else None,
            str(target_regions) if is_panel_mode else None,
            skip_duplicates,
            require_proper_pair,
            True,  # silent=True (no Rust progress bar)
        )
    except Exception as e:
        logger.error(f"Rust extraction failed: {e}")
        raise RuntimeError(f"Extraction failed: {e}") from e

    # Unpack Rust results
    (
        fragment_count,
        em_counts_raw,
        bpm_counts_raw,
        gc_obs,
        em_counts_on_raw,
        bpm_counts_on_raw,
        gc_obs_on,
        contig_guard,
    ) = result

    # Fragments on contigs the reference lacks (decoys, alts) and failed fetches have no GC and
    # enter no GC model; a wrong reference was already refused by extract.
    contig_guard = dict(contig_guard or {})
    check_reference_contigs(
        contig_guard.get("fragments_on_missing_contig", 0),
        contig_guard.get("gc_fetch_failed", 0),
        fragment_count,
    )

    # em_counts and bpm_counts from Rust are dicts (k-mer -> count)
    # Keep as dicts for compatibility with motif_processor
    em_counts = dict(em_counts_raw) if em_counts_raw else {}
    bpm_counts = dict(bpm_counts_raw) if bpm_counts_raw else {}
    # gc_observations is a dict from Rust: (length_bin, gc_pct) -> count
    # Keep as-is for Rust GC factor computation compatibility
    gc_observations = gc_obs if gc_obs else {}

    # On-target counts (also keep as dicts)
    em_counts_ontarget = dict(em_counts_on_raw) if em_counts_on_raw else {}
    bpm_counts_ontarget = dict(bpm_counts_on_raw) if bpm_counts_on_raw else {}
    gc_observations_ontarget = gc_obs_on if gc_obs_on else {}

    # Compute derived data
    kmer_frequencies = {}
    mds_score = 0.0
    if em_counts:
        # kmer_frequencies is just normalized em_counts
        total_em = sum(em_counts.values())
        if total_em > 0:
            kmer_frequencies = {k: v / total_em for k, v in em_counts.items()}
        mds_score = compute_mds(em_counts)

    elapsed = time.time() - start_time

    # Log results
    logger.info(f"  Extracted {fragment_count:,} fragments ({elapsed:.1f}s)")
    logger.debug(
        f"  Off-target: {sum(em_counts.values()):,} EM, {len(gc_observations):,} GC obs"
    )
    if is_panel_mode:
        logger.debug(f"  On-target: {sum(em_counts_ontarget.values()):,} EM")
    logger.debug(f"  MDS: {mds_score:.4f}")

    return ExtractionResult(
        sample_id=sample_name,
        input_path=input_path,
        fragment_count=fragment_count,
        bed_path=bed_path,
        em_counts=em_counts,
        bpm_counts=bpm_counts,
        gc_observations=gc_observations,
        em_counts_ontarget=em_counts_ontarget,
        bpm_counts_ontarget=bpm_counts_ontarget,
        gc_observations_ontarget=gc_observations_ontarget,
        contig_guard=contig_guard,
        mds_score=mds_score,
        kmer_frequencies=kmer_frequencies,
        is_panel_mode=is_panel_mode,
        extraction_time_seconds=elapsed,
        kmer=kmer,
        target_regions_path=str(target_regions) if target_regions else None,
        mapq=mapq,
        minlen=minlen,
        maxlen=maxlen,
        skip_duplicates=skip_duplicates,
        require_proper_pair=require_proper_pair,
        blacklist_sha256=blacklist_digest(applied_blacklist),
    )


# =============================================================================
# OUTPUT WRITING FUNCTIONS
# =============================================================================


#: The motif stages only a run with targets asks for. A caller that owns the sample's record (run-all,
#: and the PON build for its donors) records them `not_requested` without targets; the motif tool,
#: which owns no record, never does.
ONTARGET_MOTIF_STAGES = ("motif_ontarget", "mds_z_ontarget")


def write_motif_tables(
    result: ExtractionResult,
    output_dir: Path,
    *,
    pon: Optional[Any] = None,
    include_ontarget: bool = True,
    output_format: str,
    compress: bool,
) -> Tuple[Dict[str, Path], Dict[str, Outcome]]:
    """
    Write motif analysis files from extraction result.

    Writes End Motif, Breakpoint Motif, and Motif Diversity Score files
    from the extraction data. If a PON model is provided, computes and
    includes MDS z-score for comparison against healthy baseline.

    Files written (extension determined by output_format):
    - {sample}.EndMotif.tsv/.parquet: End motif k-mer frequencies
    - {sample}.BreakPointMotif.tsv/.parquet: Breakpoint motif frequencies
    - {sample}.MDS.tsv/.parquet: Motif Diversity Score (with z-score if PON)

    For panel mode (when include_ontarget=True and on-target data exists):
    - {sample}.EndMotif.ontarget.tsv/.parquet
    - {sample}.BreakPointMotif.ontarget.tsv/.parquet
    - {sample}.MDS.ontarget.tsv/.parquet

    Args:
        result: ExtractionResult from extract_sample()
        output_dir: Output directory for files
        pon: Optional PonModel for MDS z-score computation
        include_ontarget: Write on-target files for panel mode
        output_format: "tsv", "parquet", or "both" (default: "tsv")
        compress: Gzip TSV output when True (default: False)

    Returns:
        ``(paths, outcomes)``: the dict mapping output type to file path
        ({'edm': Path, 'bpm': Path, 'mds': Path, ...}), and what the motif stage, the MDS
        z-scores and the on-target tables did, for `record_stage_outcomes` (stages ``motif``,
        ``ran`` once its tables are written, and ``mds_z``, and in a panel run
        ``mds_z_ontarget`` and ``motif_ontarget``: without targets the caller says whether they
        were requested, which only run-all does). A z-score that fails
        is logged and the tables are still written, so the outcome is the only place a caller
        can learn of it.

    Example:
        >>> result = extract_sample(bam, ref)
        >>> outputs, _ = write_motif_tables(
        ...     result, Path("./output"), output_format="parquet", compress=False
        ... )
        >>> print(f"MDS file: {outputs['mds']}")
    """
    from .motif_processor import process_motif_outputs

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    sample = result.sample_id
    outputs = {}

    # Output base paths (write_table adds the correct extension)
    # The TSV one under `both`, as before: the paths returned are the ones a caller reads back.
    ext = table_extensions(output_format=output_format, compress=compress)[-1]
    edm_base = output_dir / f"{sample}.EndMotif"
    bpm_base = output_dir / f"{sample}.BreakPointMotif"
    mds_base = output_dir / f"{sample}.MDS"
    # IMPORTANT: Do NOT use .with_suffix(ext) — compound names like "EndMotif"
    # would have ".EndMotif" replaced, giving "P-XXX.tsv" instead of "P-XXX.EndMotif.tsv".
    edm_output = edm_base.parent / (edm_base.name + ext)
    bpm_output = bpm_base.parent / (bpm_base.name + ext)
    mds_output = mds_base.parent / (mds_base.name + ext)

    logger.info(f"Writing motif outputs for {sample}")

    # Write off-target (primary) motif files
    total_em, total_bpm, mds = process_motif_outputs(
        em_counts=result.em_counts,
        bpm_counts=result.bpm_counts,
        edm_output=edm_base,
        bpm_output=bpm_base,
        mds_output=mds_base,
        sample_name=sample,
        kmer=result.kmer,
        include_headers=True,
        output_format=output_format,
        compress=compress,
    )

    outputs["edm"] = edm_output
    outputs["bpm"] = bpm_output
    outputs["mds"] = mds_output

    logger.debug(f"  Off-target: {total_em:,} EM, {total_bpm:,} BPM, MDS={mds:.4f}")

    # Compute MDS z-score if PON provided
    outcomes: Dict[str, Outcome] = {
        "motif": Outcome("ran"),
        "mds_z": Outcome("not_requested"),
    }
    # The on-target z-score is a column of `MDS.ontarget`, which only a panel run writes: without
    # targets this records nothing for it, as for `motif_ontarget` below.
    if result.is_panel_mode:
        outcomes["mds_z_ontarget"] = Outcome("not_requested")
    if pon is not None and not getattr(pon, "mds_baseline", None):
        outcomes["mds_z"] = Outcome("unavailable")  # a BED-built PON has none
    elif pon is not None and mds is None:
        outcomes["mds_z"] = Outcome("unavailable")
    elif pon is not None:
        # Append z-score to MDS file (read output, add column, re-write to base)
        try:
            mds_z = (mds - pon.mds_baseline.mds_mean) / max(
                pon.mds_baseline.mds_std, 1e-10
            )
            logger.debug(f"  MDS z-score: {mds_z:.3f}")
            # Exact: `ext` is the extension this run wrote. `read_table` is Parquet-first, so a
            # TSV run beside an earlier run's `.MDS.parquet` read that file and, finding its
            # `mds_z`, skipped the append: the fresh TSV shipped with no z-score.
            mds_df = read_exact_table(mds_output)
            if mds_df is None:
                raise OSError(
                    f"could not read {mds_output.name} to append the MDS z-score"
                )
            mds_df["mds_z"] = mds_z
            write_table(
                mds_df,
                mds_base,
                output_format=output_format,
                compress=compress,
            )
            logger.debug(f"  Appended mds_z={mds_z:.3f} to {mds_output.name}")
            outcomes["mds_z"] = Outcome("ran")
        except Exception as e:
            logger.warning(f"  Could not add MDS z-score: {e}")
            outcomes["mds_z"] = Outcome.failed(e)

    # Write on-target motif files (panel mode)
    if include_ontarget and result.is_panel_mode and pon is not None:
        # Asked for; `ran` below if it gets there. No on-target fragments, or no baseline,
        # means there was nothing to score.
        outcomes["mds_z_ontarget"] = Outcome("unavailable")
    # The on-target tables are this run's or absent (#143): with no on-target fragment, an
    # earlier run's are removed and the record says why. Without targets none was asked for, and
    # this records nothing: run-all says which stages were not requested, a single tool never
    # does. A caller that asks for none in panel mode (a PON build's donors) records nothing.
    if (
        result.is_panel_mode
        and include_ontarget
        and sum(result.em_counts_ontarget.values()) == 0
    ):
        from krewlyzer.validate.contract import STAGE_TABLES, STAGE_UNAVAILABLE

        drop_tables(
            output_dir,
            sample,
            [
                strip_table_extension(suffix.lstrip("."))
                for suffix in STAGE_TABLES["motif_ontarget"]
            ],
            STAGE_UNAVAILABLE["motif_ontarget"],
        )
        outcomes["motif_ontarget"] = Outcome("unavailable")
    if (
        include_ontarget
        and result.is_panel_mode
        and sum(result.em_counts_ontarget.values()) > 0
    ):
        edm_on_base = output_dir / f"{sample}.EndMotif.ontarget"
        bpm_on_base = output_dir / f"{sample}.BreakPointMotif.ontarget"
        mds_on_base = output_dir / f"{sample}.MDS.ontarget"

        total_em_on, total_bpm_on, mds_on_val = process_motif_outputs(
            em_counts=result.em_counts_ontarget,
            bpm_counts=result.bpm_counts_ontarget,
            edm_output=edm_on_base,
            bpm_output=bpm_on_base,
            mds_output=mds_on_base,
            sample_name=sample,
            kmer=result.kmer,
            include_headers=True,
            output_format=output_format,
            compress=compress,
        )

        # See compound-extension note above (L495-497)
        outputs["edm_ontarget"] = edm_on_base.parent / (edm_on_base.name + ext)
        outputs["bpm_ontarget"] = bpm_on_base.parent / (bpm_on_base.name + ext)
        outputs["mds_ontarget"] = mds_on_base.parent / (mds_on_base.name + ext)

        logger.debug(
            f"  On-target: {total_em_on:,} EM, {total_bpm_on:,} BPM, MDS={mds_on_val:.4f}"
        )
        outcomes["motif_ontarget"] = Outcome("ran")

        # Compute on-target MDS z-score if PON provided
        # Uses mds_baseline_ontarget if available, falls back to genome-wide mds_baseline
        if pon and mds_on_val is not None:
            mds_bl = None
            bl_name = "none"
            if hasattr(pon, "mds_baseline_ontarget") and pon.mds_baseline_ontarget:
                mds_bl = pon.mds_baseline_ontarget
                bl_name = "ontarget"
            elif hasattr(pon, "mds_baseline") and pon.mds_baseline:
                mds_bl = pon.mds_baseline
                bl_name = "genome-wide (fallback)"

            if mds_bl:
                # Append z-score to on-target MDS file
                mds_on_output = mds_on_base.parent / (mds_on_base.name + ext)
                try:
                    mds_z_on = (mds_on_val - mds_bl.mds_mean) / max(
                        mds_bl.mds_std, 1e-10
                    )
                    logger.debug(
                        f"  MDS on-target z-score: {mds_z_on:.3f} (baseline: {bl_name})"
                    )
                    # Exact: `ext` is the extension this run actually wrote, so
                    # resolving could pick a sibling from an earlier run.
                    mds_on_df = read_exact_table(mds_on_output)
                    if mds_on_df is None:
                        raise OSError(
                            f"could not read {mds_on_output.name} to append the "
                            "on-target MDS z-score"
                        )
                    mds_on_df["mds_z"] = mds_z_on
                    write_table(
                        mds_on_df,
                        mds_on_base,
                        output_format=output_format,
                        compress=compress,
                    )
                    logger.debug(
                        f"  Appended mds_z={mds_z_on:.3f} to {mds_on_output.name}"
                    )
                    outcomes["mds_z_ontarget"] = Outcome("ran")
                except Exception as e:
                    logger.warning(f"  Could not add on-target MDS z-score: {e}")
                    outcomes["mds_z_ontarget"] = Outcome.failed(e)

    # Write 1-mer End Motif (Jagged Index / C-end fraction)
    from .motif_processor import write_end_motif_1mer

    edm_1mer_base = output_dir / f"{sample}.EndMotif1mer"
    c_end_metrics = write_end_motif_1mer(
        em_counts=result.em_counts,
        output_path=edm_1mer_base,
        sample_name=sample,
        include_header=True,
        output_format=output_format,
        compress=compress,
    )
    outputs["edm_1mer"] = edm_1mer_base.parent / (edm_1mer_base.name + ext)
    logger.debug(f"  C-end fraction: {c_end_metrics['c_fraction']:.4f}")

    # Per-motif z-scores against the PON's k-mer baseline.
    #
    # 625 k-mer means and sigmas were built into every PON and read by nothing;
    # EndMotif shipped Motif and Frequency alone, so a shift in one motif was
    # invisible unless it moved the whole-sample MDS enough to notice. Applied
    # here so `run-all` and the standalone `motif` command behave the same
    # (invariant #6).
    if pon is not None:
        from .motif_pon import apply_motif_pon

        # Each table against its own baseline. Until 0.9.0 all four used
        # `mds_baseline` -- an end-motif, genome-wide block -- so three of them
        # were scored against the wrong distribution.
        #
        # Breakpoint motifs are not end motifs: an end motif is the 4-mer at
        # the fragment's 5' terminus, a breakpoint motif spans the cut site and
        # includes reference bases not in the fragment. The two correlate 0.696
        # on one sample, and `BreakPointMotif` came out at median |z| 5.85
        # (XS1) and 11.25 (XS2) where a correct baseline gives ~0.67.
        #
        # `mds_baseline_ontarget` already existed and was already used for the
        # whole-sample MDS z -- just not for the per-motif frequencies.
        for key, baseline_attr in (
            ("edm", "mds_baseline"),
            ("bpm", "breakpoint_motif_baseline"),
            ("edm_ontarget", "mds_baseline_ontarget"),
            ("bpm_ontarget", "breakpoint_motif_baseline_ontarget"),
        ):
            path = outputs.get(key)
            if path is None:
                continue
            apply_motif_pon(
                path,
                pon,
                output_base=Path(strip_table_extension(str(path))),
                output_format=output_format,
                compress=compress,
                baseline_attr=baseline_attr,
            )

    logger.info(f"  Wrote {len(outputs)} motif files")
    return outputs, outcomes


def write_extraction_outputs(
    result: ExtractionResult,
    output_dir: Path,
    *,
    genome: str = "hg19",
    assay: Optional[str] = None,
    compute_gc_factors: bool = True,
    output_format: str = "tsv",  # "tsv" | "parquet" | "both"
    compress: bool = False,  # Gzip TSV when True
    settings_from: Optional[Path] = None,
) -> Dict[str, Path]:
    """
    Write extraction outputs (BED index, metadata, GC factors).

    The one writer of what an extraction leaves beside its BED, for every path that extracts:
    run-all, `extract` and the PON build (`process_sample`). The tools reading the folder, and
    `build-pon --from-outputs` reading a kept cache, judge the BED by this record, so a path that
    skipped it left a folder they refused, or one they judged by an earlier extraction's record.

    After extract_sample() writes the BED.gz file, this function:
    - Creates tabix index for the BED.gz
    - Writes the sample's record, `{sample}.metadata.*`
    - Computes and writes GC correction factors, off-target and, for a panel, on-target

    Files written:
    - {sample}.bed.gz.tbi: Tabix index (for random access)
    - {sample}.metadata.{tsv,tsv.gz,parquet}: The record: the filters the extraction applied,
      whether an off-target GC factor table was written, and the tables the sample's features
      correct with (`gc_factors_*`, `gc_correction_applied_*`), which every later tool holds to
    - {sample}.correction_factors.{parquet,tsv.gz,tsv}: off-target GC correction factors, when
      any length bin could be fitted
    - {sample}.correction_factors.ontarget.{parquet,tsv.gz,tsv}: on-target ones, for a panel

    Args:
        result: ExtractionResult from extract_sample()
        output_dir: Output directory
        genome: Genome build for asset resolution
        assay: Assay code for metadata
        compute_gc_factors: Whether to compute GC correction (default: True)
        settings_from: The folder whose record this one replaces, for the settings it carries
            over (default ``output_dir``). `extract_to_folder` writes into a staging folder and
            passes the sample's folder here

    Returns:
        Dict mapping output type to file path, naming a factor table only when one was written:
        {'tbi': Path, 'metadata': Path, 'gc_factors': Path, 'gc_factors_ontarget': Path}

    Raises:
        ValueError: If result.bed_path is None, or the genome is not one krewlyzer has assets
            for
        FileNotFoundError: If the GC reference is missing, or a Git LFS pointer
            (`require_gc_reference`)
        OSError, RuntimeError: If the index or a GC factor table cannot be written, or Rust
            cannot read the GC reference (`write_gc_factor_table`)
    """
    if result.bed_path is None:
        raise ValueError("ExtractionResult has no bed_path - was write_bed=False?")
    unrecorded = [
        f
        for f in (
            "mapq",
            "minlen",
            "maxlen",
            "skip_duplicates",
            "require_proper_pair",
            "blacklist_sha256",
        )
        if getattr(result, f) is None
    ]
    if unrecorded:
        # Recording a default for a filter nobody reported is how every record said 20/65/1000.
        raise ValueError(
            f"ExtractionResult does not say which filters it used: {unrecorded}"
        )

    output_dir = Path(output_dir)
    sample = result.sample_id
    outputs = {}

    logger.info(f"Writing extraction outputs for {sample}")

    # Index BED.gz with tabix. An index that cannot be written (a full disk) fails the extraction,
    # as a factor table does: warned about, it left a rerun that exited 0 with no index.
    if result.bed_path.exists():
        import pysam

        pysam.tabix_index(str(result.bed_path), preset="bed", force=True)
        tbi_path = result.bed_path.with_suffix(".gz.tbi")
        outputs["tbi"] = tbi_path
        logger.debug(f"  Created tabix index: {tbi_path.name}")

    # Write metadata as flat TSV/Parquet row (replaces legacy .metadata.json)
    # Using a flat dict so write_table can produce TSV or Parquet at source
    meta_base = output_dir / f"{sample}.metadata"
    meta_flat = {
        "sample_id": sample,
        "total_fragments": result.fragment_count,
        "genome": genome,
        "assay": str(assay or ""),
        "panel_mode": result.is_panel_mode,
        "target_regions": str(result.target_regions_path or ""),
        # By content too: another BED of the same name is another configuration (#143).
        "target_regions_sha256": target_regions_digest(
            Path(result.target_regions_path) if result.target_regions_path else None
        ),
        "extraction_time_seconds": round(result.extraction_time_seconds, 2),
        "mds_score": round(result.mds_score, 6),
        "filters_mapq": result.mapq,
        "filters_min_length": result.minlen,
        "filters_max_length": result.maxlen,
        "filters_skip_duplicates": bool(result.skip_duplicates),
        "filters_require_proper_pair": bool(result.require_proper_pair),
        "filters_blacklist_sha256": result.blacklist_sha256,
        "gc_correction_computed": False,  # True below only if a table was written
        "fragments_on_missing_contig": int(
            result.contig_guard.get("fragments_on_missing_contig", 0)
        ),
        "gc_fetch_failed": int(result.contig_guard.get("gc_fetch_failed", 0)),
        "timestamp": datetime.now().isoformat(),
        # Which code made the folder: a folder extracted from a BED holds this record alone, and
        # build-pon reads its donors' code from it (#99).
        **identity_fields(),
        # What this folder's tables are written in, so a rerun in another format is refused.
        TABLE_FORMATS: table_formats(output_format=output_format, compress=compress),
    }

    # Compute GC correction factors. The record and `outputs` say a table exists only when one
    # was written (`write_gc_factor_table`).
    if compute_gc_factors and write_gc_factor_table(
        result.gc_observations,
        genome,
        output_dir,
        sample,
        "off_target",
        output_format=output_format,
        compress=compress,
    ):
        outputs["gc_factors"] = factor_table_path(output_dir, sample, "off_target")
        meta_flat["gc_correction_computed"] = True
    # A panel's on-target features (gene FSC, panel WPS, mFSD) correct with their own table.
    if (
        compute_gc_factors
        and result.is_panel_mode
        and write_gc_factor_table(
            result.gc_observations_ontarget,
            genome,
            output_dir,
            sample,
            "on_target",
            output_format=output_format,
            compress=compress,
        )
    ):
        outputs["gc_factors_ontarget"] = factor_table_path(
            output_dir, sample, "on_target"
        )

    # The record is rewritten from scratch, but a setting extraction does not decide (run-all's E1
    # aggregation) is the folder's, not this run's. Carried over for run-all re-extracting a deleted
    # BED: until it stamps its own, a rerun with the other value is still refused.
    from .output_provenance import recorded_settings

    for name, value in recorded_settings(
        Path(settings_from) if settings_from is not None else output_dir,
        sample,
        output_format=output_format,
        compress=compress,
    ).items():
        meta_flat.setdefault(name, value)

    # Write metadata (after GC compute so gc_correction_computed is accurate)
    # TSV/Parquet only — consistent with all other feature outputs.
    write_table(
        pd.DataFrame([meta_flat]),
        meta_base,
        output_format=output_format,
        compress=compress,
    )
    # The GC tables this sample's features correct with, found as every tool finds them, and
    # recorded before any feature exists: a tool that would correct otherwise stops
    # (`refuse_a_different_gc_choice`). The first tool to reach the record used to write them, and
    # every later one kept its choice whatever it did itself. Found once the record above is
    # written: the off-target lookup reads this extraction's `gc_correction_computed`, not that of
    # a record this one replaced.
    gc_off, gc_on = resolve_feature_gc_tables(
        result.bed_path,
        gc_correct=compute_gc_factors,
        panel_mode=bool(result.is_panel_mode),
    )
    meta_flat.update(gc_fields({"off_target": gc_off, "on_target": gc_on}))
    write_table(
        pd.DataFrame([meta_flat]),
        meta_base,
        output_format=output_format,
        compress=compress,
    )
    # Return path to the primary tabular metadata file (TSV unless parquet-only).
    # Use parent/(name+ext) to avoid Python's with_suffix() compound-extension bug:
    # Path('panel.metadata').with_suffix('.tsv') → 'panel.tsv' (replaces 'metadata').
    meta_ext = (
        ".parquet"
        if output_format == "parquet"
        else (".tsv.gz" if compress else ".tsv")
    )
    outputs["metadata"] = meta_base.parent / (meta_base.name + meta_ext)
    logger.debug(f"  Wrote metadata: {outputs['metadata'].name}")

    logger.info(f"  Wrote {len(outputs)} extraction outputs")
    return outputs


def extract_to_folder(
    input_path: Path,
    reference: Path,
    output_dir: Path,
    sample_name: str,
    *,
    mapq: int = 20,
    minlen: int = 65,
    maxlen: int = 1000,
    kmer: int = 4,
    threads: int = 4,
    skip_duplicates: bool = True,
    require_proper_pair: bool = True,
    target_regions: Optional[Path] = None,
    exclude_regions: Optional[Path] = None,
    genome: str = "hg19",
    assay: Optional[str] = None,
    compute_gc_factors: bool = True,
    output_format: str,
    compress: bool,
) -> Tuple[ExtractionResult, Dict[str, Path]]:
    """Extract a BAM into a sample's folder: its BED, index, GC factor tables and record, or none.

    The one way extract, run-all and the PON build put an extraction in a folder. The four are one
    set: the record vouches for the BED's filters and for the tables fitted on it, and run-all
    reuses the BED on the record's word. They were written in place, one after another, and the
    earlier run's tables were removed before the engine read anything, so a rerun that failed (a
    damaged BAM, a refused region BED, a full disk) left the earlier BED and record without their
    tables, or a new or cut-short BED under the earlier record. run-all then reused that BED and
    corrected nothing.

    So everything is written into a staging folder inside ``output_dir`` (`extract_sample`, then
    `write_extraction_outputs`, carrying the settings over from the folder's own record) and moved
    in only once all of it is written (`_move_extraction_in`). A failure before then leaves the
    folder as it was. The staging folder is removed however Python stops the run, an error or an
    interrupt, and a warning names it if it cannot be. A process ended by a signal (a scheduler's
    time limit or cancellation, `kill`) runs no Python on its way out and leaves it behind;
    nothing reads it, and the next extraction of the sample into the folder names it in a warning
    rather than removing it, since another may still be writing it. While the new BED is staged
    the earlier one is still there, so the folder briefly needs room for both.

    Arguments are `extract_sample`'s and `write_extraction_outputs`'. Returns the result, its
    ``bed_path`` in ``output_dir``, and what `write_extraction_outputs` wrote, by its names in
    ``output_dir`` (a GC factor table by `factor_table_path`'s, whose extension the writer sets).
    """
    # A GC reference that cannot be used fails the extraction. Checked here, before the pass over
    # the BAM, and not only where the factors are fitted, after the whole pass.
    if compute_gc_factors:
        require_gc_reference(genome)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stale = sorted(
        p.name
        for p in output_dir.iterdir()
        if p.name.startswith(f".{sample_name}.extracting.")
    )
    if stale:
        logger.warning(
            f"{output_dir.name}/ holds {len(stale)} staging folder(s) of an extraction of "
            f"{sample_name} that was stopped, or is still running: {', '.join(stale)}. Nothing "
            "reads them; once no extraction is running into this folder, they can be deleted"
        )
    stage = Path(tempfile.mkdtemp(prefix=f".{sample_name}.extracting.", dir=output_dir))
    try:
        result = extract_sample(
            input_path,
            reference,
            mapq=mapq,
            minlen=minlen,
            maxlen=maxlen,
            kmer=kmer,
            threads=threads,
            skip_duplicates=skip_duplicates,
            require_proper_pair=require_proper_pair,
            target_regions=target_regions,
            exclude_regions=exclude_regions,
            write_bed=True,
            output_dir=stage,
            sample_name=sample_name,
            genome=genome,
        )
        written = write_extraction_outputs(
            result,
            stage,
            genome=genome,
            assay=assay,
            compute_gc_factors=compute_gc_factors,
            output_format=output_format,
            compress=compress,
            settings_from=output_dir,
        )
        _move_extraction_in(stage, output_dir, sample_name)
    finally:
        shutil.rmtree(stage, ignore_errors=True)
        if stage.exists():
            logger.warning(
                f"Could not remove the staging folder {stage.name} in {output_dir.name}/; "
                "nothing reads it, and it can be deleted"
            )
    result.bed_path = output_dir / f"{sample_name}.bed.gz"
    return result, {kind: output_dir / path.name for kind, path in written.items()}


def _move_extraction_in(stage: Path, output_dir: Path, sample: str) -> None:
    """Replace the folder's extraction with the staged one: the earlier record first, the new last.

    Every staged file moves in by `os.replace`, a rename within the folder, so each file is whole.
    The set is not: the moves happen one at a time. So the earlier record, in every format, is
    removed before anything moves, and the new record's copies move in after everything else: a
    copy of the record is in the folder only once every other file of its run is. If a move fails
    before the first copy, the folder holds no record and whatever of either extraction was moved
    or left: downstream finds no completion marker, run-all extracts the BED again or refuses a
    folder holding feature tables, and the error says a fresh folder is what works. No record
    vouches for the mixture. If one fails between copies (`--output-format both`), the new set is
    whole and the error names the copies that are in. If a copy of the earlier record cannot be
    removed, nothing has moved, and the error names the copies left: a record left only as TSV,
    which downstream does not read, is not a whole one. An interrupt anywhere in here leaves the
    same states, so its message is logged as an error before the interrupt goes on.

    The earlier run's GC factor tables and index go too, whether or not this run wrote its own
    (`remove_factor_tables`): a table belongs to the BED it was fitted on, so a run that fits none,
    or writes another format, must not leave the earlier run's beside its own BED.

    So do the earlier run's feature tables (`feature_tables`), with its record and before anything
    moves: each was made from the BED this one replaces. Only run-all replaces an extraction beside
    them (`extract` refuses to, `refuse_to_replace_a_later_record`), and it writes its own after.
    A rerun stopped in between (a time limit, a preempted node) left them under the new record,
    which names this run's code: downstream read them as this code's, a single tool at this commit
    was admitted beside them, and a later run-all reused their motif tables once a tool had stamped
    the record (#99). UXM's table reads the BAM, not the BED, so it stays only when the record this
    replaces names this run's code (`uxm_tables_of_other_code`): with no record, nothing says whose
    it is. It goes first, before that record: a rerun stopped after the record went left nothing
    to say the table was another code's, and its retry kept it under its own.
    """
    uxm, other_code = uxm_tables_of_other_code(output_dir, sample)
    staged = sorted(stage.iterdir())
    records = [p for p in staged if p.name.startswith(f"{sample}.metadata.")]
    copies = [f"{sample}.metadata{ext}" for ext in TABLE_EXTENSIONS]
    had_record = any((output_dir / name).exists() for name in copies)
    cleared = False
    try:
        other_codes = remove_earlier_tables(
            [output_dir / name for name in uxm],
            f"which no record shows this run's code made ({other_code})",
        )
        if other_codes:
            logger.warning(
                f"{sample}: removed the earlier run's "
                + ", ".join(p.name for p in other_codes)
                + f", which no record shows this run's code made ({other_code})"
            )
        for name in copies:
            (output_dir / name).unlink(missing_ok=True)
        cleared = True
        earlier = remove_earlier_tables(
            [output_dir / name for name in feature_tables(output_dir, sample)],
            "which the earlier run made from the BED this extraction replaces",
        )
        if earlier:
            logger.warning(
                f"{sample}: removed the earlier run's {len(earlier)} table(s), made from the BED "
                "this extraction replaces: " + ", ".join(p.name for p in earlier)
            )
        remove_factor_tables(output_dir, sample)
        (output_dir / f"{sample}.bed.gz.tbi").unlink(missing_ok=True)
        for path in [p for p in staged if p not in records] + records:
            os.replace(path, output_dir / path.name)
    except BaseException as e:
        failure = (
            f"{sample}'s extraction could not be moved into {output_dir.name}/ "
            f"({str(e) or type(e).__name__}): "
            + _what_a_failed_move_left(output_dir, copies, records, cleared, had_record)
        )
        if isinstance(e, Exception):
            raise RuntimeError(failure) from e
        logger.error(failure)
        raise
    logger.info(f"  Moved {len(staged)} extraction outputs into {output_dir.name}/")


def _what_a_failed_move_left(
    output_dir: Path, copies: list, records: list, cleared: bool, had_record: bool
) -> str:
    """What `_move_extraction_in` left when it stopped, read from the folder: an interrupt can land
    between a move and any note of it. ``cleared`` says every copy of the earlier record was
    removed; until it was, nothing had moved. ``had_record`` says the folder held one before.
    """
    present = [name for name in copies if (output_dir / name).exists()]
    if not present:
        before = (
            "the earlier extraction's record was removed before anything moved, so the folder now"
            if had_record
            else "the folder held no record before this run, and it still"
        )
        return (
            f"{before} holds no record: nothing in it vouches for the files left there. Run again "
            "into a fresh output folder, or remove this one."
        )
    if not cleared:
        return (
            "nothing of this run was moved in, and the earlier extraction's record is left as "
            f"{', '.join(present)}, beside the rest of its files; a copy of it in another format "
            "may be gone. Run the same command again."
        )
    if all(p.name in present for p in records):
        return "every file of this run was moved in."
    return (
        f"every other file was moved in, but its record only as {', '.join(present)}. Run the "
        "same command again to write the rest."
    )


# =============================================================================
# HIGH-LEVEL ORCHESTRATOR (BACKWARD COMPATIBLE)
# =============================================================================


def process_sample(
    input_path: Path,
    output_dir: Path,
    sample_name: str,
    *,
    reference: Optional[Path] = None,
    params: Optional[SampleParams] = None,
    target_regions: Optional[Path] = None,
    # Feature toggles
    enable_fsc: bool = True,
    enable_fsr: bool = True,
    enable_fsd: bool = True,
    enable_wps: bool = True,
    enable_ocf: bool = True,
    enable_tfbs: bool = True,
    enable_atac: bool = True,
    # PON mode (skip normalization, return raw data)
    pon_mode: bool = False,
    pon_model: Optional[Path] = None,
    assay: Optional[str] = None,
    temp_dir: Optional[Path] = None,
    # Output format of every table: extraction's record and factor tables, and the features
    output_format: str,
    compress: bool,
    write_motif_files: bool = False,
) -> SampleOutputs:
    """
    Process a single sample through full feature extraction pipeline.

    This is the high-level orchestrator that combines extraction with
    all feature extraction. It is used by pon/build.py (build-pon), once per donor.

    From a BAM it writes the BED and what run-all and `extract` write beside it (the record, the
    GC factor tables and the index) by their writer, `extract_to_folder`, then the features. A BED input
    is not extracted: the record its extraction wrote beside it is adopted into the folder first
    (`adopt_extraction_record`), then the features.

    To extract alone into a sample's folder, use `extract_to_folder`. `extract_sample` writes a
    BED in place and removes no earlier factor table, so it suits a folder of its own, not one an
    earlier extraction wrote.

    Args:
        input_path: BAM, CRAM, or BED.gz file
        output_dir: Output directory for feature files
        sample_name: Sample identifier
        reference: Reference FASTA (required for BAM/CRAM)
        params: Extraction parameters (defaults used if None)
        target_regions: Panel target BED for on/off-target split
        enable_*: Feature toggles
        pon_mode: Skip PON normalization (for PON building)
        pon_model: PON model for normalization (ignored if pon_mode=True)
        assay: Assay code for panel-specific assets
        temp_dir: Temporary directory (unused, for compatibility)

    Returns:
        SampleOutputs with all results

    Raises:
        ValueError: If reference is required but not provided, or a BED input's record has no row
        FileNotFoundError: If input file doesn't exist, or a BED input has no record beside it
    """
    params = params or SampleParams()

    input_path = Path(input_path)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    # Detect input type
    is_bam = str(input_path).lower().endswith((".bam", ".cram"))

    # Initialize outputs
    outputs = SampleOutputs(sample_id=sample_name, bed_path=input_path)
    #: What the motif stages did, for the donor's record (`write_motif_files` only).
    motif_outcomes: Dict[str, Outcome] = {}

    # Short sample ID for logging (first 20 chars)
    short_id = sample_name[:20] + "..." if len(sample_name) > 20 else sample_name

    # Import resource utils for memory tracking
    from .resource_utils import get_current_memory_gb

    # Track timing and memory
    phase_start = time.time()
    start_mem = get_current_memory_gb()

    logger.info(f"Processing sample: {sample_name}")
    logger.debug(f"Input: {input_path} ({'BAM/CRAM' if is_bam else 'BED.gz'})")

    # === Phase 1: Extract from BAM if needed ===
    if is_bam:
        if reference is None:
            raise ValueError("Reference FASTA required for BAM/CRAM input")

        # The BED and what extraction writes beside it -- the record, the GC factor tables and the
        # index -- by the writer run-all and `extract` use, all or none. `run_features` below
        # stamps this record, and `build-pon --from-outputs` judges a kept cache's donor by it.
        # Without it every donor was refused as written before the GC-lookup fix, or an earlier
        # extraction's record in the folder was stamped and disowned the tables written here.
        result, _ = extract_to_folder(
            input_path,
            reference,
            output_dir,
            sample_name,
            mapq=params.mapq,
            minlen=params.minlen,
            maxlen=params.maxlen,
            kmer=params.kmer,
            threads=params.threads,
            skip_duplicates=params.skip_duplicates,
            require_proper_pair=params.require_proper_pair,
            target_regions=target_regions,
            exclude_regions=params.exclude_regions,
            genome=params.genome,
            assay=assay,
            output_format=output_format,
            compress=compress,
        )

        # Transfer to SampleOutputs — result fields come from Rust PyO3 ExtractionResult
        # bed_path is always set when write_bed=True (asserted); None would indicate a Rust bug.
        assert (
            result.bed_path is not None
        ), "Rust did not return bed_path despite write_bed=True"
        outputs.bed_path = result.bed_path
        outputs.fragment_count = result.fragment_count
        outputs.em_counts = result.em_counts
        outputs.bpm_counts = result.bpm_counts
        outputs.gc_observations = result.gc_observations
        outputs.em_counts_ontarget = result.em_counts_ontarget
        outputs.bpm_counts_ontarget = result.bpm_counts_ontarget
        outputs.gc_observations_ontarget = result.gc_observations_ontarget
        outputs.mds_counts = result.kmer_frequencies
        outputs.mds_score = result.mds_score

        # Write the motif tables, when asked.
        #
        # This has to live here: `write_motif_tables` takes an
        # `ExtractionResult`, which is live at this point and never returned,
        # so no caller can do it afterwards. `run-all` calls it itself and
        # `build-pon` did not, which is why a `--keep-sample-outputs` cache has
        # no `EndMotif` or `MDS` table even though the same k-mer counts reach
        # the model through memory two lines above.
        #
        # That gap made the cache unreadable by `--from-outputs`: today's
        # builds are correct, but re-aggregating one after an aggregation fix
        # -- the whole point of that route -- was impossible without re-reading
        # every BAM.
        #
        # Default False so `run-all` keeps writing them at its own call site
        # and nothing is written twice.
        #
        # Their outcomes go into the donor's record, as run-all's do:
        # `--from-outputs` reads the on-target tables only through it.
        if write_motif_files:
            try:
                written, motif_outcomes = write_motif_tables(
                    result,
                    output_dir,
                    include_ontarget=result.is_panel_mode,
                    output_format=output_format,
                    compress=compress,
                )
                logger.debug(
                    f"[{short_id}] wrote motif tables: " f"{', '.join(sorted(written))}"
                )
            except Exception as exc:
                # Loud, and recorded: the donor's record says its motif stages failed, so the
                # PON leaves it out of the motif baselines with that reason, by either route,
                # and the tables the write left are removed rather than read as this run's.
                # By the error's class: its message can hold the path of a folder named for
                # the patient (--verbose shows it).
                from krewlyzer.pon.from_outputs import error_class
                from krewlyzer.validate.contract import STAGE_TABLES

                logger.error(
                    f"[{short_id}] failed to write motif tables "
                    f"({error_class(exc)}). The donor is left out of the motif baselines."
                )
                logger.debug(f"[{short_id}] motif tables: traceback", exc_info=exc)
                motif_outcomes = {"motif": Outcome.failed(exc)}
                if result.is_panel_mode:
                    motif_outcomes["motif_ontarget"] = Outcome.failed(exc)
                drop_tables(
                    output_dir,
                    sample_name,
                    [
                        strip_table_extension(suffix.lstrip("."))
                        for stage in motif_outcomes
                        for suffix in STAGE_TABLES[stage]
                    ],
                    f"writing them failed ({error_class(exc)})",
                )
            if not result.is_panel_mode:
                for stage in ONTARGET_MOTIF_STAGES:
                    motif_outcomes.setdefault(stage, Outcome("not_requested"))

        # Log checkpoint after extraction
        elapsed = time.time() - phase_start
        current_mem = get_current_memory_gb()
        logger.info(
            f"[{short_id}] +{elapsed:.0f}s | Extract done | {result.fragment_count:,} frags | Mem: {current_mem:.1f}GB"
        )
    else:
        outputs.bed_path = input_path
        # The record of the extraction that wrote this BED, as this donor's: `run_features` stamps
        # it and records the stages it ran, as for a BAM extracted above, and so does the PON
        # build's region-mds step. Without it, nothing in the folder said what this run did.
        adopt_extraction_record(
            input_path,
            output_dir,
            sample_name,
            output_format=output_format,
            compress=compress,
        )
        # No extraction result, so no motif table can be written from a BED, and the record says
        # why (`STAGE_UNAVAILABLE["motif"]`): `--from-outputs` reads the donor's folder by it.
        if write_motif_files:
            unwritten = Outcome("unavailable" if target_regions else "not_requested")
            motif_outcomes = {
                "motif": Outcome("unavailable"),
                **{stage: unwritten for stage in ONTARGET_MOTIF_STAGES},
            }
        logger.info("Using pre-extracted BED.gz")

    # === Phase 2: Run feature extraction ===
    # Log checkpoint before features
    elapsed = time.time() - phase_start
    current_mem = get_current_memory_gb()
    logger.info(f"[{short_id}] +{elapsed:.0f}s | GC done | Mem: {current_mem:.1f}GB")
    logger.info("Running feature extraction...")

    feature_outputs = run_features(
        bed_path=outputs.bed_path,
        output_dir=output_dir,
        sample_name=sample_name,
        owns_sample_record=True,  # the PON build writes the whole sample
        genome=params.genome,
        enable_fsc=enable_fsc,
        enable_fsr=enable_fsr,
        enable_fsd=enable_fsd,
        enable_wps=enable_wps,
        enable_ocf=enable_ocf,
        enable_tfbs=enable_tfbs,
        enable_atac=enable_atac,
        target_regions=target_regions,
        assay=assay,
        pon_model=None if pon_mode else pon_model,
        fsc_bins=params.bin_file,
        fsd_arms=params.arms_file,
        wps_anchors=params.wps_anchors,
        wps_background=params.wps_background,
        ocf_regions=params.ocf_regions,
        threads=params.threads,
        output_format=output_format,
        compress=compress,
    )

    outputs.feature_outputs = feature_outputs
    # After `run_features`, which records this donor's other stages in the same record.
    record_stage_outcomes(
        output_dir,
        sample_name,
        motif_outcomes,
        output_format=output_format,
        compress=compress,
    )

    # A donor whose GC factors were not found would enter the baseline uncorrected, and corrected
    # samples would be scored against it. Refuse it here, before any of its features are kept.
    gc_weighted = any(
        (
            enable_fsc,
            enable_fsr,
            enable_fsd,
            enable_wps,
            enable_ocf,
            enable_tfbs,
            enable_atac,
        )
    )
    if pon_mode and gc_weighted and feature_outputs.gc_factors_choice is not None:
        require_gc_for_pon(
            feature_outputs.gc_factors_choice, panel_mode=feature_outputs.panel_mode
        )

    # === Phase 3: Extract TFBS/ATAC entropy data for PON building ===
    # The tables this run just wrote, read back from the files written in this run's format
    # (`written_table`: `FeatureOutputs` names each by its `.tsv`). One that cannot be read, or
    # gives no label and entropy, fails the sample by the file's name: it was logged (on target,
    # not even that) and left out of its baseline while the PON counted the donor (#99). One this
    # run did not write is the build's to account for (`from_outputs.unwritten_reason`).
    if pon_mode:
        from .region_entropy_processor import load_entropy_tsv, extract_entropy_data
        from krewlyzer.pon.from_outputs import (
            NO_ENTROPY,
            UnreadableTableError,
            UnusableTableError,
        )

        for named, field in (
            (feature_outputs.tfbs, "tfbs_data"),
            (feature_outputs.tfbs_ontarget, "tfbs_data_ontarget"),
            (feature_outputs.atac, "atac_data"),
            (feature_outputs.atac_ontarget, "atac_data_ontarget"),
        ):
            if named is None:
                continue
            table = written_table(named, output_format=output_format, compress=compress)
            if not table.exists():
                continue
            try:
                frame = load_entropy_tsv(table)
            except Exception as exc:
                raise UnreadableTableError(table, exc) from exc
            try:
                data = extract_entropy_data(frame)
            except KeyError as exc:  # no label or entropy column
                raise UnusableTableError(table, NO_ENTROPY) from exc
            if not data:
                raise UnusableTableError(table, NO_ENTROPY)
            setattr(outputs, field, data)
            logger.debug(f"  Extracted {len(data)} labels from {table.name}")

    # Final checkpoint
    total_elapsed = time.time() - phase_start
    final_mem = get_current_memory_gb()
    mem_delta = final_mem - start_mem

    # Format elapsed time nicely
    if total_elapsed >= 60:
        mins, secs = divmod(int(total_elapsed), 60)
        elapsed_str = f"{mins}m{secs:02d}s"
    else:
        elapsed_str = f"{total_elapsed:.0f}s"

    logger.info(
        f"[{short_id}] COMPLETE | {elapsed_str} | Mem: {final_mem:.1f}GB ({mem_delta:+.1f}GB)"
    )
    return outputs
