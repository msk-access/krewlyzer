"""
PON model building from healthy plasma samples.

This module provides the CLI and logic for building unified PON models.
"""

import json
import shlex
import typer
from collections import Counter
from pathlib import Path
from typing import Callable, Optional, List, Dict, Iterable, Sequence, Tuple
from datetime import datetime
import logging
import tempfile

import numpy as np
import pandas as pd
from rich.console import Console
from krewlyzer.core.logging import configure_logging

from .provenance import build_provenance, donor_name
from .model import (
    PonModel,
    GcBiasModel,
    FsdBaseline,
    WpsBaseline,
    WpsShapeBaseline,
    WPS_SHAPE_STATS,
    OcfBaseline,
    MdsBaseline,
    RegionMdsBaseline,
    RegionMdsExonBaseline,
    WpsBackgroundBaseline,
    FscGeneBaseline,
    FscRegionBaseline,
    TfbsBaseline,
    AtacBaseline,
)

console = Console(stderr=True)
configure_logging()
logger = logging.getLogger("build-pon")

#: Minimum samples behind a per-key baseline entry.
#:
#: FSC gene and FSC region have required this since they were written; WPS
#: acquired it in 4cd634b. Named here so the four agree by construction
#: rather than by three separate literals happening to match.
MIN_SAMPLES_PER_KEY = 3


def sample_std_or_nan(values) -> float:
    """Sample standard deviation, or NaN when there is no spread to measure.

    The one rule, in one place. Both ``pandas.std()`` and ``np.std(ddof=1)``
    return **0.0** for identical values and NaN only below two observations --
    and 0.0 is the single worst answer available, because a z-score divided by
    it is infinite rather than absent.

    Six call sites computed a spread here and only one converted zero to NaN.
    Three of the other five carried comments claiming they did. The models built
    from them failed their own gate:

        fsc_region_baseline.depth_std   2 non-positive
        region_mds_exon.mds_std          2 non-positive
        wps_background.nrl_std           1-4 non-positive

    ``ddof=1`` throughout: a PON cohort is a sample of healthy donors, not the
    population, and the population form understates the spread -- by 2.5% at
    n=21 -- inflating every z built from it.

    Mirrors ``mean_and_sd`` in ``rust/src/pon_builder.rs``, which has been
    correct all along. That is why the WPS blocks were clean while the Python
    ones were not.
    """
    finite = pd.to_numeric(pd.Series(list(values)), errors="coerce").dropna()
    if len(finite) < 2:
        return float("nan")

    # Identity is tested on the values, not on the result.
    #
    # `std([0.95, 0.95, 0.95])` is 1.36e-16, not 0.0 -- cancellation in the
    # variance sum leaves floating-point residue. A `sd <= 0` guard therefore
    # misses the exact case it exists for, and a z divided by 1.36e-16 is 1e16.
    # Comparing min to max is exact and needs no invented tolerance: values
    # that genuinely differ, however slightly, keep whatever spread they have.
    if float(finite.max()) == float(finite.min()):
        return float("nan")

    sd = float(finite.std(ddof=1))
    if not np.isfinite(sd) or sd <= 0.0:
        return float("nan")
    return sd


# Import core tools for processing samples
from krewlyzer import _core

# Import unified sample processor
from krewlyzer import __version__
from krewlyzer import identity
from krewlyzer.core.sample_processor import process_sample, SampleParams, SampleOutputs

# Import asset resolution functions
from krewlyzer.core.asset_resolution import (
    require_blacklist_file,
    resolve_exclude_regions,
    resolve_target_regions,
)
from krewlyzer.core.output_provenance import (
    Outcome,
    blacklist_digest,
    comparable_setting,
    filter_settings,
    record_beside_bed,
    record_stage_outcomes,
    target_regions_digest,
)
from krewlyzer.core.output_utils import convert_rust_tsv, drop_tables

# Import startup banner logging
from krewlyzer.core.logging import log_startup_banner, ResolvedAsset

from krewlyzer.pon import from_outputs as _from_outputs
from krewlyzer.pon.from_outputs import (
    MDS_EXON_COLUMNS,
    WPS_BACKGROUND_COLUMNS,
    CollectedInputs,
    PonBuildError,
    TableError,
    UnreadableTableError,
    UnusableTableError,
    baseline_donors,
    donors_text,
    error_class,
)
from krewlyzer.validate.pon_gate import expected_blocks


class IncompletePonError(PonBuildError):
    """A PON short of a block its build should hold (``missing``), or that its own validation
    rejects (``errors``). It is not written: `validate-pon` would refuse it afterwards
    (`PON.BLOCK_MISSING`), and a run that skips the gate would apply it (#99)."""

    def __init__(self, model: PonModel, missing: List[str], errors: List[str]) -> None:
        self.missing = missing
        self.errors = errors
        found = []
        for block in missing:
            tally = model.baseline_donors.get(block)
            found.append(
                f"no {block} block"
                + (
                    f" (input from {donors_text(tally, model.n_samples)})"
                    if tally
                    else ""
                )
            )
        super().__init__(
            "the PON was not written: "
            + "; ".join(found + errors)
            + ". The warnings above say why a donor was left out, or a baseline came out empty."
        )


#: The format the build writes each donor's tables in: Parquet, the only one `--from-outputs` reads
#: (`from_outputs._table_path`), so a kept cache (`--keep-sample-outputs`) can be rebuilt from.
CACHE_FORMAT = "parquet"


def _sample_failed(sample_name: str, exc: BaseException) -> None:
    """Log that the donor ``sample_name`` failed with ``exc``, on one ERROR line: an expected
    stop's own message (`TableError`, `PonBuildError`), which names files by their name only, or
    else the error's class alone (`error_class`), never its message, which can hold the path of a
    folder named for the patient. The traceback goes to DEBUG (`--verbose`), where it can hold
    paths. Whether the build stops is decided once the donor loop is done."""
    if isinstance(exc, (TableError, PonBuildError)):
        why = str(exc)
    else:
        why = f"failed ({error_class(exc)})"
    logger.error(f"✗ {sample_name}: {why}")
    logger.debug(f"{sample_name}: traceback", exc_info=exc)


def _check_made_donor(folder: Path) -> None:
    """Raise `PonBuildError` naming why the ``folder`` a donor's run just wrote cannot be built
    from, as `--from-outputs` refuses such a folder (`incomplete_reason`): a donor without a GC
    factor table to correct its features with, say, or without a table its record says a stage
    wrote. Asked as each donor finishes, so a sequential build stops at that donor."""
    reason = _from_outputs.incomplete_reason(folder)
    if reason is not None:
        raise PonBuildError(f"cannot be built from: {reason}")


def _made_despite(folder: Path, sample_name: str, exc: BaseException) -> bool:
    """Whether the donor ``sample_name``, whose run raised ``exc``, is built from all the same:
    its ``folder`` holds what `--from-outputs` builds from (`incomplete_reason`), so the run raised
    once its tables and record were written, as a worker does that dies handing back its result
    when another worker's death breaks the pool. A rebuild from the kept cache judges the folder
    alone and builds from it, so the build does too, or the two would build two PONs. Says so on
    one WARNING line, by the error's class (`error_class`); the traceback goes to DEBUG.
    """
    if not folder.is_dir() or _from_outputs.incomplete_reason(folder) is not None:
        return False
    logger.warning(
        f"  {sample_name}: its run raised {error_class(exc)} after its folder was complete; "
        "built from the folder, as a rebuild from it would be"
    )
    logger.debug(f"{sample_name}: traceback", exc_info=exc)
    return True


def _refuse_or_stop(
    refused: Sequence[Tuple[Path, str]], total: int, *, allow_failures: bool
) -> None:
    """Name each donor folder in ``refused`` with why it cannot be built from, and stop the build
    unless --allow-failures goes on without them, or none of the ``total`` is left. Both routes
    refuse a folder by the same checks (`from_outputs.collect`): `--from-outputs` the folders it is
    given, the in-process build those it made. By folder name only."""
    for directory, reason in refused:
        logger.warning(f"  skipping {directory.name}: {reason}")
    if refused and not allow_failures:
        logger.error(
            f"{len(refused)} of {total} donors cannot be built from (listed above): incomplete, "
            "holding a table that cannot be read or used, or not made as this PON's donors are. "
            "Use --allow-failures to build without them."
        )
        raise typer.Exit(1)
    if refused and len(refused) == total:
        logger.error("No donors left to build from")
        raise typer.Exit(1)


def _stop_on_repeated_donors(names: Iterable[str], source: str) -> None:
    """Stop the build when ``source`` gives one donor more than once: the same input twice, two
    files of one name in two folders, a BAM and a BED of one donor, or two folders of one donor's
    tables. Each would be built from, and counted in `n_samples` and in every baseline, as two
    donors. Which of them is the donor is not the build's to guess, so --allow-failures does not
    choose one. Names each by its name and count, never by a path."""
    repeated = sorted((name, n) for name, n in Counter(names).items() if n > 1)
    if repeated:
        logger.error(
            f"The {source} gives a donor more than once: "
            + ", ".join(f"{name} ({n})" for name, n in repeated)
            + ". Give each donor once."
        )
        raise typer.Exit(1)


def _check_sample_list(
    samples: Sequence[Path], *, allow_failures: bool
) -> Dict[Path, str]:
    """The inputs of the sample list that do not exist, by their donor's name, checked before any
    donor is extracted, as a repeated donor is (`_stop_on_repeated_donors`).

    A missing input used to fail only in its turn, after the donors before it were extracted. It
    is named here on one ERROR line, by its donor's name, never its path. The build stops, or with
    --allow-failures goes on without it, and counts it with the donors that failed."""
    _stop_on_repeated_donors((donor_name(s) for s in samples), "sample list")
    missing = {s: donor_name(s) for s in samples if not s.exists()}
    if missing:
        logger.error(
            f"{len(missing)} of {len(samples)} inputs in the sample list do not exist: "
            + ", ".join(missing.values())
            + (
                ". Building without them (--allow-failures)."
                if allow_failures
                else ". Use --allow-failures to build without them."
            )
        )
        if not allow_failures:
            raise typer.Exit(1)
    return missing


def _stop_unless_donors_agree(
    values: Dict[Path, str], what: str, show: Callable[[str], str], remedy: str
) -> None:
    """Stop the build when its donors hold more than one value of a setting it does not decide
    (``values``, by donor). Which one the PON is for is not the build's to guess, so
    --allow-failures does not choose one."""
    seen = Counter(values.values())
    if len(seen) > 1:
        console.print(
            f"[bold red]❌ ERROR:[/bold red] the donors were made with {len(seen)} different "
            f"{what} ("
            + ", ".join(f"{show(value)}: {n}" for value, n in seen.most_common())
            + f"). {remedy}"
        )
        raise typer.Exit(1)


def _region_mds_for_donor(
    sample_path: Path,
    reference: Path,
    gene_bed: Optional[Path],
    assay: Optional[str],
    output_dir: Path,
    sample_name: str,
    params: SampleParams,
) -> None:
    """Region-MDS for one donor, into its folder, and what it did into the donor's record
    (`region_mds`), as run-all records it.

    Its tables are the only source of the region_mds and region_mds_exon baselines, and both
    routes take them only from a donor whose record says the stage ran: the aggregation here and
    `--from-outputs`. So when it cannot run, or fails, an earlier run's tables are removed and the
    log says why (`drop_tables`). Not raised, so one bad donor does not lose a four-hour build: the
    donor is left out of those two baselines with the reason, and counted there
    (`baseline_donors`).
    """
    if not str(sample_path).endswith((".bam", ".cram")):
        outcome = Outcome("unavailable")
        why = "the input is a fragment BED, and region-mds reads alignment records"
    elif gene_bed is None or not gene_bed.exists():
        outcome = Outcome("unavailable")
        why = f"no gene BED resolved for assay {assay!r}"
    else:
        exon, gene = (
            output_dir / f"{sample_name}.MDS.{t}.tsv" for t in ("exon", "gene")
        )
        try:
            _core.region_mds.run_region_mds(
                str(sample_path),  # BAM/CRAM path
                str(reference),  # Reference FASTA
                str(gene_bed),  # Gene BED file
                str(exon),  # Per-exon output
                str(gene),  # Per-gene output
                e1_only=False,
                mapq=params.mapq,
                min_len=params.minlen,
                # The sample's own cap, not a hardcoded 400.
                #
                # `run-all` runs region-mds at maxlen=1000, and `run-all` is
                # how every sample is measured at scoring time. A baseline
                # fitted over 65-400bp and a sample measured over 65-1000bp
                # are not the same quantity: MDS is normalised entropy, so the
                # wider window sees more fragments and reads higher.
                #
                # Measured on the xs2 duplex cohort, same 21 donors both ways:
                # every one of 146 genes shifted up, +0.0043 +/- 0.0016, which
                # against the baseline's own sigma of 0.0043 is a median z bias
                # of +1.15 -- 86 genes past 1 sigma and 11 past 2 -- in every
                # healthy sample, from the cap alone. Invariant #6.
                max_len=params.maxlen,
                silent=True,
            )
            # Rust writes TSV; the cache holds each table in the build's format.
            for table in (exon, gene):
                convert_rust_tsv(table, output_format=CACHE_FORMAT, compress=False)
            outcome, why = Outcome("ran"), ""
        except Exception as exc:
            outcome = Outcome.failed(exc)
            # The class alone, as the record has it: the message can carry the BAM's path, and
            # sample folders are named for the patient.
            why = f"region-mds failed ({outcome.error_class})"
    if outcome.status != "ran":
        drop_tables(
            output_dir,
            sample_name,
            ("MDS.gene", "MDS.exon"),
            f"{why}; this donor enters neither the region_mds nor the region_mds_exon baseline",
        )
    record_stage_outcomes(
        output_dir,
        sample_name,
        {"region_mds": outcome},
        output_format=CACHE_FORMAT,
        compress=False,
    )


def _process_sample_subprocess(
    sample_path: Path,
    output_dir: Path,
    sample_name: str,
    reference: Path,
    sample_params: "SampleParams",
    target_regions: Optional[Path],
    assay: str,
    threads_per_sample: int,
    gene_bed: Optional[Path] = None,
) -> "SampleOutputs":
    """
    Process a single sample in a subprocess.

    This wrapper configures the rayon thread pool for this subprocess,
    then calls process_sample. It's designed to be called via ProcessPoolExecutor.

    The donor's tables are written in `CACHE_FORMAT`, the format `--from-outputs` reads, and the
    build reads them as it does (`from_outputs.collect`).

    Args:
        sample_path: Path to BAM/CRAM or BED.gz file.
        output_dir: Directory for sample outputs.
        sample_name: Sample identifier.
        reference: Reference FASTA path.
        sample_params: Sample processing parameters.
        target_regions: Optional panel target regions.
        assay: Assay name for asset resolution.
        threads_per_sample: Threads to allocate to this sample's rayon pool.
        gene_bed: Optional gene BED for region-MDS.

    Returns:
        SampleOutputs with all extraction and feature results.
    """
    import logging
    import time
    from krewlyzer import _core
    from krewlyzer.core.sample_processor import process_sample
    from krewlyzer.core.resource_utils import get_current_memory_gb

    # Create a short sample ID for cleaner logs (first 20 chars)
    short_id = sample_name[:20] + "..." if len(sample_name) > 20 else sample_name

    # Create a logger for this subprocess with sample prefix
    proc_logger = logging.getLogger("build-pon")

    # Track timing
    start_time = time.time()
    start_mem = get_current_memory_gb()
    proc_logger.info(f"[{short_id}] START | Mem: {start_mem:.1f}GB")

    # Configure rayon thread pool for THIS subprocess
    try:
        _core.configure_threads(threads_per_sample)
    except Exception:
        pass  # May fail if already configured, that's ok

    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)

    # Process sample — its tables written to output_dir, in CACHE_FORMAT.
    proc_logger.debug(
        f"[{short_id}] Calling process_sample (output_format={CACHE_FORMAT}, pon_mode=True)"
    )
    outputs = process_sample(
        input_path=sample_path,
        output_dir=output_dir,
        sample_name=sample_name,
        reference=reference,
        params=sample_params,
        target_regions=target_regions,
        assay=assay,
        enable_fsc=True,
        enable_fsr=False,  # FSR not needed for PON building
        enable_fsd=True,
        enable_wps=True,
        enable_ocf=True,
        pon_mode=True,  # Skip PON normalization (we're building it)
        output_format=CACHE_FORMAT,
        compress=False,
        # The motif tables, and the record of the motif stages, that both routes build the
        # motif baselines from: the build reads its donors' folders as --from-outputs does
        # (`from_outputs.collect`), which refuses a record that holds no motif stage.
        write_motif_files=True,
    )

    # Log memory and time after sample processing
    elapsed = time.time() - start_time
    end_mem = get_current_memory_gb()
    proc_logger.info(
        f"[{short_id}] DONE | {elapsed:.0f}s | Mem: {end_mem:.1f}GB (+{end_mem - start_mem:.1f}GB) | {outputs.fragment_count:,} frags"
    )

    _region_mds_for_donor(
        sample_path, reference, gene_bed, assay, output_dir, sample_name, sample_params
    )

    return outputs


def build_pon(
    sample_list: Optional[Path] = typer.Argument(
        None,
        help="Text file with paths to BAM/CRAM or BED.gz files (one per line). BAM/CRAM required for MDS baseline. Omit when using --from-outputs.",
    ),
    from_outputs: Optional[Path] = typer.Option(
        None,
        "--from-outputs",
        help="Aggregate an existing directory of per-sample run-all outputs, written as "
        "Parquet (--output-format parquet or both), instead of extracting features. "
        "No BAM is read.",
    ),
    assay: str = typer.Option(
        ..., "--assay", "-a", help="Assay name (e.g., msk-access-v2)"
    ),
    reference: Path = typer.Option(
        ..., "--reference", "-r", help="Reference FASTA file"
    ),
    wps_anchors: Optional[Path] = typer.Option(
        None,
        "--wps-anchors",
        "-W",
        help="WPS anchors BED.gz for WPS baseline (default: bundled TSS+CTCF anchors)",
    ),
    bin_file: Optional[Path] = typer.Option(
        None,
        "--bin-file",
        "-b",
        help="Bin file for FSC/FSR (default: hg19_window_100kb.bed)",
    ),
    output: Path = typer.Option(
        ..., "--output", "-o", help="Output PON model file (.pon.parquet)"
    ),
    target_regions: Optional[Path] = typer.Option(
        None,
        "--target-regions",
        "-T",
        help="BED file with target regions (panel mode - builds dual on/off-target baselines)",
    ),
    exclude_regions: Optional[Path] = typer.Option(
        None,
        "--exclude-regions",
        "-x",
        help="Blacklist BED applied when extracting donors (default: the genome's bundled "
        "blacklist, as run-all applies to the samples scored against the PON; if it is "
        "missing, that is an error), and the one a BED donor's record must name. To "
        "exclude nothing, pass an empty file. With "
        "--from-outputs, the blacklist every donor's record must name; without it, the "
        "donors' must agree",
    ),
    cohort_label: str = typer.Option(
        "",
        "--cohort-label",
        help="A name for this cohort, recorded in the PON. Free text, for "
        "humans -- the machine-readable half is a salted digest of the sample "
        "IDs, written automatically. No identifier is stored either way.",
    ),
    temp_dir: Optional[Path] = typer.Option(
        None, "--temp-dir", help="Directory for temporary files (default: system temp)"
    ),
    keep_sample_outputs: Optional[Path] = typer.Option(
        None,
        "--keep-sample-outputs",
        help="Write each sample's feature outputs here and keep them. Without "
        "this they are extracted to a temp directory and deleted, so every "
        "rebuild re-runs extraction over every BAM from scratch -- hours -- "
        "and leave-one-out calibration is not affordable at all. Must be a new "
        "or empty directory; rebuild from a used one with --from-outputs.",
    ),
    threads: int = typer.Option(
        4, "--threads", "-p", help="Total threads (divided among parallel samples)"
    ),
    parallel_samples: int = typer.Option(
        1,
        "--parallel-samples",
        "-P",
        help="Number of samples to process concurrently (0=auto, 1=sequential)",
    ),
    memory_per_sample: float = typer.Option(
        12.0,
        "--memory-per-sample",
        help="Expected peak memory per sample in GB (for auto mode). Panel data: 12-20 GB, WGS: 4-8 GB",
    ),
    sample_timeout: int = typer.Option(
        3600,
        "--sample-timeout",
        help="Max seconds per sample (0=no timeout). Default: 3600 (1 hour)",
    ),
    allow_failures: bool = typer.Option(
        False,
        "--allow-failures",
        help="Continue building PON even if some samples fail",
    ),
    genome: str = typer.Option(
        "hg19", "--genome", "-G", help="Genome build (hg19/GRCh37/hg38/GRCh38)"
    ),
    require_proper_pair: bool = typer.Option(
        False,
        "--require-proper-pair",
        help="Only extract properly paired reads (default: False for v1 ACCESS compatibility; "
        "run-all and extract default to True). A BED or --from-outputs donor must have been "
        "extracted with the same setting, as with every read filter the build applies",
    ),
    skip_target_regions: bool = typer.Option(
        False,
        "--skip-target-regions",
        help="Disable panel mode even when --assay has bundled targets (build as WGS)",
    ),
    verbose: bool = typer.Option(False, "--verbose", "-v", help="Verbose output"),
    validate_assets: bool = typer.Option(
        False,
        "--validate-assets",
        help="Validate bundled asset file formats before running",
    ),
):
    """
    Build a unified PON model from healthy plasma samples.

    Input can be BAM/CRAM files or pre-extracted BED.gz files:
    - BAM/CRAM: Full extraction + MDS baseline (recommended)
    - BED.gz: Faster but no MDS baseline (requires sequence data)

    The PON model contains:
    - GC bias curves for FSC/FSR/WPS correction
    - FSD baseline per chromosome arm
    - WPS baseline per transcript region
    - MDS baseline (BAM input only)

    For panel data (--target-regions):
    - Builds DUAL baselines for on-target and off-target regions
    - GC model trained on off-target only (unbiased by capture)
    - FSD/WPS include separate on-target stats

    Every donor is read with the same filters. BAM/CRAM donors are extracted with the build's
    read filters and blacklist; a BED.gz or --from-outputs donor is refused, by name, unless the
    record its extraction wrote names the same ones and the GC factor tables extraction fitted
    (--allow-failures builds without it).

    Example:
        krewlyzer build-pon bams.txt --assay xs2 -r hg19.fa -o pon.parquet
        krewlyzer build-pon samples.txt -a msk-access-v2 -r hg19.fa -T targets.bed -o pon.parquet
    """

    # Configure logging
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    # Configure threads
    if threads > 0:
        try:
            _core.configure_threads(threads)
            logger.info(f"Configured {threads} threads")
        except Exception as e:
            logger.warning(f"Could not configure threads: {e}")

    # Validate inputs.
    #
    # Exactly one source of samples. Accepting both would leave it ambiguous
    # which cohort the model was actually built from -- and the cohort digest
    # would record only one of them.
    if (sample_list is None) == (from_outputs is None):
        logger.error(
            "Give either a SAMPLE_LIST or --from-outputs, not both and not "
            "neither. SAMPLE_LIST extracts features from BAMs; --from-outputs "
            "aggregates a directory of per-sample run-all outputs."
        )
        raise typer.Exit(2)

    # One cohort, one code (#99): every donor must be this build's code's, and the PON records its
    # commit. Code no commit vouches for makes neither -- the donors it would extract from BAMs
    # itself included, which no later build could admit -- so it is refused before any work.
    me = identity.code_identity()
    if not me.commit and me.source == "checkout":
        logger.error(
            "build-pon runs only from code a commit names, and git cannot name this source "
            "tree's commit (the warning above says why). Run it from krewlyzer's own git "
            "checkout, where `git status` works."
        )
        raise typer.Exit(1)
    if not me.commit:
        logger.error(
            "build-pon runs only from code a commit names, and this installed krewlyzer names "
            "none. From a git checkout, install it with `pip install -e .`, which reads the "
            "commit from git when it runs; or use a release wheel or the Docker image."
        )
        raise typer.Exit(1)
    if me.dirty:
        logger.error(
            "build-pon runs only from code a commit names, and this checkout has uncommitted "
            f"changes (commit {me.commit[:12]}). Commit them, or build from a checkout without "
            "them."
        )
        raise typer.Exit(1)

    if sample_list is not None and not sample_list.exists():
        logger.error(f"Sample list not found: {sample_list}")
        raise typer.Exit(1)

    if from_outputs is not None and not from_outputs.is_dir():
        logger.error(f"--from-outputs is not a directory: {from_outputs}")
        raise typer.Exit(1)

    # The reference is read during extraction only. Requiring it for an
    # aggregation would be asking for a 3 GB file nothing opens -- but its
    # *name* is still recorded in the model, so it stays a required option.
    if from_outputs is None and not reference.exists():
        logger.error(f"Reference FASTA not found: {reference}")
        raise typer.Exit(1)

    # A kept cache holds this build's files only. The in-process aggregation and the
    # `--from-outputs` rebuild this build prints read every donor folder in it, and every file in
    # a folder, as this build's: an earlier build's donor, or the record of a donor this build
    # failed or read from a BED, would be built from as if this build had written it.
    if keep_sample_outputs is not None and keep_sample_outputs.exists():
        if not keep_sample_outputs.is_dir() or any(keep_sample_outputs.iterdir()):
            logger.error(
                f"--keep-sample-outputs {keep_sample_outputs} is not a new or empty directory. "
                "Give a new one; to rebuild from an earlier build's kept outputs, use "
                f"build-pon --from-outputs {keep_sample_outputs}."
            )
            raise typer.Exit(1)

    # Validate user-provided override files
    from krewlyzer.core.asset_validation import validate_file, FileSchema

    if wps_anchors and wps_anchors.exists():
        logger.debug(f"Validating user-provided WPS anchors: {wps_anchors}")
        validate_file(wps_anchors, FileSchema.WPS_ANCHORS)
    if bin_file and bin_file.exists():
        logger.debug(f"Validating user-provided bin file: {bin_file}")
        validate_file(bin_file, FileSchema.BED3)
    if target_regions and target_regions.exists():
        logger.debug(f"Validating user-provided target regions: {target_regions}")
        validate_file(target_regions, FileSchema.BED3)

    # Initialize AssetManager for bundled asset access
    from krewlyzer.assets import AssetManager

    assets = AssetManager(genome)
    if validate_assets:
        logger.info("Validating bundled assets (--validate-assets)...")
        assets.validate(assay=assay)

    # ═══════════════════════════════════════════════════════════════════
    # TARGET REGIONS RESOLUTION
    # ═══════════════════════════════════════════════════════════════════
    # Use shared resolution function for consistent behavior.
    # For build-pon, --assay is required for naming but can also auto-load targets.
    try:
        resolved_target_path, target_source = resolve_target_regions(
            explicit_path=target_regions,
            assay=assay,
            skip_target_regions=skip_target_regions,
            assets=assets,
            log=logger,
        )
    except ValueError as e:
        console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
        raise typer.Exit(1)

    # What this PON's donors are made with. BAM donors are extracted with it below
    # (`SampleParams`, the genome and the target BED); a donor made elsewhere, a BED or a
    # --from-outputs folder, is held to it by its record (`from_outputs.configuration_reason`), as
    # to the blacklist. A donor read at another mapq or length range, on another genome, or split
    # by another target BED holds fragments, or GC factors, the others do not. The assay too for a
    # --from-outputs donor, whose tables the build reads: it decides which ones there are. A BED
    # donor's features are made here, with the build's, which the record in its folder names
    # (`adopt_extraction_record`), so a rebuild from that folder holds it to the PON's.
    mapq, minlen, maxlen, skip_duplicates = 20, 65, 1000, True
    # The target BED by content, as the PON records it: "" for none (WGS).
    target_digest = target_regions_digest(resolved_target_path)
    donor_settings = {
        "genome": genome,
        "target_regions_sha256": target_digest,
        **filter_settings(
            mapq=mapq,
            minlen=minlen,
            maxlen=maxlen,
            skip_duplicates=skip_duplicates,
            require_proper_pair=require_proper_pair,
        ),
    }

    # Read the cohort, from whichever source was given.
    #
    # `from_output_dirs` is resolved here rather than later so an incomplete
    # directory fails in seconds, before any setup work.
    from_output_dirs: List[Path] = []
    collected: Optional[CollectedInputs] = None
    if from_outputs is not None:
        candidates = _from_outputs.discover_samples(from_outputs)
        # By the name each folder's record holds, which its tables are named for: a folder copied
        # under a second name is the same donor.
        _stop_on_repeated_donors(
            (
                stem
                for stem in map(_from_outputs.sample_stem, candidates)
                if stem is not None
            ),
            "output directory",
        )
        reasons = {d: _from_outputs.incomplete_reason(d) for d in candidates}
        # The blacklist the donors were extracted with, as run-all scores samples with one: `-x`
        # names it, and a donor extracted with another is refused. Without `-x` they must agree,
        # as on run-all's E1 setting, which the build never decides (`_stop_unless_donors_agree`).
        blacklists: Dict[Path, str] = {}
        e1_settings: Dict[Path, str] = {}
        for d, reason in reasons.items():
            if reason is not None:
                continue
            record = d / f"{_from_outputs.sample_stem(d)}.metadata"
            # Made with the build's settings, as a BED donor is held to them below; so with each
            # other's too.
            configuration = _from_outputs.recorded_configuration(record)
            reasons[d] = _from_outputs.configuration_reason(
                configuration,
                {**donor_settings, "assay": assay},
                agreed=("fsc_e1_aggregation",),
            )
            if reasons[d] is not None:
                continue
            e1_settings[d] = comparable_setting(
                "fsc_e1_aggregation", configuration["fsc_e1_aggregation"]
            )
            digest = _from_outputs.recorded_blacklist(record)
            if digest:
                blacklists[d] = digest
        if exclude_regions is not None:
            try:
                require_blacklist_file(exclude_regions)
            except ValueError as e:
                console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
                raise typer.Exit(1)
            wanted = blacklist_digest(exclude_regions)
            for d, digest in blacklists.items():
                reasons[d] = _from_outputs.blacklist_reason(
                    digest, wanted, exclude_regions.name
                )
        # Every table the baselines take from each donor, read whole now and kept for the
        # aggregation below. A donor with one that exists and cannot be read is refused here, as
        # an incomplete one is, rather than left out of that table's baseline alone.
        collected, unreadable = _from_outputs.collect(
            [d for d, reason in reasons.items() if reason is None]
        )
        reasons.update(unreadable)
        # Compared across the donors left, so after `collect`: a donor refused for a table it
        # cannot read has no say in which blacklist the PON is for, as an incomplete one has none.
        if exclude_regions is None:
            _stop_unless_donors_agree(
                {d: v for d, v in blacklists.items() if reasons[d] is None},
                "blacklists",
                lambda digest: f"sha256 {digest[:12]}...",
                "Pass the one the PON is for with -x; donors extracted with another are then "
                "refused.",
            )
        _stop_unless_donors_agree(
            {d: v for d, v in e1_settings.items() if reasons[d] is None},
            "fsc_e1_aggregation settings",
            str,
            "Their gene FSC tables were made two ways: rerun the donors whose setting the PON is not for.",
        )
        from_output_dirs = [d for d, reason in reasons.items() if reason is None]
        _refuse_or_stop(
            [(d, reason) for d, reason in reasons.items() if reason is not None],
            len(candidates),
            allow_failures=allow_failures,
        )
        samples = [Path(d) for d in from_output_dirs]
    else:
        assert sample_list is not None  # guarded above
        with open(sample_list) as f:
            samples = [
                Path(line.strip())
                for line in f
                if line.strip() and not line.startswith("#")
            ]

    n_samples = len(samples)
    if n_samples < 1:
        source = "output directory" if from_outputs is not None else "sample list"
        logger.error(f"No samples found in {source}")
        raise typer.Exit(1)

    # The sample list, checked before any donor is extracted: a donor given twice stops the build,
    # and an input that does not exist stops it, or with --allow-failures is counted as failed.
    missing_inputs: Dict[Path, str] = {}
    # Every donor the sample list gives, by name, for the rebuild command (`_log_rebuild_command`):
    # those --allow-failures goes on without below, missing or refused, are among them.
    given: List[str] = []
    if from_outputs is None:
        missing_inputs = _check_sample_list(samples, allow_failures=allow_failures)
        given = [donor_name(s) for s in samples]
        samples = [s for s in samples if s not in missing_inputs]
        n_samples = len(samples)

    # The blacklist, by run-all's rule: a PON fitted on donors with blacklisted fragments kept is a
    # baseline for a population no scored sample belongs to, since run-all drops them. Only
    # extraction applies it: --from-outputs (which reads tables already made) checked each
    # donor's record of it above instead.
    resolved_exclude_path: Optional[Path] = None
    exclude_source = "the donors' records, which agree (--from-outputs)"
    if from_outputs is not None and exclude_regions is not None:
        resolved_exclude_path = exclude_regions
        exclude_source = "explicit, every donor's record checked (--from-outputs)"
    elif from_outputs is None:
        try:
            resolved_exclude_path, exclude_source = resolve_exclude_regions(
                exclude_regions, assets, logger
            )
        except ValueError as e:
            console.print(f"[bold red]❌ ERROR:[/bold red] {e}")
            raise typer.Exit(1)

    # A donor given as a BED is not extracted here, so neither the blacklist above nor the read
    # filters reach it: it is held to the ones its extraction recorded beside it, by the rule
    # --from-outputs holds a donor folder to. A BED filtered with none, or with others, is a donor
    # of another population, and one extracted by other code than this build's (`identity_reason`)
    # a donor of another code. Its GC record is judged too, as a donor folder's is: its features
    # are corrected with the table beside it, which must be one its extraction says it fitted.
    if from_outputs is None:
        assert (
            resolved_exclude_path is not None
        )  # resolve_exclude_regions returns or raises
        wanted = blacklist_digest(resolved_exclude_path)
        refused_beds = []
        for sample_path in samples:
            if str(sample_path).endswith((".bam", ".cram")):
                continue
            record = record_beside_bed(sample_path)
            try:
                # The blacklist first: a BED with no record beside it is told so there, where
                # the identity check would call it a record written before the code was recorded.
                reason = (
                    _from_outputs.blacklist_reason(
                        _from_outputs.recorded_blacklist(record),
                        wanted,
                        resolved_exclude_path.name,
                    )
                    or _from_outputs.identity_reason(record, identity.code_identity())
                    or _from_outputs.configuration_reason(
                        _from_outputs.recorded_configuration(record), donor_settings
                    )
                    or _from_outputs.gc_reason(record.parent, record.stem)
                )
            except _from_outputs.UnreadableTableError as exc:
                # A record that cannot be read is not one that does not say: name it.
                reason = str(exc)
            if reason is not None:
                refused_beds.append(sample_path)
                logger.warning(f"  skipping {sample_path.name}: {reason}")
        if refused_beds and not allow_failures:
            logger.error(
                f"{len(refused_beds)} of {n_samples} donors are BEDs whose records do not "
                "show them extracted by this build's code, with this PON's blacklist "
                f"({resolved_exclude_path.name}), read filters, genome and target BED, and "
                "GC-corrected by extraction's tables (listed above). Use --allow-failures to "
                "build without them."
            )
            raise typer.Exit(1)
        samples = [s for s in samples if s not in refused_beds]
        n_samples = len(samples)
        if n_samples < 1:
            logger.error("No donors left to build from")
            raise typer.Exit(1)

    # Panel mode detection (based on resolved targets)
    is_panel_mode = resolved_target_path is not None and resolved_target_path.exists()
    str(resolved_target_path) if is_panel_mode else None

    # Count target regions for detail
    target_count_detail = ""
    if is_panel_mode:
        from krewlyzer.core.asset_resolution import get_target_region_count

        n_regions = get_target_region_count(resolved_target_path)
        if n_regions:
            target_count_detail = f"{n_regions} regions"

    # ═══════════════════════════════════════════════════════════════════
    # STARTUP BANNER
    # ═══════════════════════════════════════════════════════════════════
    log_startup_banner(
        tool_name="build-pon",
        version=__version__,
        inputs={
            "Sample list": str(sample_list),
            "Reference": str(reference.name),
            "Output": str(output),
            "Samples": str(n_samples),
        },
        config={
            "Genome": f"{assets.raw_genome} → {assets.genome_dir}",
            "Assay": assay,
            "Mode": "Panel" if is_panel_mode else "WGS",
        },
        assets=[
            ResolvedAsset(
                "Targets", resolved_target_path, target_source, target_count_detail
            ),
            ResolvedAsset("Blacklist", resolved_exclude_path, exclude_source),
        ],
        logger=logger,
    )

    # Default bin file
    if bin_file is None:
        bin_file = assets.bins_100kb

    # Only extraction needs it.
    #
    # `--from-outputs` reads tables somebody else already computed, so it opens
    # no BAM, no reference and no bin file. Failing the build for a missing
    # extraction asset would make the aggregation route depend on a data
    # package it never touches -- and it did: CI has no LFS payload, so every
    # `--from-outputs` build died on this line while passing locally.
    if from_outputs is None and not bin_file.exists():
        logger.error(f"Bin file not found: {bin_file}")
        raise typer.Exit(1)

    # Default WPS anchors file
    wps_regions = wps_anchors
    if wps_regions is None:
        wps_regions = assets.wps_anchors

    if not wps_regions.exists():
        logger.warning(f"WPS regions file not found: {wps_regions}")

    # Default WPS background (Alu) file for NRL baseline
    wps_bg_file: Optional[Path] = assets.wps_background
    if wps_bg_file is not None and wps_bg_file.exists():
        logger.debug(f"Using bundled WPS background: {wps_bg_file.name}")
    else:
        wps_bg_file = None
        logger.debug(
            "WPS background file not found - Alu baseline will not be computed"
        )

    import shutil
    import time
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import multiprocessing as mp

    # Use 'spawn' context to avoid fork-related deadlocks with Rayon thread pools
    # on HPC systems. Fork + pre-initialized threads = deadlock.
    mp_context = mp.get_context("spawn")
    from krewlyzer.core.resource_utils import (
        detect_resources,
        calculate_auto_parallel_samples,
    )

    # ═══════════════════════════════════════════════════════════════════════════
    # UNIFIED SAMPLE PROCESSING (replaces Phase 1 + Phase 2)
    # Uses process_sample() from core/sample_processor.py for consistent processing
    # ═══════════════════════════════════════════════════════════════════════════

    # Determine parallel processing configuration
    detected_cpus, detected_ram = detect_resources()

    if parallel_samples == 0:
        # Auto-detect based on resources
        actual_parallel = calculate_auto_parallel_samples(
            threads=threads,
            memory_gb=detected_ram,
            memory_per_sample=memory_per_sample,
        )
        logger.info(
            f"Auto-detected resources: {detected_cpus} CPUs, {detected_ram:.1f} GB RAM"
        )
        logger.info(
            f"Auto-selected {actual_parallel} parallel samples (assuming {memory_per_sample:.1f} GB per sample)"
        )
    else:
        actual_parallel = parallel_samples
        estimated_mem = actual_parallel * memory_per_sample
        logger.info(
            f"Detected resources: {detected_cpus} CPUs, {detected_ram:.1f} GB RAM"
        )
        logger.info(
            f"User specified: {actual_parallel} parallel samples × {memory_per_sample:.1f} GB = {estimated_mem:.1f} GB estimated"
        )
        if estimated_mem > detected_ram:
            logger.warning(
                f"⚠️  Estimated memory ({estimated_mem:.1f} GB) exceeds detected RAM ({detected_ram:.1f} GB) - OOM likely!"
            )

    # Calculate threads per sample
    threads_per_sample = max(1, threads // max(1, actual_parallel))

    logger.info("=" * 60)
    logger.info(f"SAMPLE PROCESSING ({n_samples} samples)")
    logger.info("=" * 60)
    if actual_parallel > 1:
        logger.info(
            f"Parallel mode: {actual_parallel} concurrent samples, {threads_per_sample} threads each"
        )
    else:
        logger.info(f"Sequential mode: {threads} threads")

    # Setup parameters for sample processing
    sample_params = SampleParams(
        genome=genome,
        mapq=mapq,
        minlen=minlen,
        maxlen=maxlen,
        skip_duplicates=skip_duplicates,
        require_proper_pair=require_proper_pair,
        kmer=4,
        threads=threads_per_sample,
        bin_file=bin_file,
        wps_anchors=wps_regions,  # Use resolved WPS anchors (modern) or transcript file (legacy)
        wps_background=wps_bg_file,  # Bundled Alu regions for NRL baseline
        exclude_regions=resolved_exclude_path,
    )

    # Where each sample's features land. Kept when asked for: extraction is
    # the expensive half of a build, and discarding it means a rebuild costs a
    # full pass over every BAM and leave-one-out costs n of them.
    # The command that rebuilds this PON from the folders it keeps (`_log_rebuild_command`), with
    # the targets, the genome and the read filters this build used: without them the rebuild
    # resolves its own, a named assay's bundled set or an error, and hg19, and refuses every donor
    # this build read with proper pairs only.
    rebuild_argv: Optional[List[str]] = None
    if keep_sample_outputs is not None:
        keep_sample_outputs.mkdir(parents=True, exist_ok=True)
        temp_output_dir = str(keep_sample_outputs)
        logger.info(f"Sample outputs (kept): {temp_output_dir}")
        if from_outputs is None:
            rebuild_argv = [
                "krewlyzer",
                "build-pon",
                "--from-outputs",
                temp_output_dir,
                "--assay",
                assay,
                "-G",
                genome,
                *(
                    ["-T", str(resolved_target_path)]
                    if target_source == "explicit"
                    else ["--skip-target-regions"] if target_source == "skipped" else []
                ),
                *(["--require-proper-pair"] if require_proper_pair else []),
                "-r",
                str(reference),
                *(["--cohort-label", cohort_label] if cohort_label else []),
            ]
    else:
        temp_base = str(temp_dir) if temp_dir else None
        temp_output_dir = tempfile.mkdtemp(prefix="pon_build_", dir=temp_base)
        logger.info(f"Temporary output directory: {temp_output_dir}")

    # Process samples. The donors made, by name: each whose folder the build can build from,
    # whose run finished or raised once that folder was complete (`_made_despite`).
    made: List[str] = []
    # Each donor that failed, by its path, with its name: an input that does not exist, then each
    # whose processing failed.
    failed_samples: Dict[Path, str] = dict(missing_inputs)
    processing_start = time.time()

    try:
        # Resolve gene BED once for all samples
        gene_bed = assets.get_gene_bed_for_mode(assay)

        # Build sample info list
        # Extraction is skipped entirely for --from-outputs: the features
        # already exist on disk. An empty list means the processing loop below
        # runs zero times rather than needing to be wrapped in a conditional,
        # which would re-indent 150 lines of working code for no gain.
        sample_infos = (
            []
            if from_outputs is not None
            else [(sample_path, donor_name(sample_path)) for sample_path in samples]
        )

        if actual_parallel > 1:
            # ─────────────────────────────────────────────────────────────────
            # PARALLEL PROCESSING
            # ─────────────────────────────────────────────────────────────────
            logger.info(
                f"Starting parallel processing with {actual_parallel} workers..."
            )

            # Each donor whose run raised, judged once the pool has shut down (below).
            raised: List[Tuple[Path, str, Exception]] = []
            with ProcessPoolExecutor(
                max_workers=actual_parallel, mp_context=mp_context
            ) as executor:
                # Submit all sample processing tasks
                futures = {
                    executor.submit(
                        _process_sample_subprocess,
                        sample_path,
                        Path(temp_output_dir) / sample_name,
                        sample_name,
                        reference,
                        sample_params,
                        resolved_target_path if is_panel_mode else None,
                        assay,
                        threads_per_sample,
                        gene_bed,
                    ): (sample_path, sample_name)
                    for sample_path, sample_name in sample_infos
                }

                completed = 0
                for future in as_completed(futures):
                    sample_path, sample_name = futures[future]
                    completed += 1

                    try:
                        timeout_val = sample_timeout if sample_timeout > 0 else None
                        outputs = future.result(timeout=timeout_val)
                        _check_made_donor(Path(temp_output_dir) / sample_name)
                        made.append(sample_name)
                        logger.info(
                            f"[{completed}/{n_samples}] ✓ {sample_name} ({outputs.fragment_count:,} frags)"
                        )

                    except Exception as e:
                        # On to the next: the pool runs every donor submitted to it whatever
                        # fails, and whether to stop is decided after.
                        raised.append((sample_path, sample_name, e))

            # ProcessPoolExecutor.__exit__ waits for every worker to exit, so no folder changes
            # from here: each holds what a rebuild from the kept cache reads. A broken pool fails
            # each donor's future before it stops the workers, so a folder judged in the loop
            # could still be written to, and a donor the rebuild builds from left out here.
            for sample_path, sample_name, error in raised:
                if _made_despite(
                    Path(temp_output_dir) / sample_name, sample_name, error
                ):
                    made.append(sample_name)
                else:
                    failed_samples[sample_path] = sample_name
                    _sample_failed(sample_name, error)

        else:
            # ─────────────────────────────────────────────────────────────────
            # SEQUENTIAL PROCESSING (backward compatible)
            # ─────────────────────────────────────────────────────────────────
            for i, (sample_path, sample_name) in enumerate(sample_infos, 1):
                sample_start = time.time()
                logger.info(f"[{i}/{n_samples}] Processing: {sample_name}")

                try:
                    outputs = process_sample(
                        input_path=sample_path,
                        output_dir=Path(temp_output_dir) / sample_name,
                        sample_name=sample_name,
                        reference=reference,
                        params=sample_params,
                        target_regions=resolved_target_path if is_panel_mode else None,
                        assay=assay,
                        enable_fsc=True,
                        enable_fsr=False,  # FSR not needed for PON building
                        enable_fsd=True,
                        enable_wps=True,
                        enable_ocf=True,
                        pon_mode=True,  # Skip PON normalization (we're building it)
                        output_format=CACHE_FORMAT,  # as in the subprocess path above
                        compress=False,
                        # As in the subprocess path above: the build reads them from
                        # the donor's folder.
                        write_motif_files=True,
                    )

                    elapsed = time.time() - sample_start
                    logger.info(
                        f"  ✓ Done in {elapsed:.1f}s ({outputs.fragment_count:,} frags)"
                    )

                    _region_mds_for_donor(
                        sample_path,
                        reference,
                        gene_bed,
                        assay,
                        Path(temp_output_dir) / sample_name,
                        sample_name,
                        sample_params,
                    )
                    _check_made_donor(Path(temp_output_dir) / sample_name)
                    # Last, as in the subprocess path, where region-MDS runs in the worker: a
                    # donor is either built from or failed, never both.
                    made.append(sample_name)

                except Exception as e:
                    if _made_despite(
                        Path(temp_output_dir) / sample_name, sample_name, e
                    ):
                        made.append(sample_name)
                        continue
                    failed_samples[sample_path] = sample_name
                    _sample_failed(sample_name, e)
                    if not allow_failures:
                        break  # the stop is below, for both loops

        # ─────────────────────────────────────────────────────────────────
        # PROCESSING COMPLETE - CHECK RESULTS
        # ─────────────────────────────────────────────────────────────────
        processing_elapsed = time.time() - processing_start
        logger.info("-" * 60)
        logger.info(
            f"Processing complete: {len(made)} succeeded, {len(failed_samples)} failed ({processing_elapsed:.1f}s)"
        )
        if failed_samples and not allow_failures:
            # Here, after the loop, not at the failure: a parallel build runs its whole queue
            # whatever fails, and the line saying why it stopped must come after every donor's.
            if rebuild_argv is not None:
                _log_rebuild_command(
                    rebuild_argv,
                    Path(temp_output_dir),
                    given,
                    made,
                    output=output,
                    stopped=True,
                )
            logger.error(
                f"Stopped: {len(failed_samples)} donor(s) failed "
                f"({', '.join(failed_samples.values())}). Use --allow-failures to continue"
            )
            raise typer.Exit(1)
        if from_outputs is None and not made:
            logger.error("No samples processed successfully")
            raise typer.Exit(1)

        # ═══════════════════════════════════════════════════════════════════════════
        # COLLECT DATA FOR BASELINE AGGREGATION
        # ═══════════════════════════════════════════════════════════════════════════
        #
        # Both routes read their donors' tables by one function (`from_outputs.collect`), in name
        # order: --from-outputs before setup, from the folders it was given, and this route here,
        # from the folders it made. One cohort gives one PON, whichever route built it, whatever
        # order its donors were listed or finished in, and a rebuild from a kept cache gives the
        # PON the build did. A table the build cannot read or use refuses its donor by name.
        if from_outputs is None:
            logger.info("=" * 60)
            logger.info(f"COLLECTING BASELINE DATA ({len(made)} donors)")
            logger.info("=" * 60)
            collected, refused = _from_outputs.collect(
                [Path(temp_output_dir) / name for name in made]
            )
            if refused and not allow_failures and rebuild_argv is not None:
                _log_rebuild_command(
                    rebuild_argv,
                    Path(temp_output_dir),
                    given,
                    list(collected.sample_ids),
                    output=output,
                    stopped=True,
                )
            _refuse_or_stop(refused, len(made), allow_failures=allow_failures)
        assert collected is not None
        logger.info(f"  {_from_outputs.describe(collected)}")

        all_gc_data = collected.gc
        all_gc_data_ontarget = collected.gc_ontarget
        all_fsd_data = collected.fsd
        all_fsd_data_ontarget = collected.fsd_ontarget
        # OCF splits fragments by target overlap; each part needs a separate baseline.
        all_ocf_data = collected.ocf
        all_ocf_data_ontarget = collected.ocf_ontarget
        all_ocf_data_offtarget = collected.ocf_offtarget
        all_mds_data = collected.mds
        all_mds_data_ontarget = collected.mds_ontarget
        # Breakpoint 4-mers need their own baseline: they span the cut site and
        # include reference bases the fragment does not, so they are a
        # different distribution from end motifs (correlation 0.696).
        all_bpm_data = collected.breakpoint_motif
        all_bpm_data_ontarget = collected.breakpoint_motif_ontarget
        # On-target entropy has fundamentally different depth and variance, from capture
        # enrichment, so it has baselines of its own.
        all_tfbs_data = collected.tfbs
        all_tfbs_data_ontarget = collected.tfbs_ontarget
        all_atac_data = collected.atac
        all_atac_data_ontarget = collected.atac_ontarget
        # normalized_depth per gene and per region, from FSC.gene and FSC.regions.
        all_fsc_gene_data = collected.fsc_gene
        all_fsc_region_data = collected.fsc_region
        # File paths, for the baselines Rust computes.
        fsd_paths = collected.fsd_paths
        fsd_ontarget_paths = collected.fsd_ontarget_paths
        wps_paths = collected.wps_paths
        wps_panel_paths = collected.wps_panel_paths
        wps_background_paths = collected.wps_background_paths
        mds_gene_paths = collected.mds_gene_paths
        mds_exon_paths = collected.mds_exon_paths

        # The donors the PON is built from: the cohort digest and `n_samples` count these, not
        # the ones --allow-failures went on without.
        donor_names = list(collected.sample_ids)
        # What the cohort was read from, as its donors' records say, recorded in the model: the
        # gate reads it to tell a BAM-only block a fragment-BED cohort could not give from one
        # that failed (`pon_gate.FROM_BAMS`).
        input_kind = _from_outputs.cohort_kind(collected)

        # Every donor in each baseline the model holds is counted, and every one left out of a
        # baseline is counted by its reason; one in neither raises, by block (`baseline_donors`).
        n_samples = len(donor_names)
        blocks = expected_blocks(is_panel_mode, input_kind)
        donor_counts = baseline_donors(collected, n_samples, blocks)
        for block, tally in donor_counts.items():
            if tally["excluded"]:
                logger.warning(f"  {block}: built from {donors_text(tally, n_samples)}")

        logger.info("=" * 60)
        logger.info(f"PHASE 3: Model Building ({n_samples} samples)")
        logger.info("=" * 60)

        model_start = time.time()

        # Build GC bias model
        logger.info("  Computing GC bias curves...")
        gc_bias = _compute_gc_bias_model(all_gc_data)

        # Build FSD baseline
        logger.info("  Computing FSD baseline...")
        fsd_baseline = _compute_fsd_baseline(all_fsd_data, fsd_paths)

        # Build WPS baseline
        logger.info("  Computing WPS baseline...")
        wps_baseline, wps_shape_baseline = _compute_wps_baseline(wps_paths)

        # Build OCF baseline
        ocf_baseline = None
        if all_ocf_data:
            logger.info("  Computing OCF baseline...")
            ocf_baseline = _compute_ocf_baseline(all_ocf_data)

        # Build on-target OCF baseline (panel mode only)
        ocf_baseline_ontarget = None
        if is_panel_mode and all_ocf_data_ontarget:
            logger.info(
                f"  Computing on-target OCF baseline ({len(all_ocf_data_ontarget)} samples)..."
            )
            ocf_baseline_ontarget = _compute_ocf_baseline(all_ocf_data_ontarget)

        # Build off-target OCF baseline (panel mode only)
        ocf_baseline_offtarget = None
        if is_panel_mode and all_ocf_data_offtarget:
            logger.info(
                f"  Computing off-target OCF baseline ({len(all_ocf_data_offtarget)} samples)..."
            )
            ocf_baseline_offtarget = _compute_ocf_baseline(all_ocf_data_offtarget)

        # Build MDS baseline
        mds_baseline = None
        if all_mds_data:
            logger.info("  Computing MDS baseline...")
            mds_baseline = _compute_mds_baseline(all_mds_data)

        # Build on-target MDS baseline (panel mode only)
        mds_baseline_ontarget = None
        if is_panel_mode and all_mds_data_ontarget:
            logger.info(
                f"  Computing on-target MDS baseline ({len(all_mds_data_ontarget)} samples)..."
            )
            mds_baseline_ontarget = _compute_mds_baseline(all_mds_data_ontarget)

        # Breakpoint-motif baselines. Same aggregation, different distribution:
        # scoring BreakPointMotif against the end-motif baseline gave median |z|
        # 5.85 (XS1) and 11.25 (XS2) where a fitted baseline gives ~0.67.
        breakpoint_motif_baseline = None
        if all_bpm_data:
            logger.info(
                f"  Computing breakpoint-motif baseline ({len(all_bpm_data)} samples)..."
            )
            breakpoint_motif_baseline = _compute_mds_baseline(all_bpm_data)
        breakpoint_motif_baseline_ontarget = None
        if is_panel_mode and all_bpm_data_ontarget:
            logger.info(
                f"  Computing on-target breakpoint-motif baseline "
                f"({len(all_bpm_data_ontarget)} samples)..."
            )
            breakpoint_motif_baseline_ontarget = _compute_mds_baseline(
                all_bpm_data_ontarget
            )
            if mds_baseline_ontarget:
                logger.debug(
                    f"    On-target MDS: mean={mds_baseline_ontarget.mds_mean:.4f}"
                )

        # Build TFBS baseline (off-target / WGS-like)
        tfbs_baseline = None
        if all_tfbs_data:
            logger.info("  Computing TFBS baseline (off-target)...")
            tfbs_baseline = _compute_tfbs_baseline(all_tfbs_data)

        # Build ATAC baseline (off-target / WGS-like)
        atac_baseline = None
        if all_atac_data:
            logger.info("  Computing ATAC baseline (off-target)...")
            atac_baseline = _compute_atac_baseline(all_atac_data)

        # =========================================================================
        # Build on-target TFBS/ATAC baselines (panel mode only)
        # On-target regions have 1000x-5000x depth vs 0.5x-1x off-target
        # Using off-target baseline for on-target z-scores would artificially
        # inflate scores due to variance mismatch
        # =========================================================================
        tfbs_baseline_ontarget = None
        if is_panel_mode and all_tfbs_data_ontarget:
            logger.info(
                f"  Computing on-target TFBS baseline ({len(all_tfbs_data_ontarget)} samples)..."
            )
            tfbs_baseline_ontarget = _compute_tfbs_baseline(all_tfbs_data_ontarget)

        atac_baseline_ontarget = None
        if is_panel_mode and all_atac_data_ontarget:
            logger.info(
                f"  Computing on-target ATAC baseline ({len(all_atac_data_ontarget)} samples)..."
            )
            atac_baseline_ontarget = _compute_atac_baseline(all_atac_data_ontarget)

        # Build on-target FSD baseline (panel mode only)
        fsd_baseline_ontarget = None
        if is_panel_mode and all_fsd_data_ontarget:
            logger.info("  Computing on-target FSD baseline...")
            fsd_baseline_ontarget = _compute_fsd_baseline(
                all_fsd_data_ontarget, fsd_ontarget_paths
            )
            if fsd_baseline_ontarget:
                logger.debug(
                    f"    On-target FSD: {len(fsd_baseline_ontarget.arms)} arms"
                )

        # Build on-target GC bias (panel mode only)
        # Note: gc_bias_ontarget uses the same data as gc_bias since FSC already applies
        # target region filtering. For now, set to None - full implementation requires
        # separate on-target FSC data collection which is done in extract, not build-pon.
        gc_bias_ontarget = None
        if is_panel_mode and all_gc_data_ontarget:
            logger.info("  Computing on-target GC bias curves...")
            gc_bias_ontarget = _compute_gc_bias_model(all_gc_data_ontarget)

        # Build WPS background baseline (Alu NRL/periodicity)
        wps_background_baseline = None
        if wps_background_paths:
            logger.info("  Computing WPS background baseline (Alu NRL)...")
            wps_background_baseline = _compute_wps_background_baseline(
                wps_background_paths
            )

        # Build WPS panel baseline (panel mode only)
        # Uses panel-specific anchors overlapping target regions
        wps_baseline_panel = None
        if is_panel_mode and wps_panel_paths:
            logger.info(
                f"  Computing WPS panel baseline ({len(wps_panel_paths)} samples)..."
            )
            # The panel anchors get their own vector baseline; their shape
            # statistics are not separately modelled -- 285-326 anchors is too
            # few to be worth a second block, and they overlap the genome-wide set.
            wps_baseline_panel, _ = _compute_wps_baseline(wps_panel_paths)

        # A baseline that cannot be built stops the build, as every other one does: these four
        # once dropped their block with a warning, and the build wrote a PON without it, exit 0.
        # One that builds nothing (no input, or no entry its donors back) is caught by the
        # packing list before the PON is written (`_save_pon_model`).
        region_mds_baseline = None
        if mds_gene_paths:
            logger.info("  Computing Region MDS baseline...")
            region_mds_baseline = _compute_region_mds_baseline(mds_gene_paths)

        # Per exon, or per capture tile.
        region_mds_exon_baseline = None
        if mds_exon_paths:
            logger.info("  Computing Region MDS exon baseline...")
            region_mds_exon_baseline = _compute_region_mds_exon_baseline(mds_exon_paths)

        # Panel mode only.
        fsc_gene_baseline = None
        fsc_region_baseline = None
        if is_panel_mode and all_fsc_gene_data:
            logger.info("  Computing FSC gene baseline...")
            fsc_gene_baseline = _compute_fsc_gene_baseline(all_fsc_gene_data)

        if is_panel_mode and all_fsc_region_data:
            logger.info("  Computing FSC region baseline...")
            fsc_region_baseline = _compute_fsc_region_baseline(all_fsc_region_data)

        # Create PON model
        model = PonModel(
            schema_version="1.0",
            assay=assay,
            build_date=datetime.now().isoformat()[:10],
            n_samples=n_samples,
            reference=reference.name.replace(".fa", "").replace(".fasta", ""),
            panel_mode=is_panel_mode,
            target_regions_file=(
                resolved_target_path.name  # type: ignore[union-attr]  # guarded by is_panel_mode
                if is_panel_mode
                else ""
            ),
            target_regions_sha256=target_digest if is_panel_mode else "",
            # Provenance, from the names of the donors the PON is built from
            # (`donor_names`). The four models already in the repo record only n_samples,
            # so none of them can be reproduced or checked against a rebuild.
            # `input_kind` lets the gate tell "not asked for" from "went wrong":
            # mds_baseline and region_mds need a BAM, so their absence is
            # legitimate for a fragment-BED cohort and a defect for a BAM one.
            **build_provenance(donor_names, __version__, cohort_label, input_kind),
            baseline_donors=donor_counts,
            gc_bias=gc_bias,
            fsd_baseline=fsd_baseline,
            wps_baseline=wps_baseline,
            wps_shape_baseline=wps_shape_baseline,
            wps_background_baseline=wps_background_baseline,
            wps_baseline_panel=wps_baseline_panel,
            ocf_baseline=ocf_baseline,
            ocf_baseline_ontarget=ocf_baseline_ontarget,
            ocf_baseline_offtarget=ocf_baseline_offtarget,
            mds_baseline=mds_baseline,
            mds_baseline_ontarget=mds_baseline_ontarget,
            breakpoint_motif_baseline=breakpoint_motif_baseline,
            breakpoint_motif_baseline_ontarget=breakpoint_motif_baseline_ontarget,
            region_mds=region_mds_baseline,
            region_mds_exon=region_mds_exon_baseline,
            tfbs_baseline=tfbs_baseline,
            atac_baseline=atac_baseline,
            # On-target baselines (panel mode - uses panel-specific regions)
            tfbs_baseline_ontarget=tfbs_baseline_ontarget,
            atac_baseline_ontarget=atac_baseline_ontarget,
            fsc_gene_baseline=fsc_gene_baseline,
            fsc_region_baseline=fsc_region_baseline,
            fsd_baseline_ontarget=fsd_baseline_ontarget,
            gc_bias_ontarget=gc_bias_ontarget,
        )

        # Written only whole: every block this build should hold, and nothing its own validation
        # rejects (`IncompletePonError`, which the cleanup below lets through).
        logger.info(f"  Saving PON model to {output}")
        _save_pon_model(model, output, expected=blocks)

        model_elapsed = time.time() - model_start
        logger.info("-" * 60)
        logger.info(f"Model building complete ({model_elapsed:.1f}s)")
        logger.info("")
        logger.info("=" * 60)
        logger.info("PON MODEL SUMMARY")
        logger.info("=" * 60)
        logger.info(f"  Assay: {model.assay}")
        logger.info(f"  Samples: {model.n_samples}")
        logger.info(f"  Panel mode: {is_panel_mode}")
        logger.info(f"  Output: {output}")
        logger.info("")
        logger.info("BASELINES GENERATED:")
        logger.info("-" * 40)

        # Off-target baselines
        def _baseline_status(name, baseline, detail_fn=None):
            if baseline is None:
                return f"  {name}: ❌ Not generated"
            detail = detail_fn(baseline) if detail_fn else ""
            return f"  {name}: ✅ {detail}"

        logger.info(
            _baseline_status(
                "gc_bias",
                gc_bias,
                lambda b: f"{len(b.gc_bins)} bins" if hasattr(b, "gc_bins") else "OK",
            )
        )
        logger.info(
            _baseline_status(
                "fsd_baseline",
                fsd_baseline,
                lambda b: f"{len(b.arms)} arms" if hasattr(b, "arms") else "OK",
            )
        )
        logger.info(
            _baseline_status(
                "wps_baseline",
                wps_baseline,
                lambda b: (
                    f"{len(b.regions)} regions" if hasattr(b, "regions") else "OK"
                ),
            )
        )
        logger.info(
            _baseline_status(
                "wps_background",
                wps_background_baseline,
                lambda b: f"{len(b.groups)} groups" if hasattr(b, "groups") else "OK",
            )
        )
        logger.info(
            _baseline_status(
                "ocf_baseline",
                ocf_baseline,
                lambda b: (
                    f"{len(b.regions)} regions" if hasattr(b, "regions") else "OK"
                ),
            )
        )
        logger.info(_baseline_status("mds_baseline", mds_baseline, lambda b: "OK"))
        if is_panel_mode and mds_baseline_ontarget:
            logger.info(
                _baseline_status(
                    "mds_baseline_ontarget",
                    mds_baseline_ontarget,
                    lambda b: f"mean={b.mds_mean:.4f}",
                )
            )
        logger.info(
            _baseline_status(
                "region_mds",
                region_mds_baseline,
                lambda b: (
                    f"{len(b.gene_baseline)} genes"
                    if hasattr(b, "gene_baseline")
                    else "OK"
                ),
            )
        )
        logger.info(
            _baseline_status(
                "region_mds_exon",
                region_mds_exon_baseline,
                lambda b: (
                    f"{len(b.exon_baseline)} exons"
                    if hasattr(b, "exon_baseline")
                    else "OK"
                ),
            )
        )
        logger.info(
            _baseline_status(
                "tfbs_baseline",
                tfbs_baseline,
                lambda b: f"{len(b.labels)} labels" if hasattr(b, "labels") else "OK",
            )
        )
        logger.info(
            _baseline_status(
                "atac_baseline",
                atac_baseline,
                lambda b: f"{len(b.labels)} labels" if hasattr(b, "labels") else "OK",
            )
        )

        # Panel-mode baselines
        if is_panel_mode:
            logger.info("")
            logger.info("ON-TARGET BASELINES (Panel Mode):")
            logger.info("-" * 40)
            logger.info(
                _baseline_status(
                    "gc_bias_ontarget",
                    gc_bias_ontarget,
                    lambda b: (
                        f"{len(b.gc_bins)} bins" if hasattr(b, "gc_bins") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "fsd_baseline_ontarget",
                    fsd_baseline_ontarget,
                    lambda b: f"{len(b.arms)} arms" if hasattr(b, "arms") else "OK",
                )
            )
            # On-target Region Entropy baselines (capture-specific distributions)
            logger.info(
                _baseline_status(
                    "tfbs_baseline_ontarget",
                    tfbs_baseline_ontarget,
                    lambda b: (
                        f"{len(b.labels)} labels" if hasattr(b, "labels") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "atac_baseline_ontarget",
                    atac_baseline_ontarget,
                    lambda b: (
                        f"{len(b.labels)} labels" if hasattr(b, "labels") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "ocf_baseline_ontarget",
                    ocf_baseline_ontarget,
                    lambda b: (
                        f"{len(b.regions)} regions" if hasattr(b, "regions") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "ocf_baseline_offtarget",
                    ocf_baseline_offtarget,
                    lambda b: (
                        f"{len(b.regions)} regions" if hasattr(b, "regions") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "wps_baseline_panel",
                    wps_baseline_panel,
                    lambda b: (
                        f"{len(b.regions)} regions" if hasattr(b, "regions") else "OK"
                    ),
                )
            )
            logger.info(
                _baseline_status(
                    "fsc_gene_baseline",
                    fsc_gene_baseline,
                    lambda b: f"{len(b)} genes" if b else "OK",
                )
            )
            logger.info(
                _baseline_status(
                    "fsc_region_baseline",
                    fsc_region_baseline,
                    lambda b: f"{len(b)} regions" if b else "OK",
                )
            )

        logger.info("")
        logger.info("=" * 60)
        logger.info(f"✅ PON model built successfully: {output}")

    except Exception as exc:
        # On error, cleanup before re-raising -- but never when the caller
        # asked to keep the outputs. A failed build is exactly when the
        # completed samples are worth having: a rerun re-extracts every donor,
        # while `--from-outputs` reads the kept folders. Over the model build
        # as well as extraction: a build that stopped there (a table a baseline
        # could not read, a model it could not save) left the folder behind.
        if keep_sample_outputs is not None:
            logger.info(f"Build failed; per-sample outputs kept in {temp_output_dir}")
        elif temp_output_dir and Path(temp_output_dir).exists():
            shutil.rmtree(temp_output_dir)
            logger.debug(f"Cleaned up temp directory after error: {temp_output_dir}")
        if isinstance(exc, (TableError, PonBuildError)):
            # An expected stop: one line, whose message names files by their name only, and
            # exit 1. Its traceback can hold the path of a folder named for the patient, so
            # only --verbose shows it. Anything else is a bug, and keeps its traceback.
            logger.error(str(exc))
            logger.debug("traceback", exc_info=exc)
            raise typer.Exit(1) from None
        raise

    # Cleanup, unless the caller asked to keep the sample outputs.
    if keep_sample_outputs is not None:
        # Name the command, because "reuse them" was not actionable and the
        # cache could not in fact be reused until it started carrying the
        # motif tables. Re-aggregating is minutes; re-extracting is hours.
        logger.info(f"Kept per-sample outputs in {temp_output_dir}")
        if rebuild_argv is not None:
            _log_rebuild_command(
                rebuild_argv,
                Path(temp_output_dir),
                given,
                donor_names,
                output=output,
                stopped=False,
            )
    elif temp_output_dir and Path(temp_output_dir).exists():
        shutil.rmtree(temp_output_dir)
        logger.debug(f"Cleaned up temp directory: {temp_output_dir}")


def _log_rebuild_command(
    argv: Sequence[str],
    cache: Path,
    given: Sequence[str],
    admitted: Sequence[str],
    *,
    output: Path,
    stopped: bool,
) -> None:
    """Print the command that rebuilds this PON from the kept ``cache`` without re-reading a BAM:
    ``argv``, each part quoted for the shell, writing ``output``, with --allow-failures when fewer
    donors were ``admitted`` than the sample list gave (``given``, by name). An input that did not
    exist, or a BED donor the build refused, has no folder for the rebuild to see; it is counted
    all the same.

    The rebuild holds the folders to the checks the build held them to, by the same function, in
    the same order (`from_outputs.collect`): after a success it builds the same PON, refusing by
    name the folders of the donors this build failed or refused. After the build ``stopped`` on a
    donor, it is printed only when every donor given has a folder: a sequential build stops at its
    first failure, and a command printed then would rebuild from the donors before it, at or above
    the three-donor floor, and name none it never reached. The donors without a folder are named
    instead, and with none to rebuild from, no command is offered. A donor that failed has a folder
    the rebuild refuses: the record in it is incomplete (`incomplete_reason`). One whose run raised
    once its folder was complete was built from, as the rebuild builds from it (`_made_despite`).
    Printed after a stop, the command writes beside ``output``, named for its donors, never over
    it: the build wrote nothing there, and a PON there, an earlier build's, would be replaced by
    one built from fewer donors than this build was asked for.
    """
    if stopped:
        unreached = [name for name in given if not (cache / name).is_dir()]
        if unreached:
            logger.warning(
                f"  {len(unreached)} of {len(given)} donors were not reached, or failed before "
                f"writing one, so have no folder in the kept cache: {', '.join(unreached)}. A "
                "rebuild from it would leave them out; build again from the sample list, with a "
                "new --keep-sample-outputs."
            )
            return
        if not admitted:
            logger.warning(
                f"  None of its {len(given)} donors can be built from: build again from the "
                "sample list, with a new --keep-sample-outputs."
            )
            return
        output = output.with_name(
            f"{output.stem}.{len(admitted)}-of-{len(given)}-donors{output.suffix}"
        )
    command = [
        *argv,
        "-o",
        str(output),
        *(["--allow-failures"] if len(admitted) < len(given) else []),
    ]
    logger.info(
        "  Rebuild from them without re-reading a BAM "
        f"({len(admitted)} of {len(given)} donors):\n    {shlex.join(command)}"
    )
    if stopped:
        logger.info(
            f"  It writes {output.name}, beside the PON this build was to write: check it with "
            "`krewlyzer validate-pon`, then move it into place."
        )


def _compute_gc_bias_model(all_gc_data: List[dict]) -> GcBiasModel:
    """
    Compute GC bias curves from sample data.

    Uses Rust implementation for high performance.
    For each GC bin, compute median expected coverage across samples.

    Raises:
        RuntimeError: If computation fails
    """
    from krewlyzer import _core

    result = _core.pon_builder.compute_gc_bias_model(all_gc_data)
    if not result or "gc_bins" not in result:
        raise RuntimeError(
            "GC bias model computation failed: no data returned from Rust"
        )

    logger.info(f"GC bias model computed: {len(result['gc_bins'])} bins")
    return GcBiasModel(
        gc_bins=result["gc_bins"],
        short_expected=result["short_expected"],
        short_std=result["short_std"],
        intermediate_expected=result["intermediate_expected"],
        intermediate_std=result["intermediate_std"],
        long_expected=result["long_expected"],
        long_std=result["long_std"],
    )


def _as_plain_tsv(paths: List[str], staging: Path) -> List[str]:
    """Return every input as a plain TSV, materialising the ones that are not: the Rust readers
    take plain TSV only, and both routes hand on each donor's Parquet.

    Parquet and gzipped tables are read with ``read_exact_table`` and written
    out uncompressed into ``staging``. A plain TSV is passed on as it is.

    ``read_exact_table``, not ``read_table``: the caller has already resolved
    which file it wants, and ``read_table`` is parquet-first, so it would
    happily return a stale sibling instead of the file named here.

    Every input is read whole, a plain TSV too, which is then passed on as it
    is. One that cannot be read, or is missing, raises `UnreadableTableError`,
    named by its file and the error's class, never the error's message, which
    can carry the path; one without rows raises `UnusableTableError`, named.
    Each was left out of its baseline, by name, while the model counted its
    donor (#99).
    """
    from krewlyzer.core.output_utils import read_exact_table

    readable: List[str] = []
    for raw in paths:
        path = Path(raw)
        try:
            frame = read_exact_table(path)
        except Exception as exc:
            raise UnreadableTableError(path, exc) from exc
        if frame is None:
            raise UnreadableTableError(path, FileNotFoundError())
        if frame.empty:
            raise UnusableTableError(path, "has no rows")
        if path.suffix == ".tsv":
            readable.append(raw)
            continue
        materialised = staging / f"{len(readable):04d}.{path.name}.tsv"
        frame.to_csv(materialised, sep="\t", index=False)
        readable.append(str(materialised))
    return readable


def _compute_fsd_baseline(
    all_fsd_data: List[pd.DataFrame], fsd_paths: Optional[List[str]] = None
) -> Optional[FsdBaseline]:
    """
    Compute FSD baseline from sample data.

    Uses Rust implementation for high performance.
    FSD output format: DataFrame with 'region' column and size bin columns.

    Args:
        all_fsd_data: List of FSD DataFrames (unused, kept for API compat)
        fsd_paths: List of paths to FSD TSV files

    Returns:
        FsdBaseline or None if no data

    Raises:
        UnreadableTableError: A table that is missing or cannot be read, named.
        ValueError: A table with no rows or no size-bin columns, named.
    """
    if not fsd_paths:
        logger.warning("No FSD paths provided for baseline computation")
        return None

    from krewlyzer import _core

    # The Rust reader takes plain TSV -- `BufReader::lines()`, no gzip and no
    # parquet. Handed either, it once read no bin columns and skipped every
    # sample: 3 samples in, 0 arms out, exit 0. It now refuses the table.
    #
    # `run-all` writes `.FSD.parquet` and `.FSD.tsv.gz` and no plain `.tsv`, so
    # this is the normal case for any output directory rather than an edge one.
    # Normalising here rather than in each caller keeps the constraint in the
    # one place that knows about it.
    with tempfile.TemporaryDirectory(prefix="krewlyzer-fsd-") as staging:
        # A table that cannot be read, has no rows or no size-bin columns raises, by name: a
        # baseline without its donor would sit in a model whose digest and n_samples count it.
        # `--from-outputs` refuses such a donor before this is reached (`from_outputs.collect`).
        result = _core.pon_builder.compute_fsd_baseline(
            _as_plain_tsv(fsd_paths, Path(staging))
        )

    logger.info(f"FSD baseline computed: {len(result)} arms")
    arms = {}
    for arm, data in result.items():
        arms[arm] = {"expected": data["expected"], "std": data["std"]}

    # Get size bins from first arm
    first_arm = next(iter(result.values()))
    size_bins = first_arm.get("size_bins", list(range(65, 1000, 5)))

    return FsdBaseline(size_bins=size_bins, arms=arms)


def _compute_wps_baseline(
    wps_paths: List[str],
) -> tuple[Optional[WpsBaseline], Optional[WpsShapeBaseline]]:
    """
    Compute WPS baseline from Parquet vector format (v2.0).

    Uses Rust implementation for high performance.
    For each region, computes element-wise mean and std vectors across all samples.

    Args:
        wps_paths: List of paths to WPS Parquet files

    Returns:
        ``(vector baseline, shape baseline)``. Both come from the same Rust
        pass -- it already holds every sample's vectors for a region, and the
        Python side would have to re-read ~44 MB per sample to see them again.

    Raises:
        PonBuildError: no anchor is backed by `MIN_SAMPLES_PER_KEY` donors, so the baseline is
            empty: a cohort too small for one.
    """
    if not wps_paths:
        logger.warning("No WPS paths provided for baseline computation")
        return None, None

    from krewlyzer import _core

    logger.info(f"Computing WPS vector baseline from {len(wps_paths)} samples")
    result = _core.pon_builder.compute_wps_baseline(wps_paths)

    if not result:
        # "no data returned from Rust" named the wrong thing. The usual cause
        # is the >=3-sample floor added in 4cd634b dropping every anchor, which
        # is what a cohort below that floor looks like from here -- and the old
        # message sent the reader looking for a Rust bug instead.
        raise PonBuildError(
            f"WPS baseline is empty after reading {len(wps_paths)} sample(s). "
            f"Every anchor was backed by fewer than {MIN_SAMPLES_PER_KEY} "
            "samples, so none has a measurable spread. A cohort this small "
            "cannot support a WPS baseline -- see the 'skipped N of M anchors' "
            "line above for the count."
        )

    logger.info(f"WPS vector baseline computed: {len(result)} regions")

    # Convert to DataFrame for WpsBaseline (v2.0 vector format)
    rows = []
    for region_id, data in result.items():
        rows.append(
            {
                "region_id": region_id,
                "wps_nuc_mean": data.get("wps_nuc_mean", []),  # 200-element vector
                "wps_nuc_std": data.get("wps_nuc_std", []),  # 200-element vector
                "wps_tf_mean": data.get("wps_tf_mean", []),  # 200-element vector
                "wps_tf_std": data.get("wps_tf_std", []),  # 200-element vector
                "n_samples": data.get("n_samples", 0),
            }
        )

    # The derived shape quantities, keyed the same way. Kept in their own
    # baseline rather than as more columns on the vector one: these are scalars
    # per anchor and the vector table is already ~100M floats.
    shape_regions = {
        region_id: {
            **{
                f"{stat}_{moment}": float(data.get(f"{stat}_{moment}", float("nan")))
                for stat in WPS_SHAPE_STATS
                for moment in ("mean", "std")
            },
            "n_samples": int(data.get("n_samples", 0)),
        }
        for region_id, data in result.items()
    }
    shape = WpsShapeBaseline(regions=shape_regions)
    _log_baseline_quality(
        "WPS shape",
        pd.DataFrame(
            [
                {"region_id": r, "std": v["shape_corr_fisher_std"]}
                for r, v in shape_regions.items()
            ]
        ),
        "std",
        "anchor",
    )

    return WpsBaseline(regions=pd.DataFrame(rows), schema_version="2.0"), shape


def _compute_ocf_baseline(all_ocf_data: List[pd.DataFrame]) -> "Optional[OcfBaseline]":
    """
    Compute OCF baseline from sample data.

    Aggregates OCF scores per region across samples.
    """
    from .model import OcfBaseline

    if not all_ocf_data:
        return None

    # Concatenate all sample data
    combined = pd.concat(all_ocf_data, ignore_index=True)

    # Group by region and compute mean/std
    stats = combined.groupby("region_id").agg({"ocf": ["mean", "std"]}).reset_index()

    # Flatten column names
    stats.columns = ["region_id", "ocf_mean", "ocf_std"]
    stats["ocf_std"] = stats["ocf_std"].fillna(0.001)  # Handle single-sample case

    logger.info(f"OCF baseline: {len(stats)} regions, {len(all_ocf_data)} samples")

    return OcfBaseline(regions=stats)


def _compute_mds_baseline(all_mds_data: List[dict]) -> "Optional[MdsBaseline]":
    """
    Compute MDS baseline from sample data.

    Aggregates k-mer frequencies and MDS scores across samples.
    """
    from .model import MdsBaseline

    if not all_mds_data:
        return None

    # Collect all k-mer frequencies
    all_kmers = set()
    for sample in all_mds_data:
        if sample.get("kmers"):
            all_kmers.update(sample["kmers"].keys())

    # Compute mean/std for each k-mer
    kmer_expected = {}
    kmer_std = {}

    for kmer in all_kmers:
        values = []
        for sample in all_mds_data:
            if sample.get("kmers") and kmer in sample["kmers"]:
                values.append(sample["kmers"][kmer])

        if values:
            kmer_expected[kmer] = np.mean(values)
            # NaN, not 0.001: no spread is not a small spread, and a z
            # divided by 0.001 is a fabrication with three decimal places.
            kmer_std[kmer] = sample_std_or_nan(values)

    # Compute MDS mean/std
    mds_values = [s["mds"] for s in all_mds_data if s.get("mds") is not None]
    # mean 0.0 / std 1.0 would make `z` equal the raw MDS value -- about 0.95,
    # a perfectly ordinary-looking z-score for a baseline that was never fitted.
    mds_mean = float(np.mean(mds_values)) if mds_values else float("nan")
    mds_std = sample_std_or_nan(mds_values)

    logger.info(
        f"MDS baseline: {len(kmer_expected)} k-mers, {len(all_mds_data)} samples"
    )

    return MdsBaseline(
        kmer_expected=kmer_expected,
        kmer_std=kmer_std,
        mds_mean=mds_mean,
        mds_std=mds_std,
    )


def _compute_region_mds_exon_baseline(
    mds_exon_paths: List[str],
) -> "Optional[RegionMdsExonBaseline]":
    """Per-exon MDS baseline from sample ``MDS.exon`` tables.

    The finest localisation krewlyzer produces -- which exon, not which gene --
    and until now the only feature output with no baseline at all, so
    ``MDS.exon`` shipped a raw score no reader could put in context.

    Aggregated in Python rather than Rust like its per-gene sibling: 1,006
    (xs2) to 1,725 (xs1) rows per sample is a trivial groupby, and the FSC
    gene and region baselines already aggregate this way in this module.
    Adding a Rust entry point would be a second way to do the same thing.

    Keyed on ``(gene, name)``. ``name`` alone is not unique across genes, and
    coordinates would break whenever the panel BED is regenerated.

    A table that cannot be read raises `UnreadableTableError`, and one without
    the columns the baseline is built from `UnusableTableError`, as
    `--from-outputs` refuses it (`BUILT_FROM`).
    """
    from .model import RegionMdsExonBaseline

    if not mds_exon_paths:
        return None

    valid_paths = [p for p in mds_exon_paths if Path(p).exists()]
    if not valid_paths:
        logger.warning("No valid MDS.exon files found for region-MDS exon baseline")
        return None

    logger.info(
        f"Computing region-MDS exon baseline from {len(valid_paths)} samples..."
    )

    # Exactly each donor's file, the Parquet both routes hand on: a format-first read once took an
    # earlier run's table beside it in a kept cache and fitted the baseline from that run's values.
    from krewlyzer.core.output_utils import read_exact_table

    frames = []
    for path in valid_paths:
        try:
            frame = read_exact_table(Path(path))
        except Exception as exc:
            # Stopped on, not left out: the model's digest and n_samples count this donor.
            # `--from-outputs` refuses such a donor before this is reached.
            raise UnreadableTableError(Path(path), exc) from exc
        if frame is None:
            continue
        missing = [c for c in MDS_EXON_COLUMNS if c not in frame.columns]
        if missing:
            # Loud, not silent: a renamed column here would otherwise produce
            # an empty baseline that looks exactly like "no exon data".
            raise UnusableTableError(
                Path(path),
                f"is missing {missing}; found {sorted(frame.columns)}. "
                "Refusing to build a partial baseline.",
            )
        frames.append(frame[list(MDS_EXON_COLUMNS)])

    if not frames:
        logger.warning("No readable MDS.exon data for the exon baseline")
        return None

    combined = pd.concat(frames, ignore_index=True)
    combined["mds"] = pd.to_numeric(combined["mds"], errors="coerce")

    grouped = combined.groupby(["gene", "name"], sort=True)["mds"]
    stats = grouped.agg(["mean", "std", "count"])  # std is ddof=1 in pandas

    kept = stats[stats["count"] >= MIN_SAMPLES_PER_KEY]
    skipped = len(stats) - len(kept)

    exon_stats: Dict[tuple, Dict[str, float]] = {}
    for key, row in kept.iterrows():
        # A two-level MultiIndex from the (gene, name) groupby. Indexed rather
        # than unpacked: iterrows' key is untyped, and unpacking it leaves
        # mypy unable to infer either half.
        exon_key = (str(key[0]), str(key[1]))  # type: ignore[index]
        exon_stats[exon_key] = {
            "mds_mean": float(row["mean"]),
            "mds_std": sample_std_or_nan(grouped.get_group(key)),
            "n_samples": int(row["count"]),
        }

    baseline = RegionMdsExonBaseline(exon_baseline=exon_stats)
    frame = pd.DataFrame(
        [
            {"key": f"{g}|{n}", "mds_std": v["mds_std"]}
            for (g, n), v in exon_stats.items()
        ]
    )
    _log_baseline_quality("Region MDS exon", frame, "mds_std", "exon")
    if skipped:
        logger.warning(
            f"Region MDS exon baseline: skipped {skipped} of {len(stats)} exons "
            f"seen in fewer than {MIN_SAMPLES_PER_KEY} samples -- those exons "
            "get no z-score rather than one from an unmeasurable spread."
        )
    return baseline


def _compute_region_mds_baseline(
    mds_gene_paths: List[str],
) -> "Optional[RegionMdsBaseline]":
    """
    Compute Region MDS baseline from sample MDS.gene.tsv files.

    Uses Rust implementation for high performance.
    Aggregates per-gene MDS values across all samples.

    Args:
        mds_gene_paths: List of paths to MDS.gene.tsv files

    Returns:
        RegionMdsBaseline with per-gene mean/std MDS values

    Raises:
        UnreadableTableError, UnusableTableError: a table that cannot be read, or has no rows
            (`_as_plain_tsv`).
        PonBuildError: every table read, and none held a positive per-gene MDS.
        Any other failure propagates as itself: it once became a RuntimeError holding its
        message, bugs included, which could carry a path.
    """
    from .model import RegionMdsBaseline

    if not mds_gene_paths:
        return None

    logger.info(f"Computing region-MDS baseline from {len(mds_gene_paths)} samples...")

    # Plain TSV, as with FSD -- this Rust reader is the other `BufReader`
    # one. A `run-all` directory holds `.MDS.gene.parquet` and
    # `.MDS.gene.tsv.gz` and no plain `.tsv`, and handing either straight
    # over produced an empty result, one warning line, and a PON with no
    # `region_mds` block at all. `validate-pon` skips absent blocks, so
    # nothing downstream would have said so.
    with tempfile.TemporaryDirectory(prefix="krewlyzer-mdsgene-") as staging:
        # As for FSD: never fitted from the rest of the donors the model counts.
        result = _core.pon_builder.compute_region_mds_baseline(
            _as_plain_tsv(mds_gene_paths, Path(staging))
        )

    if not result:
        # Loud: every table read and none held a positive per-gene MDS, and a PON without
        # this block was written (#99).
        raise PonBuildError(
            f"region-MDS baseline is empty after reading {len(mds_gene_paths)} "
            "MDS.gene tables. They parsed but yielded no per-gene MDS -- "
            f"check the columns of {Path(mds_gene_paths[0]).name}"
        )

    # Convert to RegionMdsBaseline.
    #
    # No `0.0` / `1.0` defaults: that pair is a standard normal, so a
    # missing statistic would make z equal the raw MDS -- about 0.95, an
    # entirely ordinary-looking number. The same fabrication removed from
    # `_compute_mds_baseline` and `get_periodicity_stats`.
    gene_baseline = {}
    for gene, data in result.items():
        gene_baseline[gene] = {
            "mds_mean": data.get("mds_mean", float("nan")),
            "mds_std": data.get("mds_std", float("nan")),
            "mds_e1_mean": data.get("mds_e1_mean", float("nan")),
            "mds_e1_std": data.get("mds_e1_std", float("nan")),
            "n_samples": data.get("n_samples", 0),
        }

    logger.info(f"Region-MDS baseline: {len(gene_baseline)} genes")

    return RegionMdsBaseline(gene_baseline=gene_baseline)


def _log_baseline_quality(
    label: str, frame: "pd.DataFrame", std_col: str, key_col: str
) -> None:
    """Say out loud how much of a baseline is actually usable.

    A PON block reports its row count and nothing else, so a block that is
    entirely placeholder looks identical to one fitted from 47 samples. Every
    defect found in these models has been of that shape. This prints the one
    number that distinguishes them: how many entries carry a spread that was
    measured rather than assumed.
    """
    total = len(frame)
    if total == 0:
        logger.warning(f"{label} baseline: EMPTY -- no entries were fitted")
        return
    std = pd.to_numeric(frame[std_col], errors="coerce")
    unusable = int((~np.isfinite(std)).sum())
    usable = total - unusable
    logger.info(f"{label} baseline: {usable}/{total} {key_col}s with a measured spread")
    if unusable:
        logger.warning(
            f"{label} baseline: {unusable}/{total} {key_col}s have no measurable "
            f"spread and will yield no z-score. This is reported rather than "
            f"floored -- a z divided by a placeholder is not a measurement."
        )
    finite = std[np.isfinite(std)]
    if len(finite) > 1 and finite.nunique() == 1:
        logger.warning(
            f"{label} baseline: every {key_col} has the identical std "
            f"{finite.iloc[0]!r}. A baseline that cannot vary with the data is "
            f"the signature of a fabricated one -- check the source columns."
        )


def _compute_wps_background_baseline(
    wps_background_paths: List[str],
) -> "Optional[WpsBackgroundBaseline]":
    """
    Compute WPS background (Alu) baseline from sample WPS_background.parquet files.

    Aggregates nucleosome repeat length (NRL) and periodicity values across samples
    for Alu element stacking analysis.

    Rows whose NRL sits at the FFT search-band edge (`nrl_at_band_limit`) are
    excluded from the NRL fit but not from periodicity, and the group keeps its
    row either way -- with NaN when fewer than `MIN_SAMPLES_PER_KEY` rows
    measured an NRL. A group that xs1 can measure and xs2 cannot is itself
    information when the two models are compared, which a dropped row destroys.

    Args:
        wps_background_paths: List of paths to WPS_background.parquet files

    Returns:
        WpsBackgroundBaseline with per-group NRL/periodicity mean/std, plus
        `n_at_band_limit` and `n_nrl_fitted` recording why an NRL is absent

    Raises:
        UnusableTableError: a table has no ``group_id`` column.
        PonBuildError: no table has a column the block is built from.
        UnreadableTableError: a table cannot be read, or is gone.
        Any other failure propagates too. It once returned None, and the build wrote a PON
        without the block and reported success.
    """
    from krewlyzer.core.output_utils import read_exact_table

    from .model import WpsBackgroundBaseline

    if not wps_background_paths:
        return None

    # Filter to existing paths
    valid_paths = [p for p in wps_background_paths if Path(p).exists()]
    if not valid_paths:
        logger.warning("No valid WPS_background.parquet files found")
        return None

    logger.info(f"Computing WPS background baseline from {len(valid_paths)} samples...")

    # Load and aggregate WPS background data across samples
    all_groups = []
    for path in valid_paths:
        try:
            # Exactly the file handed on, as `collect` read it.
            df = read_exact_table(Path(path))
        except Exception as e:
            # Stops the build (below), as a table it cannot read must: it was left out at
            # DEBUG while the model's digest and n_samples counted its donor.
            raise UnreadableTableError(Path(path), e) from e
        # None only for a file gone since the check above. Either refusal names the table: one
        # left out here was still counted as a donor of this block (`baseline_donors`).
        if df is None:
            raise UnreadableTableError(Path(path), FileNotFoundError())
        if "group_id" not in df.columns:
            raise UnusableTableError(Path(path), "has no group_id column")
        all_groups.append(df)

    # Concatenate all samples
    combined = pd.concat(all_groups, ignore_index=True)

    # The columns this block is built from, as WPS_background actually
    # writes them. They were previously guessed as `nrl`/`period_score`;
    # neither has ever existed, so the `else` arm fired on every build and
    # every shipped PON carried a hardcoded 167.0/5.0/0.0/1.0 -- identical
    # across all four models and all 28 groups, from cohorts of 21 and 47.
    # Combined with the 0.8.x nrl_bp degeneracy that made nrl_z exactly
    # -3.4 for every sample ever produced.
    #
    # Named once (`WPS_BACKGROUND_COLUMNS`, which `--from-outputs` checks each
    # donor's table against), and their absence is fatal. A baseline that silently
    # substitutes a literal is worse than a missing one: it is present,
    # plausible, and passes every schema check.
    _, nrl_col, periodicity_col, limit_col = WPS_BACKGROUND_COLUMNS
    missing = [
        c for c in (nrl_col, periodicity_col, limit_col) if c not in combined.columns
    ]
    if missing:
        hint = ""
        if missing == [limit_col]:
            # By far the likeliest cause, and worth naming: pre-0.9.0
            # output has every other column. Met immediately on the 0.8.3
            # healthy-control corpus, which cannot seed this block.
            hint = (
                " This table looks like pre-0.9.0 output: everything else "
                "is present. Without the flag there is no way to tell a "
                "repeat length from the edge of the window it was searched "
                "in, so re-run WPS_background with 0.9.0 to build this "
                "block."
            )
        raise PonBuildError(
            f"WPS_background is missing {missing}; found "
            f"{sorted(combined.columns)}. Refusing to substitute a default "
            "-- a fabricated baseline cannot be told apart from a measured "
            f"one once it is written.{hint}"
        )

    # Aggregate by group_id.
    #
    # The NRL is fitted from the rows that measured one. `nrl_bp = 250` is
    # the top of the FFT search band, not a repeat length: across the xs2
    # duplex cohort all 174 band-limited rows carry exactly 250.0, one
    # unique value with zero variance, while the 414 others spread
    # 194.9 +/- 24.0. Averaging the two together reports the edge of the
    # search as the healthy expectation -- invariant #3, with the irony
    # that `nrl_at_band_limit` exists because of the original `nrl_bp`
    # degeneracy.
    #
    # Periodicity is fitted from *all* rows, including band-limited ones.
    # It was measured, not floored: the same 174 rows hold 174 distinct
    # periodicity values spanning 0.37-0.86. Only the peak position hit the
    # band edge; the peak's strength is still a measurement, and dropping
    # it would discard 30% of the cohort for no reason.
    group_stats = []
    for group_id in combined["group_id"].unique():
        group_data = combined[combined["group_id"] == group_id]
        at_limit = group_data[limit_col].fillna(False).astype(bool)
        nrl_fit = group_data.loc[~at_limit, nrl_col]

        # Below the floor there is no cohort to speak of, so the mean goes
        # too -- not just the spread. A "healthy baseline" averaged over
        # one donor is the same fabrication as a hardcoded one, and five
        # xs2 duplex groups land here (four with no usable row at all,
        # Chr13_All with exactly one).
        fittable = len(nrl_fit.dropna()) >= MIN_SAMPLES_PER_KEY

        group_stats.append(
            {
                "group_id": group_id,
                "n_samples": int(group_data[nrl_col].notna().sum()),
                # Recorded so the model says *why* a baseline is absent.
                # Without it an all-limited group is indistinguishable from
                # one that simply failed, and the reader cannot tell that
                # xs1 measured a group xs2 could not.
                "n_at_band_limit": int(at_limit.sum()),
                "n_nrl_fitted": int(len(nrl_fit.dropna())),
                # No floor. An unmeasurable spread yields NaN, which
                # propagates to an absent z rather than an enormous one --
                # dividing by a placeholder turns "no information" into
                # "infinite precision".
                "nrl_mean": float(nrl_fit.mean()) if fittable else float("nan"),
                "nrl_std": sample_std_or_nan(nrl_fit) if fittable else float("nan"),
                "periodicity_mean": group_data[periodicity_col].mean(),
                "periodicity_std": sample_std_or_nan(group_data[periodicity_col]),
            }
        )

    groups_df = pd.DataFrame(group_stats)
    _log_baseline_quality("WPS background", groups_df, "nrl_std", "group_id")

    return WpsBackgroundBaseline(groups=groups_df)


def _compute_fsc_gene_baseline(
    all_fsc_gene_data: List[Dict],
) -> "Optional[FscGeneBaseline]":
    """
    Compute FSC gene depth baseline from sample FSC.gene.tsv data.

    Aggregates normalized_depth values per gene across all samples.
    Requires minimum 3 samples per gene for reliable statistics.

    Args:
        all_fsc_gene_data: List of dicts, each {gene: normalized_depth}

    Returns:
        FscGeneBaseline with per-gene mean/std/n_samples

    Note:
        Panel mode only - requires --assay parameter during build-pon.
    """
    from .model import FscGeneBaseline
    from collections import defaultdict

    if not all_fsc_gene_data:
        logger.debug("No FSC gene data provided for baseline computation")
        return None

    logger.info(f"Computing FSC gene baseline from {len(all_fsc_gene_data)} samples...")

    # Aggregate depths per gene across all samples
    gene_values = defaultdict(list)
    for sample_data in all_fsc_gene_data:
        for gene, depth in sample_data.items():
            if depth is not None and not np.isnan(depth):
                gene_values[gene].append(depth)

    # Compute mean/std for genes with sufficient samples
    MIN_SAMPLES = 3
    data = {}
    skipped = 0

    for gene, values in gene_values.items():
        if len(values) >= MIN_SAMPLES:
            mean_depth = float(np.mean(values))
            # ddof=1: these are a sample of healthy donors, not the population.
            # np.std defaults to ddof=0 and understates the spread, which
            # inflates every z built from it -- by 2.5% at n=21.
            data[gene] = (mean_depth, sample_std_or_nan(values), len(values))
        else:
            skipped += 1

    if skipped > 0:
        logger.debug(f"FSC gene: skipped {skipped} genes with <{MIN_SAMPLES} samples")

    logger.info(f"FSC gene baseline: {len(data)} genes (min {MIN_SAMPLES} samples)")

    return FscGeneBaseline(data=data) if data else None


def _compute_fsc_region_baseline(
    all_fsc_region_data: List[Dict],
) -> "Optional[FscRegionBaseline]":
    """
    Compute FSC region (exon/probe) depth baseline from sample FSC.regions.tsv data.

    Aggregates normalized_depth values per region across all samples.
    Covers all exons (no filtering by variance).
    Requires minimum 3 samples per region for reliable statistics.

    Args:
        all_fsc_region_data: List of dicts, each {region_id: normalized_depth}

    Returns:
        FscRegionBaseline with per-region mean/std/n_samples

    Note:
        Region IDs are formatted as "chrom:start-end".
        Panel mode only - requires --assay parameter during build-pon.
    """
    from .model import FscRegionBaseline
    from collections import defaultdict

    if not all_fsc_region_data:
        logger.debug("No FSC region data provided for baseline computation")
        return None

    logger.info(
        f"Computing FSC region baseline from {len(all_fsc_region_data)} samples..."
    )

    # Aggregate depths per region across all samples
    region_values = defaultdict(list)
    for sample_data in all_fsc_region_data:
        for region_id, depth in sample_data.items():
            if depth is not None and not np.isnan(depth):
                region_values[region_id].append(depth)

    # Compute mean/std for regions with sufficient samples
    MIN_SAMPLES = 3
    data = {}
    skipped = 0

    for region_id, values in region_values.items():
        if len(values) >= MIN_SAMPLES:
            mean_depth = float(np.mean(values))
            # ddof=1: these are a sample of healthy donors, not the population.
            # np.std defaults to ddof=0 and understates the spread, which
            # inflates every z built from it -- by 2.5% at n=21.
            data[region_id] = (mean_depth, sample_std_or_nan(values), len(values))
        else:
            skipped += 1

    if skipped > 0:
        logger.debug(
            f"FSC region: skipped {skipped} regions with <{MIN_SAMPLES} samples"
        )

    logger.info(f"FSC region baseline: {len(data)} regions (min {MIN_SAMPLES} samples)")

    return FscRegionBaseline(data=data) if data else None


def _compute_tfbs_baseline(all_tfbs_data: List[dict]) -> "Optional[TfbsBaseline]":
    """
    Compute TFBS entropy baseline from sample data.

    Aggregates entropy values per TF label across samples.

    Args:
        all_tfbs_data: List of dicts, each {label: entropy_value}

    Returns:
        TfbsBaseline with per-label mean/std entropy
    """
    from .model import TfbsBaseline
    from krewlyzer.core.region_entropy_processor import RegionEntropyBaseline

    if not all_tfbs_data:
        return None

    # Build baseline using RegionEntropyBaseline.from_samples()
    baseline = RegionEntropyBaseline.from_samples(all_tfbs_data)

    logger.info(
        f"TFBS baseline: {len(baseline.data)} labels, {len(all_tfbs_data)} samples"
    )

    return TfbsBaseline(baseline=baseline)


def _compute_atac_baseline(all_atac_data: List[dict]) -> "Optional[AtacBaseline]":
    """
    Compute ATAC entropy baseline from sample data.

    Aggregates entropy values per cancer type label across samples.

    Args:
        all_atac_data: List of dicts, each {label: entropy_value}

    Returns:
        AtacBaseline with per-label mean/std entropy
    """
    from .model import AtacBaseline
    from krewlyzer.core.region_entropy_processor import RegionEntropyBaseline

    if not all_atac_data:
        return None

    # Build baseline using RegionEntropyBaseline.from_samples()
    baseline = RegionEntropyBaseline.from_samples(all_atac_data)

    logger.info(
        f"ATAC baseline: {len(baseline.data)} labels, {len(all_atac_data)} samples"
    )

    return AtacBaseline(baseline=baseline)


def _save_pon_model(
    model: PonModel, output: Path, expected: Sequence[str] = ()
) -> None:
    """Save PON model to Parquet file.

    A build passes the blocks its PON should hold (``expected``, `pon_gate.expected_blocks`), and
    the model is held to them, by the table about to be written, and to its own validation:
    short of either, `IncompletePonError`, and nothing is written. A block that came out empty is
    not written, so it is missing too. Without ``expected`` the model is written as it is, one
    block alone included.
    """
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    # Build metadata DataFrame
    metadata_df = pd.DataFrame(
        [
            {
                "table": "metadata",
                "schema_version": model.schema_version,
                "assay": model.assay,
                "build_date": model.build_date,
                "n_samples": model.n_samples,
                "reference": model.reference,
                "panel_mode": model.panel_mode,
                "target_regions_file": model.target_regions_file,
                "target_regions_sha256": model.target_regions_sha256,
                # Provenance. Inert for older readers -- PonModel.load goes
                # through meta.get(key, default), so unknown keys are ignored
                # and the four models already in the repo still load.
                "krewlyzer_version": model.krewlyzer_version,
                # The commit that built it: Phase 2.8 of the release guide diffs against it.
                "krewlyzer_commit": model.krewlyzer_commit,
                "cohort_digest": model.cohort_digest,
                "input_kind": model.input_kind,
                "cohort_label": model.cohort_label,
                # JSON: one cell per field. Null in every baseline row, so `baseline_digest`
                # skips it, as it does every metadata field.
                "baseline_donors": json.dumps(model.baseline_donors, sort_keys=True),
            }
        ]
    )

    # Build GC bias DataFrame
    gc_bias_rows = []
    if model.gc_bias:
        for i, gc_bin in enumerate(model.gc_bias.gc_bins):
            gc_bias_rows.append(
                {
                    "table": "gc_bias",
                    "gc_bin": gc_bin,
                    "short_expected": model.gc_bias.short_expected[i],
                    "short_std": model.gc_bias.short_std[i],
                    "intermediate_expected": model.gc_bias.intermediate_expected[i],
                    "intermediate_std": model.gc_bias.intermediate_std[i],
                    "long_expected": model.gc_bias.long_expected[i],
                    "long_std": model.gc_bias.long_std[i],
                }
            )

    gc_bias_df = pd.DataFrame(gc_bias_rows) if gc_bias_rows else pd.DataFrame()

    # Build FSD baseline DataFrame
    fsd_rows = []
    if model.fsd_baseline:
        for arm, data in model.fsd_baseline.arms.items():
            for i, size_bin in enumerate(model.fsd_baseline.size_bins):
                if i < len(data["expected"]):
                    fsd_rows.append(
                        {
                            "table": "fsd_baseline",
                            "arm": arm,
                            "size_bin": size_bin,
                            "expected": data["expected"][i],
                            "std": data["std"][i],
                        }
                    )

    fsd_df = pd.DataFrame(fsd_rows) if fsd_rows else pd.DataFrame()

    # Build WPS baseline DataFrame
    wps_df = pd.DataFrame()
    if model.wps_baseline and model.wps_baseline.regions is not None:
        wps_df = model.wps_baseline.regions.copy()
        wps_df["table"] = "wps_baseline"

    # Build WPS panel baseline DataFrame (panel mode only)
    wps_panel_df = pd.DataFrame()
    if model.wps_baseline_panel and model.wps_baseline_panel.regions is not None:
        wps_panel_df = model.wps_baseline_panel.regions.copy()
        wps_panel_df["table"] = "wps_baseline_panel"

    # Build OCF baseline DataFrame
    ocf_df = pd.DataFrame()
    if model.ocf_baseline and model.ocf_baseline.regions is not None:
        ocf_df = model.ocf_baseline.regions.copy()
        ocf_df["table"] = "ocf_baseline"

    # Build on-target OCF baseline DataFrame (panel mode)
    ocf_ontarget_df = pd.DataFrame()
    if model.ocf_baseline_ontarget and model.ocf_baseline_ontarget.regions is not None:
        ocf_ontarget_df = model.ocf_baseline_ontarget.regions.copy()
        ocf_ontarget_df["table"] = "ocf_baseline_ontarget"

    # Build off-target OCF baseline DataFrame (panel mode)
    ocf_offtarget_df = pd.DataFrame()
    if (
        model.ocf_baseline_offtarget
        and model.ocf_baseline_offtarget.regions is not None
    ):
        ocf_offtarget_df = model.ocf_baseline_offtarget.regions.copy()
        ocf_offtarget_df["table"] = "ocf_baseline_offtarget"

    # Build MDS baseline DataFrame
    mds_df = pd.DataFrame()
    if model.mds_baseline:
        mds_df = pd.DataFrame(
            [
                {
                    "table": "mds_baseline",
                    "mds_mean": model.mds_baseline.mds_mean,
                    "mds_std": model.mds_baseline.mds_std,
                    "kmer_expected": model.mds_baseline.kmer_expected,
                    "kmer_std": model.mds_baseline.kmer_std,
                }
            ]
        )

    # Build on-target MDS baseline DataFrame (panel mode)
    mds_ontarget_df = pd.DataFrame()
    if model.mds_baseline_ontarget:
        mds_ontarget_df = pd.DataFrame(
            [
                {
                    "table": "mds_baseline_ontarget",
                    "mds_mean": model.mds_baseline_ontarget.mds_mean,
                    "mds_std": model.mds_baseline_ontarget.mds_std,
                    "kmer_expected": model.mds_baseline_ontarget.kmer_expected,
                    "kmer_std": model.mds_baseline_ontarget.kmer_std,
                }
            ]
        )

    # Breakpoint-motif blocks. Same columns as the MDS blocks -- they reuse
    # `MdsBaseline` -- but `mds_mean`/`mds_std` are NaN, because MDS is defined
    # on end motifs and a number here would be a different statistic under the
    # same name.
    breakpoint_dfs = []
    for table, block in (
        ("breakpoint_motif_baseline", model.breakpoint_motif_baseline),
        (
            "breakpoint_motif_baseline_ontarget",
            model.breakpoint_motif_baseline_ontarget,
        ),
    ):
        if block:
            breakpoint_dfs.append(
                pd.DataFrame(
                    [
                        {
                            "table": table,
                            "mds_mean": float("nan"),
                            "mds_std": float("nan"),
                            "kmer_expected": block.kmer_expected,
                            "kmer_std": block.kmer_std,
                        }
                    ]
                )
            )

    # Build on-target FSD baseline DataFrame (panel mode)
    fsd_ontarget_rows = []
    if model.fsd_baseline_ontarget:
        for arm, data in model.fsd_baseline_ontarget.arms.items():
            for i, size_bin in enumerate(model.fsd_baseline_ontarget.size_bins):
                if i < len(data["expected"]):
                    fsd_ontarget_rows.append(
                        {
                            "table": "fsd_baseline_ontarget",
                            "arm": arm,
                            "size_bin": size_bin,
                            "expected": data["expected"][i],
                            "std": data["std"][i],
                        }
                    )

    fsd_ontarget_df = (
        pd.DataFrame(fsd_ontarget_rows) if fsd_ontarget_rows else pd.DataFrame()
    )

    # Build on-target GC bias DataFrame (panel mode)
    gc_bias_ontarget_rows = []
    if model.gc_bias_ontarget:
        for i, gc_bin in enumerate(model.gc_bias_ontarget.gc_bins):
            gc_bias_ontarget_rows.append(
                {
                    "table": "gc_bias_ontarget",
                    "gc_bin": gc_bin,
                    "short_expected": model.gc_bias_ontarget.short_expected[i],
                    "short_std": model.gc_bias_ontarget.short_std[i],
                    "intermediate_expected": model.gc_bias_ontarget.intermediate_expected[
                        i
                    ],
                    "intermediate_std": model.gc_bias_ontarget.intermediate_std[i],
                    "long_expected": model.gc_bias_ontarget.long_expected[i],
                    "long_std": model.gc_bias_ontarget.long_std[i],
                }
            )

    gc_bias_ontarget_df = (
        pd.DataFrame(gc_bias_ontarget_rows) if gc_bias_ontarget_rows else pd.DataFrame()
    )

    # Build TFBS baseline DataFrame
    tfbs_rows = []
    if model.tfbs_baseline and model.tfbs_baseline.baseline:
        for label, (mean, std) in model.tfbs_baseline.baseline.data.items():
            tfbs_rows.append(
                {
                    "table": "tfbs_baseline",
                    "label": label,
                    "entropy_mean": mean,
                    "entropy_std": std,
                }
            )
    tfbs_df = pd.DataFrame(tfbs_rows) if tfbs_rows else pd.DataFrame()

    # Build ATAC baseline DataFrame
    atac_rows = []
    if model.atac_baseline and model.atac_baseline.baseline:
        for label, (mean, std) in model.atac_baseline.baseline.data.items():
            atac_rows.append(
                {
                    "table": "atac_baseline",
                    "label": label,
                    "entropy_mean": mean,
                    "entropy_std": std,
                }
            )
    atac_df = pd.DataFrame(atac_rows) if atac_rows else pd.DataFrame()

    # =========================================================================
    # Build on-target TFBS baseline DataFrame (panel mode)
    # Separate table for on-target entropy which has different depth/variance
    # =========================================================================
    tfbs_ontarget_rows = []
    if model.tfbs_baseline_ontarget and model.tfbs_baseline_ontarget.baseline:
        for label, (mean, std) in model.tfbs_baseline_ontarget.baseline.data.items():
            tfbs_ontarget_rows.append(
                {
                    "table": "tfbs_baseline_ontarget",
                    "label": label,
                    "entropy_mean": mean,
                    "entropy_std": std,
                }
            )
    tfbs_ontarget_df = (
        pd.DataFrame(tfbs_ontarget_rows) if tfbs_ontarget_rows else pd.DataFrame()
    )

    # Build on-target ATAC baseline DataFrame (panel mode)
    atac_ontarget_rows = []
    if model.atac_baseline_ontarget and model.atac_baseline_ontarget.baseline:
        for label, (mean, std) in model.atac_baseline_ontarget.baseline.data.items():
            atac_ontarget_rows.append(
                {
                    "table": "atac_baseline_ontarget",
                    "label": label,
                    "entropy_mean": mean,
                    "entropy_std": std,
                }
            )
    atac_ontarget_df = (
        pd.DataFrame(atac_ontarget_rows) if atac_ontarget_rows else pd.DataFrame()
    )

    # Build FSC gene baseline DataFrame (panel mode)
    fsc_gene_rows = []
    if model.fsc_gene_baseline:
        for gene, (mean, std, n_samples) in model.fsc_gene_baseline.data.items():
            fsc_gene_rows.append(
                {
                    "table": "fsc_gene_baseline",
                    "gene": gene,
                    "depth_mean": mean,
                    "depth_std": std,
                    "n_samples": n_samples,
                }
            )
    fsc_gene_df = pd.DataFrame(fsc_gene_rows) if fsc_gene_rows else pd.DataFrame()

    # Build FSC region baseline DataFrame (panel mode)
    fsc_region_rows = []
    if model.fsc_region_baseline:
        for region_id, (mean, std, n_samples) in model.fsc_region_baseline.data.items():
            fsc_region_rows.append(
                {
                    "table": "fsc_region_baseline",
                    "region_id": region_id,
                    "depth_mean": mean,
                    "depth_std": std,
                    "n_samples": n_samples,
                }
            )
    fsc_region_df = pd.DataFrame(fsc_region_rows) if fsc_region_rows else pd.DataFrame()

    # Build Region MDS baseline DataFrame
    region_mds_rows = []
    if model.region_mds and model.region_mds.gene_baseline:
        for gene, data in model.region_mds.gene_baseline.items():  # type: ignore[assignment]
            region_mds_rows.append(
                {
                    "table": "region_mds",
                    "gene": gene,
                    "mds_mean": data.get("mds_mean", 0.0),
                    "mds_std": data.get("mds_std", 1.0),
                    "mds_e1_mean": data.get("mds_e1_mean"),
                    "mds_e1_std": data.get("mds_e1_std"),
                    "n_samples": data.get("n_samples", 0),
                }
            )
    region_mds_df = pd.DataFrame(region_mds_rows) if region_mds_rows else pd.DataFrame()

    # Build Region MDS exon baseline DataFrame.
    #
    # `gene` and `name` are stored as separate columns rather than a joined
    # key: the reader needs both anyway, and a delimiter would be one more
    # thing that can collide with an exon name.
    region_mds_exon_rows: List[Dict] = []
    if model.region_mds_exon and model.region_mds_exon.exon_baseline:
        for (gene, exon_name), entry in model.region_mds_exon.exon_baseline.items():
            region_mds_exon_rows.append(
                {
                    "table": "region_mds_exon",
                    "gene": gene,
                    "name": exon_name,
                    "mds_mean": entry.get("mds_mean"),
                    "mds_std": entry.get("mds_std"),
                    "n_samples": entry.get("n_samples", 0),
                }
            )
    region_mds_exon_df = (
        pd.DataFrame(region_mds_exon_rows) if region_mds_exon_rows else pd.DataFrame()
    )

    # Build WPS shape baseline DataFrame -- scalars per anchor, kept apart
    # from the 200-element vector table.
    wps_shape_rows: List[Dict] = []
    if model.wps_shape_baseline and model.wps_shape_baseline.regions:
        for region_id, entry in model.wps_shape_baseline.regions.items():
            wps_shape_rows.append(
                {"table": "wps_shape_baseline", "region_id": region_id, **entry}
            )
    wps_shape_df = pd.DataFrame(wps_shape_rows) if wps_shape_rows else pd.DataFrame()

    # Build WPS Background baseline DataFrame
    wps_background_df = pd.DataFrame()
    if (
        model.wps_background_baseline
        and model.wps_background_baseline.groups is not None
    ):
        wps_background_df = model.wps_background_baseline.groups.copy()
        wps_background_df["table"] = "wps_background"

    all_dfs = [metadata_df]
    if not gc_bias_df.empty:
        all_dfs.append(gc_bias_df)
    if not fsd_df.empty:
        all_dfs.append(fsd_df)
    if not wps_df.empty:
        all_dfs.append(wps_df)
    if not wps_panel_df.empty:
        all_dfs.append(wps_panel_df)
    if not ocf_df.empty:
        all_dfs.append(ocf_df)
    if not ocf_ontarget_df.empty:
        all_dfs.append(ocf_ontarget_df)
    if not ocf_offtarget_df.empty:
        all_dfs.append(ocf_offtarget_df)
    if not mds_df.empty:
        all_dfs.append(mds_df)
    if not mds_ontarget_df.empty:
        all_dfs.append(mds_ontarget_df)
    all_dfs.extend(breakpoint_dfs)
    if not fsd_ontarget_df.empty:
        all_dfs.append(fsd_ontarget_df)
    if not gc_bias_ontarget_df.empty:
        all_dfs.append(gc_bias_ontarget_df)
    if not tfbs_df.empty:
        all_dfs.append(tfbs_df)
    if not atac_df.empty:
        all_dfs.append(atac_df)
    # On-target entropy baselines (panel mode)
    if not tfbs_ontarget_df.empty:
        all_dfs.append(tfbs_ontarget_df)
    if not atac_ontarget_df.empty:
        all_dfs.append(atac_ontarget_df)
    # FSC gene/region baselines (panel mode)
    if not fsc_gene_df.empty:
        all_dfs.append(fsc_gene_df)
    if not fsc_region_df.empty:
        all_dfs.append(fsc_region_df)
    if not region_mds_df.empty:
        all_dfs.append(region_mds_df)
    if not region_mds_exon_df.empty:
        all_dfs.append(region_mds_exon_df)
    if not wps_shape_df.empty:
        all_dfs.append(wps_shape_df)
    if not wps_background_df.empty:
        all_dfs.append(wps_background_df)

    from krewlyzer.core.output_utils import write_parquet

    combined_df = pd.concat(all_dfs, ignore_index=True)
    if expected:
        present = set(combined_df["table"])
        missing = [block for block in expected if block not in present]
        errors = model.validate()
        if missing or errors:
            raise IncompletePonError(model, missing, errors)
    write_parquet(combined_df, output)

    # Log summary
    n_gc = len(gc_bias_rows)
    n_fsd = len(fsd_rows)
    n_wps = len(wps_df) if not wps_df.empty else 0
    n_ocf = len(ocf_df) if not ocf_df.empty else 0
    n_mds = len(model.mds_baseline.kmer_expected) if model.mds_baseline else 0
    n_fsd_on = len(fsd_ontarget_rows)
    n_gc_on = len(gc_bias_ontarget_rows)
    n_fsc_gene = len(fsc_gene_rows)
    n_fsc_region = len(fsc_region_rows)
    logger.info(f"Saved PON model: {output}")
    if model.panel_mode:
        logger.info(f"   Panel mode: ON (targets: {model.target_regions_file})")
        if n_fsd_on > 0:
            logger.info(f"   FSD on-target: {n_fsd_on} arm×size entries")
        if n_gc_on > 0:
            logger.info(f"   GC on-target: {n_gc_on} bins")
        if n_fsc_gene > 0:
            logger.info(f"   FSC gene: {n_fsc_gene} genes")
        if n_fsc_region > 0:
            logger.info(f"   FSC region: {n_fsc_region} regions")
    logger.info(f"   GC bias: {n_gc} bins")
    logger.info(f"   FSD baseline: {n_fsd} arm×size entries")
    logger.info(f"   WPS baseline: {n_wps} regions")
    logger.info(f"   OCF baseline: {n_ocf} regions")
    logger.info(f"   MDS baseline: {n_mds} k-mers")
