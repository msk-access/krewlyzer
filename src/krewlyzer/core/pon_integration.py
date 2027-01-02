"""
PON (Panel of Normals) integration module.

Provides shared functionality for loading PON models and computing
background/periodicity z-scores used by the WPS processor.

Note: Tool-specific z-score functions (FSC, FSD, WPS, OCF, TFBS, ATAC) have
been migrated to Rust for performance and are called via _core.<module>.
See the following Rust entry points:
    - _core.fsd.apply_pon_logratio      → fsd_processor.py
    - _core.wps.apply_pon_zscore        → wps_processor.py
    - _core.region_entropy.apply_pon_zscore → region_entropy_processor.py
    - _core.ocf.apply_pon_zscore        → ocf_processor.py
"""

from pathlib import Path
from typing import TYPE_CHECKING, Mapping, Optional, Sequence
import logging

from krewlyzer.pon.model import GENOME_WIDE_GROUP

if TYPE_CHECKING:
    from krewlyzer._core import Targets

    from .gc_assets import GcModelChoice

logger = logging.getLogger("core.pon_integration")


class UnusablePonError(ValueError):
    """A PON the run was asked to score against cannot be used: unreadable, or refused.

    An error, not a warning: carrying on gave an unscored run recorded as
    ``pon_applied=False`` -- indistinguishable from a deliberate ``--skip-pon`` -- and
    ``validate-output`` then stopped requiring every z-score column. A ``ValueError``, like
    every other bad ``--pon-model`` argument, so each tool reports it as an error line.
    """


def load_pon_model(
    pon_path: Path, *, assay: Optional[str], targets: Optional["Targets"]
):
    """
    Load a PON model from disk.

    Refuses a model older than `MIN_PON_VERSION`. 0.9.0 changed what the
    features mean, so an earlier PON is not stale, it is measuring something
    else -- and every z-score computed against it is wrong in a way no schema
    check can see. Recording the version was only half of that guard; this is
    the half that acts on it.

    Refusing rather than warning, because the alternative is the failure this
    whole release exists to remove: a plausible number nobody questions. A
    warning in a log nobody reads is not a guard.

    Refuses a model built for another assay, too: its baselines are fitted to donors
    measured on other regions, so every z-score compares the sample with regions it
    was not measured on. Assays compare without case; a run or a model naming no
    assay has nothing to compare. Every route loads here, so every route refuses it
    (run-all alone once did).

    Refuses a model built on other targets than the run's (`refuse_other_targets`), for the
    same reason: its baselines are fitted to the regions its donors were measured on. Here,
    so that run-all, every single tool and `check-pon` refuse the same PONs.

    Args:
        pon_path: Path to the PON parquet file
        assay: The run's assay, or None for a run that names none. Required, so no
            route leaves it out unnoticed.
        targets: The run's targets as `resolve_target_regions` read them, or None for a
            run without targets (WGS). Required for the same reason.

    Returns:
        The loaded PonModel.

    Raises:
        UnusablePonError: the file cannot be loaded, the model is too old to score against,
            or it was built for another assay.
        ConfigurationMismatch: the model was built on other targets than the run's.
    """
    from krewlyzer.pon.model import PonModel
    from krewlyzer.pon.provenance import check_pon_version

    from krewlyzer.core.output_utils import NamesStoredAsNumbersError

    try:
        pon = PonModel.load(pon_path)
    except NamesStoredAsNumbersError as e:
        # Its own message names the file and says to rebuild it; the wrapping below would name
        # the file twice and give two remedies.
        raise UnusablePonError(f"{e} Until then, --skip-pon runs without a PON.") from e
    except Exception as e:
        raise UnusablePonError(
            f"PON {Path(pon_path).name} cannot be loaded ({type(e).__name__}: {e}); "
            "refusing to run unscored. Pass a readable PON, or --skip-pon to run without one."
        ) from e

    complaint = check_pon_version(pon.krewlyzer_version, Path(pon_path).name)
    if complaint:
        raise UnusablePonError(complaint)
    if assay and pon.assay and assay.lower() != pon.assay.lower():
        raise UnusablePonError(
            f"PON {Path(pon_path).name} was built for assay '{pon.assay}', and this run is "
            f"'{assay}'. Pass the PON built for {assay}, or --skip-pon to run without one."
        )
    refuse_other_targets(pon, targets, name=Path(pon_path).name)

    logger.info(
        f"Loaded PON model: {pon.assay} (n={pon.n_samples}, "
        f"built for {pon.krewlyzer_version or 'unknown'})"
    )
    return pon


def load_requested_pon(
    pon_path: Optional[Path],
    record_dir: Optional[Path] = None,
    sample: Optional[str] = None,
    *,
    targets: Optional["Targets"],
    assay: Optional[str],
    output_format: str,
    compress: bool,
):
    """The PON a run resolved, loaded **before any work**; None when no PON was resolved.

    Every caller loads here, right after `resolve_pon_model`, so an unusable PON stops the run
    before a single table is written. Loading after the pass left unscored tables under their
    final names, beside whatever completion marker the directory already had.

    ``targets`` and ``assay`` are the run's, for `load_pon_model`, which refuses a PON built on
    other targets or for another assay.

    A single tool passes ``record_dir`` and ``sample``: if that sample's record says it was
    scored against another PON, scoring it against this one is refused (run-all, which rewrites
    the whole record, passes neither).
    """
    if not pon_path:
        return None
    pon = load_pon_model(pon_path, assay=assay, targets=targets)
    if record_dir is not None and sample:
        from .output_provenance import refuse_a_second_pon

        refuse_a_second_pon(
            Path(record_dir),
            sample,
            pon,
            Path(pon_path),
            output_format=output_format,
            compress=compress,
        )
    return pon


def refuse_other_targets(pon, targets: Optional["Targets"], *, name: str) -> None:
    """Refuse to score against a PON built on other targets than the run's.

    A baseline is fitted to the regions its donors were measured on, so a sample measured on
    other targets, or on none, would be compared with regions it was not measured on, under
    `pon_applied=True`. Targets are compared by `regions_digest`, the digest of their parsed
    intervals: the same targets gzipped, `chr`-named or in another order are the same.
    A panel PON that records no digest cannot show its targets and is refused on every run,
    a WGS run included, where two empty digests would otherwise agree, and its message opens
    with that cause: every bundled PON records none and names the run's own file. ``name`` is
    the PON's file name, which the refusal names. Called by `load_pon_model`, so by every route
    that loads a PON. Raises `ConfigurationMismatch`, which every caller reports and exits on.
    """
    from .output_provenance import ConfigurationMismatch, regions_digest

    recorded = pon.target_regions_sha256
    built_on = pon.target_regions_file or "none (WGS)"
    if recorded == regions_digest(targets) and (recorded or not pon.panel_mode):
        logger.info(f"PON targets match this run's: {built_on}")
        return
    run_on = "none (WGS)" if targets is None else Path(targets.path).name
    if pon.panel_mode and not recorded:
        named = (
            f" (it names {pon.target_regions_file})" if pon.target_regions_file else ""
        )
        raise ConfigurationMismatch(
            f"PON {name} records no digest of its targets' intervals{named}, so it cannot show "
            f"they are this run's ({run_on}): it was built before krewlyzer recorded one. Its "
            "baselines are fitted to the regions its donors were measured on. Rebuild it with "
            "build-pon on this run's targets, or pass --skip-pon to write the features unscored."
        )
    raise ConfigurationMismatch(
        f"PON {name} was built on targets {built_on}; this run's are {run_on}. Its baselines are "
        "fitted to the regions its donors were measured on, so this sample cannot be z-scored "
        "against them. Targets are compared by a digest of their parsed intervals: a PON built "
        "before that digest (which records a digest of the file's bytes) must be rebuilt with "
        "build-pon on this run's targets. Pass a PON built on them, or --skip-pon to write the "
        "features unscored."
    )


def refuse_uncorrected_scoring(
    pon,
    *,
    gc_correct: bool,
    skip_pon: bool,
    choices: Optional[Mapping[str, "GcModelChoice"]] = None,
    populations: Sequence[str] = (),
    bed_path: Optional[Path] = None,
) -> None:
    """Refuse to z-score GC-weighted features against a PON unless they are corrected as its donors
    were.

    Every PON baseline is fitted to GC-corrected donors (`from_outputs.gc_reason` refuses a donor
    without its GC models), so an uncorrected FSC, FSR, FSD, WPS, OCF, TFBS or ATAC
    scored against one carries the sample's GC bias as signal, under `pon_applied=True`. That is
    every fragment under `--no-gc-correct`, and a population's fragments when it has no model:
    no model stands in for another, so they run uncorrected. ``choices`` are the run's models by
    population (`gc_assets.resolve_gc_models`), ``populations`` the ones it corrects with; without
    them only the switch and the PON are checked, as run-all does before extraction and `check-pon`
    before any sample. Corrected otherwise than the donors is no better. A model whose hash is not
    that of the donors' (`PonModel.gc_models`) is refused, saying what differs
    (`gc_assets.what_differs`), and so is every sample against a PON that names none, unless old
    PONs are allowed (`provenance.old_pon_allowed`). Models an extraction below the PON's floor
    fitted, by the release recorded beside ``bed_path`` (`output_provenance.extraction_release`),
    are refused as an older PON is (`provenance.check_extraction_version`), and so are models whose
    record cannot be read. ``bed_path`` is the BED the models were found beside, and goes with
    ``choices``.

    Called before any table is scored by run-all (before extraction for the switch, after it for
    the models), `run_features` and `region-entropy`; motif and region-MDS z-score tables nothing
    GC-weights, and do not call it. Raises `ConfigurationMismatch`, which every caller reports
    and exits on.
    """
    if pon is None or skip_pon:
        return
    from .output_provenance import ConfigurationMismatch

    if not gc_correct:
        raise ConfigurationMismatch(
            "--no-gc-correct with a PON: its baselines are fitted to GC-corrected donors, so "
            "uncorrected features cannot be z-scored against them. Pass --skip-pon to write "
            "them unscored, or drop --no-gc-correct."
        )
    from krewlyzer.pon.provenance import (
        ALLOW_OLD_PON_ENV,
        check_extraction_version,
        old_pon_allowed,
    )

    if not pon.gc_models and not old_pon_allowed():
        raise ConfigurationMismatch(
            "The PON does not name the GC models its donors were corrected with, so nothing shows "
            "that a sample is corrected as they were: it was built before krewlyzer recorded them. "
            "Rebuild it with build-pon, or pass --skip-pon to write the features unscored. To "
            f"score against it anyway, set {ALLOW_OLD_PON_ENV}=1."
        )
    if choices is None:  # no model is known yet: run-all before extraction
        return
    missing = [p for p in populations if not choices[p].found]
    if missing:
        named = " and ".join(
            f"{p.replace('_', '-')} GC model ({choices[p].reason})" for p in missing
        )
        raise ConfigurationMismatch(
            f"No {named}: those fragments run without GC correction, and the PON's baselines "
            "are fitted to GC-corrected donors, so they cannot be z-scored against them. "
            "Extraction fits a model only from enough of a population's fragments, and its log "
            "says why it fitted none. Pass --skip-pon to write the features unscored, or "
            "re-extract with GC correction and keep its models beside the BED."
        )
    from .gc_assets import what_differs
    from .output_provenance import extraction_release

    # A caller's error, not a record's: not to be reported as a record that cannot be read.
    if bed_path is None:
        raise TypeError(
            "refuse_uncorrected_scoring: choices without the BED they are beside"
        )
    try:
        release = extraction_release(bed_path)
    except Exception as exc:  # what the record says decides: one unread says nothing
        raise ConfigurationMismatch(
            f"The record beside the BED cannot be read ({type(exc).__name__}), so nothing shows "
            "which release fitted its GC models, and its features cannot be z-scored against the "
            "PON's baselines. Re-extract the sample, or pass --skip-pon to write the features "
            "unscored."
        ) from exc
    complaint = check_extraction_version(release)
    if complaint:
        raise ConfigurationMismatch(complaint)
    differing = [
        f"{p.replace('_', '-')}, in {what_differs(choices[p].identity, pon.gc_models[p])}"
        for p in (populations if pon.gc_models else ())
        if choices[p].sha256 != pon.gc_models[p]["sha256"]
    ]
    if differing:
        raise ConfigurationMismatch(
            "This sample's GC models are not the ones the PON's donors were corrected with: they "
            f"differ {'; '.join(differing)}. Its features are not on the PON's scale and cannot be "
            "z-scored against it. Extract the sample as the donors were, pass a PON whose donors "
            "were extracted as it was, or pass --skip-pon to write the features unscored."
        )


def compute_nrl_zscore(
    observed_nrl: float, pon, group_id: str = GENOME_WIDE_GROUP
) -> Optional[float]:
    """
    Compute NRL (Nucleosome Repeat Length) z-score.

    Compares sample NRL (from Rust FFT) against healthy reference
    from WPS background baseline.

    NRL ~180-200bp in healthy plasma; deviations indicate
    altered nucleosome spacing (cancer signature).

    Args:
        observed_nrl: NRL in bp from FFT analysis (nrl_bp column)
        pon: Loaded PonModel with wps_background_baseline
        group_id: Group identifier (default: the genome-wide group)

    Returns:
        Z-score or None if not computable
    """
    if pon is None or pon.wps_background_baseline is None:
        return None

    return pon.wps_background_baseline.compute_nrl_zscore(observed_nrl, group_id)


def compute_periodicity_zscore(
    observed_periodicity: float, pon, group_id: str = GENOME_WIDE_GROUP
) -> Optional[float]:
    """
    Compute periodicity z-score.

    Periodicity measures the strength of nucleosome signal from FFT.
    Higher values indicate more regular nucleosome positioning.

    Args:
        observed_periodicity: Periodicity score from FFT
        pon: Loaded PonModel with wps_background_baseline
        group_id: Group identifier (default: the genome-wide group)

    Returns:
        Z-score or None if not computable
    """
    if pon is None or pon.wps_background_baseline is None:
        return None

    stats = pon.wps_background_baseline.get_periodicity_stats(group_id)
    if stats is None:
        return None

    mean, std = stats
    if std > 0:
        return (observed_periodicity - mean) / std
    return 0.0
