"""
GC models: what a sample's are fitted against, where they are, or why there is none.

Only extraction fits a model, one for each population of its fragments, and writes it beside the BED
(`write_gc_models`). Every feature reads it there through `resolve_gc_models`, or, with none, runs
without GC correction, and `report_gc_models` says which and why. run-all's mFSD takes
run_features' choice; the single `mfsd` tool reads a BAM, so it takes its models by name
(`--gc-model`). A single tool whose choice is not the one the sample's record names stops
(`output_provenance.refuse_a_different_gc_choice`).
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Mapping, Optional
import logging

from krewlyzer._core import Blacklist, GcFit, Targets

from .asset_resolution import read_blacklist
from .output_provenance import (
    bed_as_extracted,
    record_beside_bed,
    recorded_gc_models,
    regions_digest,
)

logger = logging.getLogger("krewlyzer.core.gc_assets")


#: Share of fragments on contigs the reference lacks above which it is warned about. Extract itself
#: refuses a wrong reference (a primary contig absent, or a length mismatch) before reading; what
#: remains is decoys and alts, recorded in the metadata whatever the share.
CONTIG_MISMATCH_WARN_SHARE = 0.01


def check_reference_contigs(n_missing: int, n_fetch_failed: int, n_total: int) -> float:
    """Report extract's contig counts; return the share of fragments on contigs the reference lacks.

    Those fragments, and any whose reference fetch failed, have no GC and enter no GC model. A
    wrong reference never reaches here: extract refuses it from the BAM header.
    """
    share = n_missing / n_total if n_total else 0.0
    if share > CONTIG_MISMATCH_WARN_SHARE:
        logger.warning(
            f"{share:.1%} of fragments are on contigs missing from the reference "
            "(decoys, alts, unplaced); their GC is unresolved and they enter no GC model"
        )
    if n_fetch_failed:
        logger.warning(
            f"{n_fetch_failed} fragments' reference sequence could not be fetched; "
            "their GC is unresolved and they enter no GC model"
        )
    return share


#: The way past a bundled file that is missing or cannot be read.
DATA_CLONE_WAY_OUT = (
    "Point KREWLYZER_DATA_DIR at a data clone that has it, with its LFS files fetched."
)
#: The other way past one that only a GC model needs. Not for a PON: it is made from GC-corrected
#: features.
UNCORRECTED_WAY_OUT = (
    "Only extract and run-all, with --no-gc-correct, can go without it."
)


def _bundled_list(path: Path, assets, other_way_out: str) -> Blacklist:
    """A bundled list; ValueError when it is missing, a Git LFS pointer, or cannot be read."""
    try:
        return read_blacklist(path)
    except ValueError as e:
        reason = assets.missing_data_reason()
        raise ValueError(
            f"This run needs {path.name}. {e}"
            + (f" ({reason})" if reason else "")
            + f". {DATA_CLONE_WAY_OUT} {other_way_out}"
        ) from None


def captured_repeats(
    assets, assay: Optional[str], targets: "Optional[Targets]"
) -> Optional[Blacklist]:
    """The repeats a panel's probes also capture: the BED marks the fragments on one, the off-target
    GC model is fitted without them, and off target they count as 1. None for a whole genome, and for
    targets krewlyzer has no such list for (``assay`` is None, or not one of `assets.GC_MASKED`).

    Raises:
        ValueError: the bundled list is missing, is a Git LFS pointer, or cannot be read.
    """
    path = assets.gc_mask(assay) if targets is not None else None
    other_way_out = "Only mfsd, without --gc-model, can go without it."
    return _bundled_list(path, assets, other_way_out) if path else None


@dataclass(frozen=True)
class OffTargetTerritory:
    """What the off-target GC model leaves out beside the run's blacklist and 1,000 bases round
    each target, and where its expected counts are saved, if they are."""

    mask: Optional[Blacklist]
    saved: Optional[Path]


def resolve_off_target_territory(
    assets, assay: Optional[str], targets: "Optional[Targets]"
) -> OffTargetTerritory:
    """The list a run's off-target GC model leaves out beside its blacklist:

    - for a whole genome, the places a 100-base read cannot be placed in. Extraction drops reads
      that match several places, so few fragments or none may come from there, which would pass for
      GC bias. Not for a panel: its fits were not better without them (`.agents/memory/decisions/
      gc-model.md`);
    - for a panel, the repeats its probes also capture, which hold too many fragments. Targets
      krewlyzer has no such list for (``assay`` is None, or not one of `assets.GC_MASKED`) run
      without one, and are warned about.

    Raises:
        ValueError: a bundled list is missing, is a Git LFS pointer, or cannot be read.
    """

    if targets is None:
        unplaceable = _bundled_list(assets.not_unique, assets, UNCORRECTED_WAY_OUT)
        return OffTargetTerritory(unplaceable, assets.gc_expected("wgs"))
    repeats = captured_repeats(assets, assay, targets)
    if repeats is None:
        logger.warning(
            f"There is no list of captured repeats for {assay or 'these targets'}: probes also pull "
            "in off-target repeats, and the off-target GC model may take that for GC bias"
        )
    return OffTargetTerritory(repeats, assets.gc_expected(assay) if assay else None)


def saved_expected_counts(territory: OffTargetTerritory) -> Optional[Path]:
    """The file the off-target model's expected counts are saved in; None when there is none, and
    the extraction counts them. Raises ValueError for a Git LFS pointer."""
    from krewlyzer.assets import is_lfs_pointer

    saved = territory.saved
    if saved is None or not saved.is_file():
        logger.info(
            "The counts the off-target GC model is fitted against are not saved for this genome and "
            "these targets, so this run makes them: minutes for a whole genome. "
            "`krewlyzer build-gc-reference` saves them"
        )
        return None
    if is_lfs_pointer(saved):
        raise ValueError(
            f"{saved.name} is a Git LFS pointer, not the file: run `git lfs pull` in the data "
            f"clone. {UNCORRECTED_WAY_OUT}"
        )
    return saved


#: The populations a GC model is fitted on. Panel runs fit both.
POPULATIONS = ("off_target", "on_target")
#: What the GC model of each population is known by (`_core.gc.gc_model_identity`).
GcIdentities = Dict[str, Dict[str, str]]
#: Why no model is used: the run turned GC correction off (`--no-gc-correct`).
GC_DISABLED = "gc correction disabled"
#: Why a run without targets has nothing on-target.
NOT_PANEL = "not panel mode"


def gc_model_path(directory: Path, sample: str, population: str) -> Path:
    """The file of the GC model an extraction fitted for ``population``, one of `POPULATIONS`."""
    from krewlyzer.validate.contract import GC_MODEL_TABLES

    return Path(directory) / f"{sample}{GC_MODEL_TABLES[population]}"


def write_gc_models(
    fits: Mapping[str, GcFit], directory: Path, sample: str
) -> Dict[str, Path]:
    """Write the GC models an extraction fitted. Returns the files written, by population: none for
    one without a model, which `report_gc_models` warns about."""
    written = {}
    for population, fit in fits.items():
        if fit.reason is not None:
            continue
        path = gc_model_path(directory, sample, population)
        fit.write(path)
        written[population] = path
        logger.info(
            f"Wrote the {population.replace('_', '-')} GC model: {path.name}, fitted on "
            f"{fit.fit_fragments:,} fragments"
        )
    return written


def gc_model_fields(
    fits: Mapping[str, GcFit], mask: Optional[Blacklist]
) -> Dict[str, Any]:
    """The record's columns on the GC models of an extraction: for each population its model's hash
    or why it has none, and what the fit says of itself. ``fits`` is empty when correction was off.

    No later run rewrites them, for they are of the models beside the BED, but one column:
    ``gc_correction_applied_*``, whether the features are corrected, which run-all sets to what it
    did (`output_provenance.gc_fields`). It is written before any feature exists, so that a single
    tool that would correct otherwise stops.
    """
    identities = {population: fit.identity or {} for population, fit in fits.items()}
    fields: Dict[str, Any] = {
        "gc_mask": regions_digest(mask) or "none",
        "gc_reference_sha256": next(
            (each["reference_sha256"] for each in identities.values() if each), ""
        ),
    }
    for population in POPULATIONS:
        tag = population.replace("_", "")  # off_target -> offtarget
        fit = fits.get(population)
        if fit is None:
            reason: Optional[str] = NOT_PANEL if fits else GC_DISABLED
        else:
            reason = fit.reason
        identity = identities.get(population, {})
        fields[f"gc_model_{tag}"] = identity.get("sha256", f"none:{reason}")
        fields[f"gc_territory_{tag}"] = identity.get("territory_sha256", "")
        fields[f"gc_correction_applied_{tag}"] = fit is not None and not reason
        fields[f"gc_fit_fragments_{tag}"] = fit.fit_fragments if fit else 0
        fields[f"gc_unweighted_fragments_{tag}"] = (
            fit.unweighted_fragments if fit else 0
        )
        for share in ("capped_share", "clamped_share", "widened_share"):
            value = getattr(fit, share) if fit else None
            fields[f"gc_{share}_{tag}"] = float("nan") if value is None else value
    return fields


def recorded_identities(row: Mapping[str, Any]) -> GcIdentities:
    """What each GC model of a sample is known by, from its record's ``row`` (`gc_model_fields`):
    one for each population it must have a model of."""
    return {
        population: {
            "sha256": row[f"gc_model_{population.replace('_', '')}"],
            "reference_sha256": row["gc_reference_sha256"],
            "territory_sha256": row[f"gc_territory_{population.replace('_', '')}"],
        }
        for population in gc_populations_needed(bool(row["panel_mode"]))
    }


def what_differs(ours: Mapping[str, str], theirs: Mapping[str, str]) -> str:
    """In words, why the hashes of two GC models differ, from what each is known by."""
    parts = {
        "reference_sha256": "the reference",
        "territory_sha256": (
            "the regions they are fitted on (targets, blacklist and repeats)"
        ),
    }
    differing = [words for part, words in parts.items() if ours[part] != theirs[part]]
    return " and ".join(differing) or "how they are fitted"


def remove_gc_models(directory: Path, sample: str) -> list:
    """Remove a sample's GC models, before a run's own take their place. Returns the paths removed.

    Called as an extraction moves its BED in (`sample_processor._move_extraction_in`), not before it
    starts: a run that fails leaves the earlier models with the BED they were fitted on. A model an
    earlier run left beside a new BED would be taken for the new BED's whenever this run fits none.
    """
    removed = []
    for population in POPULATIONS:
        model = gc_model_path(directory, sample, population)
        if model.exists():
            model.unlink()
            removed.append(model)
    if removed:
        logger.info(
            f"Removed {len(removed)} GC model(s) left by an earlier run: "
            + ", ".join(p.name for p in removed)
        )
    return removed


def gc_populations_needed(panel_mode: bool) -> tuple:
    """The models a sample must have to count as GC-corrected: panel runs fit both."""
    return POPULATIONS if panel_mode else ("off_target",)


@dataclass(frozen=True)
class GcModelChoice:
    """The GC model a run weighs one population's fragments by, or why there is none."""

    path: Optional[Path] = None
    #: What it is known by (`_core.gc.gc_model_identity`); empty without one.
    identity: Mapping[str, str] = field(default_factory=dict)
    reason: str = (
        ""  # why there is none; never a filename (filenames carry the sample ID)
    )

    @property
    def found(self) -> bool:
        return self.path is not None

    @property
    def sha256(self) -> str:
        """The model's compatibility hash, or "" without one."""
        return self.identity.get("sha256", "")

    def __str__(self) -> str:
        """As a message says it, and as the record's `gc_model_*` does, but for a shorter hash."""
        return self.sha256[:12] if self.found else f"none:{self.reason}"


#: A run's choice for each population.
GcModelChoices = Dict[str, GcModelChoice]


def resolve_gc_models(
    bed_path: Path, *, gc_correct: bool, panel_mode: bool
) -> GcModelChoices:
    """The GC model each population's fragments are weighed by, for every feature of a sample.

    Only the files beside the BED count, under the BED's stem: the models extraction fitted on its
    fragments and wrote with them. One elsewhere, such as in the folder a tool writes to, may be
    another extraction's, so it is never used. Beside the BED means where extraction wrote it, as the
    BED check places it (`output_provenance.bed_as_extracted`): in a Nextflow task, a BED the
    pipeline extracted is linked in from that extraction's folder, with its models.

    Raises:
        RuntimeError: a model there cannot be read, or is not the one the record beside the BED names.
            Features would run uncorrected, or corrected with another territory's weights, under a
            record that says otherwise.
    """
    if not gc_correct:
        return {p: GcModelChoice(reason=GC_DISABLED) for p in POPULATIONS}
    from krewlyzer import _core

    bed_path = bed_as_extracted(bed_path)
    stem = bed_path.name.removesuffix(".gz").removesuffix(".bed")
    recorded = recorded_gc_models(record_beside_bed(bed_path), POPULATIONS)

    def resolve(population: str) -> GcModelChoice:
        if population not in gc_populations_needed(panel_mode):
            return GcModelChoice(reason=NOT_PANEL)
        path = gc_model_path(bed_path.parent, stem, population)
        named = recorded[population]
        if not path.exists():
            if named.startswith("none:"):
                return GcModelChoice(reason=named.removeprefix("none:"))
            missing = f"no {path.name.removeprefix(stem)} beside the BED"
            return GcModelChoice(
                reason=missing + (", though its record names one" if named else "")
            )
        try:
            identity = _core.gc.gc_model_identity(path)
        except ValueError as e:
            raise RuntimeError(
                f"{e}; refusing to run rather than record a correction that did not happen"
            ) from None
        choice = GcModelChoice(path, identity)
        if named and named != choice.sha256:
            raise RuntimeError(
                f"{path.name} is not the GC model the record beside the BED names "
                f"({named[:12] if not named.startswith('none') else named}; the file's is "
                f"{choice}). Extract the sample again"
            )
        return choice

    return {population: resolve(population) for population in POPULATIONS}


def report_gc_models(
    choices: Mapping[str, GcModelChoice], *, panel_mode: bool, log: logging.Logger
) -> None:
    """Log the model of each population the run has, and warn of one that is missing: why, and what
    can be done. The one place that says it, for extract, run-all and every tool."""
    for population in gc_populations_needed(panel_mode):
        choice, label = choices[population], population.replace("_", "-")
        if choice.path is not None:
            log.info(f"GC model ({label}): {choice.path.name} [{choice}]")
        elif choice.reason == GC_DISABLED:
            log.info(f"No {label} GC model: {choice.reason}")
        else:
            log.warning(
                f"No {label} GC model: {choice.reason}. The {label} fragments run without GC "
                "correction in every table, never with another population's model. Only extraction "
                "fits one, from enough fragments; keep its models beside the BED"
            )
