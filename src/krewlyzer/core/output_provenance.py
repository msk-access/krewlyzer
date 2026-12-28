"""Record, in the product itself, what produced a sample and what it was scored against.

`{sample}.metadata.parquet` is the downstream consumer's **completion marker**:
a sample without it is dropped from the cohort silently (invariant #2). It
recorded the genome, the assay, the filters and whether GC correction ran — and
nothing at all about the code version or the PON.

The version *was* recorded, in `{sample}.features.json`. Downstream reads
Parquet only and never that file, so the one fact needed to tell two runs apart
lived precisely where the product ignores it.

That became load-bearing in 0.9.0. This release changed what several columns
*mean* — every FSD `_logR` was previously scored against the wrong size bin,
`pon_stability` was wrong by a median of 4709%, and WPS gained seven columns.
Every one of those defects produced output that was present, finite and
plausible. Given a results directory, there was no way to answer *was this
produced before or after the fix?* except by re-running it.

Five fields answer it:

``krewlyzer_version``      which code wrote this sample
``pon_applied``            whether any feature was z-scored at all
``pon_model``              which model, by **basename** — never the full path,
                           which would pin the operator's home directory into a
                           shipped table
``pon_cohort_digest``      which healthy cohort that model was fitted to; the
                           salted digest from `pon/provenance.py`, so it answers
                           "the same cohort?" without naming anyone
``pon_krewlyzer_version``  the release the model was stamped with

`pon_applied` is the one a reader acts on. A `--skip-pon` run and a run with no
PON are both legitimately unscored, and look identical to a reader counting
columns. (A PON that was asked for and cannot be used stops the run instead:
`pon_integration.UnusablePonError`.) Recording
the distinction is also what lets `validate-output` require the PON-derived
columns when — and only when — a PON was actually used.

The same problem one level down is the optional stages run-all carries on past (UXM, mFSD,
Region-MDS, gene FSC, panel WPS, TFBS, ATAC, and the MDS z-scores): "not requested" and
"requested and failed" both leave a table absent. `record_stage_outcomes` writes which, as
`{stage}_status` and `{stage}_error`.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Mapping, Optional, Sequence, Tuple

from .output_utils import (
    read_exact_table,
    remove_earlier_tables,
    TABLE_EXTENSIONS,
    resolve_table_path,
    table_extensions,
    table_formats,
    table_paths,
    write_table,
)

if TYPE_CHECKING:  # pandas is imported where it is used, as everywhere in this module
    import pandas as pd

    from krewlyzer._core import Targets
    from krewlyzer.identity import CodeIdentity

logger = logging.getLogger("core.output_provenance")

#: The columns this module adds that extraction does not, so a record holding one was written by a
#: later stage (`refuse_a_record_in_use`). Named once so the gate and the tests can both refer to
#: them without restating the list (invariant #5, one level down). `provenance_fields` also
#: writes `identity.IDENTITY_COLUMNS`, which extraction writes too.
PROVENANCE_COLUMNS = (
    "krewlyzer_version",
    "pon_applied",
    "pon_model",
    "pon_cohort_digest",
    "pon_digest",
    "pon_krewlyzer_version",
)


def provenance_fields(
    pon: Any = None,
    pon_path: Optional[Path] = None,
) -> Dict[str, Any]:
    """The provenance to record for one sample.

    ``pon`` is the loaded model and ``pon_path`` the file it came from; pass
    neither for an unscored run. Both are required for ``pon_applied`` to be
    True: a path without a loaded model is not a scored run. The code that ran is recorded beside
    the version (`identity.identity_fields`).
    """
    from krewlyzer import __version__
    from krewlyzer.identity import identity_fields

    applied = pon is not None and pon_path is not None
    return {
        "krewlyzer_version": __version__,
        **identity_fields(),
        "pon_applied": applied,
        # Basename only. The full path would put the operator's home directory
        # into a table that ships, which `scripts/check_phi_guard.sh` exists to
        # keep out of this project.
        "pon_model": Path(pon_path).name if (applied and pon_path) else "",
        "pon_cohort_digest": (
            str(getattr(pon, "cohort_digest", "") or "") if applied else ""
        ),
        # What the PON holds, not who it was fitted to: a PON rebuilt from the same donors keeps
        # its name and cohort digest and changes this.
        "pon_digest": str(getattr(pon, "pon_digest", "") or "") if applied else "",
        "pon_krewlyzer_version": (
            str(getattr(pon, "krewlyzer_version", "") or "") if applied else ""
        ),
    }


def record_path(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> Optional[Path]:
    """The metadata file a run of this format reads its record from: its own, else whatever exists.

    One rule for the stamp and the second-PON check, so the two never read different copies (a
    TSV run beside an earlier run's `.parquet`, or the reverse).
    """
    base = output_dir / f"{sample}.metadata"
    own = table_paths(base, output_format=output_format, compress=compress)[0]
    return own if own.exists() else resolve_table_path(base)


def _flag(value: Any) -> bool:
    """A recorded boolean, with an empty cell false: `bool(NaN)` is True, so an empty
    `pon_applied` read back from TSV counted as applied."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return False
    return bool(value)


def _as_text(value: Any) -> str:
    """A recorded field as text, with None and NaN both empty: an empty field reads back from
    TSV as NaN, which `str()` turns into "nan" and made the same PON look like another.
    """
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    return str(value)


def refuse_a_second_pon(
    output_dir: Path,
    sample: str,
    pon: Any,
    pon_path: Path,
    *,
    output_format: str,
    compress: bool,
) -> None:
    """Refuse to score a sample against a PON other than the one its record names.

    `pon_applied` is one record per sample. A single tool scoring against another PON would
    leave tables from two PONs under a record that names one, and nothing would flag it.
    """
    from .pon_integration import UnusablePonError

    existing = record_path(
        output_dir, sample, output_format=output_format, compress=compress
    )
    frame = _read_record(existing)
    if frame is None or frame.empty or "pon_applied" not in frame.columns:
        return
    if not _flag(frame["pon_applied"].iloc[0]):
        return
    ours = provenance_fields(pon, pon_path)
    recorded = {
        key: frame[key].iloc[0] if key in frame.columns else None
        for key in ("pon_model", "pon_cohort_digest", "pon_digest")
    }
    # The digest when both sides have one; a record written before it existed falls back to the
    # name and cohort digest, so a single tool still runs in a directory an older run-all scored.
    if _as_text(recorded["pon_digest"]) and ours["pon_digest"]:
        compared: tuple = ("pon_digest",)
    else:
        compared = ("pon_model", "pon_cohort_digest")
    if any(_as_text(recorded[k]) != _as_text(ours[k]) for k in compared):
        raise UnusablePonError(
            f"{sample} was scored against {recorded['pon_model']} "
            f"(cohort {recorded['pon_cohort_digest']}); refusing to score it against "
            f"{pon_path.name} as well. Re-run run-all to rescore the whole sample, or use "
            "the same PON."
        )


class ConfigurationMismatch(ValueError):
    """A run whose settings differ from the ones the folder's record holds. Raised before
    anything is written."""


class GcChoiceMismatch(ConfigurationMismatch):
    """A tool whose GC factor tables differ from the ones the sample's record names. Raised before
    anything is written."""


def gc_fields(choices: Mapping[str, Any]) -> Dict[str, Any]:
    """The record's GC columns for a run's tables, one `gc_assets.GcFactorsChoice` per population:
    which kind of table the population's features correct with, or why none (`record()`), and
    whether one does. Every writer goes through it: extraction, and a run that owns the record.
    Readers spell the column names themselves: `refuse_a_different_gc_choice`,
    `from_outputs.gc_reason`, the validate report's GC chart and the output contract."""
    fields: Dict[str, Any] = {}
    for population, choice in choices.items():
        tag = population.replace("_", "")  # off_target -> offtarget
        fields[f"gc_factors_{tag}"] = choice.record()
        fields[f"gc_correction_applied_{tag}"] = bool(choice.found)
    return fields


def refuse_a_different_gc_choice(
    output_dir: Path,
    sample: str,
    choices: Mapping[str, Any],
    *,
    populations: Sequence[str],
    output_format: str,
    compress: bool,
) -> None:
    """Refuse a tool that would correct a sample's features with other GC tables than its record
    names.

    Extraction records the tables (`write_extraction_outputs`) and a single tool never rewrites
    them (`stamp_metadata`), so a tool correcting otherwise (`--no-gc-correct` in a corrected
    folder, or a table removed since) would leave features corrected two ways under a record that
    names one. The first tool to reach the record used to write it, and every later one kept it:
    `fsd` then `wps --no-gc-correct` left an uncorrected WPS recorded as corrected. Called by
    `run_features` for a single tool and by `region-entropy`, once their tables are found and
    before any work; not by run-all or the PON build, which own the record they write.

    ``choices`` are this run's tables by population, ``populations`` the ones it corrects with.
    Only those are compared, and only where the record holds the field: a record written before
    extraction recorded them names none. Refused: a table on one side only, or two kinds. Two nones
    are not: both runs are uncorrected, whatever their reasons.
    """
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    if frame is None or frame.empty:
        return
    differing = []
    for population in populations:
        column = f"gc_factors_{population.replace('_', '')}"
        recorded = _as_text(frame[column].iloc[0]) if column in frame.columns else ""
        ours = choices[population]
        if not recorded or recorded == ours.record():
            continue
        if recorded.startswith("none") and not ours.found:
            continue
        differing.append(
            f"{population.replace('_', '-')}: the record says {recorded}, "
            f"this run {ours.record()}"
        )
    if differing:
        raise GcChoiceMismatch(
            f"{sample} in {Path(output_dir).name}/ is GC-corrected with other tables than this "
            "run would use: "
            + "; ".join(differing)
            + ". Its features would be corrected two ways under a record that names one. Rerun "
            "with the GC setting the record names, restore the table extraction wrote beside the "
            "BED, or use a fresh output folder."
        )


#: The read filters extraction applied, as the record names them. They decide which fragments
#: the BED holds, and every table is made from those fragments or, for the motif, Region-MDS and
#: mFSD tables, from the BAM read again under the filters that tool takes. (UXM reads the BAM at a
#: fixed mapq of 20 whatever the record names, so it is no table of the folder's fragments:
#: `contract.feature_table_suffixes`.) A rerun with other filters
#: therefore mixes two fragment sets under one record: run-all kept a BED `extract --mapq 30` wrote
#: and made its motif tables at mapq 20. (Region-MDS takes no duplicate or proper-pair filter: it
#: always drops duplicates, whatever the record says. Neither it nor mFSD applies the blacklist.)
#:
#: The blacklist is one of them: extraction drops the fragments it covers, as it drops those under
#: the mapq. Recorded by content (`blacklist_digest`), not by name: two files can share a name, and
#: the bundled one sits at another path in every install.
#:
#: Recorded truthfully only since the duplicate and proper-pair columns were added: every record a
#: release wrote said 20/65/1000 whatever the run used, and none held either column or any
#: blacklist. So a record holding all six can be compared, and one that does not may hold values
#: its run did not use (`filters_vouched`).
FILTER_FIELDS = (
    "filters_mapq",
    "filters_min_length",
    "filters_max_length",
    "filters_skip_duplicates",
    "filters_require_proper_pair",
    "filters_blacklist_sha256",
)

#: The settings that decide which tables a run writes, or what they are made from, as the record
#: names them. A rerun with other values writes another set of tables, and whatever the first run
#: wrote that the second does not is left looking current: a panel folder rerun without its assay
#: rewrites `TFBS` but not `TFBS.ontarget`, which then reads as its own (Greptile on #98). `genome`,
#: `assay`, `target_regions`, `target_regions_sha256` and the filters are written at extraction;
#: `fsc_e1_aggregation` by run-all's own stamp. The target BED is compared by name and by its
#: intervals (`regions_digest`): by name alone, another `targets.bed` passed as the same
#: one, and a rerun it gave no on-target fragment kept the first run's on-target tables (#143). A
#: record from before the digest is compared by name, with a WARNING, and run-all extracts its BED
#: again (`targets_vouched`).
CONFIGURATION_FIELDS = (
    "genome",
    "assay",
    "target_regions",
    "target_regions_sha256",
    "fsc_e1_aggregation",
    *FILTER_FIELDS,
)


def _file_sha256(path: Path) -> str:
    """The SHA-256 of a file's bytes: the same file at any path gives the same value, and an
    edited one another."""
    import hashlib

    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def blacklist_digest(path: Optional[Path]) -> str:
    """The `filters_blacklist_sha256` of a blacklist (`_file_sha256`), or "" for none applied."""
    return "" if path is None else _file_sha256(path)


def regions_digest(regions: Optional[Targets]) -> str:
    """The digest a record holds of the targets a run read, or "" for none (WGS). It is of their
    intervals: the same targets plain or gzipped, `chr`-prefixed or not, in any order, are one.
    """
    return "" if regions is None else regions.sha256


def target_settings(targets: Optional[Targets]) -> Dict[str, str]:
    """The two `CONFIGURATION_FIELDS` that say which targets a run read, each "" for none (WGS).
    By content too: another BED of the same name is another configuration (#143)."""
    return {
        "target_regions": "" if targets is None else targets.path,
        "target_regions_sha256": regions_digest(targets),
    }


def filter_settings(
    *,
    mapq: int,
    minlen: int,
    maxlen: int,
    skip_duplicates: Optional[bool] = None,
    require_proper_pair: Optional[bool] = None,
    blacklist: Optional[Path] = None,
) -> Dict[str, Any]:
    """The `FILTER_FIELDS` a run takes, for `refuse_a_different_configuration`. A filter the entry
    point does not take (None) is left out, so it is not compared. ``blacklist`` is the file the
    run applies (`resolve_exclude_regions`), compared by `blacklist_digest`."""
    values = {
        "filters_mapq": mapq,
        "filters_min_length": minlen,
        "filters_max_length": maxlen,
        "filters_skip_duplicates": skip_duplicates,
        "filters_require_proper_pair": require_proper_pair,
        "filters_blacklist_sha256": (
            blacklist_digest(blacklist) if blacklist is not None else None
        ),
    }
    return {k: v for k, v in values.items() if v is not None}


def filters_vouched(frame: Any) -> bool:
    """Whether a record's filters are what its run applied: it holds all six `FILTER_FIELDS`,
    which only a record written since they were recorded truthfully does."""
    return frame is not None and all(f in frame.columns for f in FILTER_FIELDS)


def targets_vouched(frame: Any) -> bool:
    """Whether a record can show which target BED split its BED: it holds `target_regions_sha256`,
    which only a record written since #143's fix does, or it names no target BED, which leaves
    nothing to show. Judged by `comparable_setting`, not truthiness: an empty field reads back from
    a TSV record as NaN, which is truthy."""
    if frame is None:
        return False
    if "target_regions_sha256" in frame.columns:
        return True
    named = (
        frame["target_regions"].iloc[0] if "target_regions" in frame.columns else None
    )
    return comparable_setting("target_regions", named) == ""


def record_vouches_for_targets(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> bool:
    """Whether the sample's record can show which target BED its BED was split with.

    For a cache, as `record_vouches_for_filters`: a record from before the digest names the target
    BED by file name only, which another `targets.bed` matched, and the BED it split, reused, kept
    the earlier run's on-target tables (#143). run-all extracts such a BED again.
    """
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    return frame is not None and not frame.empty and targets_vouched(frame)


def _recorded_code(recorded: Mapping[str, Any]) -> Optional[Tuple[str, bool]]:
    """The commit and the uncommitted-changes flag a record's row holds, or None when it holds
    either not (`IDENTITY_COLUMNS`), written before they were recorded, or holds a flag that is
    neither true nor false: unknown is not clean. As settings are compared: a TSV reads an empty
    commit back as a missing value, and "False" as truthy text."""
    from krewlyzer.identity import IDENTITY_COLUMNS

    if any(field not in recorded for field in IDENTITY_COLUMNS):
        return None
    dirty = _FLAG_TEXT.get(str(recorded["krewlyzer_dirty"]).strip().lower())
    if dirty is None:
        return None
    return comparable_setting("krewlyzer_commit", recorded["krewlyzer_commit"]), dirty


def _code_text(code: Optional[Tuple[str, bool]]) -> str:
    """A `_recorded_code` for a message."""
    if code is None:
        return "unrecorded"
    commit, dirty = code
    return (
        f"{commit[:12] or 'unidentified'}{' with uncommitted changes' if dirty else ''}"
    )


def other_code_reason(
    recorded: Mapping[str, Any], own: "CodeIdentity"
) -> Optional[str]:
    """Why output whose record holds ``recorded`` was made by other code than ``own``, or None.

    One folder, one code (#99): output made by another commit was computed by other code, whatever
    release they share, and output made with uncommitted changes by code no commit names. A record
    without `IDENTITY_COLUMNS` was written before they were recorded; one whose commit is empty (a
    TSV reads an empty cell back as a missing value) by a package built without one; one whose
    `krewlyzer_dirty` is neither true nor false does not say whether its code was clean. The
    caller says what to do about it.
    """
    from krewlyzer.identity import IDENTITY_COLUMNS

    code = _recorded_code(recorded)
    if code is None:
        missing = [field for field in IDENTITY_COLUMNS if field not in recorded]
        if not missing:
            return (
                f"krewlyzer_dirty holds neither true nor false ({recorded['krewlyzer_dirty']!r}): "
                "whether its code had uncommitted changes is unknown"
            )
        were = "it was" if len(missing) == 1 else "they were"
        return f"records no {', '.join(missing)}: written before {were} recorded"
    commit, dirty = code
    if not commit:
        return (
            "code not identified: made by code that named no commit (a package built without "
            "one, or a source tree git could not name)"
        )
    if commit != own.commit:
        return (
            f"made by another commit, {commit[:12]} "
            f"(this one: {own.commit[:12] or 'not identified'})"
        )
    if dirty:
        return f"made by code with uncommitted changes (commit {commit[:12]})"
    return None


def cache_code_reason(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> Optional[str]:
    """Why the extraction cached for ``sample`` cannot be shown to be this run's code's, or None.

    For a cache, as `record_vouches_for_filters`: run-all reuses a BED, and the GC factor and motif
    tables made with it, only when the record names this run's commit and neither run had
    uncommitted changes, which can differ between two runs at one commit. Otherwise a rerun after
    a code change kept the earlier commit's tables under a record naming the new one, and
    build-pon admitted the donor as the new code's (#99).
    """
    from krewlyzer import identity

    me = identity.code_identity()
    if me.dirty:
        return "this run's code has uncommitted changes"
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    held = {} if frame is None or frame.empty else frame.iloc[0].to_dict()
    return other_code_reason(held, me)


def record_vouches_for_filters(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> bool:
    """Whether the sample's record says which filters its BED was extracted with.

    For a cache: run-all reuses a BED only when this holds and the configuration guard has passed,
    so the BED's filters are this run's. Without a record, or with one from before the filters
    were recorded truthfully, a BED beside it was made with filters nobody knows.
    """
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    return frame is not None and not frame.empty and filters_vouched(frame)


#: The record column naming the extensions the folder's tables are written in (`table_formats`).
#: Not one of `CONFIGURATION_FIELDS`: every run decides its own format, so the guard takes it from
#: the run's `output_format`/`compress` rather than from ``given``, and every writer of the record
#: records it. A rerun in another format leaves the first run's tables beside its own, and each
#: reader then picks by its own rule: downstream reads the old Parquet.
TABLE_FORMATS = "table_formats"

#: The record column naming the release that extracted the sample: its BED and the GC factor tables
#: fitted with it. Its own column, not `krewlyzer_version`, which the stages after extraction write
#: and which `refuse_a_record_in_use` takes as a sign of them. A scored run holds the tables to the
#: PON's floor by it (`pon_integration.refuse_uncorrected_scoring`): a table says nothing of how
#: it was fitted.
EXTRACTION_VERSION = "extraction_krewlyzer_version"


def _as_table_formats(extensions: Sequence[str]) -> str:
    """The `table_formats` a run writing exactly these extensions records, else the extensions
    joined: a set no single run writes, which equals no run's value."""
    for output_format in ("parquet", "tsv", "both"):
        for compress in (False, True):
            if set(
                table_extensions(output_format=output_format, compress=compress)
            ) == set(extensions):
                return table_formats(output_format=output_format, compress=compress)
    return ",".join(sorted(extensions))


def _recorded_table_formats(
    output_dir: Path, sample: str, frame: Any
) -> Tuple[str, bool]:
    """The folder's `table_formats`, and whether it is certain enough to advise a rerun with it.

    As recorded, unless a copy of the record exists in an extension the value does not name: a
    run in another format wrote that copy (a TSV run published over a Parquet one), so the folder
    is mixed, and the value says so and equals no run's. A record written before the field
    existed (every 0.9.0 folder) is judged by its own extensions, since `write_table` writes the
    record in every format a run writes: one ``.parquet`` record is ``.parquet``, a ``.parquet``
    and a ``.tsv`` are ``both``. The residual: an older Parquet run followed by an older TSV run
    also leaves two records, so a ``both`` rerun is let through, and no refusal advises one.
    """
    base = Path(output_dir) / f"{sample}.metadata"
    present = [e for e in TABLE_EXTENSIONS if (base.parent / (base.name + e)).exists()]
    value = (
        _as_text(frame[TABLE_FORMATS].iloc[0]) if TABLE_FORMATS in frame.columns else ""
    )
    if value:
        named = value.split(",")
        stray = [e for e in present if e not in named]
        if stray:
            return f"{_as_table_formats(named + stray)} (mixed)", False
        return value, True
    return _as_table_formats(present), len(present) <= 1


def _format_flags(value: str) -> Optional[str]:
    """The options a run needs to write `table_formats` ``value``, or None for a mixed folder."""
    for output_format in ("parquet", "tsv", "both"):
        for compress in (False, True):
            if table_formats(output_format=output_format, compress=compress) == value:
                return f"--output-format {output_format}" + (
                    " --compress" if compress else ""
                )
    return None


#: A recorded flag as text, in either format: Parquet's `True`, a TSV's "True", or a number. Any
#: other text (an empty cell, a null) is not a flag.
_FLAG_TEXT = {
    "true": True,
    "1": True,
    "1.0": True,
    "false": False,
    "0": False,
    "0.0": False,
}


def comparable_setting(field: str, value: Any) -> str:
    """A setting in the form two runs can compare."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    text = str(value).strip()
    if field == "genome":
        from krewlyzer.assets import genome_build

        try:
            return genome_build(text) if text else ""
        except ValueError:
            return text.lower()
    if field == "assay":
        return text.lower()
    if field == "target_regions":
        # By file name: Nextflow stages the BED at a new path in every task, and the record holds
        # whatever path extraction was given.
        return Path(text).name if text else ""
    if field in ("filters_mapq", "filters_min_length", "filters_max_length"):
        return text
    if field in (
        "filters_blacklist_sha256",
        "target_regions_sha256",
        "krewlyzer_commit",
    ):
        return text.lower()
    # fsc_e1_aggregation and the two filter flags. Not `bool(text)`: "False" read back from a TSV
    # record is truthy.
    return "true" if _FLAG_TEXT.get(text.lower()) else "false"


def recorded_settings(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> Dict[str, Any]:
    """The `CONFIGURATION_FIELDS` the folder's record holds, for a writer that replaces the record
    but does not decide all of them. `extract` no longer reaches here over run-all's record (it
    refuses it); run-all does, when it re-extracts a deleted BED, and stamps its own settings only
    after its feature pass. Carrying them over means a run-all killed in between still leaves the
    folder's E1 setting in the record, so a rerun with the other one is refused."""
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    if frame is None or frame.empty:
        return {}
    return {f: frame[f].iloc[0] for f in CONFIGURATION_FIELDS if f in frame.columns}


def refuse_a_different_configuration(
    output_dir: Path,
    sample: str,
    given: Mapping[str, Any],
    *,
    output_format: str,
    compress: bool,
    creates_the_record: bool = False,
) -> None:
    """Refuse a run whose settings differ from the ones the folder's record holds.

    Called by every entry point that writes a settings-dependent set of tables, before it writes
    anything: run-all, `extract`, the `run_features` tools, `motif`, `region-entropy`,
    `region-mds`, `uxm` (the genome picks its markers) and `mfsd` (its genome, assay, targets and
    five read filters); not run-all's own calls or the PON build, which own the record they write.
    ``given`` holds the settings this entry point takes, by `CONFIGURATION_FIELDS` name; a setting
    it does not take is not compared. Nothing to compare in a fresh folder, nor for a field the
    record does not hold (written before the field existed), nor for the filters of a record that
    does not hold all six (`filters_vouched`): their values may not be what that run applied.
    run-all then extracts its BED again rather than reuse it (`record_vouches_for_filters`), and it
    and the tools reading the BAM refuse to write beside tables another step made
    (`refuse_tables_of_unrecorded_filters`), which they call next; the tools reading the BED
    compare a BED from another folder (`refuse_a_bed_the_record_does_not_describe`). A record
    that names a target BED but holds no `target_regions_sha256` (`targets_vouched`) is compared
    by the BED's name alone, with a WARNING saying so; run-all extracts its BED again
    (`record_vouches_for_targets`).

    The output format is always compared, from ``output_format``/``compress``, and is not a
    ``given`` setting (`TABLE_FORMATS`): a record without the field is judged by the extensions of
    its record files (`_recorded_table_formats`).

    So is the code, for every caller but run-all and `extract`, which write the record
    (``creates_the_record``): one folder, one code (#99). A tool adding a table beside another
    code's would leave it under a record naming that code, or, raising ``pon_applied``
    (`stamp_metadata`), rename the folder's code to its own, and build-pon admits a folder as the
    code its record names. Compared for equality (`IDENTITY_COLUMNS`); a record without them, from
    before they were recorded, or whose `krewlyzer_dirty` is neither true nor false, is another
    code's. Uncommitted changes at one commit on both sides,
    or no commit on either, pass: build-pon refuses such folders (`other_code_reason`), and a
    package installed without a commit still runs its tools one after another.

    Raises `ConfigurationMismatch`, naming each differing setting with both values, and saying to
    use a fresh output folder: a legitimate change of settings changes every table anyway.
    """
    unknown = sorted(set(given) - set(CONFIGURATION_FIELDS))
    if unknown:
        raise ValueError(f"unknown setting(s) {unknown}; one of {CONFIGURATION_FIELDS}")
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    if frame is None or frame.empty:
        return
    differing = []
    vouched = filters_vouched(frame)
    if not vouched and any(f in FILTER_FIELDS for f in given):
        # run-all extracts the BED again in this case; a tool reading the BAM cannot, and runs
        # only when no other step's tables are there (`refuse_tables_of_unrecorded_filters`).
        logger.warning(
            f"{sample}'s record in {Path(output_dir).name}/ does not say which read filters its "
            "BED was extracted with (written before the filters were recorded), so this run's "
            "filters cannot be compared with them"
        )
    if comparable_setting(
        "target_regions_sha256", given.get("target_regions_sha256")
    ) and not targets_vouched(frame):
        # run-all extracts the BED again in this case; a tool reading the BED cannot, and makes
        # its on-target tables from the fragments of whichever target BED it was given.
        logger.warning(
            f"{sample}'s record in {Path(output_dir).name}/ does not say which target BED split "
            "its BED (written before the target BED's digest was recorded), so this run's target "
            "BED cannot be compared with it beyond its name"
        )
    for field, value in given.items():
        if field not in frame.columns or (field in FILTER_FIELDS and not vouched):
            continue
        recorded = comparable_setting(field, frame[field].iloc[0])
        ours = comparable_setting(field, value)
        if recorded != ours:
            differing.append(
                f"{field}={recorded or '(none)'} there, {ours or '(none)'} here"
            )
    rerun_with = ""
    recorded_formats, certain = _recorded_table_formats(output_dir, sample, frame)
    our_formats = table_formats(output_format=output_format, compress=compress)
    code_note = ""
    if not creates_the_record:
        from krewlyzer import identity

        me = identity.code_identity()
        theirs = _recorded_code(frame.iloc[0].to_dict())
        if theirs != (me.commit, me.dirty):
            differing.append(
                f"code={_code_text(theirs)} there, {_code_text((me.commit, me.dirty))} here"
            )
            code_note = (
                " Two codes' tables would stand under a record naming one, and build-pon would "
                "admit them all as its."
            )
    if recorded_formats != our_formats:
        differing.append(
            f"{TABLE_FORMATS}={recorded_formats} there, {our_formats} here"
        )
        flags = _format_flags(recorded_formats) if certain else None
        rerun_with = (
            f" This folder's tables are {recorded_formats}: rerun with {flags}."
            if flags
            else f" This folder already holds tables in {recorded_formats}."
        )
    if differing:
        raise ConfigurationMismatch(
            f"{sample} in {Path(output_dir).name}/ was written with other settings: "
            + "; ".join(differing)
            + ". A rerun with other settings would leave the first run's extra tables looking "
            "current."
            + rerun_with
            + code_note
            + " Use a fresh output folder, or remove this one."
        )


class RecordInUse(ValueError):
    """A record later stages wrote into, which an extraction would replace. Raised before
    anything is written."""


class LinkedOutput(ConfigurationMismatch):
    """A file an extraction would write that is a link to one elsewhere. Raised before anything
    is read or written."""


def refuse_links_where_extraction_writes(output_dir: Path, sample: str) -> None:
    """Refuse an extraction into a folder where a file it writes is a link.

    Written through, a link rewrites the file it points to. Nextflow stages a task's inputs as
    links, and so can a person (`ln -s`): over `b/S.bed.gz -> a/S.bed.gz`, `extract -o b
    --minlen 150` rewrote a's BED under a's record, which says 65, and nothing in b could see it.
    Extraction now moves its files in (`sample_processor.extract_to_folder`), which replaces a link
    rather than writing through it. But a linked file is still read as b's by every check and
    stage, and the record is stamped in place, through a link into a/. Checked: the BED and its
    index, every copy of the record, and every GC factor table (removed as a run moves its own in).

    Called first by `extract` and run-all, before any check reads the folder. Raises
    `LinkedOutput` naming each link; the files they point to are left as they are.
    """
    from .gc_assets import FACTOR_KINDS, POPULATIONS, factor_table_base

    folder = Path(output_dir)
    paths = [folder / f"{sample}.bed.gz", folder / f"{sample}.bed.gz.tbi"]
    paths += [folder / f"{sample}.metadata{ext}" for ext in TABLE_EXTENSIONS]
    paths += [
        Path(f"{factor_table_base(folder, sample, population)}{ext}")
        for population in POPULATIONS
        for _, ext in FACTOR_KINDS
    ]
    linked = [p.name for p in paths if p.is_symlink()]
    if linked:
        raise LinkedOutput(
            f"{folder.name}/ holds a link where {sample}'s extraction writes "
            f"({', '.join(linked)}): every check reads it as this folder's own, and a record "
            "stamped through it rewrites the file it points to, in another folder. Remove the "
            "link, or use a fresh output folder."
        )


def feature_tables(
    output_dir: Path, sample: str, *, excluding: Sequence[str] = ()
) -> list:
    """The names of the sample's declared tables made from its fragments: every table the output
    contract declares but extraction's own (`contract.feature_table_suffixes`) and ``excluding``
    (suffixes, as the contract names them), in any format. Undeclared ones (`.TFBS.raw`,
    `features.json`) are not looked for: a folder holding them holds declared tables too. One of
    them beside a BED means the BED cannot be replaced without leaving it stale."""
    from krewlyzer.validate.contract import feature_table_suffixes

    return _tables_present(
        Path(output_dir),
        sample,
        [suffix for suffix in feature_table_suffixes() if suffix not in excluding],
    )


def uxm_tables_of_other_code(output_dir: Path, sample: str) -> Tuple[list, str]:
    """The names of the sample's UXM tables, in any format, unless its record names this run's
    code, and why (`other_code_reason`, or no record); ``([], "")`` when it does.

    UXM reads the BAM, never the BED, so a new BED leaves its table no staler (`feature_tables`
    leaves it out), but other code may have made it: the record about to be replaced is all that
    says which. Without one nothing does, and unknown is not this code's: a rerun stopped after
    removing the record, then run again by other code, would install that code's record beside
    it. A table the `uxm` tool wrote into a folder without a record (it writes into one only when
    there is one) goes too; the pipeline runs it in a folder of its own. The record is read only
    when a UXM table is there to judge; one that cannot be read raises, as it does for every
    reader of it here (`refuse_to_replace_a_later_record`).
    """
    from krewlyzer import identity
    from krewlyzer.validate.contract import STAGE_TABLES

    folder = Path(output_dir)
    tables = _tables_present(folder, sample, STAGE_TABLES["uxm"])
    if not tables:
        return [], ""
    frame = _read_record(record_file(folder / f"{sample}.metadata"))
    if frame is None:
        return tables, "no record says which code made it"
    held = {} if frame.empty else frame.iloc[0].to_dict()
    reason = other_code_reason(held, identity.code_identity())
    return (tables, reason) if reason else ([], "")


def _tables_present(folder: Path, sample: str, suffixes: Sequence[str]) -> list:
    """The names of the sample's tables with ``suffixes`` (as the contract names them, `.parquet`)
    that ``folder`` holds, in any format."""
    return [
        name
        for suffix in suffixes
        for ext in TABLE_EXTENSIONS
        if (
            folder / (name := f"{sample}{suffix.removesuffix('.parquet')}{ext}")
        ).exists()
    ]


class UnrecordedFilters(ConfigurationMismatch):
    """Output made with read filters no record names, which a run would mix its own tables with:
    a configuration that cannot be compared. Raised before anything is written."""


def refuse_tables_of_unrecorded_filters(
    output_dir: Path,
    sample: str,
    *,
    own: Sequence[str] = (),
    creates_the_record: bool,
    output_format: str,
    compress: bool,
) -> None:
    """Refuse a run beside tables made with read filters the folder's record does not name.

    A record written before the filters were recorded truthfully cannot say which fragments the
    folder's tables counted (`filters_vouched`), so no run can be checked against them: its tables
    would sit beside theirs with nothing to say whether both came from the same fragments. run-all
    cannot reuse that BED nor extract another under them; `motif`, `region-mds` and `mfsd` read the
    BAM under their own filters, and only warned (the configuration check skips those filters).

    ``own`` are the tables this run replaces (suffixes, as the contract names them), which are no
    reason to refuse it. ``creates_the_record`` is for run-all, which writes the completion marker:
    with no record at all it would vouch for whatever tables are there. A single tool writes no
    record into a folder without one (`record_stage_outcomes`), so there it has nothing to compare
    and leaves nothing claiming the tables are one sample's.

    The BED counts as output too, for every run but run-all, which extracts it again: a tool reading
    the BAM beside it left the BED for a BED tool to make tables from afterwards, unchecked. So the
    order the tools run in no longer decides whether they are refused.

    Called by run-all, `motif`, `region-mds` and `mfsd`. `extract` refuses any table at all
    (`refuse_to_replace_a_later_record`). The tools reading the BED make their tables from the
    fragments their record names, or compare another folder's BED (`refuse_a_bed_the_record_does_not_describe`).
    """
    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    has_record = frame is not None and not frame.empty
    if has_record and filters_vouched(frame):
        return
    if not has_record and not creates_the_record:
        return
    others = feature_tables(output_dir, sample, excluding=own)
    bed = Path(output_dir) / f"{sample}.bed.gz"
    if not creates_the_record and bed.exists():
        others.insert(0, bed.name)
    if others:
        named = "its record does not name" if has_record else "no record names"
        raise UnrecordedFilters(
            f"{Path(output_dir).name}/ holds output made with read filters {named} "
            f"({len(others)}, among them {', '.join(others[:3])}). This run's tables would sit "
            "beside them, and nothing could say whether both were made from the same "
            "fragments. Use a fresh output folder, or remove this one."
        )


def bed_as_extracted(bed_path: Path) -> Path:
    """The path that stands for a BED where extraction wrote it: its folder holds the BED's record
    and GC factor tables, and its name is the one extraction gave it.

    One rule for the BED check (`refuse_a_bed_the_record_does_not_describe`) and the factor-table
    lookup (`gc_assets.resolve_gc_factors`), so a tool reads a BED's fragments with that BED's
    table. A link is followed to its end, as the reader follows it, and the BED stands at the last
    file along it that an extraction claims: the path given; a file of the same name
    (`c/S.bed.gz -> b/S.bed.gz` is b's BED); or a renamed file with a record of its name beside the
    link, or with any record in its own folder if that is another (`b/S.bed.gz -> a/S.v1.bed.gz` is
    a's file, refused as not named for the sample; `b/S.bed.gz -> b/S.v1.bed.gz -> a/S.bed.gz` is
    a's BED). A file no extraction claims holds the bytes of the BED before it: `S.bed.gz ->
    S.v1.bed.gz` beside the link, or a git-annex, DataLad or DVC object in a store that holds no
    record, is the BED of the folder the link is in. Judged by such a file, the folder's own BED
    was refused as another sample's, and the tools refitted GC factors and removed extract's table;
    judged short of a's file, a's fragments were read under b's record and table.

    A record here is any file named `*.metadata{.tsv,.tsv.gz,.parquet}`, read by name only. Not
    told apart, and taken as the link's BED: a renamed file in a folder holding no record, and
    another sample's BED beside the link with no record of it.
    """
    path = Path(bed_path).absolute()
    path = path.parent.resolve() / path.name
    stand, seen = path, {path}
    while path.is_symlink():
        hop = path.parent / path.readlink()
        hop = hop.parent.resolve() / hop.name
        if hop in seen:  # a loop of links: reading the BED fails on its own
            break
        claimed = hop.name == path.name
        if not claimed:
            if hop.parent == path.parent:
                stem = hop.name.removesuffix(".gz").removesuffix(".bed")
                records = [
                    hop.parent / f"{stem}.metadata{ext}" for ext in TABLE_EXTENSIONS
                ]
            else:  # a store holds no record; a folder extraction wrote holds one
                records = [
                    p
                    for ext in TABLE_EXTENSIONS
                    for p in hop.parent.glob(f"*.metadata{ext}")
                ]
            claimed = any(p.exists() for p in records)
        seen.add(hop)
        path = hop
        if claimed:
            stand = path
    return stand


def record_beside_bed(bed: Path) -> Path:
    """The record `extract` and run-all write beside a fragment BED: `{name}.metadata`, without
    its extension, for `{name}.bed.gz`.

    Beside the BED where extraction wrote it, placed as the build places it to read its fragments
    and find its GC factor tables (`bed_as_extracted`): a link to another extraction's BED is that
    extraction's, whatever record is beside the link.
    """
    bed = bed_as_extracted(bed)
    name = bed.name.removesuffix(".gz").removesuffix(".bed")
    return bed.parent / f"{name}.metadata"


def record_file(base: Path) -> Optional[Path]:
    """The file the record ``base`` (``{stem}.metadata``, without its extension) is read from: its
    Parquet, else whichever exists; None without one.

    A donor folder's record is its Parquet, as `--from-outputs` reads every table there. The
    record beside a BED is in the format its extraction was asked for (`extract` writes TSV unless
    asked for Parquet), and says only how the BED was made, which no baseline reads. One rule for
    the build's judgment of a BED donor and for the record it adopts, so the two read one file.
    """
    parquet = base.with_name(f"{base.name}.parquet")
    return parquet if parquet.exists() else resolve_table_path(base)


def extraction_release(bed: Path) -> str:
    """The release the extraction that wrote ``bed`` recorded beside it (`EXTRACTION_VERSION`), and
    with it the GC factor tables `gc_assets.resolve_gc_factors` finds there; ``""`` when nothing
    there names one: no record, or one written before extraction recorded its release.

    Raises when the record cannot be read: what it says decides whether the tables may be scored.
    """
    import pandas as pd

    frame = _read_record(record_file(record_beside_bed(bed)))
    if frame is None or frame.empty or EXTRACTION_VERSION not in frame.columns:
        return ""
    value = frame[EXTRACTION_VERSION].iloc[0]
    return "" if pd.isna(value) else str(value).strip()


def adopt_extraction_record(
    bed: Path,
    output_dir: Path,
    sample: str,
    *,
    assay: Optional[str],
    output_format: str,
    compress: bool,
) -> None:
    """Make the record of the extraction that wrote ``bed`` (`record_beside_bed`) ``sample``'s
    record in ``output_dir``, in this run's format, for a run that reads a BED it did not extract.

    A run that extracts writes its own (`write_extraction_outputs`); one given a BED wrote none, so
    `stamp_metadata` and `record_stage_outcomes`, both no-ops without a record, left the folder
    saying nothing of what its run did, and the PON build took every stage of such a donor as run.
    Without the stages the extraction's record holds: they say what an earlier run (run-all) did
    beside that BED, not what this run does here, which records its own. With this run's
    ``assay``, not extraction's: the assay decides which feature tables the folder holds (gene
    FSC, panel WPS, on-target entropy), this run makes them, and `--from-outputs` holds the folder
    to the PON's assay by it. An earlier record in the
    folder, in any format, goes first, as an extraction's does (`_move_extraction_in`).

    Raises FileNotFoundError when no record is beside the BED, and ValueError when it has no row.
    """
    from krewlyzer.validate.contract import STAGES

    source = record_file(record_beside_bed(bed))
    if source is None:
        raise FileNotFoundError(
            f"{bed.name}: no record beside it says how it was extracted"
        )
    frame = _read_record(source)
    if frame is None or frame.empty:
        raise ValueError(f"{source.name}: has no rows")
    stage_columns = [f"{s}_{f}" for s in STAGES for f in ("status", "error")]
    frame = frame.drop(columns=[c for c in stage_columns if c in frame.columns])
    frame["assay"] = assay or ""
    for ext in TABLE_EXTENSIONS:
        (output_dir / f"{sample}.metadata{ext}").unlink(missing_ok=True)
    write_table(
        frame,
        output_dir / f"{sample}.metadata",
        output_format=output_format,
        compress=compress,
    )


def extracted_without_gc(
    output_dir: Path, sample: str, *, output_format: str, compress: bool
) -> bool:
    """Whether the sample's record says its BED was extracted without GC correction: extraction
    wrote no off-target factor table (`extraction_wrote_no_factor_table`), and the run that last
    wrote the record, extraction or run-all, had correction off (`none:` `gc_assets.GC_DISABLED`).

    For run-all's cache: such a BED has no table, and reused by a run that corrects, every stage
    ran uncorrected. That run extracts it again instead; the filters, which the configuration
    guard has held to the record's, give the same fragments. Both halves are needed. Extraction's
    outcome alone would extract again, for nothing, a BED whose fragments fitted no table with
    correction on; the setting alone, a BED run-all left with its tables when it ran with
    correction off (`gc_correction_computed` is extraction's, and a stamp keeps it).
    """
    from .gc_assets import GC_DISABLED

    frame = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    if frame is None or frame.empty or "gc_factors_offtarget" not in frame.columns:
        return False
    disabled = _as_text(frame["gc_factors_offtarget"].iloc[0]) == f"none:{GC_DISABLED}"
    return disabled and extraction_wrote_no_factor_table(frame)


def extraction_wrote_no_factor_table(record: Any) -> bool:
    """Whether a sample record says its extraction wrote no off-target GC factor table.

    `gc_correction_computed` is extraction's own outcome: `write_extraction_outputs` sets it True
    only once the table is written, and no later step changes it. Builds before the refit's
    removal fitted a table from the whole BED when extraction wrote none, into the folder a
    feature step wrote to, under extraction's name; in run-all's folder that is beside the BED.
    So a table used beside a record saying False is not extraction's. Only an explicit False
    says so: a record without the column, or with it empty, says nothing.
    """
    import pandas as pd

    if record is None or record.empty or "gc_correction_computed" not in record.columns:
        return False
    value = record["gc_correction_computed"].iloc[0]
    if isinstance(value, str):
        return value.strip().lower() in ("false", "0")
    if pd.isna(value):
        return False
    return not bool(value)


def extraction_wrote_none_beside(directory: Path, stem: str, ext: str) -> bool:
    """Whether extraction's record of `stem` in `directory` says it wrote no off-target table.

    The record in the table's format (`ext`), else whichever exists: a TSV tool's refit beside a
    Parquet extraction is judged by that extraction's record. A record that cannot be read says
    nothing, as no record does, and is warned about.
    """
    base = directory / f"{stem}.metadata"
    own = base.with_name(base.name + ext)
    path = own if own.exists() else resolve_table_path(base)
    if path is None:
        return False
    try:
        record = _read_record(path)
    except (
        Exception
    ) as exc:  # a damaged record: say so, and judge the table as without one
        logger.warning(
            f"{path.name} could not be read ({type(exc).__name__}): whether extraction wrote the "
            "GC factor table beside the BED cannot be told, so it is used"
        )
        return False
    return extraction_wrote_no_factor_table(record)


def refuse_a_bed_the_record_does_not_describe(
    bed_path: Path,
    output_dir: Path,
    sample: str,
    *,
    output_format: str,
    compress: bool,
) -> None:
    """Refuse tables made from a BED other than the one the folder's record describes, unless its
    own record shows it holds the same fragments.

    The tools reading the BED are given it by path, and make their tables from whatever fragments
    it holds: `fsd -i a/S.bed.gz -o b` rewrote b's FSD from a's minlen-150 fragments under b's
    record, which says 65; in a folder two samples share, `fsd -i b/T.bed.gz -s S` rewrote S's
    from T's. So:

    - **Another sample's BED** (not named for this sample) is refused, whatever filters made it:
      nothing shows its fragments are this sample's.
    - **A BED from another folder** is compared with the folder's record by the record beside it,
      over `genome`, `assay`, `target_regions`, `target_regions_sha256`, `FILTER_FIELDS` and the
      code that made it (`IDENTITY_COLUMNS`; a record naming none differs from one that does):
      the GC factor table beside it comes with it. A record that does not hold all six filters
      (`filters_vouched`), none beside the BED, or one that cannot be read, cannot be compared,
      and is refused too. One beside it from before the target BED's digest (`targets_vouched`)
      is compared by the target BED's name only, with a WARNING, as
      `refuse_a_different_configuration` treats the folder's own.

    Not compared: the sample's own BED in the folder, which is the one its record describes; and
    anything into a folder without a record, where nothing claims the tables are one sample's
    (tools run by hand, and Nextflow's tasks, each writing its own folder with the BED staged in).

    A link is judged where `bed_as_extracted` places it: a link elsewhere to the folder's own BED,
    under its own name, is that BED; a link in the folder that reaches a file in another
    extraction's folder is not, whatever the names along the way; a link in the folder to a
    versioned file beside it, or to an annex or DVC object, is the folder's own.

    Called by the `run_features` tools and `region-entropy`, after
    `refuse_a_different_configuration`. Raises `ConfigurationMismatch` naming each differing
    setting with both values, or `UnrecordedFilters`.
    """
    bed = bed_as_extracted(bed_path)
    folder = Path(output_dir)
    # As the tools name the sample from the BED.
    bed_sample = bed.name.replace(".bed.gz", "").replace(".bed", "")
    if bed_sample == sample and bed.parent == folder.resolve():
        return
    ours = _read_record(
        record_path(folder, sample, output_format=output_format, compress=compress)
    )
    if ours is None or ours.empty:
        return
    where, here = f"{bed.parent.name}/", f"{folder.name}/"
    if bed_sample != sample:
        raise ConfigurationMismatch(
            f"{bed.name} is not named {sample}.bed.gz, so it cannot be shown to be {sample}'s "
            f"BED, and {here} holds {sample}'s record: this run's tables could be made from "
            f"another sample's fragments under it. Use {sample}.bed.gz, or a fresh output folder."
        )
    advice = (
        " This run's tables would sit beside the folder's, and nothing could say whether both "
        f"were made from the same fragments. Use the BED in {here}, or a fresh output folder."
    )
    if not filters_vouched(ours):
        raise UnrecordedFilters(
            f"The record in {here} does not name the read filters its tables were made with, "
            f"so {bed.name} from {where} cannot be compared with the record in {here}."
            + advice
        )
    beside = record_path(
        bed.parent, bed_sample, output_format=output_format, compress=compress
    )
    try:
        theirs = _read_record(beside)
    except (
        Exception
    ) as e:  # any reader's error: a record nobody can read names no filters
        raise UnrecordedFilters(
            f"{beside.name if beside else 'The record'} in {where} cannot be read "
            f"({type(e).__name__}), so nothing names the read filters {bed.name} was extracted "
            f"with, and it cannot be compared with the record in {here}." + advice
        ) from e
    if theirs is None or theirs.empty:
        raise UnrecordedFilters(
            f"{where} holds no record of {bed_sample}, so nothing names the read filters "
            f"{bed.name} was extracted with, and it cannot be compared with the record in "
            f"{here}." + advice
        )
    if not filters_vouched(theirs):
        raise UnrecordedFilters(
            f"The record in {where} does not name the read filters {bed.name} was extracted "
            f"with, so it cannot be compared with the record in {here}." + advice
        )
    differing = []
    # What extraction recorded: the BED's fragments, and the GC factor table beside it, fitted on
    # the off-target fragments the targets left (`resolve_gc_factors` looks only beside the BED).
    for field in (
        "genome",
        "assay",
        "target_regions",
        "target_regions_sha256",
        *FILTER_FIELDS,
    ):
        if field not in ours.columns or field not in theirs.columns:
            continue  # in a record written before the field was recorded
        recorded = comparable_setting(field, ours[field].iloc[0])
        given = comparable_setting(field, theirs[field].iloc[0])
        if recorded != given:
            differing.append(
                f"{field}={recorded or '(none)'} in {here}, {given or '(none)'} in {where}"
            )
    # And the code that made it (#99): the folder's record names this run's (as
    # `refuse_a_different_configuration` has required), so tables from another code's BED would
    # stand under it, and build-pon would admit them as this code's.
    code_here, code_there = _recorded_code(ours.iloc[0].to_dict()), _recorded_code(
        theirs.iloc[0].to_dict()
    )
    if code_here != code_there:
        differing.append(
            f"code={_code_text(code_here)} in {here}, {_code_text(code_there)} in {where}"
        )
    if differing:
        raise ConfigurationMismatch(
            f"{bed.name} in {where} was extracted with other settings than the record in "
            f"{here} names: " + "; ".join(differing) + "." + advice
        )
    if not targets_vouched(theirs):
        logger.warning(
            f"{bed_sample}'s record in {where} does not say which target BED split {bed.name} "
            "(written before the target BED's digest was recorded), so it is compared with the "
            f"record in {here} by the target BED's name only"
        )


def refuse_to_replace_a_later_record(output_dir: Path, sample: str) -> None:
    """Refuse an extraction into a folder where a later stage read the BED or wrote the record.

    `extract` writes the record from scratch, with its own fields only. Over run-all's record it
    dropped every provenance column and every `{stage}_status` (about thirty columns), and the
    sample still looked complete to a reader of the completion marker alone. Updating only its own
    fields, as single tools do, would not do either: a new BED (other filters) would leave every
    table the later stages made from the old one under their recorded `ran`.

    Two signs of a later stage, either of which refuses:

    - **A feature table** for the sample, any table the output contract declares but extraction's
      own (`contract.feature_table_suffixes`), in any format. The record cannot be the only sign:
      a run-all killed between writing the record and stamping it, or a folder written before
      provenance existed, holds tables beside a record that looks like extraction's alone.
    - **A record holding `PROVENANCE_COLUMNS` or a stage status**, which run-all and the single
      tools add. Every copy is read, not only this run's format: a single tool updates only the
      copies in its own (`record_stage_outcomes`).

    A folder extraction wrote alone has neither, so a rerun of `extract` is allowed (with the
    folder's settings: `refuse_a_different_configuration` runs first).
    """
    from krewlyzer.validate.contract import STAGES

    folder = Path(output_dir)
    tables = feature_tables(folder, sample)
    if tables:
        raise RecordInUse(
            f"{folder.name}/ holds this sample's feature tables ({len(tables)}, among them "
            f"{', '.join(tables[:3])}). Extracting again would replace the BED and the record "
            "beside them, and leave them looking current. Use a fresh output folder, or remove "
            "this one."
        )

    later = set(PROVENANCE_COLUMNS) | {f"{stage}_status" for stage in STAGES}
    base = folder / f"{sample}.metadata"
    for ext in TABLE_EXTENSIONS:
        path = base.parent / (base.name + ext)
        if not path.exists():
            continue
        frame = _read_record(path)
        found = sorted(later & set(frame.columns)) if frame is not None else []
        if found:
            raise RecordInUse(
                f"{path.name} in {Path(output_dir).name}/ holds what later stages recorded "
                f"({len(found)} columns, among them {', '.join(found[:3])}). Extracting again "
                "would replace that record with extraction's alone, and leave the tables those "
                "stages made from this folder's BED looking current. Use a fresh output folder, "
                "or remove this one."
            )


def record_names_pon(
    output_dir: Path,
    sample: str,
    pon: Any,
    pon_path: Optional[Path],
    *,
    output_format: str,
    compress: bool,
) -> bool:
    """Whether the sample's record says it was scored against exactly this PON (or, for
    ``pon=None``, against none).

    For a cache: a table made under one PON is not reusable under another. run-all reused its
    motif tables whatever the PON, so a run without one and then a run with one shipped
    ``pon_applied=True`` beside an MDS with no z-score. No record, or one without provenance,
    names nothing, so nothing cached can be trusted against it.
    """
    existing = record_path(
        output_dir, sample, output_format=output_format, compress=compress
    )
    frame = _read_record(existing)
    if frame is None or frame.empty or "pon_applied" not in frame.columns:
        return False
    ours = provenance_fields(pon, pon_path)
    if _flag(frame["pon_applied"].iloc[0]) != ours["pon_applied"]:
        return False
    if not ours["pon_applied"]:
        return True
    # By content only. A record without a digest (written before it existed) cannot show the PON
    # is unchanged, so nothing cached under it is reused.
    recorded = _as_text(
        frame["pon_digest"].iloc[0] if "pon_digest" in frame.columns else None
    )
    return bool(recorded) and recorded == ours["pon_digest"]


def recorded_status(
    output_dir: Path,
    sample: str,
    stage: str,
    *,
    output_format: str,
    compress: bool,
) -> Optional[str]:
    """The status the sample's record holds for ``stage``, or None when it records none."""
    existing = record_path(
        output_dir, sample, output_format=output_format, compress=compress
    )
    column = f"{stage}_status"
    frame = _read_record(existing)
    if frame is None or frame.empty or column not in frame.columns:
        return None
    return _as_text(frame[column].iloc[0]) or None


def recorded_outcomes(record: "pd.DataFrame") -> Dict[str, Tuple[str, str]]:
    """``{stage: (status, error_class)}`` for each stage the record (a sample's metadata table, as
    read) holds a status for. Empty for one written before stage outcomes were recorded.

    One reading for every reader of the record: the gate's (`validate-output`) and the PON build's
    (`--from-outputs`). An empty field reads back from TSV as NaN, which reads as no status.
    """
    from krewlyzer.validate.contract import STAGES

    if record.empty:
        return {}
    row = record.iloc[0]
    found = {}
    for stage in STAGES:
        status = _as_text(row.get(f"{stage}_status"))
        if status:
            found[stage] = (status, _as_text(row.get(f"{stage}_error")))
    return found


def record_pon_used(
    output_dir: Path,
    sample: str,
    pon: Any,
    pon_path: Optional[Path],
    *,
    output_format: str,
    compress: bool,
) -> bool:
    """A standalone scorer's entry in the sample's record, after it has scored.

    `motif` and `region-mds` do not go through `run_features`, so without this
    they checked the record (`refuse_a_second_pon`) but never wrote it: after `extract`, one could
    score with PON A and a later tool with PON B, unnoticed. Raise-only, like every single tool,
    and never the GC fields, which extraction records.
    """
    return stamp_metadata(
        output_dir,
        sample,
        pon=pon,
        pon_path=pon_path if pon is not None else None,
        output_format=output_format,
        compress=compress,
        owns_record=False,
    )


def stamp_metadata(
    output_dir: Path,
    sample: str,
    pon: Any = None,
    pon_path: Optional[Path] = None,
    *,
    output_format: str,
    compress: bool,
    gc_factors: Optional[dict] = None,
    owns_record: bool = True,
    settings: Optional[Mapping[str, Any]] = None,
) -> bool:
    """Add the provenance columns to `{sample}.metadata.*`. True if written.

    `gc_factors` maps "off_target"/"on_target" to the `GcFactorsChoice` the run used; it records
    which kind of factor table each population was corrected with, or why none was (redesign
    item 0: production ran panel WPS, TFBS and ATAC uncorrected and nothing said so). Written
    only by a run that owns the record: extraction wrote them first (`write_extraction_outputs`).

    A no-op when there is no metadata table, which is the normal case for a
    single-feature CLI run: those write one feature table and no completion
    marker. Logged at debug rather than warned, because it is not a fault.

    `owns_record` is True for run-all and the PON build, which rewrite the whole record. A single
    tool (False) fills the PON fields in where none exist, and otherwise may only raise
    ``pon_applied``, so that flag does not depend on the order single tools ran in. It never
    writes the GC fields. Which PON, which GC tables and which code are recorded is kept consistent
    by `refuse_a_second_pon`, `refuse_a_different_gc_choice` and `refuse_a_different_configuration`,
    which stop a single tool before any work.

    Read-modify-write rather than appended at creation: the metadata table is
    written during extraction, before any PON is loaded, so the PON fields are
    not knowable yet at that point.

    ``settings`` are `CONFIGURATION_FIELDS` this run decided that extraction could not record
    (run-all's E1 aggregation), written only when the run owns the record: a single tool must not
    rewrite the configuration a later rerun is checked against.
    """
    base = output_dir / f"{sample}.metadata"
    # Read the file this run's format writes (`record_path`), then write all of them. Resolving
    # `.tsv` first and then reading Parquet-first meant a TSV run beside an earlier run's
    # `.parquet` read the stale row and wrote it back over this run's.
    existing = record_path(
        output_dir, sample, output_format=output_format, compress=compress
    )
    if existing is None:
        logger.debug(
            f"No metadata table for {sample}; skipping provenance stamp. "
            "Expected for a single-feature run, which writes no completion marker."
        )
        return False

    frame = _read_record(existing)
    if frame is None or frame.empty:
        logger.warning(
            f"{existing.name} could not be read; provenance not recorded. "
            "Downstream cannot tell which build produced this sample."
        )
        return False

    fields = provenance_fields(pon, pon_path)
    recorded = "pon_applied" in frame.columns
    if not owns_record:
        # A single tool never writes the GC fields: extraction records them, and a tool that would
        # correct otherwise stops before any work (`refuse_a_different_gc_choice`). A record
        # without them was written before extraction recorded them, maybe beside tables a build
        # before the GC-lookup fix left uncorrected; `from_outputs.gc_reason` refuses such a
        # folder on their absence. One tool's tables written in would vouch for features it never
        # computed, and the first tool to reach the record decided it for every later one.
        gc_factors = None
    if not owns_record and recorded:
        # A single tool keeps the sample's record (run-all's, or an earlier tool's): rewriting
        # pon_applied from one tool's run made validate-output stop checking every other table.
        # It may only *raise* pon_applied, so any order of single tools ends with the same record:
        # a table one of them left unscored is then flagged, not hidden.
        if not (fields["pon_applied"] and not _flag(frame["pon_applied"].iloc[0])):
            logger.info(
                f"{existing.name} already records how this sample was run; a single tool keeps it"
            )
            return False

    for name, value in fields.items():
        frame[name] = value
    if owns_record:
        for name, value in (settings or {}).items():
            if name not in CONFIGURATION_FIELDS:
                raise ValueError(
                    f"unknown setting {name!r}; one of {CONFIGURATION_FIELDS}"
                )
            frame[name] = value
    for name, value in gc_fields(gc_factors or {}).items():
        frame[name] = value
    frame[TABLE_FORMATS] = table_formats(output_format=output_format, compress=compress)

    write_table(frame, base, output_format=output_format, compress=compress)

    code = (
        f"krewlyzer {fields['krewlyzer_version']} at commit "
        f"{fields['krewlyzer_commit'] or 'unknown'}"
        f"{' with uncommitted changes' if fields['krewlyzer_dirty'] else ''}"
    )
    if fields["pon_applied"]:
        logger.info(
            f"Provenance: {code}, scored against "
            f"{fields['pon_model']} (cohort {fields['pon_cohort_digest'] or 'unrecorded'})"
        )
    else:
        logger.info(
            f"Provenance: {code}, no PON applied — "
            "every z-score column is absent by design, not by failure."
        )
    return True


#: Columns read back from a TSV record as text: a digit-only cohort digest such as '0123…' read
#: back as an integer, and a status column must never become a number either.
_RECORD_TEXT = (
    "filters_blacklist_sha256",
    "target_regions_sha256",
    "pon_model",
    "pon_cohort_digest",
    "pon_digest",
    "pon_krewlyzer_version",
    "krewlyzer_version",
    EXTRACTION_VERSION,
    "krewlyzer_commit",
)


def record_dtypes() -> Dict[str, type]:
    """The columns of a sample record read as text from a TSV: `_RECORD_TEXT`, and every stage's
    status and error.

    As text: a digit-only digest or commit such as '0123…' reads back from TSV as an integer, and
    an empty one as NaN. One dtype map for every reader of a record (this module's and
    `from_outputs`'), so a column added to the record is read the same way everywhere.
    """
    from krewlyzer.validate.contract import STAGES

    text: Dict[str, type] = {name: str for name in _RECORD_TEXT}
    text.update({f"{s}_{f}": str for s in STAGES for f in ("status", "error")})
    return text


def _read_record(path: Optional[Path]):
    """A sample record, its text columns read as text (`record_dtypes`), every stage column
    included."""
    if path is None:
        return None
    return read_exact_table(path, dtype=record_dtypes())


@dataclass(frozen=True)
class Outcome:
    """What one optional stage did: a status from `contract.STAGE_STATUSES`, and for a failure
    the exception's **class name**.

    Never the message. Messages carry BAM, reference and output paths, and sample directories
    are named for the patient (invariant #4); the full message stays in the log.
    """

    status: str
    error_class: str = ""

    def __post_init__(self) -> None:
        from krewlyzer.validate.contract import STAGE_STATUSES

        if self.status not in STAGE_STATUSES:
            raise ValueError(
                f"unknown stage status {self.status!r}; one of {STAGE_STATUSES}"
            )
        if (self.status == "failed") != bool(self.error_class):
            raise ValueError(
                "a failed outcome carries the exception's class name, and only a failed one"
            )
        if self.error_class and not self.error_class.isidentifier():
            raise ValueError(
                "error_class is an exception's class name, never its message: "
                f"{self.error_class[:40]!r}"
            )

    @classmethod
    def failed(cls, exc: BaseException) -> "Outcome":
        return cls("failed", type(exc).__name__)


#: What tells one copy of a table from one written after it: its modification time and size. Not
#: its inode, which some network and FUSE mounts renumber for a file nobody changed.
TableSignature = Tuple[int, int]


def _signature(path: Path) -> TableSignature:
    st = path.stat()
    return (st.st_mtime_ns, st.st_size)


def earlier_stage_tables(output_dir: Path, sample: str) -> Dict[str, TableSignature]:
    """The sample's stage tables (`STAGE_TABLES`) that ``output_dir`` holds, in any format, by
    name, each with its `_signature`. run-all takes this before it writes anything, so that
    `remove_tables_of_stages_not_run` can tell a table an earlier run left from one this run
    wrote."""
    from krewlyzer.validate.contract import STAGE_TABLES

    return {
        name: _signature(output_dir / name)
        for tables in STAGE_TABLES.values()
        for name in _tables_present(output_dir, sample, tables)
    }


def remove_tables_of_stages_not_run(
    output_dir: Path,
    sample: str,
    earlier: Mapping[str, TableSignature],
    *,
    output_format: str,
    compress: bool,
) -> None:
    """Remove, in every format, the tables an earlier run left of each stage the sample's record
    says did not run, so that none is read as this run's: `features.json` took them by their
    presence, and downstream reads the consumed ones, with only `STAGE.STALE_TABLE` or
    `STAGE.UNEXPECTED_TABLE` to say otherwise.

    run-all calls it once, after writing the whole record, which it owns: every stage it did not
    run is there, whether it failed, could not run, had no variants or was not asked for. A single
    tool's ``ran`` for a stage run-all was not asked for is no longer there, so that tool's table
    would be read as this run's too.

    An earlier run's table is one ``earlier`` (`earlier_stage_tables`) names, unchanged since.
    What a stage wrote in this run before it failed stays: it is this run's, and the gate reports
    it as `STAGE.STALE_TABLE`. Logs a WARNING naming each table removed, and nothing when there
    was none: the stage has already said why it did not run. One that cannot be removed raises
    `RuntimeError` naming it (`remove_earlier_tables`), the record already saying why its stage
    did not run.
    """
    from krewlyzer.validate.contract import STAGE_TABLES

    record = _read_record(
        record_path(output_dir, sample, output_format=output_format, compress=compress)
    )
    if record is None or record.empty:
        logger.warning(
            f"No record of {sample} could be read, so no table an earlier run left was removed."
        )
        return
    for stage, (status, _) in recorded_outcomes(record).items():
        if status == "ran":
            continue
        left = [
            output_dir / name
            for name in _tables_present(output_dir, sample, STAGE_TABLES.get(stage, ()))
            if earlier.get(name) == _signature(output_dir / name)
        ]
        removed = remove_earlier_tables(
            left, f"which an earlier run left, and {stage} is {status} in this run"
        )
        if removed:
            logger.warning(
                f"{stage}: {status} in this run, so removed "
                f"{', '.join(p.name for p in removed)}, which an earlier run left"
            )


def record_stage_outcomes(
    output_dir: Path,
    sample: str,
    outcomes: Mapping[str, Outcome],
    *,
    output_format: str,
    compress: bool,
    owns_record: bool = True,
) -> bool:
    """Write `{stage}_status` and `{stage}_error` into `{sample}.metadata.*`. True if written.

    The one writer for stage outcomes.

    ``owns_record`` is True for run-all, which records every stage on every run. It reads the
    record its own format writes (`record_path`), exactly, and writes all of its formats, as
    `stamp_metadata` does.

    A single tool (False) passes only the stages whose outputs it rewrote, and records each as it
    passes it, whatever the status. `krewlyzer fsc` without `--assay` did not run gene FSC, so it
    passes no `gene_fsc` (run-all may have run it). `motif --skip-pon` rewrote `MDS` without
    `mds_z`, so it passes `mds_z=not_requested`: the z-score stage lives in a table the tool just
    rewrote, and run-all's `ran` there would describe a column that is gone. (A filter here once
    dropped every `not_requested` from a single tool, which kept that `ran` -- Greptile on #98.)
    The last writer wins, because it rewrote that stage's outputs -- in the format it wrote them. So it updates
    only the copies of the record in its own format(s) (`tsv` the `.tsv`, or the `.tsv.gz`
    with `--compress`; `parquet` the `.parquet`; `both` both), and creates none. A tool at
    `-F tsv` after a Parquet run-all rewrote `.TFBS.tsv`, not the `.TFBS.parquet` downstream
    reads; recording `ran` in `.metadata.parquet` would have hidden that stale table from the
    gate. And a `.metadata.parquet` created in a TSV directory is a completion marker.

    A no-op when there is no metadata table: a single tool run into an empty directory writes no
    completion marker.
    """
    from krewlyzer.validate.contract import STAGES

    unknown = sorted(set(outcomes) - set(STAGES))
    if unknown:
        raise ValueError(
            f"unknown stage(s) {unknown}; declare them in validate/contract.py first"
        )
    if not outcomes:
        return False

    base = output_dir / f"{sample}.metadata"
    if owns_record:
        existing = record_path(
            output_dir, sample, output_format=output_format, compress=compress
        )
        targets = [(existing, output_format, compress)] if existing is not None else []
    else:
        written_by_this_run = [
            (
                (path, "parquet", False)
                if path.suffix == ".parquet"
                else (path, "tsv", compress)
            )
            for path in table_paths(
                base, output_format=output_format, compress=compress
            )
        ]
        targets = [t for t in written_by_this_run if t[0].exists()]
    if not targets:
        logger.debug(f"No metadata table for {sample}; stage outcomes not recorded.")
        return False

    written = False
    for path, fmt, gz in targets:
        frame = _read_record(path)
        if frame is None or frame.empty:
            logger.warning(
                f"{path.name} could not be read; stage outcomes not recorded in it. "
                "Downstream cannot tell a failed stage from one that was not requested."
            )
            continue
        for stage, outcome in outcomes.items():
            frame[f"{stage}_status"] = outcome.status
            frame[f"{stage}_error"] = outcome.error_class
        # The run's formats, not this copy's: one copy of a `both` record is `.parquet`.
        frame[TABLE_FORMATS] = table_formats(
            output_format=output_format, compress=compress
        )
        write_table(frame, base, output_format=fmt, compress=gz)
        written = True
    if not written:
        return False
    failed = [
        f"{k} ({o.error_class})" for k, o in outcomes.items() if o.status == "failed"
    ]
    logger.info(
        "Stage outcomes: "
        + ", ".join(f"{k}={o.status}" for k, o in outcomes.items())
        + (f"; failed: {', '.join(failed)}" if failed else "")
    )
    return True
