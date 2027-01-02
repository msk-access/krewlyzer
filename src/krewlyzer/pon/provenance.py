"""What a PON was built from, recorded without recording who.

The four models in this repository carry `n_samples` and nothing else. There
is no way to tell which samples produced them, whether two were built from the
same cohort, or whether a rebuild reproduced the last one. `n_samples: 21` is a
single integer with nothing behind it — and the build script that produced it
has a stale header comment claiming 47, so even the integer is not
corroborated anywhere.

That is a problem for a file whose whole job is to be the reference every
z-score is measured against.

## Why not just store the sample list

Sample directories are named for the patient (invariant #4). A PON ships in
this repository, in the Docker image and on PyPI, so it is the last place a
list of identifiers may appear.

A **salted hash** gives the useful half without the dangerous half: two builds
from the same cohort produce the same digest, a build from a different cohort
produces a different one, and the digest reveals nothing about who is in it.
The salt is fixed and public — its purpose is domain separation, so a digest
here cannot be compared against one computed elsewhere, not secrecy. Identifier
spaces are small enough that an unsalted hash of a known ID list is reversible
by enumeration; this is why the salt is not optional.

What you can answer with the digest: *is this the cohort I think it is?* What
you cannot: *who is in it?* That is the intended split.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, Iterable, Optional

if TYPE_CHECKING:
    import pandas as pd

    from krewlyzer.core.gc_assets import GcIdentities

#: Domain separator. Public by design, and stable: changing it changes every
#: digest and silently breaks "same cohort?" comparisons against older models.
COHORT_SALT = b"krewlyzer-pon-cohort-v1"

#: How much of the digest to keep. 16 hex characters is 64 bits -- ample to
#: distinguish cohorts, short enough to read in a log line.
DIGEST_CHARS = 16


#: The input extensions `build-pon` takes, longest first: one comes off the end of a donor's file
#: name, and only one (`donor_name`).
INPUT_EXTENSIONS = (".bed.gz", ".bed", ".bam", ".cram")


def donor_name(path: Path) -> str:
    """The donor an input of `build-pon` is: its file name, without its folder and without one
    input extension, from the end only. ``S1.sorted.bam`` is the donor ``S1.sorted``, and
    ``S1.bammy.bam`` the donor ``S1.bammy``.

    The name of the donor's folder of tables, so a rebuild from that folder (whose record has
    the same name) counts the same donor, and of its cohort digest (`cohort_digest`).
    """
    name = Path(path).name
    for extension in INPUT_EXTENSIONS:
        if name.endswith(extension):
            return name[: -len(extension)]
    return name


def cohort_digest(names: Iterable[str]) -> str:
    """A stable, non-reversible fingerprint of the cohort: of its donors' names (`donor_name`),
    sorted, each whole.

    Of names rather than paths, so the digest survives the cohort being moved between
    filesystems or re-run from a different working directory — which a path-based hash would
    not, making it useless for the one question it exists to answer. Each name whole: two
    cohorts whose donors differ only after a dot are two cohorts. The build gives each donor
    once (`build._stop_on_repeated_donors`), so nothing here removes a repeat.
    """
    ordered = sorted(names)
    if not ordered:
        return ""
    digest = hashlib.sha256(COHORT_SALT)
    for name in ordered:
        digest.update(b"\x00")
        digest.update(name.encode("utf-8"))
    return digest.hexdigest()[:DIGEST_CHARS]


#: Domain separator and version of the baseline digest's serialisation. Changing how cells are
#: encoded changes every digest, which makes every recorded PON look foreign: bump this with it.
BASELINE_DIGEST_TAG = b"krewlyzer-pon-baseline-v1"


def baseline_digest(frame: "pd.DataFrame") -> str:
    """The sha256 of a PON's baseline rows: what it measures against, not what it is called.

    The cohort digest says *who* a PON was fitted to; a PON rebuilt from the same donors keeps it
    while its fitted values change. This one changes with the values. It is the identity a sample
    record compares, for the motif cache and the one-PON-per-sample check.

    Every row except ``table == "metadata"``, in file order, so `stamp-pon` -- which rewrites only
    that row at each release -- does not change it. A column null or ``""`` in every baseline row
    is skipped for the same reason (the stamp backfills a missing ``krewlyzer_version`` with
    ``""``). Columns in name order; each cell encoded exactly:

    - numbers as little-endian float64, with a null mask;
    - array cells (the WPS profiles) as their float64 bytes, length-prefixed;
    - dict cells (the k-mer baselines) as JSON with sorted keys (floats by ``repr``, round-trip
      exact);
    - text as UTF-8.

    Not CSV or ``str()``, which round floats (numpy's ``str`` keeps 8 digits, so a small change in a
    fitted value would leave the digest unchanged) and are slow; not Parquet bytes, which embed the
    writer's version; not `hash_pandas_object`, which depends on the dtype.
    """
    import json

    import numpy as np
    import pandas as pd

    rows = frame[frame["table"] != "metadata"]
    digest = hashlib.sha256(BASELINE_DIGEST_TAG)
    digest.update(b"rows=%d\x00" % len(rows))
    for name in sorted(rows.columns):
        col = rows[name]
        missing = col.isna().to_numpy()
        if missing.all():
            continue
        if pd.api.types.is_numeric_dtype(col) or pd.api.types.is_bool_dtype(col):
            values = col.astype("float64").to_numpy(copy=True)
            values[missing] = 0.0
            digest.update(name.encode("utf-8") + b"\x00n\x00")
            digest.update(np.packbits(missing).tobytes())
            digest.update(values.astype("<f8").tobytes())
            continue
        cells = col.to_numpy()
        present = [cell for cell, m in zip(cells, missing) if not m]
        if all(isinstance(cell, str) and cell == "" for cell in present):
            continue
        digest.update(name.encode("utf-8") + b"\x00o\x00")
        for cell, m in zip(cells, missing):
            if m:
                digest.update(b"N")
            elif isinstance(cell, (np.ndarray, list)):
                raw = np.asarray(cell, dtype="<f8").tobytes()
                digest.update(b"A%d:" % len(raw) + raw)
            elif isinstance(cell, dict):
                raw = json.dumps(cell, sort_keys=True).encode("utf-8")
                digest.update(b"D%d:" % len(raw) + raw)
            elif isinstance(cell, str):
                raw = cell.encode("utf-8")
                digest.update(b"S%d:" % len(raw) + raw)
            else:
                raw = repr(cell).encode("utf-8")
                digest.update(b"R%d:" % len(raw) + raw)
    return digest.hexdigest()


def build_provenance(
    donor_names: Iterable[str],
    krewlyzer_version: str,
    cohort_label: Optional[str] = None,
    input_kind: str = "",
) -> dict:
    """The provenance fields to write into a PON's metadata row.

    ``krewlyzer_version`` is the one that matters most: 0.9.0 changes what
    every feature *means*, so a PON built by an earlier version is not merely
    old, it is measuring something else. Recording it is what lets the loader
    refuse one (Phase C3) instead of silently producing wrong z-scores.

    ``input_kind`` records what the cohort was read from, as its donors' records say
    (`from_outputs.cohort_kind`) -- ``"bam"``, ``"bed"`` or ``"mixed"``; PONs built with
    `--from-outputs` before it read their donors' records say ``"outputs"``, and were read from
    BAMs (`pon_gate.FROM_BAMS`). Without it the gate cannot tell a
    block that was never asked for from one that failed: ``mds_baseline`` and
    ``region_mds`` need a BAM, so their absence is legitimate for a fragment-BED
    cohort and a defect for a BAM one. It stayed a warning for both until this
    field existed. Empty for models built before it did.

    The commit of the code that runs the build (`identity.code_identity`) names the code more
    exactly than the version does: every donor was made by it (`from_outputs.identity_reason`),
    and Phase 2.8 of the release guide asks whether a release changes what a PON means by the diff
    from it. build-pon runs only from a commit with no uncommitted changes, so it is the code.
    """
    from krewlyzer.identity import code_identity

    me = code_identity()
    return {
        "krewlyzer_version": krewlyzer_version,
        "krewlyzer_commit": me.commit,
        "cohort_digest": cohort_digest(donor_names),
        "cohort_label": cohort_label or "",
        "input_kind": input_kind,
    }


#: The oldest PON release this code can score against, and the oldest release whose
#: extraction's GC models it scores against one (`check_extraction_version`).
#:
#: 0.9.0 changed what the features *mean*, so an older model is not merely
#: stale -- it is measuring something else, and every z-score computed against
#: it is wrong in a way no schema check can see. Among the differences:
#: `wps_background` held a hardcoded 167.0/5.0 across all groups and both
#: cohorts; six sigma floors turned "no spread measured" into a divisor;
#: region-MDS was fitted over 65-400bp while samples are measured over
#: 65-1000bp, a median bias of +1.15 sigma in every gene.
#:
#: Compared against the *stamped* version, which `stamp-pon` sets to the
#: release a model ships with -- not the code that happened to build it.
#:
#: A tuple, not a string, and deliberately so. This is a compatibility floor,
#: not the package version: it moves only when a release changes what the
#: features mean, not with every release. 0.9.0 was one; the release that ships
#: the new WPS coordinate convention is the next, and its version bump fails
#: `test_pon_version_guard.py` until this moves with it. Writing it
#: as "0.9.0" would also trip `test_no_module_restates_the_version`, which
#: exists precisely because a version literal outside `__init__.py` falls a
#: release behind -- a rule this constant should not be exempt from so much as
#: outside of.
MIN_PON_VERSION = (0, 9, 0)


def parse_baseline_donors(raw: object) -> Dict[str, Dict[str, Any]]:
    """``{block: {"used": n, "excluded": {reason: count}}}`` from a PON's metadata cell
    ``baseline_donors`` (JSON, written by `build-pon`), or empty for a model built before it was
    recorded: no such column, or nothing in it.

    A value of another shape raises `ValueError` (`_parse_cell`). Loading the model lets that stop
    the run; the gate (`validate-pon`) reports it.
    """

    def check(block: Any) -> None:
        int(block["used"])
        dict(block["excluded"])

    return _parse_cell("baseline_donors", raw, check)


def parse_gc_models(raw: object) -> "GcIdentities":
    """What the GC model of each population the donors were corrected with is known by, from a PON's
    metadata cell ``gc_models`` (JSON, written by `build-pon`); empty for a model built before it
    was recorded, as in `parse_baseline_donors`."""

    def check(model: Any) -> None:
        for part in ("sha256", "reference_sha256", "territory_sha256"):
            model[part]

    return _parse_cell("gc_models", raw, check)


def _parse_cell(
    name: str, raw: object, check: Callable[[Any], None]
) -> Dict[str, Dict[str, Any]]:
    """The metadata cell ``name``, a JSON object whose values each pass ``check``; empty when there
    is no such column, or nothing in it. The build writes it with `json.dumps`, so another shape is
    a damaged file, not an old one: `ValueError`."""
    import json

    if not isinstance(raw, str) or not raw.strip():
        return {}
    try:
        cell = json.loads(raw)
        for value in cell.values():
            check(value)
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{name} is not readable ({type(exc).__name__})") from exc
    return cell


def format_version(version: tuple) -> str:
    """``(0, 9, 0)`` -> ``"0.9.0"``, for messages."""
    return ".".join(str(part) for part in version)


#: Set to any non-empty value to score against a PON older than the floor.
#:
#: Deliberately provided. Without a documented way out, someone who genuinely
#: wants an old model for comparison edits the parquet instead, and then the
#: version no longer means anything at all.
ALLOW_OLD_PON_ENV = "KREWLYZER_ALLOW_OLD_PON"


def old_pon_allowed() -> bool:
    """Whether the run asked to score against an old PON all the same (`ALLOW_OLD_PON_ENV`)."""
    import os

    return bool(os.environ.get(ALLOW_OLD_PON_ENV, "").strip())


def parse_version(text: str) -> Optional[tuple]:
    """``"0.9.0"`` -> ``(0, 9, 0)``, or None when it is not a version.

    Numeric tuples, not string comparison: ``"0.10.0" < "0.9.0"`` is true as
    strings and false as releases, and that ordering error would silently
    reverse the guard on the first double-digit minor.
    """
    core = str(text or "").strip().split("+")[0].split("-")[0]
    if not core:
        return None
    parts = core.split(".")
    try:
        return tuple(int(p) for p in parts[:3])
    except ValueError:
        return None


def check_pon_version(recorded: str, path_name: str = "PON") -> Optional[str]:
    """Why this PON must not be scored against, or None when it may be.

    Returns a message rather than raising so the caller decides the severity;
    the loader treats it as fatal.
    """
    shortfall = _below_the_floor(recorded)
    if shortfall == "unversioned":
        return (
            f"{path_name} records no usable krewlyzer_version "
            f"({recorded!r}). Every PON built before "
            f"{format_version(MIN_PON_VERSION)} carries defects "
            "that change what its z-scores mean, and without a version there "
            "is no way to tell one apart. Rebuild it with build-pon, or stamp "
            f"a known-good model with `krewlyzer stamp-pon`. To score against "
            f"it anyway, set {ALLOW_OLD_PON_ENV}=1."
        )
    if shortfall == "older":
        return (
            f"{path_name} was built for krewlyzer {recorded}, older than the "
            f"{format_version(MIN_PON_VERSION)} floor. Version "
            f"{format_version(MIN_PON_VERSION)} changed what the features mean, "
            "so its baselines measure something else -- a fabricated "
            "wps_background, floored sigmas, and a region-MDS fitted over a "
            "different fragment range. Rebuild it with build-pon. To score "
            f"against it anyway, set {ALLOW_OLD_PON_ENV}=1."
        )
    return None


def check_extraction_version(recorded: str) -> Optional[str]:
    """Why the GC models of an extraction that recorded the release ``recorded`` must not
    be scored against a PON, or None when they may be.

    A PON's donors were corrected as the extraction of its release fits, so the floor that refuses
    an older PON refuses an older extraction's models, and its escape hatch lifts both. ``""`` is a record that
    names no release: every extraction before one was recorded. A message, as `check_pon_version`
    gives, for the caller to raise.
    """
    shortfall = _below_the_floor(recorded)
    if shortfall is None:
        return None
    floor = format_version(MIN_PON_VERSION)
    fitted_by = (
        "were fitted by an extraction that recorded no release beside the BED, as none did "
        "before the release was recorded there"
        if shortfall == "unversioned"
        else f"were fitted by krewlyzer {recorded}, older than the {floor} floor"
    )
    return (
        f"This sample's GC models {fitted_by}. The PON's donors were corrected as extraction at "
        f"{floor} or later fits, so its features cannot be z-scored against the baselines. Re-extract the sample with this "
        "release, or pass --skip-pon to write the features unscored. To score them anyway, set "
        f"{ALLOW_OLD_PON_ENV}=1."
    )


def _below_the_floor(recorded: str) -> Optional[str]:
    """How the release ``recorded`` falls short of `MIN_PON_VERSION`: ``"unversioned"`` when it
    is no version, ``"older"`` when it is an older one; None when it is at or past the floor, or
    when `ALLOW_OLD_PON_ENV` lifts it. The one test for a PON and for an extraction's tables.
    """
    if old_pon_allowed():
        return None
    version = parse_version(recorded)
    if version is None:
        return "unversioned"
    return "older" if version < MIN_PON_VERSION else None
