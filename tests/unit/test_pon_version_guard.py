"""0.9.0 changed what the features mean, so an older PON measures something else.

Recording `krewlyzer_version` was half a guard. `stamp-pon` writes it and
`validate-pon` flags it missing, but nothing stopped a run scoring against a
model built before the meaning changed -- a fabricated `wps_background`, six
floored sigmas, a region-MDS fitted over 65-400bp while samples are measured
over 65-1000bp. Every z-score against such a model is wrong in a way no schema
check can see, because the columns are all present and finite.

Refusing, not warning: a warning in a log nobody reads is not a guard, and a
plausible wrong number is the exact failure this release exists to remove.
"""

from __future__ import annotations

import dataclasses
import json
import pandas as pd
import re

import pytest

from conftest import FIXTURES_DIR, requires_data
from krewlyzer.pon.provenance import (
    ALLOW_OLD_PON_ENV,
    MIN_PON_VERSION,
    check_pon_version,
    format_version,
    parse_version,
)

#: The version a model standing in for a current PON carries: the floor itself, so
#: raising the floor moves every such model with it.
CURRENT = format_version(MIN_PON_VERSION)

# ---------------------------------------------------------------------------
# the comparison
# ---------------------------------------------------------------------------


def test_versions_compare_as_numbers_not_strings():
    """`"0.10.0" < "0.9.0"` is true as strings and false as releases.

    That ordering error would silently reverse the guard on the first
    double-digit minor -- accepting exactly the models it exists to refuse.
    """
    assert parse_version("0.10.0") > parse_version("0.9.0")
    assert "0.10.0" < "0.9.0", "the string comparison this avoids"


@pytest.mark.parametrize(
    "text,expected",
    [
        ("0.9.0", (0, 9, 0)),
        ("1.2.3", (1, 2, 3)),
        ("0.9.0+local", (0, 9, 0)),
        ("0.9.0-rc1", (0, 9, 0)),
        ("", None),
        ("   ", None),
        ("unknown", None),
        ("v0.9.0", None),
    ],
)
def test_version_parsing(text, expected):
    assert parse_version(text) == expected


def test_the_floor_is_a_tuple_not_a_version_string():
    """It is a compatibility floor, not the package version.

    It moves only when a release changes what the features mean, not with every
    release. A string would also trip
    `test_no_module_restates_the_version`, correctly. Its value is pinned once, by
    the `pon.min_version` claim; the tests here read it, so raising it changes the
    constant and its claim, not them.
    """
    assert isinstance(MIN_PON_VERSION, tuple)


#: The last release whose PONs hold WPS baselines in the old coordinate
#: convention: each fragment one base to the right, minus-strand windows
#: reflected about the window midpoint, an empty bin read as 0.0. The next
#: release changes every WPS value a baseline holds.
_LAST_RELEASE_WITH_OLD_WPS = (0, 9, 2)


def test_a_release_after_the_wps_convention_change_raises_the_floor():
    """A version bump past the last release with the old WPS fails until the floor
    moves past it too.

    Without this the release could ship with the floor still at 0.9.0: every 0.9.x
    PON would load, and score the new WPS against baselines built the old way, with
    no warning. Phase 2.8 of the release guide asks whether the floor moves; this
    makes the answer for this release a check rather than a memory.
    """
    from krewlyzer import __version__

    if parse_version(__version__) <= _LAST_RELEASE_WITH_OLD_WPS:
        pytest.skip(
            f"krewlyzer {__version__} is not past "
            f"{format_version(_LAST_RELEASE_WITH_OLD_WPS)}: no release to check yet"
        )
    assert MIN_PON_VERSION > _LAST_RELEASE_WITH_OLD_WPS, (
        f"krewlyzer {__version__} ships the new WPS coordinate convention, but "
        f"MIN_PON_VERSION is still {format_version(MIN_PON_VERSION)}, so a PON built "
        f"with the old one still loads. Raise the floor past "
        f"{format_version(_LAST_RELEASE_WITH_OLD_WPS)} (the constant and its "
        f"`pon.min_version` claim) and rebuild every bundled PON."
    )


# ---------------------------------------------------------------------------
# the decision
# ---------------------------------------------------------------------------


def test_a_current_pon_is_accepted():
    assert check_pon_version(CURRENT) is None
    assert check_pon_version("1.4.2") is None


def test_an_older_pon_is_refused_and_told_why():
    complaint = check_pon_version("0.8.3", "xs1.duplex.pon.parquet")
    assert complaint
    assert "0.8.3" in complaint and CURRENT in complaint
    assert "xs1.duplex.pon.parquet" in complaint, "does not name the file"
    assert "build-pon" in complaint, "does not say what to do"


def test_a_pon_with_no_version_is_refused():
    """Absent is not old, but it is equally unusable.

    Every PON built before provenance existed carries the defects; without a
    version there is no way to tell one from a good model.
    """
    for recorded in ("", "   ", "unknown"):
        assert check_pon_version(recorded), f"{recorded!r} was accepted"


def test_the_escape_hatch_works_and_must_be_deliberate(monkeypatch):
    """Without a documented way out, someone edits the parquet instead.

    Then the version stops meaning anything at all, which is worse than an old
    model knowingly used.
    """
    assert check_pon_version("0.8.3")
    monkeypatch.setenv(ALLOW_OLD_PON_ENV, "1")
    assert check_pon_version("0.8.3") is None


def test_an_empty_escape_hatch_does_not_count(monkeypatch):
    monkeypatch.setenv(ALLOW_OLD_PON_ENV, "")
    assert check_pon_version("0.8.3")


# ---------------------------------------------------------------------------
# the loader, and everything that reaches a PON
# ---------------------------------------------------------------------------


def _pon(tmp_path, version, fitted=1.0, assay="xs1", name="t.pon.parquet", **metadata):
    """A minimal PON. ``fitted`` stands for its baselines: two PONs that differ in it are two
    PONs, whatever they are called (`pon_digest` hashes the baseline rows). ``assay`` is the
    assay it records, ``""`` for none; ``metadata`` adds to its metadata row. Its donors were
    corrected with the GC models `_fragments` leaves beside its BED."""
    from krewlyzer import _core
    from krewlyzer.core.gc_assets import POPULATIONS
    from tests.invariants.synth import write_gc_model

    model = _core.gc.gc_model_identity(write_gc_model(tmp_path / "donors.gc_model"))
    metadata = {
        "gc_models": json.dumps({population: model for population in POPULATIONS}),
        **metadata,
    }
    frame = pd.DataFrame(
        [
            {
                "table": "metadata",
                "schema_version": "1.0",
                "assay": assay,
                "n_samples": 21.0,
                "krewlyzer_version": version,
                **metadata,
            },
            {"table": "test_baseline", "fitted": fitted},
        ]
    )
    path = tmp_path / name
    frame.to_parquet(path)
    return path


def test_the_loader_refuses_an_old_model(tmp_path):
    """Refused means the run stops. It used to return None, and the run finished unscored with
    pon_applied=False -- indistinguishable from a deliberate --skip-pon."""
    from krewlyzer.core.pon_integration import UnusablePonError, load_pon_model

    with pytest.raises(UnusablePonError, match="0.8.3"):
        load_pon_model(_pon(tmp_path, "0.8.3"), assay=None, targets=None)


def test_the_loader_accepts_a_current_model(tmp_path):
    from krewlyzer.core.pon_integration import load_pon_model

    assert load_pon_model(_pon(tmp_path, CURRENT), assay=None, targets=None) is not None


@pytest.mark.parametrize(
    "run_assay, pon_assay, refused",
    [
        pytest.param("xs2", "xs1", True, id="other-assay"),
        pytest.param("XS1", "xs1", False, id="same-assay-other-case"),
        pytest.param(None, "xs1", False, id="run-names-no-assay"),
        pytest.param("xs1", "", False, id="pon-records-no-assay"),
    ],
)
def test_the_loader_refuses_a_pon_built_for_another_assay(
    tmp_path, run_assay, pon_assay, refused
):
    """A baseline is fitted to donors of one assay; a sample of another scored against it gets
    z-scores under `pon_applied=True` that compare it with regions it was not measured on.
    Assays compare without case, and a run or a PON naming no assay has nothing to compare.
    """
    from krewlyzer.core.pon_integration import UnusablePonError, load_pon_model

    path = _pon(tmp_path, CURRENT, assay=pon_assay)
    if not refused:
        assert load_pon_model(path, assay=run_assay, targets=None).assay == pon_assay
        return
    with pytest.raises(UnusablePonError) as e:
        load_pon_model(path, assay=run_assay, targets=None)
    assert all(
        word in str(e.value) for word in ("t.pon.parquet", "xs1", "xs2", "--skip-pon")
    ), str(e.value)


#: `_fragments` without the record extraction writes beside its BED.
NO_RECORD = object()
#: A record beside the BED that cannot be read.
UNREADABLE = object()


def _fragments(directory, record=None, **provenance):
    """A fragment file in extract's format, on contig 1, with both populations' GC models beside
    it, as extraction leaves them: a PON scores only GC-corrected tables, and only those
    its record shows a release at the floor fitted. The record's columns are ``record``'s, by
    default the release this one (`EXTRACTION_VERSION`); `NO_RECORD` writes none. The models were
    fitted as its PON's donors' were (`_pon`), but for ``provenance``."""
    import pysam

    from krewlyzer import __version__
    from krewlyzer.core.gc_assets import POPULATIONS, gc_model_path
    from krewlyzer.core.output_provenance import EXTRACTION_VERSION
    from tests.invariants.synth import write_gc_model

    text = directory / "s.bed"
    with text.open("w") as fh:
        for i in range(200):
            start = 1_000_000 + i * 100
            fh.write(f"1\t{start}\t{start + 167}\t0.45\t66\t0\n")
    gz = directory / "s.bed.gz"
    pysam.tabix_compress(str(text), str(gz), force=True)
    for population in POPULATIONS:
        write_gc_model(gc_model_path(directory, "s", population), **provenance)
    if record is not NO_RECORD:
        columns = {EXTRACTION_VERSION: __version__} if record is None else record
        pd.DataFrame([{"sample_id": "s", **columns}]).to_csv(
            directory / "s.metadata.tsv", sep="\t", index=False
        )
    return gz


def _extracted_models(directory, run_input, *options):
    """``gc_models`` of a PON whose donors were corrected as a run of ``run_input``
    (`_run_all_input`) with ``options`` corrects its sample."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from tests.invariants.synth import gc_models_cell

    bam, reference, blacklist, sample = run_input
    args = ["extract", "-i", bam, "-r", reference, "-x", blacklist, "-s", sample]
    result = CliRunner().invoke(app, [*args, "-o", str(directory), *options])
    assert result.exit_code == 0, result.output[-800:]
    return gc_models_cell(directory, sample)


def _run_all_input(directory, **profile):
    """``(bam, reference, blacklist, sample)`` for run-all: a sample whose extraction fits a GC
    model in each population, since a PON scores only GC-corrected tables. The fixture BAM, 3,142
    reads, fits none."""
    from tests.invariants.synth import GC_FIT, make_sample

    s = make_sample(directory / "s", dataclasses.replace(GC_FIT, **profile))
    return str(s.bam), str(s.reference), str(s.assets.blacklist), s.bam.stem


@pytest.mark.parametrize(
    "route",
    [
        pytest.param("run-all", marks=requires_data),
        "fsd",
        "region-entropy",
        pytest.param("motif", marks=requires_data),
        pytest.param("region-mds", marks=requires_data),
        "check-pon",
    ],
)
@pytest.mark.parametrize(
    "run_assay, refused",
    [("xs2", True), ("xs1", False)],
    ids=["other-assay", "same-assay"],
)
def test_every_scoring_route_refuses_a_pon_built_for_another_assay(
    route, run_assay, refused, tmp_path
):
    """Every route that scores refuses a PON of another assay before any work. run-all alone
    did; fsd, region-entropy, motif and region-MDS scored a sample against it without a word.
    `check-pon`, which the pipeline runs before any sample, refuses what they refuse.
    No bundled targets: the assay would resolve them, and they are not what this compares.
    The PON's name has brackets, which rich reads as markup unless the message is escaped:
    the refusal names the PON as it is named.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "out"
    bam, ref = str(FIXTURES_DIR / "test_sample.bam"), str(
        FIXTURES_DIR / "test_genome.fa"
    )
    # Only run-all's entry is used for run-all; building its sample costs seconds.
    run_bam, run_ref, blacklist, run_sample = run_input = (
        _run_all_input(tmp_path) if route == "run-all" else (None,) * 4
    )
    options = ["--assay", run_assay, "--skip-target-regions"]
    donors = {}
    if route == "run-all" and not refused:
        donors["gc_models"] = _extracted_models(tmp_path / "d", run_input, *options)
    pon = _pon(tmp_path, CURRENT, name="t[red].pon.parquet", **donors)
    untargeted = ["-P", str(pon), *options]
    args = {
        "run-all": [
            "run-all",
            *("-i", run_bam, "-r", run_ref, "-x", blacklist),
            *("-o", str(out)),
            *untargeted,
        ],
        "motif": ["motif", "-i", bam, "-r", ref, "-o", str(out), *untargeted],
        "fsd": [
            "fsd",
            "-i",
            str(_fragments(tmp_path)),
            "-s",
            "S",
            "-o",
            str(out),
            *untargeted,
        ],
        "region-entropy": [
            "region-entropy",
            "-i",
            str(_fragments(tmp_path)),
            "-s",
            "S",
            "-o",
            str(out),
            *untargeted,
        ],
        "region-mds": ["region-mds", bam, ref, str(out), *untargeted],
        "check-pon": ["check-pon", *untargeted],
    }[route]

    result = CliRunner().invoke(app, args)

    def plain(text):
        return " ".join(re.sub(r"\x1b\[[0-9;]*m", "", text).split())

    printed = plain(result.output)
    said = plain(f"{result.output} {result.exception or ''}")
    if not refused:
        assert result.exit_code == 0, said[-800:]
        return
    # region-mds reports a PON it cannot use as a usage error, as it does one it cannot find.
    assert result.exit_code == (2 if route == "region-mds" else 1), said[-800:]
    assert "xs1" in said and "xs2" in said and pon.name in said, said[-800:]
    if route in ("run-all", "check-pon"):
        # An error line on the console, not a traceback.
        assert isinstance(result.exception, SystemExit), repr(result.exception)
        assert f"ERROR: PON {pon.name} was built for assay 'xs1'" in printed, printed
    written = (
        sorted(p.name for p in out.rglob("*") if p.is_file()) if out.exists() else []
    )
    assert not written, f"{route} wrote {written}"


@pytest.mark.parametrize("route", ["fsd", "region-entropy"])
@pytest.mark.parametrize(
    "release, allow, says",
    [
        (NO_RECORD, False, ("recorded no release", CURRENT, ALLOW_OLD_PON_ENV)),
        ({}, False, ("recorded no release", CURRENT, ALLOW_OLD_PON_ENV)),
        ("0.0.1", False, ("krewlyzer 0.0.1", CURRENT, ALLOW_OLD_PON_ENV)),
        ("0.0.1", True, None),
        (UNREADABLE, True, ("cannot be read",)),
        (CURRENT, False, None),
    ],
    ids=[
        "no-record",
        "no-release",
        "older",
        "older-allowed",
        "unreadable-allowed",
        "at-the-floor",
    ],
)
def test_scoring_refuses_gc_models_an_extraction_below_the_floor_fitted(
    route, release, allow, says, tmp_path, monkeypatch
):
    """A PON's donors were corrected as the extraction of its release fits, and features corrected
    as an earlier one fitted, scored against it, read the difference as signal under
    `pon_applied=True`. So the floor
    that refuses an older PON refuses such models, by the release extraction recorded beside the
    BED; a BED whose record names none, every extraction before it was recorded, is refused too.
    The PON's escape hatch lifts it, and not a record that cannot be read, which says nothing of
    the release. run-all is not a route here: it extracts, or reuses a BED
    only that very code extracted, so its record always names this release."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.core.output_provenance import EXTRACTION_VERSION

    if allow:
        monkeypatch.setenv(ALLOW_OLD_PON_ENV, "1")
    else:
        monkeypatch.delenv(ALLOW_OLD_PON_ENV, raising=False)
    if release is UNREADABLE:  # a damaged Parquet, read before the TSV beside it
        bed = _fragments(tmp_path)
        (tmp_path / "s.metadata.parquet").write_bytes(b"not a parquet file")
    else:
        record = (
            release if not isinstance(release, str) else {EXTRACTION_VERSION: release}
        )
        bed = _fragments(tmp_path, record=record)
    out = tmp_path / "out"
    pon = _pon(tmp_path, CURRENT)
    args = [route, "-i", str(bed), "-s", "S", "-o", str(out), "-P", str(pon)]
    result = CliRunner().invoke(app, args + ["--assay", "xs1", "--skip-target-regions"])

    said = " ".join(
        re.sub(
            r"\x1b\[[0-9;]*m", "", f"{result.output} {result.exception or ''}"
        ).split()
    )
    if says is None:
        assert result.exit_code == 0, said[-800:]
        return
    assert result.exit_code == 1, said[-800:]
    assert "Traceback" not in said
    for named in ("GC models", "--skip-pon", *says):
        assert named in said, (named, said[-800:])
    written = (
        sorted(p.name for p in out.rglob("*") if p.is_file()) if out.exists() else []
    )
    assert not written, f"{route} wrote {written}"


@pytest.mark.parametrize("route", ["fsd", "region-entropy"])
@pytest.mark.parametrize(
    "sample, donors, allow, says",
    [
        ({"reference_sha256": "1" * 64}, {}, True, "off-target, in the reference."),
        (
            {"territory_sha256": "1" * 64},
            {},
            False,
            "off-target, in the regions they are fitted on (targets, blacklist and repeats).",
        ),
        (
            {"reference_sha256": "1" * 64, "territory_sha256": "1" * 64},
            {},
            False,
            "off-target, in the reference and the regions they are fitted on",
        ),
        ({"fit_version": 1}, {}, False, "off-target, in how they are fitted."),
        ({}, {"gc_models": ""}, False, "does not name the GC models"),
        pytest.param({}, {"gc_models": ""}, True, None, marks=requires_data),
        pytest.param(
            {"krewlyzer_version": "another"}, {}, False, None, marks=requires_data
        ),
    ],
    ids=[
        "reference",
        "regions",
        "both",
        "settings",
        "pon-names-none",
        "pon-names-none-allowed",
        "same",
    ],
)
def test_a_pon_scores_only_a_sample_corrected_as_its_donors_were(
    route, sample, donors, allow, says, tmp_path, monkeypatch
):
    """Two GC models of one hash were fitted against the same reference and regions in the same
    way; features corrected with another are not measured on the PON's scale. They were scored
    all the same, under `pon_applied=True`. Refused before any table is written, saying what
    differs. The escape hatch for an old PON lets one that names no models score, as its age is
    what the hatch is for; not a sample known to be corrected otherwise."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    if allow:
        monkeypatch.setenv(ALLOW_OLD_PON_ENV, "1")
    else:
        monkeypatch.delenv(ALLOW_OLD_PON_ENV, raising=False)
    bed, pon = _fragments(tmp_path, **sample), _pon(tmp_path, CURRENT, **donors)
    out = tmp_path / "out"
    args = [route, "-i", str(bed), "-s", "S", "-o", str(out), "-P", str(pon)]
    result = CliRunner().invoke(app, args + ["--assay", "xs1", "--skip-target-regions"])

    said = " ".join(re.sub(r"\x1b\[[0-9;]*m", "", result.output).split())
    if says is None:
        assert result.exit_code == 0, said[-800:]
        assert any(out.iterdir())
        return
    assert result.exit_code == 1, said[-800:]
    assert says in said and "--skip-pon" in said, said[-800:]
    assert "Traceback" not in said
    assert not out.exists() or not any(out.iterdir()), f"{route} wrote into the folder"


@pytest.mark.parametrize(
    "pon, args, exit_code, says",
    [
        (
            "current",
            [],
            0,
            f"t.pon.parquet: usable (xs1, n=21, built for {CURRENT}, targets none (WGS))",
        ),
        ("old", [], 1, "0.8.3"),
        ("unreadable", [], 1, "cannot be loaded"),
        ("missing", [], 1, "no such file"),
        ("no-assay", [], 0, "t.pon.parquet: usable (no assay recorded, n=21"),
        ("no-gc-models", [], 1, "does not name the GC models"),
        (None, [], 0, "No PON resolved"),
        # The targets are resolved as run-all resolves them, with a PON or without: an assay with
        # none bundled for this genome or data folder is refused, as each sample refuses it.
        (
            "no data folder",
            ["-A", "xs1"],
            1,
            "No bundled target regions for assay 'xs1'",
        ),
        (
            None,
            ["-A", "xs1", "-G", "hg38"],
            1,
            "No bundled target regions for assay 'xs1'",
        ),
        # Named, they resolve, and with no PON for the assay the run is not scored.
        (
            "no data folder",
            ["-A", "xs1", "-T", "own.targets.bed"],
            0,
            "there is no data folder at",
        ),
        (
            None,
            ["-A", "xs1", "-G", "hg38", "-T", "own.targets.bed"],
            0,
            "No PON resolved (no bundled all_unique PON for assay 'xs1' on hg38)",
        ),
        (None, ["-G", "hg99"], 1, "Unsupported genome: hg99"),
        # Under --skip-pon, as run-all is given it, no PON is resolved and the run is not scored;
        # its targets are resolved still, and refused as each sample refuses them.
        (
            None,
            ["-A", "xs1", "-G", "hg38", "--skip-pon"],
            1,
            "No bundled target regions for assay 'xs1'",
        ),
        (
            None,
            ["-A", "xs1", "-G", "hg38", "-T", "own.targets.bed", "--skip-pon"],
            0,
            "No PON resolved (--skip-pon)",
        ),
        ("current", ["--skip-pon"], 1, "Cannot use both --pon-model and --skip-pon"),
        # A bundled PON records no digest of its targets, so it cannot show they are the run's.
        pytest.param(
            None,
            ["-A", "xs1"],
            1,
            "PON xs1.all_unique.pon.parquet records no digest of its targets' intervals",
            marks=requires_data,
        ),
        pytest.param(
            None,
            ["-A", "xs1", "--pon-variant", "duplex"],
            1,
            "PON xs1.duplex.pon.parquet records no digest of its targets' intervals",
            marks=requires_data,
        ),
        # Under --skip-pon that bundled PON is not loaded: the run is not scored, so it is not
        # refused, and its bundled targets resolve.
        pytest.param(
            None,
            ["-A", "xs1", "--skip-pon"],
            0,
            "No PON resolved (--skip-pon)",
            marks=requires_data,
        ),
        # The assay's bundled targets are the run's, as run-all resolves them; skipped, none are.
        pytest.param(
            "on-xs1-targets",
            ["-A", "xs1"],
            0,
            "t.pon.parquet: usable (xs1, n=21",
            marks=requires_data,
        ),
        pytest.param(
            "on-xs1-targets",
            ["-A", "xs1", "--skip-target-regions"],
            1,
            "this run's are none (WGS)",
            marks=requires_data,
        ),
    ],
)
def test_check_pon_refuses_the_pon_every_run_would(
    tmp_path, request, pon, args, exit_code, says
):
    """`check-pon` is the refusal every run makes before any work, made once. The pipeline runs
    it before any sample: refused by each sample instead, a retry-then-ignore policy turned it
    into a run that finished with no samples. It takes run-all's PON options and resolves them
    as run-all does: a `--pon-model` that is not there is refused, an assay picks its bundled
    PON of the variant asked for, and with neither, or under `--skip-pon`, no PON is resolved
    and the PON refuses nothing. The run's targets are resolved as run-all resolves them, the
    assay's bundled targets included, whether or not a PON is: targets a run cannot resolve
    are refused (on hg38, or
    with no data folder, none are bundled), and a PON built on others is refused. With no
    bundled PON for the assay, it says why. A genome no run accepts is refused as run-all
    refuses it, with exit 1. Through the CLI, as the pipeline calls it.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    path = tmp_path / "t.pon.parquet"
    if pon == "unreadable":
        path.write_bytes(b"not a parquet file")
    elif pon in ("current", "old"):
        _pon(tmp_path, CURRENT if pon == "current" else "0.8.3")
    elif pon == "no-assay":
        _pon(tmp_path, CURRENT, assay="")
    elif pon == "no-gc-models":
        _pon(tmp_path, CURRENT, gc_models="")
    elif pon == "no data folder":
        request.getfixturevalue("dataless_package")
    elif pon == "on-xs1-targets":
        from krewlyzer.assets import AssetManager

        _panel_pon(tmp_path, AssetManager("hg19").get_target_bed("xs1"))
    named = [] if pon in (None, "no data folder") else ["-P", str(path)]
    (tmp_path / "own.targets.bed").write_text("1\t100\t200\n")
    args = [str(tmp_path / a) if a == "own.targets.bed" else a for a in args]
    result = CliRunner().invoke(app, ["check-pon", *named, *args])
    assert result.exit_code == exit_code, result.output
    assert says in " ".join(result.output.split())


def test_every_subcommand_goes_through_the_guarded_loader():
    """`PonModel.load` bypasses the guard, so nothing outside it may call it.

    `motif` and `region-mds` both did, which meant those subcommands would
    score against a model `run-all` refuses -- invariant #6, single-tool and
    run-all behaving differently.
    """
    import subprocess

    hits = subprocess.run(
        ["grep", "-rn", "PonModel.load", "src/krewlyzer"],
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    offenders = []
    for hit in hits:
        parts = hit.split(":", 2)
        if len(parts) < 3:
            continue  # grep printed something without a body
        path, _lineno, code = parts
        if path.endswith("core/pon_integration.py"):
            continue  # the guard itself
        if code.strip().startswith("#"):
            continue  # a comment naming it, not a call
        offenders.append(hit)
    assert not offenders, "these bypass the version guard:\n" + "\n".join(offenders)


def test_a_refused_pon_does_not_reach_the_rust_scorers():
    """The Rust scorers take a parquet *path* and read it themselves.

    Setting that path regardless of whether the Python load succeeded meant a
    refused model was still normalised against by FSD, WPS, OCF and region
    entropy: the Python half stopped and the Rust half carried on.
    """
    import ast
    import inspect

    from krewlyzer.core import unified_processor

    tree = ast.parse(inspect.getsource(unified_processor))

    # Parsed, not grepped. The invariant is "`pon_parquet` is never bound to a
    # path unless the guarded load returned a model" -- a substring check pins
    # one spelling of that and passes the moment someone writes an equivalent
    # one. Every binding must be either None or conditional on `pon`.
    bindings = [
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        for target in node.targets
        if isinstance(target, ast.Name) and target.id == "pon_parquet"
    ]
    assert bindings, "pon_parquet is gone; this test needs rewriting"
    for value in bindings:
        is_none = isinstance(value, ast.Constant) and value.value is None
        is_guarded = isinstance(value, ast.IfExp) and any(
            isinstance(n, ast.Name) and n.id == "pon" for n in ast.walk(value.test)
        )
        assert is_none or is_guarded, (
            "pon_parquet is bound unconditionally: a refused PON would reach "
            f"the Rust scorers again ({ast.dump(value)[:90]})"
        )

    # And the scorers that take the path must be handed *that* variable, not a
    # loaded model. WPS joined this set in 0.9.0 when its scoring moved to
    # Rust, so it is named explicitly rather than assumed.
    source = inspect.getsource(unified_processor)
    for call in ("apply_wps_pon(",):
        assert call in source, f"{call} is gone; the guard's coverage changed"
    calls = re.findall(r"apply_wps_pon\((.*?)\n\s*\)", source, re.S)
    assert calls, "no apply_wps_pon call sites found"
    for c in calls:
        assert "pon_parquet" in c, (
            "apply_wps_pon is not being handed the guarded path; a refused PON "
            f"would still be scored against:\n{c}"
        )


def test_an_unusable_pon_stops_a_single_tool_before_it_writes_anything(tmp_path):
    """Loading after the pass left unscored tables under their final names, beside whatever
    marker the directory already had."""
    from krewlyzer.core.pon_integration import UnusablePonError
    from krewlyzer.core.sample_processor import extract_sample
    from krewlyzer.core.unified_processor import run_features
    from tests.invariants.synth import make_sample

    sample = make_sample(tmp_path / "s")
    extract_sample(
        sample.bam,
        sample.reference,
        output_dir=tmp_path / "bed",
        sample_name="s",
        threads=1,
    )
    junk = tmp_path / "junk.pon.parquet"
    junk.write_bytes(b"not a parquet file")
    out = tmp_path / "out"
    with pytest.raises(UnusablePonError):
        run_features(
            bed_path=tmp_path / "bed" / "s.bed.gz",
            output_dir=out,
            sample_name="s",
            fsc_bins=sample.assets.bins,
            enable_fsc=True,
            enable_fsd=True,
            fsd_arms=sample.assets.arms,
            gc_correct=False,
            pon_model=junk,
            threads=1,
            output_format="tsv",
            compress=False,
        )
    assert not out.exists() or not any(out.iterdir()), sorted(
        p.name for p in out.iterdir()
    )


def test_a_single_tool_refuses_to_score_a_sample_against_a_second_pon(tmp_path):
    """The sample's record names the PON it was scored against. A single tool scoring it against
    another one would leave tables from two PONs under one record, with nothing to flag it
    (review of #88 PR A). Refused before any work; the same PON again is fine."""
    import pandas as pd

    from krewlyzer.core.output_provenance import stamp_metadata
    from krewlyzer.core.pon_integration import UnusablePonError, load_requested_pon

    x_dir, y_dir = tmp_path / "x", tmp_path / "y"
    x_dir.mkdir(), y_dir.mkdir()
    pon_x, pon_y = _pon(x_dir, CURRENT), _pon(y_dir, CURRENT, fitted=2.0)
    pon_y = pon_y.rename(y_dir / "other.pon.parquet")
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame([{"sample_id": "s"}]).to_parquet(out / "s.metadata.parquet")
    model_x = load_requested_pon(
        pon_x, targets=None, assay=None, output_format="tsv", compress=False
    )
    stamp_metadata(
        out, "s", pon=model_x, pon_path=pon_x, output_format="parquet", compress=False
    )

    assert (
        load_requested_pon(
            pon_x,
            record_dir=out,
            sample="s",
            targets=None,
            assay=None,
            output_format="tsv",
            compress=False,
        )
        is not None
    )
    with pytest.raises(
        UnusablePonError,
        match="t.pon.parquet.*other.pon.parquet|other.pon.parquet.*t.pon.parquet",
    ):
        load_requested_pon(
            pon_y,
            record_dir=out,
            sample="s",
            targets=None,
            assay=None,
            output_format="tsv",
            compress=False,
        )


def test_the_refusal_reads_the_record_this_run_writes_not_a_stale_copy(tmp_path):
    """A stale `.tsv` record from an earlier run (PON X) beside this run's `.parquet` (PON Y):
    checking Y against the `.tsv` refused the run's own PON."""
    import pandas as pd

    from krewlyzer.core.output_provenance import refuse_a_second_pon, stamp_metadata
    from krewlyzer.core.pon_integration import load_requested_pon

    x_dir, y_dir = tmp_path / "x", tmp_path / "y"
    x_dir.mkdir(), y_dir.mkdir()
    pon_x = _pon(x_dir, CURRENT)
    pon_y = _pon(y_dir, CURRENT, fitted=2.0).rename(y_dir / "other.pon.parquet")
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame([{"sample_id": "s"}]).to_csv(
        out / "s.metadata.tsv", sep="\t", index=False
    )
    stamp_metadata(
        out,
        "s",
        pon=load_requested_pon(
            pon_x, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon_path=pon_x,
        output_format="tsv",
        compress=False,
    )
    pd.DataFrame([{"sample_id": "s"}]).to_parquet(out / "s.metadata.parquet")
    stamp_metadata(
        out,
        "s",
        pon=load_requested_pon(
            pon_y, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon_path=pon_y,
        output_format="parquet",
        compress=False,
    )

    refuse_a_second_pon(
        out,
        "s",
        load_requested_pon(
            pon_y, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon_y,
        output_format="parquet",
        compress=False,
    )


def test_run_all_owns_the_record_for_region_mds():
    """run-all rewrites the whole record, so its region-MDS call must not run the second-PON
    check (a stale copy could refuse run-all's own PON, and run-all's catch would hide it).
    """
    import inspect

    from krewlyzer import wrapper

    source = inspect.getsource(wrapper)
    assert "owns_sample_record=True" in source.split("region_mds_stage(", 1)[1].split(
        ")", 1
    )[0] or (
        "owns_sample_record=True"
        in source[
            source.index("region_mds_stage(") : source.index("region_mds_stage(") + 1500
        ]
    )


def test_the_same_pon_is_accepted_again_on_a_tsv_record_with_no_cohort_digest(tmp_path):
    """An empty `pon_cohort_digest` reads back from TSV as NaN, which compared as the string
    'nan' and refused the very PON the record names (Greptile on #96)."""
    import pandas as pd

    from krewlyzer.core.output_provenance import refuse_a_second_pon, stamp_metadata
    from krewlyzer.core.pon_integration import load_requested_pon

    pon_path = _pon(tmp_path, CURRENT)
    model = load_requested_pon(
        pon_path, targets=None, assay=None, output_format="tsv", compress=False
    )
    model.cohort_digest = None
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame([{"sample_id": "s"}]).to_csv(
        out / "s.metadata.tsv", sep="\t", index=False
    )
    stamp_metadata(
        out, "s", pon=model, pon_path=pon_path, output_format="tsv", compress=False
    )
    refuse_a_second_pon(out, "s", model, pon_path, output_format="tsv", compress=False)


def test_a_pon_recorded_by_a_standalone_scorer_stops_a_later_tool_using_another(
    tmp_path,
):
    """Behavioural, not a source grep: record PON A the way motif/region-entropy/region-mds do,
    then a tool asking for PON B is refused; recording "no PON" never raises the flag.
    """
    import pandas as pd

    from krewlyzer.core.output_provenance import record_pon_used
    from krewlyzer.core.pon_integration import UnusablePonError, load_requested_pon

    a_dir, b_dir = tmp_path / "a", tmp_path / "b"
    a_dir.mkdir(), b_dir.mkdir()
    pon_a = _pon(a_dir, CURRENT)
    pon_b = _pon(b_dir, CURRENT, fitted=2.0).rename(b_dir / "other.pon.parquet")
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame([{"sample_id": "s"}]).to_csv(
        out / "s.metadata.tsv", sep="\t", index=False
    )

    record_pon_used(out, "s", None, None, output_format="tsv", compress=False)
    assert not bool(
        pd.read_csv(out / "s.metadata.tsv", sep="\t")["pon_applied"].iloc[0]
    )
    record_pon_used(
        out,
        "s",
        load_requested_pon(
            pon_a, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon_a,
        output_format="tsv",
        compress=False,
    )
    with pytest.raises(UnusablePonError):
        load_requested_pon(
            pon_b,
            record_dir=out,
            sample="s",
            targets=None,
            assay=None,
            output_format="tsv",
            compress=False,
        )


def test_an_empty_pon_applied_cell_is_not_read_as_applied(tmp_path):
    """bool(NaN) is True: an empty cell in a TSV record read as "applied"."""
    import pandas as pd

    from krewlyzer.core.output_provenance import refuse_a_second_pon
    from krewlyzer.core.pon_integration import load_requested_pon

    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame(
        [{"sample_id": "s", "pon_applied": None, "pon_model": "x.pon.parquet"}]
    ).to_csv(out / "s.metadata.tsv", sep="\t", index=False)
    pon = _pon(tmp_path, CURRENT)
    refuse_a_second_pon(
        out,
        "s",
        load_requested_pon(
            pon, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon,
        output_format="tsv",
        compress=False,
    )


def test_a_digit_only_cohort_digest_survives_a_tsv_round_trip(tmp_path):
    """'0123…' read back from TSV as the integer 123…, refusing the same PON."""
    import pandas as pd

    from krewlyzer.core.output_provenance import refuse_a_second_pon, stamp_metadata
    from krewlyzer.core.pon_integration import load_requested_pon

    pon_path = _pon(tmp_path, CURRENT)
    model = load_requested_pon(
        pon_path, targets=None, assay=None, output_format="tsv", compress=False
    )
    model.cohort_digest = "0123456789012345"
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame([{"sample_id": "s"}]).to_csv(
        out / "s.metadata.tsv", sep="\t", index=False
    )
    stamp_metadata(
        out, "s", pon=model, pon_path=pon_path, output_format="tsv", compress=False
    )
    refuse_a_second_pon(out, "s", model, pon_path, output_format="tsv", compress=False)


def test_the_standalone_scorers_record_only_what_they_scored():
    import inspect

    from krewlyzer import motif, region_mds

    assert 'motif_outcomes["mds_z"].status == "ran"' in inspect.getsource(motif)
    src = inspect.getsource(region_mds)
    assert "if scored" in src or "requested_pon if scored" in src


# ---------------------------------------------------------------------------
# the targets
# ---------------------------------------------------------------------------

#: The whole of the synthetic chr1, so run-all's sample fits an on-target GC model.
_TARGETS_A = "1\t0\t300000\n2\t500\t900\n"
#: The same intervals, `chr`-named and in another order.
_TARGETS_A_AGAIN = "chr2\t500\t900\nchr1\t0\t300000\n"


def _targets(directory, name, text=_TARGETS_A):
    """A targets file ``name`` holding ``text``, gzipped when the name ends in .gz."""
    import gzip

    path = directory / name
    if name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


def _panel_pon(tmp_path, targets, *, digest=True, **metadata):
    """`_pon` built in panel mode on ``targets``; with ``digest=False`` it records no targets
    digest, as a PON built before the digest existed."""
    from krewlyzer._core import Targets

    return _pon(
        tmp_path,
        CURRENT,
        panel_mode=True,
        target_regions_file=targets.name,
        target_regions_sha256=Targets.read(targets).sha256 if digest else "",
        **metadata,
    )


@pytest.mark.parametrize(
    "pon_on,run_on,refused",
    [
        pytest.param("a", "b", True, id="other-targets"),
        pytest.param("a", None, True, id="wgs-run-panel-pon"),
        pytest.param(None, "a", True, id="panel-run-wgs-pon"),
        pytest.param("a-without-digest", None, True, id="panel-pon-with-no-digest"),
        pytest.param(
            "a-without-digest",
            "a",
            True,
            id="panel-pon-with-no-digest-on-its-own-targets",
        ),
        pytest.param("a", "a-again", False, id="same-targets"),
        pytest.param(None, None, False, id="wgs"),
    ],
)
def test_a_pon_scores_only_a_run_on_its_own_targets(tmp_path, pon_on, run_on, refused):
    """A baseline is fitted to the regions its donors were measured on, so a sample measured on
    other targets is compared with other regions, under `pon_applied=True`. The targets are
    their intervals: the same ones gzipped, `chr`-named and in another order are the same
    targets. A panel PON that records no digest cannot show its targets and is refused even on
    a WGS run, where a bare comparison of two empty digests would let it through, and on the
    targets it names; the message opens with that cause. Every bundled PON records none and
    names the run's own file, so an opening that compared the two names read as a contradiction.
    """
    from krewlyzer._core import Targets
    from krewlyzer.core.output_provenance import ConfigurationMismatch
    from krewlyzer.core.pon_integration import load_requested_pon

    a = _targets(tmp_path, "a.targets.bed")
    files = {
        "a": a,
        "a-without-digest": a,
        "b": _targets(tmp_path, "b.targets.bed", "1\t5000\t6000\n"),
        "a-again": _targets(tmp_path, "a.again.bed.gz", _TARGETS_A_AGAIN),
    }
    if pon_on is None:
        pon = _pon(tmp_path, CURRENT)
    else:
        pon = _panel_pon(tmp_path, files[pon_on], digest=pon_on != "a-without-digest")
    run_targets = Targets.read(files[run_on]) if run_on else None

    def load():
        return load_requested_pon(
            pon, targets=run_targets, assay=None, output_format="tsv", compress=False
        )

    if not refused:
        assert load() is not None
        return
    with pytest.raises(ConfigurationMismatch) as excinfo:
        load()
    message = str(excinfo.value)
    for side in (pon_on, run_on):
        assert (files[side].name if side else "none") in message, message
    assert "intervals" in message, "does not say what the digest is of"
    assert "build-pon" in message, "does not say what to do"
    if pon_on == "a-without-digest":
        assert "records no digest" in message.split(". ")[0], message


@pytest.mark.parametrize(
    "route",
    [
        pytest.param("run-all", marks=requires_data),
        "fsd",
        "region-entropy",
        pytest.param("motif", marks=requires_data),
        pytest.param("region-mds", marks=requires_data),
        "check-pon",
    ],
)
@pytest.mark.parametrize(
    "refused", [True, False], ids=["other-targets", "same-targets"]
)
def test_every_scoring_route_compares_its_targets_with_the_pon(
    route, refused, tmp_path, caplog
):
    """Every route that scores passes its own targets to the check, before any work: a route
    that left them out would score every panel sample against whichever PON it was given. The
    check compares intervals, so the PON's targets gzipped, `chr`-named and in another order
    are scored; a route comparing names or bytes would refuse them. run-all's region MDS
    compares them again in its own stage, whose refusal run-all would log and carry on past:
    it must have run. `check-pon`, which the pipeline runs before any sample, compares them as
    the samples do. The other targets' name has brackets, which rich reads as markup unless
    the message is escaped: the refusal names them as they are named. region-mds reports the
    refusal as a usage error, as it does a PON it cannot use.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    other = (
        _targets(tmp_path, "b[red].targets.bed", "1\t5000\t6000\n")
        if refused
        else _targets(tmp_path, "a.again.bed.gz", _TARGETS_A_AGAIN)
    )
    out = tmp_path / "out"
    bam, ref = str(FIXTURES_DIR / "test_sample.bam"), str(
        FIXTURES_DIR / "test_genome.fa"
    )
    # Only run-all's entry is used for run-all; building its sample costs seconds. Off target it has
    # half its fragments, less those in the repeats XS1's probes also capture.
    run_bam, run_ref, blacklist, run_sample = run_input = (
        _run_all_input(tmp_path, n_fragments=400_000)
        if route == "run-all"
        else (None,) * 4
    )
    donors = {}
    if route == "run-all" and not refused:
        options = ["-T", str(other), "-A", "xs1"]
        donors["gc_models"] = _extracted_models(tmp_path / "d", run_input, *options)
    pon = _panel_pon(tmp_path, _targets(tmp_path, "a.targets.bed"), **donors)
    scored = ["-T", str(other), "-P", str(pon)]
    args = {
        # An assay, so run-all's region MDS runs: a stage of its own that loads the PON again.
        "run-all": [
            "run-all",
            *("-i", run_bam, "-r", run_ref, "-x", blacklist),
            *("-o", str(out), "-A", "xs1"),
            *scored,
        ],
        "motif": ["motif", "-i", bam, "-r", ref, "-o", str(out), *scored],
        "fsd": [
            "fsd",
            "-i",
            str(_fragments(tmp_path)),
            "-s",
            "S",
            "-o",
            str(out),
            *scored,
        ],
        "region-entropy": [
            "region-entropy",
            "-i",
            str(_fragments(tmp_path)),
            "-s",
            "S",
            "-o",
            str(out),
            *scored,
        ],
        "region-mds": ["region-mds", bam, ref, str(out), *scored],
        "check-pon": ["check-pon", *scored],
    }[route]

    caplog.set_level("INFO", logger="core.pon_integration")
    result = CliRunner().invoke(app, args)
    output = " ".join(re.sub(r"\x1b\[[0-9;]*m", "", result.output).split())
    if not refused:
        assert result.exit_code == 0, output[-800:]
        assert "PON targets match this run's: a.targets.bed" in caplog.text, output[
            -800:
        ]
        if route == "run-all":
            from krewlyzer.core.output_provenance import recorded_status

            status = recorded_status(
                out, run_sample, "region_mds", output_format="tsv", compress=False
            )
            assert status == "ran", f"region MDS {status}: {caplog.text[-800:]}"
        return
    assert result.exit_code == (2 if route == "region-mds" else 1), output[-800:]
    assert "a.targets.bed" in output and other.name in output, output[-800:]
    written = (
        sorted(p.name for p in out.rglob("*") if p.is_file()) if out.exists() else []
    )
    assert not written, f"{route} wrote {written}"
