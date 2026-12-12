"""Stamping a PON asserts it is fit to score against, so it has to be earned.

A PON is built from `develop`, where the version still reads the previous
release — so the model records that, however new the code is. Restamping at
release time is the alternative to bumping the version before a four-hour
build.

The risk that creates is obvious once stated: `stamp-pon --version 0.9.0` on
one of the four models carrying the fabricated `167.0 / 5.0` baseline would
claim exactly the compatibility the guard exists to deny. So stamping runs
`validate-pon` first and refuses on failure.
"""

from __future__ import annotations

import pandas as pd
import pytest

from krewlyzer.core.output_utils import NamesStoredAsNumbersError
from krewlyzer.validate.pon_stamp import stamp_release

pytestmark = pytest.mark.unit


def _pon(tmp_path, *, nrl_std, version="0.8.3", name="t.pon.parquet"):
    meta = pd.DataFrame(
        [
            {
                "table": "metadata",
                "schema_version": "1.0",
                "assay": "xs2",
                "build_date": "2026-08-03",
                "n_samples": 21.0,
                "reference": "r",
                # Not panel mode: these tests are about the version stamp,
                # and panel mode would require nine on-target blocks the
                # fixture has no opinion about.
                "panel_mode": False,
                "target_regions_file": "t",
                "krewlyzer_version": version,
                "krewlyzer_commit": "c" * 40,
                "krewlyzer_dirty": False,
                "cohort_digest": "abc123def4567890",
                "cohort_label": "healthy-donors",
                "input_kind": "bed",
            }
        ]
    )
    block = pd.DataFrame(
        {
            "table": "wps_background",
            "group_id": [f"Chr{i}_All" for i in range(1, 6)],
            "nrl_mean": [190.0] * 5,
            "nrl_std": nrl_std,
        }
    )
    # The core blocks come from `pon_fixtures`: since the gate checks a
    # packing list, metadata plus one block is an incomplete PON and
    # `stamp_release` would refuse it for that rather than for its sigma.
    from . import pon_fixtures

    path = tmp_path / name
    frames = [meta] + pon_fixtures.core_blocks(exclude=("wps_background",)) + [block]
    pd.concat(frames, ignore_index=True).to_parquet(path)
    return path


_FITTED = [4.0, 5.1, 6.2, 4.8, 5.5]
_FABRICATED = [5.0] * 5


def test_a_fitted_model_can_be_stamped(tmp_path):
    path = _pon(tmp_path, nrl_std=_FITTED)
    assert stamp_release(path, "0.9.0") == "0.8.3"
    meta = pd.read_parquet(path).query("table == 'metadata'").iloc[0]
    assert meta.krewlyzer_version == "0.9.0"


def test_a_fabricated_model_is_refused(tmp_path):
    """The laundering path this guard closes.

    One σ repeated across every group is the `wps_background` signature. A
    stamp would assert 0.9.0 compatibility for a model that has none.
    """
    path = _pon(tmp_path, nrl_std=_FABRICATED)
    with pytest.raises(ValueError, match="fails validate-pon"):
        stamp_release(path, "0.9.0")
    meta = pd.read_parquet(path).query("table == 'metadata'").iloc[0]
    assert meta.krewlyzer_version == "0.8.3", "the file must be left untouched"


def test_the_refusal_names_what_failed(tmp_path):
    """So the fix is obvious without running validate-pon separately."""
    path = _pon(tmp_path, nrl_std=_FABRICATED)
    with pytest.raises(ValueError) as excinfo:
        stamp_release(path, "0.9.0")
    assert "BLOCK_DEGENERATE" in str(excinfo.value)


def test_force_exists_for_restamping_and_says_so(tmp_path):
    """The one legitimate exception: correcting a version on a model that passed.

    Pinned so that if `force` ever becomes the default path, this fails.
    """
    path = _pon(tmp_path, nrl_std=_FABRICATED)
    assert stamp_release(path, "0.9.0", force=True) == "0.8.3"


def test_a_missing_version_alone_does_not_block(tmp_path):
    """`PON.NO_VERSION` is the condition being fixed, not a reason to refuse.

    Models built before provenance existed have no such column at all.
    """
    path = _pon(tmp_path, nrl_std=_FITTED, version="")
    table = pd.read_parquet(path).drop(columns=["krewlyzer_version"])
    table.to_parquet(path, index=False)
    assert stamp_release(path, "0.9.0") == ""
    meta = pd.read_parquet(path).query("table == 'metadata'").iloc[0]
    assert meta.krewlyzer_version == "0.9.0"


def test_nothing_but_the_version_changes(tmp_path):
    """Every baseline copied through, and the build date left alone.

    `build_date` matters: with the version now meaning "the release this ships
    with", the date is the only remaining record of when it was actually built.
    """
    path = _pon(tmp_path, nrl_std=_FITTED)
    before = pd.read_parquet(path)
    stamp_release(path, "0.9.0")
    after = pd.read_parquet(path)

    b = before[before.table != "metadata"].reset_index(drop=True)
    a = after[after.table != "metadata"].reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b)

    meta = after.query("table == 'metadata'").iloc[0]
    assert meta.build_date == "2026-08-03"
    assert meta.cohort_digest == "abc123def4567890"
    # The commit that built it, which the release guide's Phase 2.8 diffs against.
    assert (meta.krewlyzer_commit, bool(meta.krewlyzer_dirty)) == ("c" * 40, False)
    assert meta.n_samples == 21.0


def test_a_dry_run_writes_nothing(tmp_path):
    path = _pon(tmp_path, nrl_std=_FITTED)
    assert stamp_release(path, "0.9.0", dry_run=True) == "0.8.3"
    meta = pd.read_parquet(path).query("table == 'metadata'").iloc[0]
    assert meta.krewlyzer_version == "0.8.3"


def test_something_that_is_not_a_pon_is_refused(tmp_path):
    path = tmp_path / "other.parquet"
    pd.DataFrame({"a": [1]}).to_parquet(path)
    with pytest.raises(ValueError):
        stamp_release(path, "0.9.0")


def _with_numeric_region_ids(tmp_path):
    """A PON an older krewlyzer wrote: its `region_id` names stored as numbers."""
    path = _pon(tmp_path, nrl_std=_FITTED)
    table = pd.read_parquet(path)
    ids = table["region_id"]
    table["region_id"] = ids.where(ids.isna(), ids.factorize()[0].astype(float))
    table["region_id"] = table["region_id"].astype("float64")
    table.to_parquet(path)
    return path


def test_a_pon_with_names_stored_as_numbers_is_not_stamped(tmp_path):
    """Stamping rewrites the whole file, so a PON that fails validate-pon for storing names as
    numbers is refused by the gate, with the PON's remedy; a dry run is refused too."""
    path = _with_numeric_region_ids(tmp_path)
    before = path.read_bytes()
    for dry_run in (True, False):
        with pytest.raises(ValueError, match="fails validate-pon") as refused:
            stamp_release(path, "0.9.0", dry_run=dry_run)
        assert "PON.NAMES_AS_NUMBERS" in str(refused.value)
        assert "build-pon" in str(refused.value)
        assert "run-all" not in str(refused.value)
    assert path.read_bytes() == before


def test_force_does_not_stamp_a_pon_with_names_stored_as_numbers(tmp_path):
    """`--force` skips the gate, not the read: such a PON is refused on read, as an old file
    rather than by the writer as a krewlyzer bug, and told to rebuild with build-pon."""
    path = _with_numeric_region_ids(tmp_path)
    before = path.read_bytes()
    with pytest.raises(
        NamesStoredAsNumbersError,
        match=r"^t\.pon\.parquet: name column 'region_id' is stored as numbers",
    ) as refused:
        stamp_release(path, "0.9.0", force=True)
    assert "build-pon" in str(refused.value)
    assert "run-all" not in str(refused.value)
    assert path.read_bytes() == before


def test_force_names_a_pon_it_cannot_read(tmp_path):
    """pyarrow's own text for a zero-byte file names no file, and stamp-pon takes several."""
    path = tmp_path / "t.pon.parquet"
    path.write_bytes(b"")
    with pytest.raises(ValueError, match=r"^t\.pon\.parquet: cannot be read \("):
        stamp_release(path, "0.9.0", force=True)


def test_the_cli_names_a_refused_pon_once(tmp_path):
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    path = _with_numeric_region_ids(tmp_path)
    for force in ([], ["--force"]):
        result = CliRunner().invoke(
            app, ["stamp-pon", str(path), "--version", "0.9.0", *force]
        )
        assert result.exit_code == 2, result.output
        text = " ".join(result.output.split())
        assert text.count("t.pon.parquet") == 1, text
        assert "build-pon" in text
