"""A failed in-process `build-pon` leaves no temporary folder, and keeps the outputs it was told to.

Extraction ran under a cleanup that removed the build's `pon_build_*` folder on any error. The model
build after it ran under none, so a build that failed there left the folder in `--temp-dir`, with
every donor's outputs in it. A `--keep-sample-outputs` folder is the contrast: a failed build is when
it is worth most, and it stays.

The failure is a baseline that cannot be built, which stops the build in its model step: the
Region-MDS one, made to raise (the dense panel's fragments reach no gene, so it builds none anyway).
The dense panel is the synthetic donor the bundled GC reference fits a table for, so its build
reaches the model build. The `--from-outputs` half is in tests/unit/test_build_pon_from_outputs.py.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pytest

from conftest import requires_data

from krewlyzer.pon import build

from .buildpon import synth_build_pon
from .pon_donor import dense_panel

pytestmark = [pytest.mark.invariant, requires_data]


@pytest.fixture(scope="module")
def dense(tmp_path_factory):
    donor, _ = dense_panel(tmp_path_factory.mktemp("pon_build_temp_folder"))
    return donor


class _Failed(Exception):
    """What the Region-MDS baseline raises here."""


def _cannot_build(paths):
    raise _Failed("this baseline could not be built")


def _build_that_fails(dense, workdir: Path, caplog, monkeypatch, *extra, keep: bool):
    """A build whose Region-MDS baseline raises: it exits 1 and writes no PON."""
    monkeypatch.setattr(build, "_compute_region_mds_baseline", _cannot_build)
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = synth_build_pon(dense, workdir, *extra, keep=keep)
    assert "PHASE 3: Model Building" in caplog.text, result.output
    assert isinstance(result.exception, _Failed), (result.output, result.exception)
    assert result.exit_code == 1
    assert not (workdir / "pon.parquet").exists()


def test_a_build_that_fails_building_the_model_leaves_no_temporary_folder(
    dense, tmp_path, caplog, monkeypatch
):
    temp = tmp_path / "temp"
    temp.mkdir()
    _build_that_fails(
        dense, tmp_path / "build", caplog, monkeypatch, "--temp-dir", temp, keep=False
    )

    made = re.search(r"Temporary output directory: (\S+)", caplog.text)
    assert made and Path(made.group(1)).parent == temp, caplog.text
    assert not list(temp.iterdir()), [p.name for p in temp.iterdir()]


def test_a_build_that_fails_building_the_model_keeps_the_outputs_it_was_told_to(
    dense, tmp_path, caplog, monkeypatch
):
    workdir = tmp_path / "build"
    _build_that_fails(dense, workdir, caplog, monkeypatch, keep=True)

    kept = workdir / "kept" / dense.bam.stem
    assert kept.is_dir() and any(kept.iterdir()), kept
    assert "Build failed; per-sample outputs kept in" in caplog.text, caplog.text
