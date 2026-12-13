"""A failed in-process `build-pon` leaves no temporary folder, and keeps the outputs it was told to.

Extraction ran under a cleanup that removed the build's `pon_build_*` folder on any error. The model
build after it ran under none, so a build that failed there left the folder in `--temp-dir`, with
every donor's outputs in it. A `--keep-sample-outputs` folder is the contrast: a failed build is when
it is worth most, and it stays.

Each failure stops the build where it happens, and names what it could not use: a baseline that
cannot be built (the Region-MDS one, made to raise: the dense panel's fragments reach no gene, so it
builds none anyway), and a table of the donor's that the build wrote and cannot read or use, at
extraction or as the build collects its inputs. Each of those was logged at DEBUG, or not at all,
and the donor left out of that input while the PON counted it.

A table it cannot use, and a donor that fails, are expected stops: one ERROR line that names the
file by its name, never its path (sample folders are named for the patient), and exit 1, with no
traceback. A baseline whose builder raises is a bug, and raises. The dense panel is the synthetic
donor the bundled GC reference fits a table for, so its build reaches the model build. The
`--from-outputs` half is in tests/unit/test_build_pon_from_outputs.py.
"""

from __future__ import annotations

import logging
import re
import shutil
from pathlib import Path

import pandas as pd
import pytest

from conftest import clean_commit, requires_data
from damaged_tables import damage

from krewlyzer.core import region_entropy_processor
from krewlyzer.pon import build

from .buildpon import synth_build_pon
from .pon_donor import dense_panel

pytestmark = [pytest.mark.invariant, requires_data, clean_commit]


@pytest.fixture(scope="module")
def dense(tmp_path_factory):
    donor, _ = dense_panel(tmp_path_factory.mktemp("pon_build_temp_folder"))
    return donor


class _Failed(Exception):
    """What the Region-MDS baseline raises here."""


def _cannot_build(paths):
    raise _Failed("this baseline could not be built")


def _harm_when_collected(monkeypatch, harm) -> None:
    """``harm(sample_dir, stem)`` to the donor's tables after its run wrote them, as the build
    begins to collect them."""
    collect = build.stage_outcomes

    def harmed(sample_dir: Path, stem: str):
        harm(sample_dir, stem)
        return collect(sample_dir, stem)

    monkeypatch.setattr(build, "stage_outcomes", harmed)


def _without_gc(sample_dir: Path, stem: str) -> None:
    counts = sample_dir / f"{stem}.fsc_counts.parquet"
    pd.read_parquet(counts).drop(columns="mean_gc").to_parquet(counts, index=False)


def _without_region_mds_status(sample_dir: Path, stem: str) -> None:
    """Drop what the donor's record says its region-mds step did, as a record that could not be
    read when the step recorded it is left (`record_stage_outcomes`)."""
    record = sample_dir / f"{stem}.metadata.parquet"
    pd.read_parquet(record).drop(
        columns=["region_mds_status", "region_mds_error"]
    ).to_parquet(record, index=False)


def _header_only(path: Path) -> None:
    """Keep the table's columns and none of its rows."""
    pd.read_parquet(path).iloc[:0].to_parquet(path, index=False)


def _without_entropy(path: Path) -> None:
    """Drop the table's ``entropy`` column, keeping its rows."""
    pd.read_parquet(path).drop(columns="entropy").to_parquet(path, index=False)


def _harm_when_read_back(monkeypatch, suffix: str, harm=damage) -> None:
    """``harm`` the donor's ``suffix`` table as its extraction reads it back for the build."""
    read_back = region_entropy_processor.load_entropy_tsv

    def harmed(path: Path):
        if path.name.endswith(suffix):
            harm(path)
        return read_back(path)

    monkeypatch.setattr(region_entropy_processor, "load_entropy_tsv", harmed)


#: How the build fails; the step it fails in, and the next, which it must not reach; what it
#: raises, SystemExit for an expected stop; and the start of that stop's ERROR line, or of what it
#: raises, by the donor's stem.
FAILURES = {
    "a baseline that cannot be built": (
        lambda mp: mp.setattr(build, "_compute_region_mds_baseline", _cannot_build),
        ("PHASE 3: Model Building", "PON model built successfully"),
        _Failed,
        "this baseline could not be built",
    ),
    "a table it cannot read": (
        lambda mp: _harm_when_collected(
            mp, lambda d, s: damage(d / f"{s}.FSD.parquet")
        ),
        ("COLLECTING BASELINE DATA", "PHASE 3: Model Building"),
        SystemExit,
        "{stem}.FSD.parquet: cannot be read (",
    ),
    "a table without the columns its input is built from": (
        lambda mp: _harm_when_collected(mp, _without_gc),
        ("COLLECTING BASELINE DATA", "PHASE 3: Model Building"),
        SystemExit,
        "{stem}.fsc_counts.parquet: lacks the columns the gc input is built from",
    ),
    "a table without rows": (
        lambda mp: _harm_when_collected(
            mp, lambda d, s: _header_only(d / f"{s}.OCF.parquet")
        ),
        ("COLLECTING BASELINE DATA", "PHASE 3: Model Building"),
        SystemExit,
        "{stem}.OCF.parquet: has no rows",
    ),
    "a record without the status of a stage it reads": (
        lambda mp: _harm_when_collected(mp, _without_region_mds_status),
        ("COLLECTING BASELINE DATA", "PHASE 3: Model Building"),
        RuntimeError,
        "{stem}'s record holds no status for region_mds",
    ),
    "an entropy table it cannot read back": (
        lambda mp: _harm_when_read_back(mp, ".TFBS.parquet"),
        ("SAMPLE PROCESSING", "COLLECTING BASELINE DATA"),
        SystemExit,
        "✗ {stem}: {stem}.TFBS.parquet: cannot be read (",
    ),
    "an entropy table without rows": (
        lambda mp: _harm_when_read_back(mp, ".ATAC.parquet", _header_only),
        ("SAMPLE PROCESSING", "COLLECTING BASELINE DATA"),
        SystemExit,
        "✗ {stem}: {stem}.ATAC.parquet: has no label and entropy to take",
    ),
    "an entropy table without its entropy column": (
        lambda mp: _harm_when_read_back(mp, ".ATAC.parquet", _without_entropy),
        ("SAMPLE PROCESSING", "COLLECTING BASELINE DATA"),
        SystemExit,
        "✗ {stem}: {stem}.ATAC.parquet: has no label and entropy to take",
    ),
}


def _errors(caplog) -> list:
    return [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]


def _build_that_fails(
    dense, workdir: Path, caplog, monkeypatch, base: Path, failure: str, *extra, keep
):
    """A build that fails as ``failure`` says: it exits 1, writes no PON, and names the cause,
    in an expected stop's ERROR line by file names only (no path under ``base``)."""
    install, (stage, next_stage), error, message = FAILURES[failure]
    install(monkeypatch)
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = synth_build_pon(dense, workdir, *extra, keep=keep)
    assert stage in caplog.text, result.output
    assert next_stage not in caplog.text, result.output
    assert isinstance(result.exception, error), (result.output, result.exception)
    expected = message.format(stem=dense.bam.stem)
    if error is SystemExit:
        errors = _errors(caplog)
        assert any(e.startswith(expected) for e in errors), errors
        assert not [e for e in errors if str(base) in e], errors
    else:
        assert str(result.exception).startswith(expected), str(result.exception)
    assert result.exit_code == 1
    assert not (workdir / "pon.parquet").exists()


@pytest.mark.parametrize("failure", FAILURES)
def test_a_build_that_fails_building_the_model_leaves_no_temporary_folder(
    dense, tmp_path, tmp_path_factory, caplog, monkeypatch, failure
):
    temp = tmp_path / "temp"
    temp.mkdir()
    _build_that_fails(
        dense,
        tmp_path / "build",
        caplog,
        monkeypatch,
        tmp_path_factory.getbasetemp(),
        failure,
        "--temp-dir",
        temp,
        keep=False,
    )

    made = re.search(r"Temporary output directory: (\S+)", caplog.text)
    assert made and Path(made.group(1)).parent == temp, caplog.text
    assert not list(temp.iterdir()), [p.name for p in temp.iterdir()]


@pytest.mark.parametrize("failure", FAILURES)
def test_a_build_that_fails_building_the_model_keeps_the_outputs_it_was_told_to(
    dense, tmp_path, tmp_path_factory, caplog, monkeypatch, failure
):
    workdir = tmp_path / "build"
    _build_that_fails(
        dense,
        workdir,
        caplog,
        monkeypatch,
        tmp_path_factory.getbasetemp(),
        failure,
        keep=True,
    )

    kept = workdir / "kept" / dense.bam.stem
    assert kept.is_dir() and any(kept.iterdir()), kept
    assert "Build failed; per-sample outputs kept in" in caplog.text, caplog.text


def _cut_after_header(bam: Path, cut: Path) -> None:
    """A copy of ``bam`` that ends with its first BGZF block, which holds its header, with its
    intact index beside it: a BAM an interrupted copy leaves, with no end-of-file marker.
    """
    data = bam.read_bytes()
    first = int.from_bytes(data[16:18], "little") + 1
    cut.parent.mkdir(parents=True)
    cut.write_bytes(data[:first])
    shutil.copy(f"{bam}.bai", f"{cut}.bai")


@pytest.mark.xfail(strict=True, raises=AssertionError)
def test_each_donor_failing_in_a_worker_is_named_and_the_stop_comes_last(
    dense, tmp_path, tmp_path_factory, caplog, own_code
):
    """A donor whose BAM cannot be read fails in its worker process with an OSError, whose message
    holds the BAM's path, and sample folders are named for the patient. Each such donor is named on
    one line, with the error's class, and the build exits 1 with no traceback.

    The queue runs to its end whatever fails, so the line saying why the build stopped comes last,
    after every donor's: it stopped at the first failure while the rest of the queue ran on, and a
    second donor that failed was never named."""
    cuts = [tmp_path / name / f"{name}.bam" for name in ("P-0000000", "cut-short")]
    for cut in cuts:
        _cut_after_header(dense.bam, cut)

    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = synth_build_pon(
            dense,
            tmp_path / "build",
            "--parallel-samples",
            2,
            donors=cuts,
            keep=False,
        )

    errors = _errors(caplog)
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert result.exit_code == 1
    for name in ("P-0000000", "cut-short"):
        assert any(e.startswith(f"✗ {name}: failed (OSError)") for e in errors), errors
    last = [r for r in caplog.records if r.levelno >= logging.INFO][-1]
    assert last.levelno == logging.ERROR, last.getMessage()
    assert "--allow-failures" in last.getMessage(), last.getMessage()
    assert "P-0000000" in last.getMessage() and "cut-short" in last.getMessage()
    base = str(tmp_path_factory.getbasetemp())
    assert not [e for e in errors if base in e], errors
    assert not (tmp_path / "build" / "pon.parquet").exists()
