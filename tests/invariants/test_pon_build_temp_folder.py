"""A failed in-process `build-pon` leaves no temporary folder, and keeps the outputs it was told to.

Extraction ran under a cleanup that removed the build's `pon_build_*` folder on any error. The model
build after it ran under none, so a build that failed there left the folder in `--temp-dir`, with
every donor's outputs in it. A `--keep-sample-outputs` folder is the contrast: a failed build is when
it is worth most, and it stays.

Each failure stops the build where it happens, and names what it could not use: a baseline that
cannot be built (the Region-MDS one, made to raise), and a table of one donor's that the build
wrote and cannot read or use, or a record that cannot say which tables are this run's, as the build
collects its donors' tables (`from_outputs.collect`), as `--from-outputs` does. That donor is
refused by name and the build stops. Each of those was logged at DEBUG, or not at all, and the
donor left out of that input while the PON counted it; a table read back at extraction stopped the
build there, and a record without a stage's status stopped it on a traceback.

A table it cannot use, and a donor that fails, are expected stops: one ERROR line that names the
file by its name, never its path (sample folders are named for the patient), and exit 1, with no
traceback. A baseline whose builder raises is a bug, and raises. The builds are of the whole
synthetic cohort, which unharmed builds a PON with every block. The `--from-outputs` half is in
tests/unit/test_build_pon_from_outputs.py.
"""

from __future__ import annotations

import logging
import re
import shutil
from pathlib import Path

import pandas as pd
import pytest

from conftest import clean_commit
from damaged_tables import damage, header_only

from krewlyzer.pon import build, from_outputs

from .buildpon import cohort_build_pon

pytestmark = [
    pytest.mark.invariant,
    clean_commit,
    pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True),
]


class _Failed(Exception):
    """What the Region-MDS baseline raises here."""


def _cannot_build(paths):
    raise _Failed("this baseline could not be built")


def _harm_when_collected(monkeypatch, donor: str, harm) -> None:
    """``harm(sample_dir, stem)`` to ``donor``'s tables after its run wrote them, as the build
    begins to collect them (`from_outputs.collect`)."""
    collect = from_outputs.collect

    def harmed(sample_dirs):
        for sample_dir in sample_dirs:
            if sample_dir.name == donor:
                harm(sample_dir, donor)
        return collect(sample_dirs)

    monkeypatch.setattr(from_outputs, "collect", harmed)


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


def _without_entropy(path: Path) -> None:
    """Drop the table's ``entropy`` column, keeping its rows."""
    pd.read_parquet(path).drop(columns="entropy").to_parquet(path, index=False)


def _collected_with(harm, suffix: str):
    """Install ``harm`` to a donor's ``suffix`` table as the build collects its tables."""
    return lambda mp, donor: _harm_when_collected(
        mp, donor, lambda d, s: harm(d / f"{s}{suffix}")
    )


#: The steps a donor refused as the build collects its tables fails in, and must not get past.
COLLECTING = ("COLLECTING BASELINE DATA", "PHASE 3: Model Building")

#: The line that stops a build when one of its four donors is refused as it collects their tables.
REFUSED = "1 of 4 donors cannot be built from"

#: How the build fails, given the stem of the one donor it harms; the step it fails in, and the
#: next, which it must not reach; what it raises, SystemExit for an expected stop; the start of
#: that stop's ERROR line, or of what it raises; and for a donor refused as the build collects its
#: tables, the start of the reason it is refused for. Each by that donor's stem.
FAILURES = {
    "a baseline that cannot be built": (
        lambda mp, _: mp.setattr(build, "_compute_region_mds_baseline", _cannot_build),
        ("PHASE 3: Model Building", "PON model built successfully"),
        _Failed,
        "this baseline could not be built",
        None,
    ),
    "a table it cannot read": (
        _collected_with(damage, ".FSD.parquet"),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.FSD.parquet: cannot be read (",
    ),
    "a table without the columns its input is built from": (
        lambda mp, donor: _harm_when_collected(mp, donor, _without_gc),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.fsc_counts.parquet: lacks the columns the gc input is built from",
    ),
    "a table without rows": (
        _collected_with(header_only, ".OCF.parquet"),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.OCF.parquet: has no rows",
    ),
    "a record without the status of a stage it reads": (
        lambda mp, donor: _harm_when_collected(mp, donor, _without_region_mds_status),
        COLLECTING,
        SystemExit,
        REFUSED,
        "records no region_mds_status",
    ),
    "an entropy table it cannot read": (
        _collected_with(damage, ".TFBS.parquet"),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.TFBS.parquet: cannot be read (",
    ),
    "an entropy table without rows": (
        _collected_with(header_only, ".ATAC.parquet"),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.ATAC.parquet: has no rows",
    ),
    "an entropy table without its entropy column": (
        _collected_with(_without_entropy, ".ATAC.parquet"),
        COLLECTING,
        SystemExit,
        REFUSED,
        "{stem}.ATAC.parquet: has no label and entropy to take",
    ),
}


def _errors(caplog) -> list:
    return [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]


def _build_that_fails(
    cohort, workdir: Path, caplog, monkeypatch, base: Path, failure: str, *extra, keep
):
    """A build of the cohort that fails as ``failure`` says, in its first donor: it exits 1,
    writes no PON, and names the cause, in an expected stop's ERROR line by file names only (no
    path under ``base``), and a donor it refuses by name, with the reason."""
    install, (stage, next_stage), error, message, refusal = FAILURES[failure]
    harmed = cohort.bams[0].bam.stem
    install(monkeypatch, harmed)
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = cohort_build_pon(cohort, workdir, *extra, keep=keep)
    assert stage in caplog.text, result.output
    assert next_stage not in caplog.text, result.output
    assert isinstance(result.exception, error), (result.output, result.exception)
    expected = message.format(stem=harmed)
    if error is SystemExit:
        errors = _errors(caplog)
        assert any(e.startswith(expected) for e in errors), errors
        assert not [e for e in errors if str(base) in e], errors
    else:
        assert str(result.exception).startswith(expected), str(result.exception)
    if refusal is not None:
        skipped = f"  skipping {harmed}: {refusal.format(stem=harmed)}"
        warnings = [
            r.getMessage() for r in caplog.records if r.levelno == logging.WARNING
        ]
        assert any(w.startswith(skipped) for w in warnings), warnings
    assert result.exit_code == 1
    assert not (workdir / "pon.parquet").exists()


@pytest.mark.parametrize("failure", FAILURES)
def test_a_build_that_fails_building_the_model_leaves_no_temporary_folder(
    cohort_env, tmp_path, tmp_path_factory, caplog, monkeypatch, failure
):
    temp = tmp_path / "temp"
    temp.mkdir()
    _build_that_fails(
        cohort_env,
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
    cohort_env, tmp_path, tmp_path_factory, caplog, monkeypatch, failure
):
    workdir = tmp_path / "build"
    _build_that_fails(
        cohort_env,
        workdir,
        caplog,
        monkeypatch,
        tmp_path_factory.getbasetemp(),
        failure,
        keep=True,
    )

    kept = workdir / "kept" / cohort_env.bams[0].bam.stem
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


def test_each_donor_failing_in_a_worker_is_named_and_the_stop_comes_last(
    cohort_env, tmp_path, tmp_path_factory, caplog, own_code
):
    """A donor whose BAM cannot be read fails in its worker process with an OSError, whose message
    holds the BAM's path, and sample folders are named for the patient. Each such donor is named on
    one line, with the error's class, and the build exits 1 with no traceback.

    The queue runs to its end whatever fails, so the line saying why the build stopped comes last,
    after every donor's: it stopped at the first failure while the rest of the queue ran on, and a
    second donor that failed was never named."""
    cuts = [tmp_path / name / f"{name}.bam" for name in ("P-0000000", "cut-short")]
    whole = cohort_env.bams[0].bam
    for cut in cuts:
        _cut_after_header(whole, cut)

    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = cohort_build_pon(
            cohort_env,
            tmp_path / "build",
            "--parallel-samples",
            2,
            inputs=[whole, *cuts],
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
