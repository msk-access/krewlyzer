"""A failed `extract` rerun into an earlier run's folder replaces nothing.

The earlier run's files are one set: the BED, its index, its GC factor tables and the record
(`{sample}.metadata.*`, downstream's completion marker) that vouches for them. `extract_sample`
removed the tables before the engine read anything, so a rerun that then failed (a damaged BAM, a
refused region BED, a full disk) exited 1 and left the BED, index and record without their tables.
The record still said a table was written, so run-all reused the BED and corrected nothing, with
only a warning. A failure while the engine wrote truncated the BED itself, under its record.

Each failure test breaks the rerun at one point and compares every entry of the folder, hidden ones
included, by SHA-256. The rerun reads another BAM, so a file it replaced cannot match by chance.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import os
from pathlib import Path

import pytest
from typer.testing import CliRunner

from conftest import requires_data
from krewlyzer import _core
from krewlyzer.cli import app
from krewlyzer.core import sample_processor

from .runall import record, synth_run_all
from .synth import BASELINE, GC_FIT, make_sample

pytestmark = [pytest.mark.invariant, requires_data]

SAMPLE = "S"
#: Another GC-fittable sample: its BED, index, tables and record all differ from GC_FIT's.
GC_FIT_OTHER = dataclasses.replace(GC_FIT, name="gc_fit_other", seed=12)


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    root = tmp_path_factory.mktemp("atomic_extract_in")
    return make_sample(root / "a", GC_FIT), make_sample(root / "b", GC_FIT_OTHER)


def _extract(bam_sample, out, assets, *extra, fmt="parquet"):
    """`extract` in panel mode, so the set holds both factor tables when they fit. The targets and
    blacklist are always the first sample's, so the configuration guard passes every rerun.
    """
    return CliRunner().invoke(
        app,
        [
            str(a)
            for a in (
                "extract",
                "-i",
                bam_sample.bam,
                "-r",
                bam_sample.reference,
                "-o",
                out,
                "-s",
                SAMPLE,
                "-x",
                assets.blacklist,
                "-T",
                assets.targets,
                "-F",
                fmt,
                "-t",
                1,
                *extra,
            )
        ],
    )


def _state(out: Path) -> dict:
    """Every entry of the folder, hidden ones included: a file by its SHA-256, a folder as one."""
    return {
        p.name: (
            "<folder>" if p.is_dir() else hashlib.sha256(p.read_bytes()).hexdigest()
        )
        for p in sorted(out.iterdir())
    }


def _earlier_run(samples, out, fmt="parquet") -> dict:
    """The first sample extracted into ``out``; returns its state, checked to be a whole set."""
    first, _ = samples
    result = _extract(first, out, first.assets, fmt=fmt)
    assert result.exit_code == 0, result.output
    state = _state(out)
    for name in (
        f"{SAMPLE}.bed.gz",
        f"{SAMPLE}.bed.gz.tbi",
        f"{SAMPLE}.correction_factors.parquet",
        f"{SAMPLE}.metadata.parquet",
    ):
        assert name in state, f"the earlier run wrote no {name}: {sorted(state)}"
    return state


# ── How a rerun fails ───────────────────────────────────────────────────────────────────────
# Each takes pytest's monkeypatch and breaks the rerun at one point. The engine's eighth
# positional argument (index 7) is the path it writes the BED to.

FIT = sample_processor.write_gc_factor_table


def _engine_refuses_before_writing(monkeypatch):
    def refuse(*args, **kwargs):
        raise OSError("simulated: the engine refused an input before writing")

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", refuse)


def _engine_fails_while_writing(monkeypatch):
    def cut_short(*args, **kwargs):
        Path(args[7]).write_bytes(gzip.compress(b"chr1\t100\t267\n" * 50)[:20])
        raise OSError("simulated: the engine failed while writing the BED")

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", cut_short)


def _fit_fails_before_any_table(monkeypatch):
    def fail(*args, **kwargs):
        raise MemoryError("simulated: fitting failed")

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", fail)


def _fails_after_a_table(monkeypatch):
    def fit_then_fail(*args, **kwargs):
        FIT(*args, **kwargs)
        raise MemoryError("simulated: failed after writing a factor table")

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", fit_then_fail)


def _record_write_fails(monkeypatch):
    def fail(*args, **kwargs):
        raise OSError("simulated: no space left to write the record")

    monkeypatch.setattr(sample_processor, "write_table", fail)


FAILURES = {
    "before the BED is written": _engine_refuses_before_writing,
    "while the BED is written": _engine_fails_while_writing,
    "after the BED, before any table": _fit_fails_before_any_table,
    "after a table, before the record": _fails_after_a_table,
    "while the record is written": _record_write_fails,
}


@pytest.mark.parametrize("fail", FAILURES.values(), ids=FAILURES.keys())
def test_a_failed_rerun_leaves_the_earlier_set_byte_identical(
    samples, tmp_path, monkeypatch, fail
):
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    fail(monkeypatch)
    result = _extract(second, out, first.assets)

    assert result.exit_code == 1, result.output
    assert _state(out) == before


def test_a_rerun_that_succeeds_replaces_every_file(samples, tmp_path):
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    result = _extract(second, out, first.assets)

    assert result.exit_code == 0, result.output
    after = _state(out)
    assert sorted(after) == sorted(before), "the rerun left another set of files"
    kept = [name for name, digest in before.items() if after[name] == digest]
    assert kept == [], f"the rerun did not replace {kept}"


def test_a_rerun_that_fits_no_table_leaves_none_of_the_earlier_ones(
    samples, tmp_path_factory, tmp_path
):
    """400 fragments fit no GC factor: the earlier run's tables must not stay beside its BED."""
    first, _ = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)
    small = make_sample(tmp_path_factory.mktemp("atomic_extract_small"), BASELINE)

    result = _extract(small, out, first.assets)

    assert result.exit_code == 0, result.output
    after = _state(out)
    tables = [name for name in after if ".correction_factors" in name]
    assert tables == [], f"the earlier run's tables outlived its BED: {tables}"
    assert after[f"{SAMPLE}.bed.gz"] != before[f"{SAMPLE}.bed.gz"]


def test_a_rerun_whose_bed_could_not_be_indexed_keeps_no_earlier_index(
    samples, tmp_path, monkeypatch
):
    """Indexing is warned about, not fatal: the earlier index must not stay beside the new BED."""
    import pysam

    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    def fail(*args, **kwargs):
        raise OSError("simulated: tabix could not index the BED")

    monkeypatch.setattr(pysam, "tabix_index", fail)
    result = _extract(second, out, first.assets)

    assert result.exit_code == 0, result.output
    after = _state(out)
    assert after[f"{SAMPLE}.bed.gz"] != before[f"{SAMPLE}.bed.gz"]
    assert f"{SAMPLE}.bed.gz.tbi" not in after, "the earlier BED's index outlived it"


def _refuse_moving(monkeypatch, refused: str) -> None:
    """Make `os.replace` fail for the one file named ``refused`` as it moves into the folder."""
    real_replace = os.replace

    def refuse_one(src, dst, *args, **kwargs):
        if Path(dst).name == refused:
            raise OSError(f"simulated: {refused} could not be moved in")
        return real_replace(src, dst, *args, **kwargs)

    monkeypatch.setattr(os, "replace", refuse_one)


def _errors(caplog) -> list:
    return [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]


@pytest.mark.parametrize("refused", [f"{SAMPLE}.bed.gz", f"{SAMPLE}.metadata.parquet"])
def test_a_rerun_interrupted_while_moving_its_files_in_leaves_no_record(
    samples, tmp_path, monkeypatch, caplog, refused
):
    """The one point a rerun can fail with part of the folder replaced: moving its files in. The
    record moves last and the earlier one goes first, so nothing then vouches for the mixture,
    whichever move fails. The error says so, and what works: a fresh folder (a run-all folder
    holds feature tables, so `extract` or run-all into it is then refused)."""
    first, second = samples
    out = tmp_path / "out"
    _earlier_run(samples, out)

    _refuse_moving(monkeypatch, refused)
    result = _extract(second, out, first.assets)

    assert result.exit_code == 1, result.output
    after = _state(out)
    records = [name for name in after if ".metadata" in name]
    assert records == [], f"a record vouches for a part-replaced folder: {records}"
    assert [name for name in after if name.startswith(".")] == []
    failure = _errors(caplog)
    assert any(
        "holds no record" in m and "fresh output folder" in m for m in failure
    ), failure


def test_a_move_failing_between_two_record_copies_says_which_is_in(
    samples, tmp_path, monkeypatch, caplog
):
    """`--output-format both` writes the record twice. Records move last, so a copy in the folder
    means every other file of the new run is in: the error must name the copy, not say none.
    """
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out, fmt="both")
    assert f"{SAMPLE}.metadata.tsv" in before

    _refuse_moving(monkeypatch, f"{SAMPLE}.metadata.tsv")
    result = _extract(second, out, first.assets, fmt="both")

    assert result.exit_code == 1, result.output
    after = _state(out)
    assert sorted(n for n in after if ".metadata" in n) == [
        f"{SAMPLE}.metadata.parquet"
    ]
    replaced = [n for n in after if n in before and after[n] != before[n]]
    assert sorted(replaced) == sorted(
        n for n in after if not n.startswith(".")
    ), "a record copy is in, but not every file of its run"
    failure = _errors(caplog)
    assert any(f"only as {SAMPLE}.metadata.parquet" in m for m in failure), failure


def test_a_failed_extraction_by_the_pon_build_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch
):
    """The PON build extracts each donor into its folder by the same writer (`process_sample`)."""
    from krewlyzer.core.sample_processor import SampleParams, process_sample

    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    _engine_fails_while_writing(monkeypatch)
    with pytest.raises(RuntimeError, match="simulated"):
        process_sample(
            second.bam,
            out,
            SAMPLE,
            reference=second.reference,
            params=SampleParams(exclude_regions=first.assets.blacklist, threads=1),
            target_regions=first.assets.targets,
            pon_mode=True,
            output_format="parquet",
            compress=False,
        )

    assert _state(out) == before


def test_a_failed_re_extraction_by_run_all_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch
):
    """run-all extracts again over a BED extracted without GC correction: the same writer."""
    first, _ = samples
    out = tmp_path / "out"
    result = CliRunner().invoke(
        app,
        [
            str(a)
            for a in (
                "extract",
                "-i",
                first.bam,
                "-r",
                first.reference,
                "-o",
                out,
                "-s",
                "S",
                "-x",
                first.assets.blacklist,
                "--skip-target-regions",
                "-F",
                "parquet",
                "--no-gc-correct",
            )
        ],
    )
    assert result.exit_code == 0, result.output
    before = _state(out)
    assert "S.bed.gz" in before and "S.metadata.parquet" in before

    _engine_fails_while_writing(monkeypatch)
    code = synth_run_all(first, out)

    assert code == 1
    assert _state(out) == before


def test_a_staged_record_keeps_the_settings_extraction_does_not_decide(
    samples, tmp_path, monkeypatch
):
    """The record is written in the staging folder, but the settings extraction does not decide
    (run-all's E1 aggregation) come from the sample folder's own record. Read from the empty
    staging folder, a run-all re-extracting a deleted BED and stopped before its feature pass
    stamped its own left a record without E1, and a rerun with the other setting passed.
    """
    from krewlyzer.core import unified_processor

    first, _ = samples
    out = tmp_path / "out"
    assert synth_run_all(first, out, assay="xs1", disable_e1_aggregation=True) is None
    assert record(out)["fsc_e1_aggregation"] is not None
    assert not record(out)["fsc_e1_aggregation"]
    (out / "S.bed.gz").unlink()

    def stop(*args, **kwargs):
        raise RuntimeError("simulated: stopped before the feature pass")

    monkeypatch.setattr(unified_processor, "run_features", stop)
    assert synth_run_all(first, out, assay="xs1", disable_e1_aggregation=True) == 1

    assert (out / "S.bed.gz").exists(), "run-all did not extract the BED again"
    kept = record(out)
    assert (
        "fsc_e1_aggregation" in kept
    ), "the re-extracted record lost the folder's E1 setting"
    assert not kept["fsc_e1_aggregation"]


def test_an_interrupt_while_fitting_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch
):
    """An interrupt is not an `Exception`: the fit's own handler lets it through, and so must the
    staging, which removes its folder whatever stops it."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    def interrupt(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", interrupt)
    with pytest.raises(KeyboardInterrupt):
        sample_processor.extract_to_folder(
            second.bam,
            second.reference,
            out,
            SAMPLE,
            threads=1,
            target_regions=first.assets.targets,
            exclude_regions=first.assets.blacklist,
            output_format="parquet",
            compress=False,
        )

    assert _state(out) == before
