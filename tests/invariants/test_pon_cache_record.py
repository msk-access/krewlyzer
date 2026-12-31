"""A kept `build-pon` cache carries each donor's record, as run-all's and `extract`'s folders do.

`build-pon --keep-sample-outputs` ends by printing the `--from-outputs` command that rebuilds the
PON from the cache without re-reading a BAM, and that rebuild refused every donor: it reads each
donor's GC provenance from its record (`{sample}.metadata`), and the PON build wrote none. run-all
and `extract` write it through `write_extraction_outputs`; the build's per-donor path
(`process_sample`) wrote the GC files itself and skipped the record, so `run_features` had nothing
to stamp. In a cache that already held an `extract` record it stamped that one instead: another
extraction's word on what was fitted, beside what this build had just fitted.
"""

from __future__ import annotations

import logging
from types import SimpleNamespace

import pandas as pd
import pytest

from conftest import clean_commit, requires_data

from krewlyzer.core.gc_assets import gc_model_path

from .buildpon import cohort_build_pon
from .pon_donor import build_donor, chr1_targets, dense_panel, extract, gc_models
from .runall import SAMPLE

pytestmark = [pytest.mark.invariant, requires_data, clean_commit]

#: Record columns that differ between two extractions of the same input by design.
RUN_SPECIFIC = {"timestamp", "extraction_time_seconds"}


@pytest.fixture(scope="module")
def panel(tmp_path_factory):
    """The dense panel donor, with targets on chr1 only, for which extraction fits both GC models,
    and with those that leave too few fragments off target for one."""
    donor, unfitted = dense_panel(tmp_path_factory.mktemp("pon_cache_record"))
    return SimpleNamespace(donor=donor, fitted=chr1_targets(donor), unfitted=unfitted)


def _record(folder):
    """The folder's record, from its Parquet: the build writes its donors' tables so, and the
    extractions compared with it here are asked to."""
    path = folder / f"{SAMPLE}.metadata.parquet"
    assert path.exists(), f"no record in {folder.name}"
    return pd.read_parquet(path).iloc[0]


def test_the_pon_build_writes_the_record_extract_writes(panel, tmp_path):
    """One donor through `extract` and through the build's per-donor path, with the same settings:
    every column `extract` records, the same, and the same GC models beside it."""
    extracted, built = tmp_path / "extract", tmp_path / "build"
    result = extract(panel.donor, extracted, panel.fitted, output_format="parquet")
    assert result.exit_code == 0, result.output
    build_donor(panel.donor, built, panel.fitted)

    want, got = _record(extracted), _record(built)
    differ = {
        column: (want[column], got.get(column))
        for column in want.index
        if column not in RUN_SPECIFIC and str(want[column]) != str(got.get(column))
    }
    assert not differ, f"the build's record differs from extract's: {differ}"
    assert gc_models(built) == [
        "off_target",
        "on_target",
    ], "a population fitted no model"
    for population in gc_models(built):
        theirs, ours = (
            gc_model_path(d, SAMPLE, population) for d in (extracted, built)
        )
        assert ours.read_bytes() == theirs.read_bytes(), population


def test_a_bed_donor_carries_its_extraction_s_record_with_this_run_s_stages(
    panel, tmp_path
):
    """The per-donor path given a BED, as `build-pon` is given one, wrote no record: nothing in
    the folder said which stages its run did, and the build took every one as run. It carries the
    record of the extraction that wrote the BED, every column as `extract` wrote it, with the
    stages this run recorded and none an earlier run (run-all) recorded beside the BED, nor
    extraction's own: the fragments file is not copied. On targets, no on-target motif table can
    be written from a BED, and the record says so.
    """
    extracted, built = tmp_path / "extract", tmp_path / "build"
    result = extract(panel.donor, extracted, panel.fitted, output_format="parquet")
    assert result.exit_code == 0, result.output
    earlier = {
        "motif_ontarget_status": "ran",
        "region_mds_status": "ran",
        "fragment_export_status": "ran",
        "fragment_export_error": "",
    }
    record = extracted / f"{SAMPLE}.metadata.parquet"
    pd.read_parquet(record).assign(**earlier).to_parquet(record, index=False)

    build_donor(
        panel.donor, built, panel.fitted, input_path=extracted / f"{SAMPLE}.bed.gz"
    )

    want, got = _record(extracted), _record(built)
    differ = {
        column: (want[column], got.get(column))
        for column in want.index
        if column not in RUN_SPECIFIC | set(earlier)
        and str(want[column]) != str(got.get(column))
    }
    assert not differ, f"the build's record differs from extract's: {differ}"
    assert got["motif_ontarget_status"] == "unavailable"
    assert not {"region_mds_status", "fragment_export_status"} & set(got.index)


def _region_mds(monkeypatch, fails):
    from krewlyzer import _core

    monkeypatch.setattr(_core.region_mds, "run_region_mds", fails)


def _motif_tables(monkeypatch, fails):
    from krewlyzer.core import sample_processor

    monkeypatch.setattr(sample_processor, "write_motif_tables", fails)


#: A step of the build's per-donor path made to fail, in every donor: how; the stage its donors'
#: records name the failure under; the line that logs it; and what that does to the build.
#: Without a Region-MDS or a motif table from any donor, those baselines cannot be built, so the
#: build stops naming one.
FAILED_STEPS = {
    "region-mds": (
        _region_mds,
        "region_mds",
        "region-mds failed (OSError)",
        "the PON was not written: no region_mds block",
    ),
    "motif tables": (
        _motif_tables,
        "motif",
        "failed to write motif tables (OSError)",
        "the PON was not written: no mds_baseline block",
    ),
}


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
@pytest.mark.parametrize("step", FAILED_STEPS)
def test_a_failed_step_is_recorded_and_logged_by_its_class_alone(
    cohort_env, tmp_path, caplog, monkeypatch, step
):
    """The build's region-mds step, and its motif tables' write, logged a failure with its
    message, which can carry the BAM's path, and sample folders are named for the patient
    (invariant #4). The donors' records and the log name the exception's class."""
    make_fail, stage, logged, stop = FAILED_STEPS[step]
    where = f"{tmp_path}/P-0000000/sample.bam"

    def fails(*args, **kwargs):
        raise OSError(f"cannot open {where}")

    make_fail(monkeypatch, fails)
    with caplog.at_level(logging.WARNING):
        built = cohort_build_pon(cohort_env, tmp_path / "build")

    assert built.exit_code == 1, built.output
    assert stop in caplog.text, caplog.text
    for donor in cohort_env.bams:
        stem = donor.bam.stem
        row = pd.read_parquet(
            tmp_path / "build" / "kept" / stem / f"{stem}.metadata.parquet"
        ).iloc[0]
        assert (row[f"{stage}_status"], row[f"{stage}_error"]) == (
            "failed",
            "OSError",
        ), stem
    assert logged in caplog.text, caplog.text
    assert "P-0000000" not in caplog.text, caplog.text


@pytest.mark.parametrize("given", ["bam", "bed"])
def test_both_routes_hold_a_donor_s_folder_to_its_gc_models(panel, tmp_path, given):
    """The GC check of a donor's folder (`gc_reason`), which the build and `--from-outputs` both
    make: it accepts the donor whose extraction fitted a model for each population, from its BAM or
    its BED, and refuses one with too few fragments off target for a model, for that reason.
    `--from-outputs` once refused what the build had accepted."""
    from krewlyzer.pon import from_outputs

    said = {}
    for name in ("fitted", "unfitted"):
        targets, bed = getattr(panel, name), None
        if given == "bed":
            result = extract(panel.donor, tmp_path / f"{name}_bed", targets)
            assert result.exit_code == 0, result.output
            bed = tmp_path / f"{name}_bed" / f"{SAMPLE}.bed.gz"
        cache = tmp_path / name
        build_donor(panel.donor, cache, targets, input_path=bed)
        said[name] = from_outputs.gc_reason(cache, SAMPLE)
    assert said["fitted"] is None
    assert said["unfitted"].startswith("not GC-corrected, off-target (none:"), said
    assert "fragments to fit it on" in said["unfitted"], said


@pytest.mark.parametrize("given", ["bam", "bed"])
def test_an_earlier_record_in_the_folder_is_replaced(panel, tmp_path, given):
    """The per-donor path into a folder holding an `extract --no-gc-correct` record of the donor.
    It fits both models, and that record, saying there is none, disowned them: the PON build
    refused the donor for having no off-target one. The record must be this run's, from its
    extraction or the BED's, and no copy of the earlier one, in any format, is left beside it.
    (`build-pon` itself refuses a used `--keep-sample-outputs` directory; the per-donor path must
    not depend on that.)"""
    cache = tmp_path / SAMPLE
    result = extract(
        panel.donor, cache, panel.fitted, "--no-gc-correct", output_format="tsv"
    )
    assert result.exit_code == 0, result.output
    earlier = cache / f"{SAMPLE}.metadata.tsv"
    disabled = "none:gc correction disabled"
    assert pd.read_csv(earlier, sep="\t").iloc[0]["gc_model_offtarget"] == disabled
    bed = None
    if given == "bed":
        extracted = tmp_path / "extract"
        result = extract(panel.donor, extracted, panel.fitted, output_format="tsv")
        assert result.exit_code == 0, result.output
        bed = extracted / f"{SAMPLE}.bed.gz"

    build_donor(panel.donor, cache, panel.fitted, input_path=bed)

    assert not _record(cache)["gc_model_offtarget"].startswith("none")
    assert not earlier.exists()
