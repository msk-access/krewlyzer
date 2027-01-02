"""The GC models an extraction fits: the files it leaves beside the BED, and what the record says.

A model belongs to the BED it was fitted on and to one population of its fragments. A file the
record does not name, or a population without a model that nobody was told of, ends as features
corrected with the wrong weights, or not at all, under a record that says otherwise.
"""

from __future__ import annotations

import gzip
import logging
import math
import os
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

import krewlyzer
from conftest import requires_data
from krewlyzer import _core
from krewlyzer.assets import AssetManager
from krewlyzer.core.asset_resolution import read_blacklist

from .pon_donor import build_donor, extract
from .runall import SAMPLE, record, synth_run_all
from .synth import (
    BASELINE,
    Contig,
    SynthProfile,
    SynthSample,
    make_sample,
    write_gc_model,
)

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

OFF, ON = f"{SAMPLE}.gc_model.parquet", f"{SAMPLE}.gc_model.ontarget.parquet"

#: The record's numbers on a population's model.
NUMBERS = ("fit_fragments", "unweighted_fragments")
SHARES = ("capped_share", "clamped_share", "widened_share")


@pytest.fixture(scope="module")
def dense(tmp_path_factory) -> SynthSample:
    """Fragments enough for a model on either half of a panel whose targets are all of chr1."""
    profile = SynthProfile("dense", 300_000, ((167, 8, 1.0),), seed=7)
    contigs = (Contig("chr1", 300_000), Contig("chr2", 300_000))
    sample = make_sample(tmp_path_factory.mktemp("dense"), profile, contigs=contigs)
    (sample.directory / "chr1.bed").write_text("chr1\t0\t300000\n")
    return sample


@pytest.fixture(scope="module")
def thin(tmp_path_factory) -> SynthSample:
    """40,000 fragments on either half of a panel whose targets are all of chr1: enough for a model
    off target, where one needs 25,000, and not on target, where one needs 100,000."""
    profile = SynthProfile("thin", 80_000, ((167, 8, 1.0),), seed=7)
    sample = make_sample(tmp_path_factory.mktemp("thin"), profile)
    (sample.directory / "chr1.bed").write_text("chr1\t0\t300000\n")
    return sample


@pytest.fixture(scope="module")
def sparse(tmp_path_factory) -> SynthSample:
    return make_sample(tmp_path_factory.mktemp("sparse"), BASELINE)


def _models(out: Path) -> dict:
    return {p.name: p.read_bytes() for p in out.iterdir() if ".gc_model." in p.name}


def _of(row: dict, population: str) -> dict:
    """The record's columns on one population's model, by what they say."""
    names = ("model", *(f"{n}" for n in (*NUMBERS, *SHARES)))
    return {name: row[f"gc_{name}_{population}"] for name in names}


def _warnings(caplog, population: str) -> list:
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelno >= logging.WARNING
        and f"No {population} GC model" in r.getMessage()
    ]


def test_a_panel_gets_one_model_for_each_population_on_any_number_of_threads(
    dense, tmp_path
):
    """The two files and their record, from two runs that differ in their threads and in the format
    of their tables, which a model's file does not follow."""
    env = {
        **os.environ,
        "PYTHONPATH": str(Path(krewlyzer.__file__).resolve().parents[1]),
    }
    runs = {
        threads: subprocess.Popen(
            [
                *(sys.executable, "-c", "from krewlyzer.cli import app; app()"),
                *("extract", "-i", dense.bam, "-r", dense.reference, "-s", SAMPLE),
                *("-T", dense.directory / "chr1.bed", "-x", dense.assets.blacklist),
                *("-o", tmp_path / threads, "-F", fmt, "--threads", threads),
            ],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        for threads, fmt in (("1", "parquet"), ("8", "tsv"))
    }
    for run in runs.values():
        output, _ = run.communicate(timeout=300)
        assert run.returncode == 0, output[-3000:]
    one, eight = (_models(tmp_path / threads) for threads in runs)
    assert set(one) == {OFF, ON}
    assert one == eight
    assert one[OFF] != one[ON]

    row = record(tmp_path / "1")
    hashes = set()
    for population, name in (("offtarget", OFF), ("ontarget", ON)):
        said = _of(row, population)
        assert len(said["model"]) == 64 and int(said["model"], 16)
        hashes.add(said["model"])
        assert _core.gc.gc_model_identity(tmp_path / "1" / name) == {
            "sha256": said["model"],
            "reference_sha256": row["gc_reference_sha256"],
            "territory_sha256": row[f"gc_territory_{population}"],
        }
        rows = pq.read_table(tmp_path / "1" / name).num_rows
        assert rows > 100_000, "a weight for each length and GC count"
        assert 100_000 <= said["fit_fragments"] < 200_000, population
        # The synthetic reference has no N, and every fragment is of a length the model covers.
        assert said["unweighted_fragments"] == 0
        assert all(0 <= said[share] <= 1 for share in SHARES), said
    assert len(hashes) == 2
    assert row["gc_mask"] == "none", "targets of the test's own have no list of repeats"


@requires_data
@pytest.mark.parametrize(
    "assay, switch",
    [(None, "--gc-correct"), ("xs1", "--gc-correct"), ("xs1", "--no-gc-correct")],
    ids=["whole-genome", "panel", "panel-uncorrected"],
)
def test_the_record_names_the_list_the_off_target_model_leaves_out(
    sparse, tmp_path, assay, switch
):
    """And the BED marks the fragments on a panel's list, which count as 1: its probes capture what
    lies there, whether or not the run corrects for GC. A whole genome's list is of places a read
    cannot be placed in, and marks nothing.
    """
    out = tmp_path / "out"
    targets = sparse.assets.targets if assay else None
    options = ["--fragment-export", switch, *(["--assay", assay] if assay else [])]
    result = extract(sparse, out, targets, *options)
    assert result.exit_code == 0, result.output
    assets = AssetManager("hg19")
    left_out = assets.gc_mask(assay) if assay else assets.not_unique
    assert record(out)["gc_mask"] == read_blacklist(left_out).sha256
    with gzip.open(out / f"{SAMPLE}.bed.gz", "rt") as bed:
        rows = [line.rstrip("\n").removeprefix("chr").split("\t") for line in bed]
    with gzip.open(left_out, "rt") as listed:
        places = [line.removeprefix("chr").split("\t")[:3] for line in listed]
    near = [
        (c, int(s), int(e))
        for c, s, e in places
        if c in ("1", "2") and int(s) < 300_000
    ]
    on_it = [
        str(int(any(c == at and s < int(end) and int(start) < e for c, s, e in near)))
        for at, start, end, *_ in rows
    ]
    assert len(set(on_it)) == 2, "no fragment on the list, or none off it: void"
    marked = on_it if assay else ["0"] * len(rows)
    assert [row[5] for row in rows] == marked
    export = pq.read_table(out / f"{SAMPLE}.fragments.parquet").to_pydict()
    assert [str(int(on)) for on in export["captured_repeat"]] == marked


def _panel_no_fragment_reaches(sample: SynthSample) -> Path:
    targets = sample.directory / "unreached.bed"
    targets.write_text("chr2\t299990\t299999\n")
    return targets


def _extracts(route: str, sample: SynthSample, out: Path, targets) -> None:
    """The sample's BAM extracted into ``out`` by one of the routes that write a BED."""
    if route == "extract":
        result = extract(sample, out, targets)
        assert result.exit_code == 0, result.output
    elif route == "build-pon":
        build_donor(sample, out, targets)
    else:
        options = {"skip_target_regions": False, "target_regions": targets}
        assert synth_run_all(sample, out, **options) is None


@requires_data
@pytest.mark.parametrize(
    "route, case, off, on",
    [
        ("extract", "too few", "fragments to fit it on", "fragments to fit it on"),
        ("run-all", "too few", "fragments to fit it on", "fragments to fit it on"),
        ("build-pon", "too few", "fragments to fit it on", "fragments to fit it on"),
        ("extract", "none on target", "to fit it on", "0 fragments to fit it on"),
        ("extract", "no autosome", "none of the chromosomes 1 to 22", "none of the"),
        ("extract", "whole genome", "fragments to fit it on", None),
        ("extract", "enough off target", "", "at least 100000 needed"),
    ],
)
def test_a_population_without_a_model_is_warned_about_with_the_reason(
    sparse, thin, tmp_path, caplog, route, case, off, on
):
    """One warning each from every route, the same reason in the record, and no file, not even one
    an earlier run left there: its weights would be taken for the new BED's. A whole genome has no
    on-target fragments, which is no fault. And nothing is said of a population with a model ("").
    """
    sample = sparse
    if case == "no autosome":
        contigs = (Contig("chrX", 300_000),)
        sample = make_sample(tmp_path / "x", BASELINE, contigs=contigs)
        targets = tmp_path / "x.bed"
        targets.write_text("chrX\t0\t100000\n")
    elif case == "none on target":
        targets = _panel_no_fragment_reaches(sample)
    elif case == "enough off target":
        sample, targets = thin, thin.directory / "chr1.bed"
    else:
        targets = None if case == "whole genome" else sample.assets.targets
    out = tmp_path / "out"
    out.mkdir()
    for earlier in (OFF, ON):
        write_gc_model(out / earlier)
    with caplog.at_level(logging.WARNING):
        _extracts(route, sample, out, targets)
    assert set(_models(out)) == {n for n, why in ((OFF, off), (ON, on)) if why == ""}
    row = record(out)
    for population, label, why in (
        ("offtarget", "off-target", off),
        ("ontarget", "on-target", on),
    ):
        said, warned = _of(row, population), _warnings(caplog, label)
        if why is None:
            assert (said["model"], warned) == ("none:not panel mode", [])
            continue
        if why == "":
            assert len(said["model"]) == 64 and warned == []
            continue
        assert said["model"].startswith("none:") and why in said["model"]
        assert len(warned) == 1 and said["model"][len("none:") :] in warned[0]
        assert said["unweighted_fragments"] == 0
        assert all(math.isnan(said[share]) for share in SHARES), said


def test_no_model_is_fitted_when_correction_is_off(dense, tmp_path, caplog):
    out = tmp_path / "out"
    with caplog.at_level(logging.WARNING):
        result = extract(dense, out, dense.directory / "chr1.bed", "--no-gc-correct")
    assert result.exit_code == 0, result.output
    assert _models(out) == {}
    row = record(out)
    for population, label in (("offtarget", "off-target"), ("ontarget", "on-target")):
        said = _of(row, population)
        assert said["model"] == "none:gc correction disabled"
        assert said["fit_fragments"] == 0
        assert _warnings(caplog, label) == [], "the user asked for it"
    assert row["gc_mask"] == "none"
