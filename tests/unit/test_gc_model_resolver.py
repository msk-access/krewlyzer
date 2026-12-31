"""The GC model a run corrects with: the one extraction wrote beside the BED, for each population.

`resolve_gc_models` is the one place that looks for it, for run-all, every single tool and the PON
build. Each consumer once looked for its own file name, and panel WPS, TFBS, ATAC and gene FSC ran
uncorrected in every production sample while the PON's donors were corrected.
"""

import logging
from pathlib import Path

import pandas as pd
import pytest

from krewlyzer.core.gc_assets import (
    POPULATIONS,
    GcModelChoice,
    gc_model_path,
    resolve_gc_models,
)
from tests.invariants.synth import write_gc_model as _write_gc_model

pytestmark = pytest.mark.rust


def _touch(p: Path) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("x")
    return p


def write_gc_model(p: Path) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    return _write_gc_model(p)


def _off_target(bed: Path) -> GcModelChoice:
    return resolve_gc_models(bed, gc_correct=True, panel_mode=False)["off_target"]


def _record(directory: Path, sample: str = "s", **columns) -> None:
    pd.DataFrame([{"sample_id": sample, **columns}]).to_parquet(
        directory / f"{sample}.metadata.parquet", index=False
    )


def test_each_population_takes_its_own_model_and_only_in_a_run_that_has_it(tmp_path):
    bed = _touch(tmp_path / "s.bed.gz")
    for population in POPULATIONS:
        write_gc_model(gc_model_path(tmp_path, "s", population))
    panel, genome, off = (
        resolve_gc_models(bed, gc_correct=correct, panel_mode=targets)
        for correct, targets in ((True, True), (True, False), (False, True))
    )
    assert {p: c.path.name for p, c in panel.items()} == {
        "off_target": "s.gc_model.parquet",
        "on_target": "s.gc_model.ontarget.parquet",
    }
    assert genome["off_target"] == panel["off_target"]
    assert str(genome["on_target"]) == "none:not panel mode"
    assert {str(c) for c in off.values()} == {"none:gc correction disabled"}


@pytest.mark.parametrize(
    "recorded, why",
    [
        ("none:312 fragments to fit it on", "312 fragments to fit it on"),
        (None, "no .gc_model.parquet beside the BED"),
        ("a" * 64, "no .gc_model.parquet beside the BED, though its record names one"),
    ],
    ids=["none-fitted", "no-record", "model-removed"],
)
def test_a_missing_model_says_why_without_naming_the_sample(tmp_path, recorded, why):
    # The reason goes into messages and tables; a file's name carries the sample's.
    bed = _touch(tmp_path / "SAMPLE_ID.bed.gz")
    if recorded:
        _record(tmp_path, "SAMPLE_ID", gc_model_offtarget=recorded)
    choice = _off_target(bed)
    assert not choice.found
    assert str(choice) == f"none:{why}"


@pytest.mark.parametrize("population", POPULATIONS)
@pytest.mark.parametrize("recorded", ["none:312 fragments to fit it on", "a" * 64])
def test_a_model_the_record_does_not_name_stops_the_run(tmp_path, population, recorded):
    # Another extraction's file beside the BED: its weights are of other fragments.
    bed = _touch(tmp_path / "s.bed.gz")
    write_gc_model(gc_model_path(tmp_path, "s", population))
    _record(tmp_path, **{f"gc_model_{population.replace('_', '')}": recorded})
    with pytest.raises(RuntimeError, match="is not the GC model the record") as raised:
        resolve_gc_models(bed, gc_correct=True, panel_mode=True)
    assert str(tmp_path) not in str(raised.value)


@pytest.mark.parametrize("population", POPULATIONS)
def test_a_model_that_cannot_be_read_stops_the_run(tmp_path, population):
    # Rust logged it and ran uncorrected, under a record that said the correction was applied.
    bed = _touch(tmp_path / "s.bed.gz")
    for each in POPULATIONS:
        write_gc_model(gc_model_path(tmp_path, "s", each))
    broken = _touch(gc_model_path(tmp_path, "s", population))
    with pytest.raises(RuntimeError, match="refusing to run") as raised:
        resolve_gc_models(bed, gc_correct=True, panel_mode=True)
    assert broken.name in str(raised.value) and str(tmp_path) not in str(raised.value)


def test_a_record_that_cannot_be_read_is_warned_of_and_says_nothing(tmp_path, caplog):
    # Judged as no record: the lookup neither fails the run nor quietly drops the model.
    bed = _touch(tmp_path / "s.bed.gz")
    write_gc_model(tmp_path / "s.gc_model.parquet")
    _touch(tmp_path / "s.metadata.parquet")
    with caplog.at_level(logging.WARNING, logger="core.output_provenance"):
        assert _off_target(bed).found
    assert any("could not be read" in r.getMessage() for r in caplog.records)


def test_beside_a_linked_bed_is_beside_the_file_it_points_to(tmp_path):
    # Extraction wrote the model with the BED, and the tools judge a linked BED by its file
    # (`refuse_a_bed_the_record_does_not_describe`). Beside the link, another table was read
    # with that BED's fragments (sixth review).
    bed = _touch(tmp_path / "b" / "s.bed.gz")
    model = write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    write_gc_model(tmp_path / "c" / "s.gc_model.parquet")
    (tmp_path / "c" / "s.bed.gz").symlink_to(bed)
    c = _off_target(tmp_path / "c" / "s.bed.gz")
    assert c.path.samefile(model)


@pytest.mark.parametrize(
    "held",
    ["store/SHA256E-s1--0a1b.bed.gz", "store/0a1b2c", "b/s.v1.bed.gz"],
    ids=["annex-object", "dvc-object", "versioned"],
)
def test_beside_a_link_to_a_renamed_file_without_a_record_is_beside_the_link(
    tmp_path, held
):
    # The BED held as a git-annex, DataLad or DVC object, or as a versioned file: following the
    # link looked for the object's model, and found none (seventh review).
    obj = _touch(tmp_path / held)
    model = write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    (tmp_path / "b" / "s.bed.gz").symlink_to(obj)
    c = _off_target(tmp_path / "b" / "s.bed.gz")
    assert c.found and c.path.samefile(model)


def test_a_chain_of_links_is_followed_to_the_last_file_extraction_named(tmp_path):
    # `d/s.bed.gz -> c/s.bed.gz -> b/s.bed.gz -> <annex object>`: b's BED is held in an annex, c
    # links it, and a Nextflow task (d) stages c's link. b is where it was extracted.
    obj = _touch(tmp_path / "store" / "SHA256E-s1--0a1b.bed.gz")
    model = write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    (tmp_path / "b" / "s.bed.gz").symlink_to(obj)
    for link, target in (("c", "b"), ("d", "c")):
        write_gc_model(tmp_path / link / "s.gc_model.parquet")
        (tmp_path / link / "s.bed.gz").symlink_to(tmp_path / target / "s.bed.gz")
    c = _off_target(tmp_path / "d" / "s.bed.gz")
    assert c.found and c.path.samefile(model)


def test_a_loop_of_links_is_not_followed_forever(tmp_path):
    (tmp_path / "x").mkdir()
    (tmp_path / "y").mkdir()
    (tmp_path / "x" / "s.bed.gz").symlink_to(tmp_path / "y" / "s.bed.gz")
    (tmp_path / "y" / "s.bed.gz").symlink_to(tmp_path / "x" / "s.bed.gz")
    c = _off_target(tmp_path / "x" / "s.bed.gz")
    assert not c.found


def test_a_link_to_another_extractions_bed_is_followed_whatever_its_name(tmp_path):
    # A record beside the target says extraction wrote it there: its model came with it.
    target = _touch(tmp_path / "a" / "t.bed.gz")
    _touch(tmp_path / "a" / "t.metadata.parquet")
    model = write_gc_model(tmp_path / "a" / "t.gc_model.parquet")
    write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    (tmp_path / "b" / "s.bed.gz").symlink_to(target)
    c = _off_target(tmp_path / "b" / "s.bed.gz")
    assert c.found and c.path.samefile(model)


@pytest.mark.parametrize(
    "record",
    ["s.metadata.parquet", "t.metadata.tsv.gz"],
    ids=["its-own", "another-samples"],
)
def test_a_renamed_file_in_a_folder_extraction_wrote_is_not_beside_the_link(
    tmp_path, record
):
    # `b/s.bed.gz -> a/s.v1.bed.gz`, a record in a: the file is a's, not b's BED held under
    # another name, and b's model is of other fragments (review of the seventh fix).
    target = _touch(tmp_path / "a" / "s.v1.bed.gz")
    _touch(tmp_path / "a" / record)
    model_b = write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    (tmp_path / "b" / "s.bed.gz").symlink_to(target)
    c = _off_target(tmp_path / "b" / "s.bed.gz")
    assert not (c.found and c.path.samefile(model_b))


@pytest.mark.parametrize(
    "middle",
    ["b/s.v1.bed.gz", "beds/s_cfDNA.bed.gz"],
    ids=["renamed-link-beside", "folder-of-renamed-links"],
)
def test_a_chain_through_a_renamed_link_uses_the_model_of_the_bed_it_reaches(
    tmp_path, middle
):
    # `b/s.bed.gz -> <renamed link> -> a/s.bed.gz`: the reader reaches a's BED, so a's model goes
    # with it, not b's (ninth review).
    bed = _touch(tmp_path / "a" / "s.bed.gz")
    _touch(tmp_path / "a" / "s.metadata.parquet")
    model = write_gc_model(tmp_path / "a" / "s.gc_model.parquet")
    write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    link = tmp_path / middle
    link.parent.mkdir(exist_ok=True)
    link.symlink_to(bed)
    (tmp_path / "b" / "s.bed.gz").symlink_to(link)
    c = _off_target(tmp_path / "b" / "s.bed.gz")
    assert c.found and c.path.samefile(model)


def test_a_versioned_file_beside_the_link_held_in_an_annex_is_the_links_bed(tmp_path):
    # `b/s.bed.gz -> s.v1.bed.gz -> <annex object>`: no record claims anything after the link.
    obj = _touch(tmp_path / "store" / "SHA256E-s1--0a1b.bed.gz")
    model = write_gc_model(tmp_path / "b" / "s.gc_model.parquet")
    (tmp_path / "b" / "s.v1.bed.gz").symlink_to(obj)
    (tmp_path / "b" / "s.bed.gz").symlink_to(tmp_path / "b" / "s.v1.bed.gz")
    c = _off_target(tmp_path / "b" / "s.bed.gz")
    assert c.found and c.path.samefile(model)
