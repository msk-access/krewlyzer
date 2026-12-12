"""Every donor a PON is built from was read with the same filters, as its record shows.

build-pon extracts its BAM donors with its own read filters. A donor it does not extract, a BED.gz
or a `--from-outputs` folder, was read by an earlier extraction whose filters only its record
names (`filters_*`), and only the blacklist among them was compared: a BED extracted with another
length range, mapq or proper-pair setting entered a PON whose BAM donors were read with the
build's, and the build exited 0. Each such donor is now held to the build's filters by its record,
as to its blacklist, and refused by name: the build stops, or with `--allow-failures` builds
without it.

The `--from-outputs` half is in tests/unit/test_build_pon_from_outputs.py, whose synthetic donor
folders hold every table that route reads. The synthetic genome fits no GC factor table, so a
build here never gets past its BAM donor; what is asserted is what the build refused before it
read any donor, and whether the BAM donor was extracted at all.
"""

from __future__ import annotations

import logging
import shlex

import pytest

from conftest import requires_data

from .buildpon import (
    bed_donor,
    build_with_a_bed_donor,
    edit_record,
    kept_bed,
    past_the_model,
    synth_build_pon,
)
from .pon_donor import dense_panel, extract
from .runall import SAMPLE
from .synth import BASELINE, make_sample

#: Every donor here is made by `OWN_COMMIT`, and every build here runs as it, but for one that takes
#: `own_code`.
pytestmark = [pytest.mark.invariant, pytest.mark.usefixtures("one_commit")]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("pon_donor_filters_in"), BASELINE)


def test_a_bed_donor_extracted_with_another_length_range_is_refused(
    sample, tmp_path, caplog
):
    bed = bed_donor(
        sample, tmp_path / "bed", sample.assets.blacklist, minlen=150, maxlen=400
    )

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "skipping BEDDONOR.bed.gz" in logged, logged
    assert "filters_min_length" in logged and "filters_max_length" in logged, logged
    assert not kept_bed(
        sample, tmp_path / "build"
    ).exists(), "a refused build extracted a donor"


def test_a_bed_donor_whose_record_names_no_read_filters_is_refused(
    sample, tmp_path, caplog
):
    """A record written before the duplicate and proper-pair filters were recorded said 20/65/1000
    whatever its run used (`output_provenance.filters_vouched`): it cannot say how the BED was
    read."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)
    edit_record(bed, drop=("filters_skip_duplicates", "filters_require_proper_pair"))

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "skipping BEDDONOR.bed.gz" in logged, logged
    assert (
        "records no filters_skip_duplicates, filters_require_proper_pair" in logged
    ), logged


@pytest.mark.parametrize(
    "commit, says",
    [
        # All digits: read as a number, it would name commit 0.
        ("0" * 40, "another commit"),
        # An empty cell reads back from a TSV as a missing value, not as a missing column.
        ("", "not identified"),
    ],
    ids=["another-commit", "no-commit"],
)
def test_a_bed_donor_made_by_other_code_is_refused(
    sample, tmp_path, caplog, commit, says
):
    """A BED's record is read as its extraction wrote it, as text here (#99)."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)
    edit_record(bed, krewlyzer_commit=commit)

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "skipping BEDDONOR.bed.gz" in logged, logged
    assert says in logged, logged


def test_a_bed_donor_is_held_to_the_proper_pair_setting_of_the_build(
    sample, tmp_path, caplog
):
    """Two settings of the build, two outcomes on the same BED: the build's own filters are the
    reference, not a constant. `extract` requires proper pairs by default and build-pon does not,
    so a BED from `extract`'s defaults is refused by a build without `--require-proper-pair` and
    goes on to processing with it."""
    bed = bed_donor(
        sample, tmp_path / "bed", sample.assets.blacklist, require_proper_pair=True
    )

    _, refused = build_with_a_bed_donor(sample, tmp_path / "default", bed, caplog)
    caplog.clear()
    _, accepted = build_with_a_bed_donor(
        sample, tmp_path / "proper", bed, caplog, "--require-proper-pair"
    )

    assert "skipping BEDDONOR.bed.gz" in refused, refused
    assert "filters_require_proper_pair" in refused, refused
    assert "skipping BEDDONOR.bed.gz" not in accepted, accepted
    assert "SAMPLE PROCESSING (2 samples)" in accepted, accepted


# A PON build fits GC, and fails without the bundled GC reference.
@requires_data
def test_with_allow_failures_the_build_goes_on_without_the_refused_bed(
    sample, tmp_path, caplog
):
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist, mapq=30)

    _, logged = build_with_a_bed_donor(
        sample, tmp_path, bed, caplog, "--allow-failures"
    )

    assert "skipping BEDDONOR.bed.gz" in logged and "filters_mapq" in logged, logged
    assert "SAMPLE PROCESSING (1 samples)" in logged, logged
    assert kept_bed(
        sample, tmp_path / "build"
    ).exists(), "the BAM donor was not extracted"


def test_a_linked_bed_donor_is_judged_by_the_record_beside_the_bed_it_reaches(
    sample, tmp_path, caplog
):
    """The build reads a linked BED's fragments, and finds its GC factor tables, where extraction
    wrote it (`output_provenance.bed_as_extracted`). A record in the link's folder, naming the
    build's filters, does not describe another extraction's fragments read through the link.
    """
    elsewhere = bed_donor(
        sample, tmp_path / "a", sample.assets.blacklist, minlen=150, maxlen=400
    )
    here = bed_donor(sample, tmp_path / "b", sample.assets.blacklist)
    here.unlink()
    here.symlink_to(elsewhere)

    result, logged = build_with_a_bed_donor(sample, tmp_path, here, caplog)

    assert result.exit_code == 1, result.output
    assert "skipping BEDDONOR.bed.gz" in logged, logged
    assert "filters_min_length" in logged, logged
    assert not kept_bed(
        sample, tmp_path / "build"
    ).exists(), "a refused build extracted a donor"


def test_a_linked_bed_donor_with_its_record_beside_the_bed_it_reaches_goes_on(
    sample, tmp_path, caplog
):
    """The contrast: a link alone in its folder, to a BED beside its record. It was refused as
    having no record of its blacklist."""
    source = bed_donor(sample, tmp_path / "a", sample.assets.blacklist)
    link = tmp_path / "b" / source.name
    link.parent.mkdir()
    link.symlink_to(source)

    _, logged = build_with_a_bed_donor(sample, tmp_path, link, caplog)

    assert "skipping BEDDONOR.bed.gz" not in logged, logged
    assert "SAMPLE PROCESSING (2 samples)" in logged, logged


@requires_data
def test_a_donor_that_failed_is_counted_neither_in_the_pon_nor_in_any_baseline(
    tmp_path, monkeypatch
):
    """In process, with --allow-failures: a donor whose processing failed is not one of the PON's.
    `n_samples` counted the GC records and the cohort digest every input asked for, so the PON
    named a donor it was not built from. Every baseline counts the one donor it was. (The model,
    as the build would write it: `past_the_model`.)"""
    from krewlyzer.pon.provenance import cohort_digest
    from krewlyzer.validate.pon_gate import expected_blocks

    dense, _ = dense_panel(tmp_path)
    broken = tmp_path / "broken.bam"
    broken.write_text("not a BAM\n")
    models = past_the_model(monkeypatch)

    built = synth_build_pon(
        dense, tmp_path / "build", "--allow-failures", donors=[broken], keep=False
    )

    assert built.exit_code == 0, built.output
    (pon,) = models
    assert (pon.n_samples, pon.cohort_digest) == (1, cohort_digest([dense.bam]))
    assert pon.baseline_donors == {
        block: {"used": 1, "excluded": {}} for block in expected_blocks(False, "bam")
    }


@requires_data
@pytest.mark.parametrize("with_bam", [False, True], ids=["beds", "bam-and-bed"])
def test_an_in_process_build_counts_a_bed_donor_in_every_baseline(
    tmp_path, monkeypatch, with_bam
):
    """A donor given as a fragment BED had no record in the build's folder, so the build took
    every stage of it as run: a WGS build stopped reading an on-target table no WGS run writes,
    and one with a BAM donor beside it stopped at the Region-MDS baseline, which neither used the
    BED donor nor left it out. Every baseline counts it, used or left out with the reason, and
    those only a BAM gives leave it out. (WGS: the dense donor, extracted by `extract`, is one the
    bundled GC reference fits a table for, so the build reaches its model and goes past it,
    `past_the_model`. On targets, a synthetic donor's on-target entropy tables have no labels and
    the build refuses it first; what a panel BED donor's record says is in
    test_pon_cache_record.py.)"""
    from krewlyzer.validate.pon_gate import BAM_ONLY_BLOCKS

    dense, _ = dense_panel(tmp_path)
    extracted = extract(dense, tmp_path / "bed", None, output_format="tsv")
    assert extracted.exit_code == 0, extracted.output
    models = past_the_model(monkeypatch)

    built = synth_build_pon(
        dense,
        tmp_path / "build",
        "--exclude-regions",
        dense.assets.blacklist,
        "--require-proper-pair",  # as `extract` read the BED
        donors=[tmp_path / "bed" / f"{SAMPLE}.bed.gz"],
        bam=with_bam,
    )

    assert built.exit_code == 0, built.output
    (pon,) = models
    n_donors = 1 + with_bam
    assert pon.n_samples == n_donors
    unaccounted = {
        block: tally
        for block, tally in pon.baseline_donors.items()
        if tally["used"] + sum(tally["excluded"].values()) != n_donors
    }
    assert not unaccounted, unaccounted
    if with_bam:
        assert {b: pon.baseline_donors[b]["used"] for b in BAM_ONLY_BLOCKS} == {
            b: 1 for b in BAM_ONLY_BLOCKS
        }


@requires_data
def test_the_rebuild_command_reads_the_kept_donors_with_the_builds_filters(
    tmp_path, caplog, monkeypatch, own_code
):
    """A kept cache's rebuild command named the build's targets and genome, not its read filters:
    a build with `--require-proper-pair` printed a `--from-outputs` command that refused every
    donor it had just extracted. Run as printed, it must not refuse them for their filters. (The
    dense panel is the synthetic donor the bundled GC reference fits a table for, so the build
    reaches its model, and goes past it (`past_the_model`). Its fragments reach no xs2 gene and no
    panel anchor, so its Region-MDS and panel WPS tables have no rows, which `validate-output`
    refuses (`ROWS`) and so does the rebuild.)
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    dense, _ = dense_panel(tmp_path)
    past_the_model(monkeypatch)
    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = synth_build_pon(dense, tmp_path / "build", "--require-proper-pair")
    assert built.exit_code == 0, built.output
    monkeypatch.undo()
    offered = [
        r.getMessage() for r in caplog.records if "Rebuild from" in r.getMessage()
    ]
    assert offered, caplog.text
    argv = shlex.split(offered[0].split("\n", 1)[1])
    assert argv[:2] == ["krewlyzer", "build-pon"], argv
    argv[argv.index("-o") + 1] = str(tmp_path / "rebuilt.pon.parquet")

    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="build-pon"):
        CliRunner().invoke(app, argv[1:])

    refusals = [r.getMessage() for r in caplog.records if "skipping " in r.getMessage()]
    assert refusals, caplog.text
    assert all("has no rows" in refusal for refusal in refusals), refusals
