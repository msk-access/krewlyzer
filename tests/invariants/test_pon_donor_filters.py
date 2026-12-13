"""Every donor a PON is built from was read with the same filters, as its record shows.

build-pon extracts its BAM donors with its own read filters. A donor it does not extract, a BED.gz
or a `--from-outputs` folder, was read by an earlier extraction whose filters only its record
names (`filters_*`), and only the blacklist among them was compared: a BED extracted with another
length range, mapq or proper-pair setting entered a PON whose BAM donors were read with the
build's, and the build exited 0. Each such donor is now held to the build's filters by its record,
as to its blacklist, and refused by name: the build stops, or with `--allow-failures` builds
without it.

The `--from-outputs` half is in tests/unit/test_build_pon_from_outputs.py, whose synthetic donor
folders hold every table that route reads. The single synthetic sample here fits no GC factor
table, so a build of it never gets past its BAM donor; what is asserted is what the build refused
before it read any donor, and whether the BAM donor was extracted at all. The tests of what a whole
build counts, and of its rebuild command, build from the whole synthetic cohort (`whole_cohort`).
"""

from __future__ import annotations

import logging
import shlex
import shutil
from pathlib import Path
from typing import List, Tuple

import pandas as pd
import pytest

from conftest import requires_data

from .buildpon import (
    bed_donor,
    build_with_a_bed_donor,
    cohort_build_pon,
    edit_record,
    kept_bed,
)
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


def _pon(path):
    from krewlyzer.pon.model import PonModel

    return PonModel.load(path)


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
def test_a_donor_that_failed_is_counted_neither_in_the_pon_nor_in_any_baseline(
    cohort_env, tmp_path
):
    """In process, with --allow-failures: a donor whose processing failed is not one of the PON's.
    `n_samples` counted the GC records and the cohort digest every input asked for, so the PON
    named a donor it was not built from. Every baseline counts the four donors it was.
    """
    from krewlyzer.pon.provenance import cohort_digest, donor_name
    from krewlyzer.validate.pon_gate import expected_blocks

    bams = [donor.bam for donor in cohort_env.bams]
    broken = tmp_path / "broken.bam"
    broken.write_text("not a BAM\n")

    built = cohort_build_pon(
        cohort_env,
        tmp_path / "build",
        "--allow-failures",
        inputs=[*bams, broken],
        keep=False,
    )

    assert built.exit_code == 0, built.output
    pon = _pon(tmp_path / "build" / "pon.parquet")
    assert (pon.n_samples, pon.cohort_digest) == (
        4,
        cohort_digest([donor_name(bam) for bam in bams]),
    )
    assert pon.baseline_donors == {
        block: {"used": 4, "excluded": {}} for block in expected_blocks(False, "bam")
    }


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
@pytest.mark.parametrize("n_bams", [0, 3], ids=["beds", "bams-and-a-bed"])
def test_an_in_process_build_counts_a_bed_donor_in_every_baseline(
    cohort_env, tmp_path, n_bams
):
    """A donor given as a fragment BED had no record in the build's folder, so the build took
    every stage of it as run: a WGS build stopped reading an on-target table no WGS run writes,
    and one with a BAM donor beside it stopped at the Region-MDS baseline, which neither used the
    BED donor nor left it out. Every baseline counts it, used or left out with the reason, and
    those only a BAM gives leave it out. (What a panel BED donor's record says is in
    test_pon_cache_record.py.)"""
    from krewlyzer.validate.pon_gate import BAM_ONLY_BLOCKS

    inputs = [d.bam for d in cohort_env.bams[:n_bams]] + list(cohort_env.beds[n_bams:])

    built = cohort_build_pon(cohort_env, tmp_path / "build", inputs=inputs)

    assert built.exit_code == 0, built.output
    pon = _pon(tmp_path / "build" / "pon.parquet")
    assert pon.n_samples == 4
    unaccounted = {
        block: tally
        for block, tally in pon.baseline_donors.items()
        if tally["used"] + sum(tally["excluded"].values()) != 4
    }
    assert not unaccounted, unaccounted
    if n_bams:
        assert {b: pon.baseline_donors[b]["used"] for b in BAM_ONLY_BLOCKS} == {
            b: n_bams for b in BAM_ONLY_BLOCKS
        }


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
def test_a_bed_donor_s_kept_folder_can_be_rebuilt_from(cohort_env, tmp_path):
    """Motifs are counted while reading a BAM, so a donor given as a fragment BED has no motif
    tables, and its record could not say why: `--from-outputs` refused its kept folder as missing
    `.EndMotif`, and a build with a BED donor could not be rebuilt from its folders. Its record
    says the `motif` stage was unavailable, the BAM donors' that it ran, and every folder is one
    the rebuild reads."""
    from krewlyzer.pon.from_outputs import incomplete_reason

    inputs = [d.bam for d in cohort_env.bams[:3]] + [cohort_env.beds[3]]
    built = cohort_build_pon(cohort_env, tmp_path / "build", inputs=inputs)

    assert built.exit_code == 0, built.output
    folders = sorted((tmp_path / "build" / "kept").iterdir())
    assert {
        d.name: pd.read_parquet(d / f"{d.name}.metadata.parquet")["motif_status"].iloc[
            0
        ]
        for d in folders
    } == {"donor1": "ran", "donor2": "ran", "donor3": "ran", "donor4": "unavailable"}
    assert {d.name: incomplete_reason(d) for d in folders} == {
        d.name: None for d in folders
    }


def _copied_elsewhere(cohort, tmp_path) -> Path:
    """The first donor's BAM, with its index, copied into another folder under its own name."""
    bam = cohort.bams[0].bam
    copy = tmp_path / "elsewhere" / bam.name
    copy.parent.mkdir()
    shutil.copy(bam, copy)
    shutil.copy(f"{bam}.bai", f"{copy}.bai")
    return copy


#: A sample list the build checks before it extracts any donor: the input added to the cohort's
#: four BAMs; the name the refusal gives it; and whether `--allow-failures` builds without it. A
#: repeated name has no override: the build cannot tell which of the two is the donor.
LIST_FAULTS = {
    "the same BAM twice": (lambda cohort, _: cohort.bams[0].bam, "donor1 (2)", False),
    "a copy in another folder": (_copied_elsewhere, "donor1 (2)", False),
    "a BAM and a BED of one donor": (
        lambda cohort, _: cohort.beds[0],
        "donor1 (2)",
        False,
    ),
    "an input that does not exist": (lambda _, tmp: tmp / "absent.bam", "absent", True),
}


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
@pytest.mark.parametrize("fault", LIST_FAULTS)
def test_a_sample_list_is_checked_before_extraction(
    cohort_env, tmp_path, tmp_path_factory, caplog, fault
):
    """A donor listed twice -- one BAM twice, two files of one name, or a BAM and a BED of one
    donor -- was built from twice and counted twice in `n_samples`, with no warning. An input
    that does not exist failed only in its turn, after the donors before it were extracted. The
    list is checked first, and each fault named by the donor's name, never its path: the build
    stops before it extracts a donor, or with `--allow-failures` goes on without a missing input.
    """
    add, named, overridable = LIST_FAULTS[fault]
    inputs = [d.bam for d in cohort_env.bams] + [add(cohort_env, tmp_path)]
    base = str(tmp_path_factory.getbasetemp())

    for allowed in (False, True):
        workdir = tmp_path / ("allowed" if allowed else "stopped")
        caplog.clear()
        with caplog.at_level(logging.INFO, logger="build-pon"):
            result = cohort_build_pon(
                cohort_env,
                workdir,
                *(["--allow-failures"] if allowed else []),
                inputs=inputs,
            )
        errors = [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]
        assert any(named in e for e in errors), errors
        assert not [e for e in errors if base in e], errors
        if allowed and overridable:
            assert result.exit_code == 0, result.output
            assert _pon(workdir / "pon.parquet").n_samples == 4
            assert "4 succeeded, 1 failed" in caplog.text, caplog.text
        else:
            assert result.exit_code == 1, result.output
            assert not (workdir / "kept").exists()


def _printed_rebuild(caplog, output) -> List[str]:
    """The arguments of the `--from-outputs` command the build logged (in ``caplog``), with its
    output ``output``."""
    offered = [
        r.getMessage() for r in caplog.records if "Rebuild from" in r.getMessage()
    ]
    assert offered, caplog.text
    argv = shlex.split(offered[0].split("\n", 1)[1])
    assert argv[:2] == ["krewlyzer", "build-pon"], argv
    argv[argv.index("-o") + 1] = str(output)
    return argv[1:]


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
def test_the_rebuild_command_reads_the_kept_donors_with_the_builds_filters(
    cohort_env, tmp_path, caplog
):
    """A kept cache's rebuild command named the build's targets and genome, not its read filters:
    a build with `--require-proper-pair` printed a `--from-outputs` command that refused every
    donor it had just extracted. Run as printed, it rebuilds the PON from every donor the build
    kept, refusing none.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(
            cohort_env, tmp_path / "build", "--require-proper-pair"
        )
    assert built.exit_code == 0, built.output
    argv = _printed_rebuild(caplog, tmp_path / "rebuilt.pon.parquet")

    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="build-pon"):
        rebuilt = CliRunner().invoke(app, argv)

    refusals = [r.getMessage() for r in caplog.records if "skipping " in r.getMessage()]
    assert not refusals, refusals
    assert rebuilt.exit_code == 0, rebuilt.output
    assert _pon(tmp_path / "rebuilt.pon.parquet").n_samples == 4


def _rebuilt_twice(cohort, tmp_path, caplog, request) -> Tuple[Path, Path]:
    """The cohort built in process, keeping its donors, and then rebuilt twice from that cache
    with the command the build printed."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(cohort, tmp_path / "build")
    assert built.exit_code == 0, built.output
    pons = (tmp_path / "first.pon.parquet", tmp_path / "second.pon.parquet")
    for pon in pons:
        rebuilt = CliRunner().invoke(app, _printed_rebuild(caplog, pon))
        assert rebuilt.exit_code == 0, rebuilt.output
    return pons


def _built_in_workers_in_two_orders(cohort, tmp_path, caplog, request):
    """The cohort built twice in process, by two worker processes, from its sample list in order
    and then reversed: the two workers' first donor is one of the list's first two, so the order
    the donors finish in differs between the builds whichever worker is faster."""
    request.getfixturevalue("own_code")  # no pin reaches a worker
    bams = [d.bam for d in cohort.bams]
    pons = []
    for name, inputs in (("in order", bams), ("reversed", bams[::-1])):
        built = cohort_build_pon(
            cohort, tmp_path / name, "--parallel-samples", "2", inputs=inputs
        )
        assert built.exit_code == 0, built.output
        pons.append(tmp_path / name / "pon.parquet")
    return tuple(pons)


#: Two builds of one cohort, by one code: the two PONs they write.
TWO_BUILDS = {
    "rebuilt twice": _rebuilt_twice,
    "built in workers in two orders": _built_in_workers_in_two_orders,
}

#: Until the in-process build admits its donors in name order (#110): it takes them in the order
#: they finish, from memory.
_UNTIL_ONE_COLLECTOR = pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="the in-process build takes its donors in the order they finish, from memory",
)


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
@pytest.mark.parametrize(
    "how",
    [
        pytest.param(how, marks=_UNTIL_ONE_COLLECTOR) if "workers" in how else how
        for how in TWO_BUILDS
    ],
)
def test_one_cohort_builds_one_pon(cohort_env, tmp_path, caplog, request, how):
    """One cohort gives one PON, row for row apart from its build date, with one `pon_digest`.
    Two `--from-outputs` builds of one kept cache wrote six blocks in different row orders: the
    builder filled them from hash maps, and the digest hashes rows in file order, so a sample
    scored against one PON was refused against a rebuild of it."""
    first, second = TWO_BUILDS[how](cohort_env, tmp_path, caplog, request)

    pd.testing.assert_frame_equal(
        pd.read_parquet(first).drop(columns="build_date"),
        pd.read_parquet(second).drop(columns="build_date"),
        check_exact=True,
    )
    assert _pon(first).pon_digest == _pon(second).pon_digest


#: The inputs a cohort is given as: its four BAMs; three of them and the fourth donor's own BED;
#: its four BEDs; or its four BAMs, the fourth of which cannot write its motif tables.
COHORT_INPUTS = {
    "bam": lambda cohort: [d.bam for d in cohort.bams],
    "mixed": lambda cohort: [d.bam for d in cohort.bams[:3]] + [cohort.beds[3]],
    "bed": lambda cohort: list(cohort.beds),
    "motif failed": lambda cohort: [d.bam for d in cohort.bams],
}


def _motif_tables_fail_for(monkeypatch, donor: str) -> None:
    """Make writing ``donor``'s motif tables raise, as a full disk would."""
    from krewlyzer.core import sample_processor

    write = sample_processor.write_motif_tables

    def fails_for_one(result, output_dir, *args, **kwargs):
        if Path(output_dir).name == donor:
            raise OSError("no space left on device")
        return write(result, output_dir, *args, **kwargs)

    monkeypatch.setattr(sample_processor, "write_motif_tables", fails_for_one)


@pytest.mark.parametrize(
    ("whole_cohort", "cohort", "parallel"),
    [pytest.param("panel", "bam", 2, marks=_UNTIL_ONE_COLLECTOR)],
    indirect=["whole_cohort"],
)
def test_a_kept_cache_rebuilds_the_same_pon(
    cohort_env, tmp_path, caplog, monkeypatch, request, cohort, parallel
):
    """A build that keeps its donors' folders prints the command that rebuilds it from them, and
    that command, run as printed, rebuilds the same PON: row for row apart from its build date,
    with one digest, one cohort and one count of every baseline's donors. The in-process build
    took its donors from memory, in the order they finished, and the rebuild from their tables,
    in name order: the motif blocks differed, and so did the cohort's kind."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    if parallel > 1:
        request.getfixturevalue("own_code")  # no pin reaches a worker
    if cohort == "motif failed":
        _motif_tables_fail_for(monkeypatch, "donor4")
    kept = tmp_path / "kept cache"  # a space, which the printed command must quote
    built_pon, rebuilt_pon = (
        tmp_path / "build" / "pon.parquet",
        tmp_path / "rebuilt.pon",
    )

    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(
            cohort_env,
            tmp_path / "build",
            "--keep-sample-outputs",
            kept,
            "--cohort-label",
            "test",
            "--parallel-samples",
            parallel,
            inputs=COHORT_INPUTS[cohort](cohort_env),
            keep=False,
        )
    assert built.exit_code == 0, built.output
    argv = _printed_rebuild(caplog, rebuilt_pon)
    assert ["--cohort-label", "test"] in [
        argv[i : i + 2] for i in range(len(argv))
    ], argv
    rebuilt = CliRunner().invoke(app, argv)
    assert rebuilt.exit_code == 0, rebuilt.output

    pd.testing.assert_frame_equal(
        pd.read_parquet(built_pon).drop(columns="build_date"),
        pd.read_parquet(rebuilt_pon).drop(columns="build_date"),
        check_exact=True,
    )
    fields = (
        "pon_digest",
        "cohort_digest",
        "n_samples",
        "input_kind",
        "baseline_donors",
    )
    first, second = _pon(built_pon), _pon(rebuilt_pon)
    assert {f: getattr(first, f) for f in fields} == {
        f: getattr(second, f) for f in fields
    }
    if cohort == "bed":
        assert first.input_kind == "bed"
    if cohort == "motif failed":
        for block in ("mds_baseline", "breakpoint_motif_baseline"):
            assert first.baseline_donors[block]["excluded"] == {
                "motif failed (OSError)": 1
            }, block
        assert not (kept / "donor4" / "donor4.EndMotif.parquet").exists()
