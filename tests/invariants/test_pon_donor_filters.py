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

import inspect
import logging
import os
import shlex
import shutil
from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd
import pytest

from conftest import requires_data
from damaged_tables import header_only
from krewlyzer.core.output_utils import strip_table_extension
from krewlyzer.pon import from_outputs
from krewlyzer.validate.contract import STAGE_TABLES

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


def _not_a_bam(cohort, tmp_path, monkeypatch):
    """The four BAMs and a fifth input that is not a BAM, whose processing fails."""
    broken = tmp_path / "broken.bam"
    broken.write_text("not a BAM\n")
    bams = [d.bam for d in cohort.bams]
    return [*bams, broken], bams


def _region_mds_without_rows(cohort, tmp_path, monkeypatch):
    """The four BAMs, the fourth of whose Region-MDS gene table has no rows once its run wrote
    it: the in-process build took that table by its existence, and its baseline stopped the build
    on it, `--allow-failures` or not."""
    from krewlyzer.pon import build

    run = build._region_mds_for_donor

    def emptied(*args, **kwargs):
        run(*args, **kwargs)
        donor = inspect.signature(run).bind(*args, **kwargs).arguments
        if donor["sample_name"] == "donor4":
            header_only(Path(donor["output_dir"]) / "donor4.MDS.gene.parquet")

    monkeypatch.setattr(build, "_region_mds_for_donor", emptied)
    bams = [d.bam for d in cohort.bams]
    return bams, bams[:3]


#: How a donor is left out: the inputs the build is given, and the donors it builds from.
LEFT_OUT = {
    "an input that is not a BAM": _not_a_bam,
    "a Region-MDS table without rows": _region_mds_without_rows,
}


@pytest.mark.parametrize("whole_cohort", ["wgs"], indirect=True)
@pytest.mark.parametrize("how", LEFT_OUT)
def test_a_donor_left_out_is_counted_neither_in_the_pon_nor_in_any_baseline(
    cohort_env, tmp_path, monkeypatch, how
):
    """In process, with --allow-failures: a donor whose processing failed, or one of whose tables
    cannot be built from, is not one of the PON's, and the build goes on without it. `n_samples`
    counted the GC records and the cohort digest every input asked for, so the PON named a donor
    it was not built from. Every baseline counts the donors it was.
    """
    from krewlyzer.pon.provenance import cohort_digest, donor_name
    from krewlyzer.validate.pon_gate import expected_blocks

    inputs, built_from = LEFT_OUT[how](cohort_env, tmp_path, monkeypatch)

    built = cohort_build_pon(
        cohort_env,
        tmp_path / "build",
        "--allow-failures",
        inputs=inputs,
        keep=False,
    )

    assert built.exit_code == 0, built.output
    pon = _pon(tmp_path / "build" / "pon.parquet")
    n = len(built_from)
    assert (pon.n_samples, pon.cohort_digest) == (
        n,
        cohort_digest([donor_name(bam) for bam in built_from]),
    )
    assert pon.baseline_donors == {
        block: {"used": n, "excluded": {}} for block in expected_blocks(False, "bam")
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
    The rebuild it then prints counted only the donors that existed (`4 of 4 donors`) and left out
    `--allow-failures`: it counts every donor the list gave, as the build's summary does.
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
            offered = [
                r.getMessage()
                for r in caplog.records
                if "Rebuild from" in r.getMessage()
            ]
            assert offered and "(4 of 5 donors)" in offered[0], offered
            assert "--allow-failures" in shlex.split(offered[0].split("\n", 1)[1])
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


def _rebuilt_from_folders_named_otherwise(
    cohort, tmp_path, caplog, request
) -> Tuple[Path, Path]:
    """The cohort built in process, keeping its donors, and rebuilt with the command the build
    printed twice: from its cache, and from a copy whose folders are named in the reverse order
    of their donors. `--from-outputs` takes a folder of any name; its record names the donor.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(cohort, tmp_path / "build")
    assert built.exit_code == 0, built.output
    kept = tmp_path / "build" / "kept"
    renamed = tmp_path / "renamed"
    folders = sorted(d for d in kept.iterdir() if d.is_dir())
    for i, folder in enumerate(reversed(folders)):
        shutil.copytree(folder, renamed / f"{i}-{folder.name}")
    pons = (tmp_path / "first.pon.parquet", tmp_path / "second.pon.parquet")
    for cache, pon in zip((kept, renamed), pons):
        argv = _printed_rebuild(caplog, pon)
        argv[argv.index("--from-outputs") + 1] = str(cache)
        rebuilt = CliRunner().invoke(app, argv)
        assert rebuilt.exit_code == 0, rebuilt.output
    return pons


def _raised_after_its_folder_was_complete(
    cohort, tmp_path, caplog, request
) -> Tuple[Path, Path]:
    """The cohort built in process with `--allow-failures`, one donor's run raising once its
    folder is complete, as a worker does that dies handing back its result; and rebuilt from the
    kept cache with the command the build printed. The build left the donor out, and the rebuild,
    which judges its folder alone, built from it."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.pon import build

    finish = build._region_mds_for_donor

    def raises_for_one(*args, **kwargs):
        finish(*args, **kwargs)
        if args[4].name == "donor2":
            raise RuntimeError("the pool broke")

    request.getfixturevalue("monkeypatch").setattr(
        build, "_region_mds_for_donor", raises_for_one
    )
    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(
            cohort, tmp_path / "build", "--parallel-samples", 1, "--allow-failures"
        )
    assert built.exit_code == 0, built.output
    warned = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert any(
        "donor2: its run raised RuntimeError after its folder was complete" in w
        for w in warned
    ), warned
    rebuilt_pon = tmp_path / "rebuilt.pon.parquet"
    rebuilt = CliRunner().invoke(app, _printed_rebuild(caplog, rebuilt_pon))
    assert rebuilt.exit_code == 0, rebuilt.output
    return tmp_path / "build" / "pon.parquet", rebuilt_pon


#: Imported by every Python the build below starts (as `sitecustomize`, from the first folder on
#: its path), so by each worker process: `donor1`, its folder complete, breaks the pool by dying
#: once `donor2` waits to write its last record. `donor2` ignores the SIGTERM a broken pool sends,
#: and writes that record once the build has said it failed (the file ``go``), or after five
#: seconds.
_BREAK_THE_POOL = """
import os, signal, time
from pathlib import Path

from krewlyzer.pon import build

signals = Path(os.environ["KREWLYZER_TEST_POOL_SIGNALS"])
finish = build._region_mds_for_donor


def wait_for(name, seconds):
    end = time.monotonic() + seconds
    while not (signals / name).exists() and time.monotonic() < end:
        time.sleep(0.05)


def region_mds(*args, **kwargs):
    donor = args[4].name
    if donor == "donor2":
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        (signals / "waiting").touch()
        wait_for("go", 5)
        finish(*args, **kwargs)
        os._exit(0)
    finish(*args, **kwargs)
    if donor == "donor1":
        wait_for("waiting", 60)
        os._exit(1)


build._region_mds_for_donor = region_mds
"""


def _pool_broke_while_a_donor_finished(
    cohort, tmp_path, caplog, request
) -> Tuple[Path, Path]:
    """The cohort built in process by two workers, with `--allow-failures`, one dying once its
    donor's folder is complete while another is writing its donor's last record; and rebuilt from
    the kept cache with the command the build printed. A broken pool fails each donor's future
    before it stops the workers, so the build judged `donor2`'s folder before its last record
    was written, left it out, and the rebuild built from it."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.pon import build

    request.getfixturevalue("own_code")  # no pin reaches a worker
    monkeypatch = request.getfixturevalue("monkeypatch")
    hook, signals = tmp_path / "hook", tmp_path / "signals"
    hook.mkdir()
    signals.mkdir()
    (hook / "sitecustomize.py").write_text(_BREAK_THE_POOL)
    monkeypatch.setenv("KREWLYZER_TEST_POOL_SIGNALS", str(signals))
    monkeypatch.setenv(
        "PYTHONPATH",
        os.pathsep.join(p for p in (str(hook), os.environ.get("PYTHONPATH")) if p),
    )
    said_failed = build._sample_failed

    def says_go(sample_name, exc):
        said_failed(sample_name, exc)
        if sample_name == "donor2":
            (signals / "go").touch()

    monkeypatch.setattr(build, "_sample_failed", says_go)
    bams = [d.bam for d in cohort.bams]
    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(
            cohort,
            tmp_path / "build",
            "--parallel-samples",
            2,
            "--allow-failures",
            inputs=[bams[2], bams[3], bams[0], bams[1]],
        )
    assert built.exit_code == 0, built.output
    warned = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert any(
        "donor2: its run raised" in w and "after its folder was complete" in w
        for w in warned
    ), warned
    rebuilt_pon = tmp_path / "rebuilt.pon.parquet"
    rebuilt = CliRunner().invoke(app, _printed_rebuild(caplog, rebuilt_pon))
    assert rebuilt.exit_code == 0, rebuilt.output
    return tmp_path / "build" / "pon.parquet", rebuilt_pon


def _built_in_two_orders(parallel: int):
    """The cohort built in process twice, from its sample list in order and then reversed, by
    ``parallel`` processes. The sums run in donor order. With two workers, their first donor is one
    of the list's first two, so the order the donors finish in differs between the builds whichever
    worker is faster."""

    def built(cohort, tmp_path, caplog, request) -> Tuple[Path, Path]:
        if parallel > 1:
            request.getfixturevalue("own_code")  # no pin reaches a worker
        bams = [d.bam for d in cohort.bams]
        pons = []
        for name, inputs in (("in order", bams), ("reversed", bams[::-1])):
            done = cohort_build_pon(
                cohort,
                tmp_path / name,
                "--parallel-samples",
                parallel,
                inputs=inputs,
                keep=False,
            )
            assert done.exit_code == 0, done.output
            pons.append(tmp_path / name / "pon.parquet")
        return pons[0], pons[1]

    return built


#: Two builds of one cohort, by one code: the two PONs they write.
TWO_BUILDS = {
    "rebuilt twice": _rebuilt_twice,
    "sample list reversed": _built_in_two_orders(1),
    "built in workers in two orders": _built_in_two_orders(2),
    "folders named otherwise": _rebuilt_from_folders_named_otherwise,
    "a donor raised after its folder was complete": _raised_after_its_folder_was_complete,
    "the pool broke while a donor finished": _pool_broke_while_a_donor_finished,
}


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
@pytest.mark.parametrize("how", TWO_BUILDS)
def test_one_cohort_builds_one_pon(cohort_env, tmp_path, caplog, request, how):
    """One cohort gives one PON, row for row apart from its build date, with one `pon_digest`.
    Two `--from-outputs` builds of one kept cache wrote six blocks in different row orders: the
    builder filled them from hash maps, and the digest hashes rows in file order, so a sample
    scored against one PON was refused against a rebuild of it. The sums run in donor order, and
    the in-process build took its donors in the order they finished, from memory: a reversed
    sample list gave other floats in 17 blocks. Both routes then read the folders in the order of
    their names, which `--from-outputs` does not require to be their donors': a cache copied under
    other names gave other floats too."""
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
    """Make writing ``donor``'s motif tables raise once they are written, as a disk that fills
    before the write returns would: what the write left must not be read as this run's.
    """
    from krewlyzer.core import sample_processor

    write = sample_processor.write_motif_tables

    def fails_for_one(result, output_dir, *args, **kwargs):
        written = write(result, output_dir, *args, **kwargs)
        if Path(output_dir).name == donor:
            raise OSError("no space left on device")
        return written

    monkeypatch.setattr(sample_processor, "write_motif_tables", fails_for_one)


@pytest.mark.parametrize(
    ("whole_cohort", "cohort", "parallel"),
    [
        ("panel", "bam", 1),
        ("wgs", "bam", 1),
        ("panel", "mixed", 1),
        ("panel", "bed", 1),
        ("panel", "motif failed", 1),
        ("panel", "bam", 2),
    ],
    indirect=["whole_cohort"],
)
def test_a_kept_cache_rebuilds_the_same_pon(
    cohort_env, tmp_path, caplog, monkeypatch, request, cohort, parallel
):
    """A build that keeps its donors' folders prints the command that rebuilds it from them, and
    that command, run as printed, rebuilds the same PON: row for row apart from its build date,
    with one digest, one cohort and one count of every baseline's donors. The in-process build
    took its donors from memory, in the order they finished, and the rebuild from their tables,
    in name order: the motif blocks differed, and so did the cohort's kind. The command carries
    the build's read filters too: one that named only its targets and genome refused every donor
    a build with `--require-proper-pair` had just read, so a cohort of BAMs is read with proper
    pairs only. (A BED donor's record holds the filters it was extracted with, which are not.)
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    if parallel > 1:
        request.getfixturevalue("own_code")  # no pin reaches a worker
    if cohort == "motif failed":
        _motif_tables_fail_for(monkeypatch, "donor4")
    kept = tmp_path / "kept cache"  # a space, which the printed command must quote
    bams_only = cohort in ("bam", "motif failed")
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
            *(["--require-proper-pair"] if bams_only else []),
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
    # By either route, a BED donor's motif and region-MDS gaps are its input's, not failures: no
    # WARNING per input (the blocks count them). A failed write's are WARNINGs.
    gaps = [
        r.getMessage()
        for r in caplog.records
        if r.levelno >= logging.WARNING and ": left out of " in r.getMessage()
    ]
    of_a_bed = [
        g
        for g in gaps
        for stage in from_outputs.READ_FROM_ALIGNMENTS
        if g.endswith(f": {stage} unavailable")
    ]
    assert of_a_bed == [], of_a_bed
    if cohort != "motif failed":
        return
    failed = [g for g in gaps if g.endswith("failed (OSError)")]
    assert failed and all("donor4: left out of " in g for g in failed), gaps
    for block in ("mds_baseline", "breakpoint_motif_baseline"):
        assert first.baseline_donors[block]["excluded"] == {
            "motif failed (OSError)": 1
        }, block
    # The tables the failed write left are removed, and the log says so, not as an earlier run's.
    motif = {
        strip_table_extension(table.lstrip("."))
        for stage in ("motif", "motif_ontarget")
        for table in STAGE_TABLES[stage]
    }
    left = [
        p.name
        for p in (kept / "donor4").iterdir()
        if strip_table_extension(p.name.removeprefix("donor4.")) in motif
    ]
    assert left == [], left
    assert (
        f"not written for donor4: writing them failed (OSError); removed {len(motif)} "
        "table(s) left in the folder: "
    ) in caplog.text, caplog.text


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
def test_a_bam_donors_region_mds_is_what_region_mds_writes_for_it(
    cohort_env, tmp_path, monkeypatch
):
    """A BAM donor's region-MDS tables are what `region-mds` writes for that BAM on the build's
    targets, so the region_mds baselines hold the population a sample's tables hold. The build
    ran its own region-MDS pass, which took no targets: a panel donor counted every fragment in
    an exon, and a sample only its on-target ones. Each exon here is its target block and 10 kb
    either side, so it holds off-target fragments too."""
    from typer.testing import CliRunner

    from krewlyzer.assets import AssetManager
    from krewlyzer.cli import app

    from .pon_donor import TARGET_BLOCKS
    from .synth import PANEL_GENE_HEADER

    genes = tmp_path / "genes.bed"
    exons = [
        f"{chrom}\t{start - 10_000}\t{end + 10_000}\tGENE{i:02d}\tGENE{i:02d}_1\t"
        f"ENST{i:05d}.1\t1\t+\t1\t0\t1"
        for i, (chrom, start, end) in enumerate(TARGET_BLOCKS)
    ]
    genes.write_text("\n".join([PANEL_GENE_HEADER, *exons]) + "\n")
    monkeypatch.setattr(
        AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: genes
    )
    # In-process, so the gene BED above is the build's.
    built = cohort_build_pon(cohort_env, tmp_path / "build", "--parallel-samples", 1)
    assert built.exit_code == 0, built.output

    for donor in cohort_env.bams:
        name, out = donor.bam.stem, tmp_path / "region-mds" / donor.bam.stem
        result = CliRunner().invoke(
            app,
            [
                "region-mds",
                *(str(p) for p in (donor.bam, cohort_env.reference, out)),
                *("-g", str(genes), "-T", str(cohort_env.targets), "-s", name),
                *("--skip-pon", "--output-format", "parquet"),
            ],
        )
        assert result.exit_code == 0, result.output
        for table in ("MDS.exon", "MDS.gene"):
            own = pd.read_parquet(out / f"{name}.{table}.parquet")
            assert own["n_fragments"].sum() > 0, f"{name}.{table}: void"
            pd.testing.assert_frame_equal(
                pd.read_parquet(
                    tmp_path / "build" / "kept" / name / f"{name}.{table}.parquet"
                ),
                own,
                obj=f"{name}.{table}",
            )


#: Every score a PON gives a panel sample, by table: one per row.
SCORES = {
    ".FSD": ["pon_stability"],
    ".FSD.ontarget": ["pon_stability"],
    ".MDS": ["mds_z"],
    ".MDS.ontarget": ["mds_z"],
    ".MDS.gene": ["mds_z", "mds_e1_z"],
    ".OCF": ["ocf_z"],
    ".OCF.ontarget": ["ocf_z"],
    ".TFBS": ["z_score"],
    ".TFBS.ontarget": ["z_score"],
    ".ATAC": ["z_score"],
    ".ATAC.ontarget": ["z_score"],
    ".WPS": ["wps_log_amplitude_z", "wps_shape_corr_z"],
    ".WPS.panel": ["wps_log_amplitude_z", "wps_shape_corr_z"],
}


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
def test_a_cohort_pon_scores_every_panel_row(cohort_env, tmp_path):
    """A PON built from a panel cohort holds a baseline for every row a sample of that panel
    writes, main and on target: each table's population and regions are the same in both. An
    anchor's per-bin z is finite where its bins are reachable, and nowhere else. The panel
    anchors' amplitude and shape had no baseline once they left the main table, whose anchors
    alone the build measured."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    built = cohort_build_pon(cohort_env, tmp_path / "build", "--parallel-samples", 1)
    assert built.exit_code == 0, built.output

    out = tmp_path / "out"
    result = CliRunner().invoke(
        app,
        [
            "run-all",
            *("-i", str(cohort_env.bams[0].bam), "-r", str(cohort_env.reference)),
            *("-o", str(out), "-s", "S", "-A", "xs2"),
            *("-P", str(tmp_path / "build" / "pon.parquet")),
            *("--target-regions", str(cohort_env.targets)),
            *("--bin-input", str(cohort_env.bins)),
            *("--wps-anchors", str(cohort_env.anchors)),
            *("--exclude-regions", str(cohort_env.blacklist)),
            *("--output-format", "parquet"),
        ],
    )
    assert result.exit_code == 0, result.output

    unscored = {}
    for table, scores in SCORES.items():
        frame = pd.read_parquet(out / f"S{table}.parquet")
        if table == ".OCF.ontarget":
            # No target reaches a Liver region here: no fragment is counted, in any donor either.
            frame = frame[frame["tissue"] != "Liver"]
        assert len(frame), f"{table}: void"
        missing = {
            c: int(frame[c].isna().sum()) for c in scores if frame[c].isna().any()
        }
        if missing:
            unscored[table] = (missing, len(frame))
    assert not unscored, f"rows with no score, of the table's: {unscored}"

    panel = pd.read_parquet(out / "S.WPS.panel.parquet")
    for z, reachable in zip(panel["wps_nuc_z"], panel["reachable_nuc"]):
        assert np.array_equal(np.isfinite(z), reachable == 1)


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
@pytest.mark.parametrize("sparse_at", ["last", "first", "alone"])
def test_a_failed_build_prints_a_rebuild_only_for_the_whole_cohort(
    cohort_env, tmp_path, caplog, sparse_at
):
    """A build that stops on a donor it cannot use prints the command that rebuilds its PON from
    the folders it kept, with `--allow-failures`, only when every donor it was given has one. The
    command was printed after a success only. A sequential build stops at its first failure, so a
    command printed then would rebuild from the donors before it, at or above the three-donor floor,
    and name none it never reached: those are named instead, and no command is printed. Nor is
    one with no donor to rebuild from. The command writes beside the PON the build was to write,
    named for its donors: run as printed, it replaced the PON there, which the stopped build left
    as it was, with one built from fewer donors than asked for.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    bams = [d.bam for d in cohort_env.bams]
    sparse = cohort_env.sparse.bam
    inputs = {"last": [*bams, sparse], "first": [sparse, *bams], "alone": [sparse]}
    work = tmp_path / "build"
    work.mkdir()
    there = b"the PON this build was to replace"
    (work / "pon.parquet").write_bytes(there)

    with caplog.at_level(logging.INFO, logger="build-pon"):
        built = cohort_build_pon(cohort_env, work, inputs=inputs[sparse_at])

    assert built.exit_code == 1, built.output
    errors = [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]
    assert any(e.startswith("✗ sparse: ") for e in errors), errors
    offered = [
        r.getMessage() for r in caplog.records if "Rebuild from" in r.getMessage()
    ]
    if sparse_at == "last":
        assert "(4 of 5 donors)" in offered[0], offered
        argv = shlex.split(offered[0].split("\n", 1)[1])
        assert "--allow-failures" in argv, argv
        beside = work / "pon.4-of-5-donors.parquet"
        assert argv[argv.index("-o") + 1] == str(beside), argv
        rebuilt = CliRunner().invoke(app, argv[1:])
        assert rebuilt.exit_code == 0, rebuilt.output
        assert (work / "pon.parquet").read_bytes() == there
        assert _pon(beside).n_samples == 4
        return
    assert not offered, offered
    if sparse_at == "first":
        unreached = [
            r.getMessage() for r in caplog.records if "not reached" in r.getMessage()
        ]
        assert len(unreached) == 1, caplog.text
        assert all(d.bam.stem in unreached[0] for d in cohort_env.bams), unreached
    else:
        assert "None of its 1 donors can be built from" in caplog.text, caplog.text
