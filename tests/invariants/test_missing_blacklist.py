"""A blacklist that was asked for and is not there is an error on every path into extraction.

`extract_sample` used to apply `exclude_regions` only when the file existed: a path that did not
was treated as no blacklist, so the run kept every blacklisted fragment, recorded
`filters_blacklist_sha256=""` ("none applied") and exited 0. The CLI tools resolve the blacklist
first (`resolve_exclude_regions`, which refuses a missing file), but `process_sample` -- the path
`build-pon` takes -- and any direct caller handed the path straight through. The refusal now
lives in `extract_sample` itself, which every one of them reaches, so there is one rule.

`None` -- no blacklist asked for -- is still a run with none applied, recorded as such.
"""

from __future__ import annotations

import hashlib
import logging
import os
import subprocess
import sys
from pathlib import Path

import pytest

from krewlyzer.core.sample_processor import SampleParams, extract_sample, process_sample

from .buildpon import fragments, kept_bed, synth_build_pon
from .synth import BASELINE, BLACKLIST_WINDOW, make_sample

pytestmark = pytest.mark.invariant

LFS_POINTER = (
    "version https://git-lfs.github.com/spec/v1\n"
    "oid sha256:" + "0" * 64 + "\n"
    "size 12345\n"
)


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("missing_blacklist_in"), BASELINE)


def _extract(sample, out, exclude_regions):
    return extract_sample(
        sample.bam,
        sample.reference,
        threads=1,
        exclude_regions=exclude_regions,
        write_bed=True,
        output_dir=out,
        sample_name="S",
    )


def test_extract_sample_refuses_a_blacklist_that_does_not_exist(sample, tmp_path):
    missing = tmp_path / "no_such_blacklist.bed"
    out = tmp_path / "out"

    with pytest.raises(ValueError, match="no_such_blacklist.bed"):
        _extract(sample, out, missing)

    assert not (out / "S.bed.gz").exists(), "a refused run wrote a BED"


def test_extract_sample_refuses_a_blacklist_that_is_an_lfs_pointer(sample, tmp_path):
    """A pointer exists and reads as a blacklist of nothing: the same failure as a missing file."""
    pointer = tmp_path / "blacklist.bed"
    pointer.write_text(LFS_POINTER)

    with pytest.raises(ValueError, match="LFS pointer"):
        _extract(sample, tmp_path / "out", pointer)


def test_extract_sample_refuses_a_blacklist_that_is_a_directory(sample, tmp_path):
    """A directory exists, so an existence check passed it, and reading it for the record's
    digest raised IsADirectoryError: a crash, not the refusal every other bad path gets.
    """
    folder = tmp_path / "blacklists"
    folder.mkdir()
    out = tmp_path / "out"

    with pytest.raises(ValueError, match="is a directory, not a BED file"):
        _extract(sample, out, folder)

    assert not (out / "S.bed.gz").exists(), "a refused run wrote a BED"


#: How long a child extraction may take to refuse a blacklist. A refusal comes before any read,
#: so this is mostly the child's imports; without the check the digest blocks on these paths.
REFUSAL_DEADLINE_SECONDS = 30

_EXTRACT_IN_A_CHILD = """
import sys
from pathlib import Path
from krewlyzer.core.sample_processor import extract_sample
bam, reference, blacklist, out = map(Path, sys.argv[1:])
try:
    extract_sample(bam, reference, threads=1, exclude_regions=blacklist, write_bed=True,
                   output_dir=out, sample_name="S")
except ValueError as e:
    sys.exit(f"ValueError: {e}")
"""


def _refusal_in_a_child(sample, out, blacklist) -> str:
    """`extract_sample` on ``blacklist`` in a child process with a deadline, returning what it
    printed. These paths are ones the record's digest read without end: run in-process, a
    reverted check hung the suite until CI killed the job. Here the child is killed and the test
    fails, naming the path."""
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    argv = [sample.bam, sample.reference, blacklist, out]
    try:
        child = subprocess.run(
            [sys.executable, "-c", _EXTRACT_IN_A_CHILD, *map(str, argv)],
            capture_output=True,
            text=True,
            timeout=REFUSAL_DEADLINE_SECONDS,
            env=env,
        )
    except subprocess.TimeoutExpired:
        pytest.fail(
            f"extract_sample did not refuse {blacklist} in {REFUSAL_DEADLINE_SECONDS} s: "
            "it read it instead"
        )
    assert child.returncode != 0, f"extract_sample took {blacklist}: {child.stderr}"
    return child.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no named pipes here")
def test_extract_sample_refuses_a_blacklist_that_is_a_pipe(sample, tmp_path):
    """What process substitution gives: read once for the record's digest, the filter would
    then get nothing, and the record would name a blacklist that was not applied. With no
    writer, the digest's open waited for one."""
    pipe = tmp_path / "blacklist.fifo"
    os.mkfifo(pipe)

    assert "is not a regular file" in _refusal_in_a_child(
        sample, tmp_path / "out", pipe
    )


@pytest.mark.skipif(not hasattr(os, "openpty"), reason="no pseudo-terminals here")
def test_extract_sample_refuses_a_blacklist_that_is_a_device(sample, tmp_path):
    """A device other than /dev/null may never end: /dev/zero read without end for the
    record's digest, and a terminal waited for input. A terminal here: without the check it
    blocks, where /dev/zero would fill memory until the deadline (the resolver's own test
    refuses /dev/zero without reading it)."""
    leader, follower = os.openpty()
    try:
        terminal = Path(os.ttyname(follower))
        printed = _refusal_in_a_child(sample, tmp_path / "out", terminal)
    finally:
        os.close(follower)
        os.close(leader)

    assert "is not a regular file" in printed


@pytest.mark.skipif(not Path("/dev/null").exists(), reason="no /dev/null here")
def test_dev_null_as_the_blacklist_excludes_nothing(sample, tmp_path):
    """`-x /dev/null` is the usual way to say "exclude nothing": a device, not a regular file,
    and not to be refused as one. It keeps every fragment no blacklist keeps."""
    none = _extract(sample, tmp_path / "none", None)
    dev_null = _extract(sample, tmp_path / "dev_null", Path("/dev/null"))

    assert dev_null.fragment_count == none.fragment_count


def test_process_sample_refuses_a_blacklist_that_does_not_exist(sample, tmp_path):
    """The build-pon path: `SampleParams.exclude_regions` reaches `extract_sample` unresolved."""
    params = SampleParams(threads=1, exclude_regions=tmp_path / "no_such_blacklist.bed")

    with pytest.raises(ValueError, match="no_such_blacklist.bed"):
        process_sample(
            sample.bam,
            tmp_path / "out",
            "S",
            reference=sample.reference,
            params=params,
            pon_mode=True,
            output_format="tsv",
            compress=False,
        )


def test_no_blacklist_asked_for_is_recorded_as_none_applied(sample, tmp_path):
    result = _extract(sample, tmp_path / "out", None)

    assert result.fragment_count > 0
    assert result.blacklist_sha256 == ""


def test_the_blacklist_applied_is_the_one_recorded(sample, tmp_path):
    """Two different inputs, two different records (invariant #1): an applied blacklist is
    recorded by its content and drops the fragments it covers."""
    none = _extract(sample, tmp_path / "none", None)
    applied = _extract(sample, tmp_path / "applied", sample.assets.blacklist)

    expected = hashlib.sha256(sample.assets.blacklist.read_bytes()).hexdigest()
    assert applied.blacklist_sha256 == expected
    assert applied.fragment_count < none.fragment_count


# ── build-pon: the donors are extracted with the blacklist samples are scored with ─────────────
#
# build-pon never set `SampleParams.exclude_regions`, so every PON was fitted on donors with
# no blacklist applied, while run-all scores each sample with the genome's blacklist applied.
# It now resolves one by run-all's rule (`resolve_exclude_regions`: `-x`, else the bundled one,
# else an error); the bundled-blacklist case is in test_missing_bundled_assets.py.


def _in_window(frags, window):
    chrom, start, end = window
    return [f for f in frags if f[0] == chrom and f[1] < end and f[2] > start]


def test_build_pon_applies_the_blacklist_it_was_given(sample, tmp_path):
    truth = [(f.chrom, f.start, f.start + f.length) for f in sample.fragments]
    assert _in_window(
        truth, BLACKLIST_WINDOW
    ), "the synthetic window holds no fragments"

    synth_build_pon(sample, tmp_path, "--exclude-regions", sample.assets.blacklist)

    bed = kept_bed(sample, tmp_path)
    assert bed.exists(), "build-pon extracted no donor"
    kept = fragments(bed)
    assert any(
        f[0] == BLACKLIST_WINDOW[0] for f in kept
    ), "the whole contig was dropped"
    assert (
        _in_window(kept, BLACKLIST_WINDOW) == []
    ), "a blacklisted fragment reached the PON"


def test_build_pon_refuses_a_blacklist_that_does_not_exist(sample, tmp_path):
    result = synth_build_pon(
        sample, tmp_path, "--exclude-regions", tmp_path / "no_such_blacklist.bed"
    )

    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert "no_such_blacklist.bed" in "".join(result.output.split())
    assert not kept_bed(sample, tmp_path).exists(), "a refused build extracted a donor"


# ── build-pon: a BED donor is held to the blacklist its extraction recorded ────────────────────
#
# A donor given as a BED is not extracted by the build, so the blacklist the build resolves never
# reached it: a cohort of BAM donors filtered with the PON's blacklist and BED donors extracted
# with none, or with another, made one PON and exited 0. The BED is now judged by the record its
# extraction wrote beside it, by the rule `--from-outputs` holds a donor folder to.


def _bed_donor(sample, folder: Path, blacklist, *, record: bool = True) -> Path:
    """A donor BED as `extract` leaves it: `{name}.bed.gz` beside its record, extracted with
    ``blacklist`` (None for none)."""
    from krewlyzer.core.sample_processor import write_extraction_outputs

    result = extract_sample(
        sample.bam,
        sample.reference,
        threads=1,
        exclude_regions=blacklist,
        write_bed=True,
        output_dir=folder,
        sample_name="BEDDONOR",
    )
    write_extraction_outputs(result, folder, compute_gc_factors=False)
    if not record:
        for written in folder.glob("BEDDONOR.metadata.*"):
            written.unlink()
    return folder / "BEDDONOR.bed.gz"


def _build_with_a_bed_donor(sample, tmp_path, bed, caplog):
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = synth_build_pon(
            sample,
            tmp_path / "build",
            "--exclude-regions",
            sample.assets.blacklist,
            donors=[bed],
        )
    return result, caplog.text


def test_build_pon_refuses_a_bed_donor_extracted_without_the_blacklist(
    sample, tmp_path, caplog
):
    bed = _bed_donor(sample, tmp_path / "bed", None)

    result, logged = _build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "BEDDONOR.bed.gz" in logged and "no blacklist applied" in logged, logged
    assert not kept_bed(
        sample, tmp_path / "build"
    ).exists(), "a refused build extracted a donor"


def test_build_pon_refuses_a_bed_donor_with_no_record(sample, tmp_path, caplog):
    bed = _bed_donor(sample, tmp_path / "bed", sample.assets.blacklist, record=False)

    result, logged = _build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert (
        "BEDDONOR.bed.gz" in logged and "no record of its blacklist" in logged
    ), logged


def test_build_pon_accepts_a_bed_donor_extracted_with_the_pons_blacklist(
    sample, tmp_path, caplog
):
    """The contrast: the same BED donor, extracted with the blacklist the build applies, goes on
    to processing with the BAM donor (where the synthetic genome's missing GC reference stops it,
    after extraction)."""
    bed = _bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)

    result, logged = _build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert "skipping BEDDONOR.bed.gz" not in logged, logged
    assert "SAMPLE PROCESSING (2 samples)" in logged, logged
    assert kept_bed(
        sample, tmp_path / "build"
    ).exists(), "the BAM donor was not extracted"
