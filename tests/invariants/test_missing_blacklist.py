"""A blacklist that was asked for is the one applied and the one recorded, or the run is refused.

A file that did not exist was once treated as no blacklist, and a line that could not be read as no
region: the run kept the fragments the blacklist should remove and exited 0. The resolver
(`resolve_exclude_regions`) refuses both, for every command; what else it refuses is tested in
`test_asset_resolution.py`.

`None`, no blacklist asked for, is a run with none applied, recorded as such.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import pandas as pd
import pytest

from conftest import plain, requires_data

from .buildpon import (
    bed_donor,
    build_with_a_bed_donor,
    fragments,
    kept_bed,
    synth_build_pon,
)
from .runall import synth_run_all
from .synth import BASELINE, BLACKLIST_WINDOW, make_sample

#: Every donor here is made by `OWN_COMMIT`, and every build here runs as it.
pytestmark = [pytest.mark.invariant, pytest.mark.usefixtures("one_commit")]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("missing_blacklist_in"), BASELINE)


@pytest.mark.parametrize(
    "line", ["chr1 145000 155000", "chr1\t145000.0\t155000"], ids=["spaces", "decimal"]
)
def test_run_all_refuses_a_blacklist_with_a_line_it_cannot_use(
    sample, tmp_path, capsys, line
):
    """Each was skipped without a word: the fragments of the region it names stayed in every table,
    under a record that named the blacklist as applied."""
    blacklist = tmp_path / "blacklist.bed"
    blacklist.write_text(f"chr2\t0\t10\n{line}\n")
    out = tmp_path / "out"

    assert synth_run_all(sample, out, exclude_regions=blacklist) == 1

    said = plain(capsys.readouterr().err)
    assert "blacklist.bed line 2: " in said, said
    assert not any(out.glob("S*")), "a refused run wrote into the folder"


def _extracted(sample, folder, blacklist):
    """The fragments an extraction with ``blacklist`` keeps, and the blacklist its record names."""
    bed = bed_donor(sample, folder, blacklist)
    row = pd.read_csv(folder / "BEDDONOR.metadata.tsv", sep="\t", keep_default_na=False)
    return fragments(bed), row["filters_blacklist_sha256"].iloc[0]


def test_the_blacklist_applied_is_the_one_recorded(sample, tmp_path):
    """Two different inputs, two different records (invariant #1): an applied blacklist is
    recorded by its content and drops the fragments it covers, and one of no region, which
    `-x /dev/null` is the usual way to ask for, drops none and is recorded as applied.
    """
    everything, none = _extracted(sample, tmp_path / "none", None)
    kept, applied = _extracted(sample, tmp_path / "applied", sample.assets.blacklist)
    kept_by_empty, empty = _extracted(sample, tmp_path / "empty", Path(os.devnull))

    assert _in_window(everything, BLACKLIST_WINDOW)
    assert kept == [f for f in everything if not _in_window([f], BLACKLIST_WINDOW)]
    assert kept_by_empty == everything
    content = sample.assets.blacklist.read_bytes()
    assert (none, applied, empty) == (
        "",
        hashlib.sha256(content).hexdigest(),
        hashlib.sha256(b"").hexdigest(),
    )


# ── build-pon: the donors are extracted with the blacklist samples are scored with ─────────────
#
# build-pon once gave its donors' extraction no blacklist, so every PON was fitted on donors with
# none applied, while run-all scores each sample with the genome's blacklist applied.
# It now resolves one by run-all's rule (`resolve_exclude_regions`: `-x`, else the bundled one,
# else an error); the bundled-blacklist case is in test_missing_bundled_assets.py.


def _in_window(frags, window):
    chrom, start, end = window
    return [f for f in frags if f[0] == chrom and f[1] < end and f[2] > start]


# A PON build fits GC, and fails without the bundled GC reference.
@requires_data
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


def test_build_pon_refuses_a_bed_donor_extracted_without_the_blacklist(
    sample, tmp_path, caplog
):
    bed = bed_donor(sample, tmp_path / "bed", None)

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "BEDDONOR.bed.gz" in logged and "no blacklist applied" in logged, logged
    assert not kept_bed(
        sample, tmp_path / "build"
    ).exists(), "a refused build extracted a donor"


def test_build_pon_refuses_a_bed_donor_with_no_record(sample, tmp_path, caplog):
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist, record=False)

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert (
        "BEDDONOR.bed.gz" in logged and "no record of its blacklist" in logged
    ), logged


# A PON build fits GC, and fails without the bundled GC reference.
@requires_data
def test_build_pon_accepts_a_bed_donor_extracted_with_the_pons_blacklist(
    sample, tmp_path, caplog
):
    """The contrast: the same BED donor, extracted with the blacklist the build applies, goes on
    to processing with the BAM donor (where no GC factor can be fitted for the synthetic genome,
    which stops it after extraction)."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert "skipping BEDDONOR.bed.gz" not in logged, logged
    assert "SAMPLE PROCESSING (2 samples)" in logged, logged
    assert kept_bed(
        sample, tmp_path / "build"
    ).exists(), "the BAM donor was not extracted"
