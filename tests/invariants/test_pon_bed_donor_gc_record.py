"""A BED donor is held to the GC record its extraction wrote, as a `--from-outputs` folder is.

`build-pon --from-outputs` refuses a donor folder by the GC fields of its record (`gc_reason`): one
written before the GC-lookup fix, one that says no table was fitted, or one corrected with a table
extraction did not write (a feature step's refit, recorded as `recomputed`). A BED donor was judged
only by whether a factor table was found beside it once its features were being computed, so a
refit there, beside a record that does not say extraction wrote none, was taken for extraction's.
The same function now judges the record beside a BED, before any donor is read: the build stops,
or with `--allow-failures` builds without it.

The synthetic genome fits no GC factor table, so a build here never gets past its BAM donor; what
is asserted is what the build refused before it read any donor.
"""

from __future__ import annotations

import pytest

from .buildpon import bed_donor, build_with_a_bed_donor, edit_record, kept_bed
from .synth import BASELINE, make_sample

#: Every donor here is made by `OWN_COMMIT`, and every build here runs as it, but for one that takes
#: `own_code`.
pytestmark = [pytest.mark.invariant, pytest.mark.usefixtures("one_commit")]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("bed_donor_gc_in"), BASELINE)


@pytest.mark.parametrize(
    "drop, columns, says",
    [
        # A refit was recorded by builds older than `gc_correction_computed`.
        (
            ("gc_correction_computed",),
            {"gc_factors_offtarget": "recomputed"},
            "not extraction's",
        ),
        (
            (),
            {
                "gc_factors_offtarget": "none:gc correction disabled",
                "gc_correction_applied_offtarget": "False",
            },
            "not GC-corrected",
        ),
        (
            ("gc_factors_offtarget", "gc_correction_applied_offtarget"),
            {},
            "GC-lookup fix",
        ),
    ],
    ids=["a-refit", "none-fitted", "before-the-gc-record"],
)
def test_a_bed_donor_is_refused_by_its_gc_record_before_any_donor_is_read(
    sample, tmp_path, caplog, drop, columns, says
):
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)
    edit_record(bed, drop=drop, **columns)

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert "skipping BEDDONOR.bed.gz" in logged and says in logged, logged
    assert not kept_bed(
        sample, tmp_path / "build"
    ).exists(), "a refused build extracted a donor"


def test_a_bed_donor_whose_record_cannot_be_read_is_refused_by_the_file_not_as_unrecorded(
    sample, tmp_path, caplog
):
    """A record that exists but cannot be read was read as no record at all: the donor was refused
    for a blacklist its extraction never recorded, which sends its owner to re-extract it.
    """
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)
    record = bed.parent / "BEDDONOR.metadata.tsv"
    record.write_bytes(record.read_bytes() + b"\xff\xfe\xfa\n")

    result, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert result.exit_code == 1, result.output
    assert (
        "skipping BEDDONOR.bed.gz: BEDDONOR.metadata.tsv: cannot be read "
        "(UnicodeDecodeError)" in logged
    ), logged
    assert "no record" not in logged, logged


def test_a_bed_donor_whose_record_says_extraction_fitted_its_table_goes_on(
    sample, tmp_path, caplog
):
    """The contrast: the same donor, its record as a fitted extraction leaves it."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)

    _, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert "skipping BEDDONOR.bed.gz" not in logged, logged
    assert "SAMPLE PROCESSING (2 samples)" in logged, logged
