"""A BED donor is held to the GC record its extraction wrote, as a `--from-outputs` folder is.

`build-pon --from-outputs` refuses a donor folder by the GC fields of its record (`gc_reason`): one
written before extraction fitted GC models, one that says none was fitted, or one whose features
were not corrected with it. Donors corrected with different models stop the build. A BED donor was judged only once its features were being computed. The
same function now judges the record beside a BED, before any donor is read: the build stops, or with
`--allow-failures` builds without it.

The sample has too few fragments to fit a GC model, so a build here never gets past its BAM donor;
what is asserted is what the build refused before it read any donor.
"""

from __future__ import annotations

import pytest

from .buildpon import bed_donor, build_with_a_bed_donor, edit_record, kept_bed
from .synth import BASELINE, make_sample

#: Every donor here is made by `OWN_COMMIT`, and every build here runs as it.
pytestmark = [pytest.mark.invariant, pytest.mark.usefixtures("one_commit")]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("bed_donor_gc_in"), BASELINE)


@pytest.mark.parametrize(
    "drop, columns, says",
    [
        (
            (),
            {
                "gc_model_offtarget": "none:50 fragments to fit it on",
                "gc_correction_applied_offtarget": "False",
            },
            "not GC-corrected, off-target (none:50 fragments to fit it on)",
        ),
        (
            (),
            {"gc_correction_applied_offtarget": "False"},
            "it was run with --no-gc-correct",
        ),
        (
            ("gc_model_offtarget", "gc_correction_applied_offtarget"),
            {},
            "written before extraction fitted GC models",
        ),
        (("gc_reference_sha256",), {}, "no gc_reference_sha256"),
    ],
    ids=[
        "none-fitted",
        "features-uncorrected",
        "before-the-gc-record",
        "without-what-it-was-fitted-on",
    ],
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


def test_bed_donors_corrected_with_different_gc_models_stop_the_build_before_any_is_read(
    sample, tmp_path, caplog
):
    """Features corrected with different models make no one baseline, and which one the PON is for
    is not the build's to guess: --allow-failures does not choose one."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)
    other = bed_donor(
        sample, tmp_path / "other", sample.assets.blacklist, name="OTHERDONOR"
    )
    edit_record(other, gc_model_offtarget="1" * 64)

    result, logged = build_with_a_bed_donor(
        sample, tmp_path, bed, caplog, "--allow-failures", beds=[other]
    )

    assert result.exit_code == 1, result.output
    said = " ".join(result.output.split())
    assert "2 different off-target GC models (" in said, said
    assert f"{'0' * 12}...: 1" in said and f"{'1' * 12}...: 1" in said, said
    assert "SAMPLE PROCESSING" not in logged, logged
    assert not kept_bed(sample, tmp_path / "build").exists()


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


def test_a_bed_donor_whose_record_says_extraction_fitted_its_model_goes_on(
    sample, tmp_path, caplog
):
    """The contrast: the same donor, its record as a fitted extraction leaves it."""
    bed = bed_donor(sample, tmp_path / "bed", sample.assets.blacklist)

    _, logged = build_with_a_bed_donor(sample, tmp_path, bed, caplog)

    assert "skipping BEDDONOR.bed.gz" not in logged, logged
    assert "SAMPLE PROCESSING (2 samples)" in logged, logged
