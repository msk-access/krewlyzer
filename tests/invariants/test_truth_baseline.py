"""The extractor against the simulated truth, with its deviations pinned.

The cases where extraction deviates are asserted with what it writes for them, so
a change that fixes a case fails here as one that breaks a case does, until
``KNOWN_DEVIATIONS`` says so in the same commit. Run as the pipeline runs it
(``require_proper_pair=False``). The fragment BED holds chrom, start, end and gc,
so those are what is scored.
"""

from __future__ import annotations

import pytest

from .pipeline import extract_bam_to_bedgz
from .truth import make_truth_sample, score_bed

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

#: Cases where extraction deviates from the truth, and the gc of each row it
#: writes at the case's interval.
KNOWN_DEVIATIONS = {
    # gc is 0.0 where the insert has no A/C/G/T base to resolve it. Nothing tells
    # that 0.0 from a measured one.
    "all_n_insert": [0.0],
    "contig_absent_from_fasta": [0.0],
    # Lost: a fragment is written from its R1 alone. The same fault in R2
    # (mate_missing, mate_low_mapq) loses no fragment.
    "r1_missing": [],
    "r1_low_mapq": [],
}

#: The BED stores gc to 4 decimals; anything above this is an error.
GC_ROUNDING = 5e-5


@pytest.fixture(scope="module")
def scored(tmp_path_factory):
    d = tmp_path_factory.mktemp("truth_baseline")
    sample = make_truth_sample(d / "sample")
    bed = extract_bam_to_bedgz(
        sample.bam, sample.reference, d / "extract", require_proper_pair=False
    )
    return score_bed(sample.truth, bed)


def _is_true(expected, emitted):
    """As many rows as the truth, each with its gc, or with none where it has none."""
    return len(emitted) == len(expected) and all(
        (
            got is None
            if want is None
            else got is not None and abs(got - want) <= GC_ROUNDING
        )
        for want, got in zip(expected, emitted)
    )


def _deviations(cases):
    return {case: r["emitted"] for case, r in cases.items() if not _is_true(**r)}


def test_no_fragment_appears_at_an_interval_the_truth_does_not_have(scored):
    assert scored[1] == 0


def test_the_deviations_are_exactly_the_recorded_ones(scored):
    assert _deviations(scored[0]) == KNOWN_DEVIATIONS, (
        "extraction against the simulated truth changed. If that is intended, update "
        "KNOWN_DEVIATIONS in the same commit."
    )
