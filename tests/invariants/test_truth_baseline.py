"""The extractor against the simulated truth, with its deviations pinned.

The set of cases where extraction deviates is asserted, not counted, so a change
that fixes a case fails here as one that breaks a case does, until
``KNOWN_DEVIATIONS`` says so in the same commit. Run as the pipeline runs it
(``require_proper_pair=False``). The fragment BED holds chrom, start, end and gc,
so those are what is scored.
"""

from __future__ import annotations

import pytest

from .pipeline import extract_bam_to_bedgz
from .truth import make_truth_sample, score_bed

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

#: Cases where extraction deviates from the truth, and how.
KNOWN_DEVIATIONS = {
    # gc is 0.0 where the insert has no A/C/G/T base to resolve it. Nothing tells
    # that 0.0 from a measured one.
    "all_n_insert": "gc_reported_unresolvable",
    "contig_absent_from_fasta": "gc_reported_unresolvable",
    # Lost: a fragment is written from its R1 alone. The same fault in R2
    # (mate_missing, mate_low_mapq) loses no fragment.
    "r1_missing": "not_at_its_interval",
    "r1_low_mapq": "not_at_its_interval",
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


def _deviations(scored):
    out = {}
    for case, r in scored.items():
        if case == "_extra_rows":
            continue
        if r["emitted_at_true_interval"] != r["expected_at_interval"]:
            out[case] = "not_at_its_interval"
        elif r["gc_reported_unresolvable"]:
            out[case] = "gc_reported_unresolvable"
        elif r["gc_error"] is not None and r["gc_error"] > GC_ROUNDING:
            out[case] = "gc_error"
    return out


def test_no_fragment_appears_at_an_interval_the_truth_does_not_have(scored):
    assert scored["_extra_rows"]["count"] == 0


def test_the_deviations_are_exactly_the_recorded_ones(scored):
    assert _deviations(scored) == KNOWN_DEVIATIONS, (
        "extraction against the simulated truth changed. If that is intended, update "
        "KNOWN_DEVIATIONS in the same commit."
    )
