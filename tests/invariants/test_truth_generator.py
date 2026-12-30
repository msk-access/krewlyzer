"""The simulated truth must agree with the BAM it describes.

``truth.py`` computes each case's expected record from the case. Here the BAM is
read back independently -- pysam alignments, the FASTA, the targets BED -- and
the truth is checked against it. Otherwise an extractor scored against the truth
would be scored on the generator's mistakes.
"""

from __future__ import annotations

from collections import defaultdict

import pysam
import pytest

from .truth import CASES, CHUNK, N_BLOCK, make_truth_sample, revcomp

pytestmark = pytest.mark.invariant


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_truth_sample(tmp_path_factory.mktemp("truth"))


@pytest.fixture(scope="module")
def reads(sample):
    primaries, supplementary = defaultdict(list), defaultdict(list)
    with pysam.AlignmentFile(str(sample.bam)) as bam:
        for r in bam.fetch(until_eof=True):
            (supplementary if r.is_supplementary else primaries)[r.query_name].append(r)
    return primaries, supplementary


def _rows(sample):
    return {t["case"]: t for t in sample.truth}


def _aligned_bases(r):
    seq = r.query_sequence
    return "".join(seq[q] for q, _ in r.get_aligned_pairs(matches_only=True))


def _clips(r, side):
    """(soft, hard) at one side of a read, in reference order."""
    cigar = r.cigartuples if side == "left" else r.cigartuples[::-1]
    hard = cigar[0][1] if cigar[0][0] == 5 else 0
    op, n = cigar[bool(hard)]  # hard clips sit outside soft clips
    return n if op == 4 else 0, hard


def _pair(primaries, t):
    """The case's left read, which is the forward one, and its right one if it has one."""
    return sorted(primaries[t["qname"]], key=lambda r: r.is_reverse)


def test_every_case_is_present_once(sample):
    names = [c.name for c in CASES]
    assert len(names) == len(set(names))
    assert {t["case"] for t in sample.truth} == set(names)


def test_coordinates_spans_and_indels_match_the_alignments(sample, reads):
    primaries, _ = reads
    for t in sample.truth:
        recs = _pair(primaries, t)
        assert len(recs) == (1 if t["right_span"] is None else 2), t["case"]
        left = recs[0]
        trim = t["trim"]
        assert left.reference_start == t["start"] + trim, t["case"]
        assert left.reference_length == t["left_span"], t["case"]
        assert left.template_length == t["end"] - t["start"] - 2 * trim, t["case"]
        ins = sum(n for op, n in left.cigartuples if op == 1)
        dele = sum(n for op, n in left.cigartuples if op == 2)
        assert (ins, dele) == (t["ins_bp_left"], t["del_bp_left"]), t["case"]
        assert left.is_read1 == t["r1_is_left"], t["case"]
        assert left.is_reverse == t["left_reverse"], t["case"]
        assert all(r.is_proper_pair == t["proper_pair"] for r in recs), t["case"]
        assert not any(r.is_duplicate for r in recs) and not t["is_duplicate"]
        tags = left.get_tag("NM"), left.get_tag("AS")
        assert tags == (t["nm_left"], t["as_left"]), t["case"]
        if len(recs) == 2:
            right = recs[1]
            assert right.template_length == -left.template_length, t["case"]
            assert right.reference_end == t["end"] + t["past"] - trim, t["case"]
            first = min(left.reference_start, right.reference_start) - trim
            last = max(left.reference_end, right.reference_end) + trim
            shifts = first - t["start"], last - t["end"]
            assert shifts == (t["outer_start_shift"], t["outer_end_shift"]), t["case"]
            assert right.reference_length == t["right_span"], t["case"]
            assert right.is_reverse == t["right_reverse"], t["case"]
            ins = sum(n for op, n in right.cigartuples if op == 1)
            dele = sum(n for op, n in right.cigartuples if op == 2)
            assert (ins, dele) == (t["ins_bp_right"], t["del_bp_right"]), t["case"]
            tags = right.get_tag("NM"), right.get_tag("AS")
            assert tags == (t["nm_right"], t["as_right"]), t["case"]
            assert (
                left.get_tag("MC") == right.cigarstring
                and right.get_tag("MC") == left.cigarstring
            )
        else:
            # Coordinates come from TLEN when the mate is absent.
            assert left.reference_start + left.template_length == t["end"], t["case"]


def test_clips_are_on_the_side_the_truth_says(sample, reads):
    primaries, _ = reads
    for t in sample.truth:
        # The 5' end, which is the fragment's, leads a forward read and trails a reverse one.
        for r, side, ends in zip(
            _pair(primaries, t),
            ("left", "right"),
            (("left", "right"), ("right", "left")),
        ):
            for name, where in zip(("end", "inner"), ends):
                want = tuple(
                    t[f"{kind}_clip_{name}_{side}"] for kind in ("soft", "hard")
                )
                assert _clips(r, where) == want, t["case"]


def _differ(read, reference):
    """How many bases differ; None when an N, or the contig's end, leaves it unknown."""
    if "N" in read + reference or len(reference) < len(read):
        return None
    return sum(a != b for a, b in zip(read, reference))


def test_end_kmers_and_mismatches_match_reads_and_reference(sample, reads):
    primaries, _ = reads
    fasta = pysam.FastaFile(str(sample.reference))
    for t in sample.truth:
        if not t["reference_available"]:
            continue
        recs = _pair(primaries, t)
        lk = _aligned_bases(recs[0])[:8]
        assert lk == t["kmer_left_ref"], t["case"]
        first, last = t["start"] + t["trim"], t["end"] + t["past"] - t["trim"]
        ref_l = fasta.fetch(t_chrom(t), first, first + 8).upper()
        assert t["read_kmer_left"] == (None if "N" in lk else lk), t["case"]
        assert t["end_mismatch_left"] == _differ(lk, ref_l), t["case"]
        if len(recs) == 2:
            rk = _aligned_bases(recs[1])[-8:]
            assert rk == t["kmer_right_ref"], t["case"]
            ref_r = fasta.fetch(t_chrom(t), last - 8, last).upper()
            assert t["read_kmer_right"] == (None if "N" in rk else revcomp(rk))
            assert t["end_mismatch_right"] == _differ(rk, ref_r), t["case"]
    assert _rows(sample)["n_in_end_kmer_left"]["read_kmer_left"] is None
    assert _rows(sample)["mismatch_in_end_kmer_right"]["end_mismatch_right"] == 1


def t_chrom(t):
    return "chr" + t["chrom"]


def test_quality_tags_and_families_match(sample, reads):
    primaries, supplementary = reads
    for t in sample.truth:
        recs = _pair(primaries, t)
        assert recs[0].mapping_quality == t["mapq_left"], t["case"]
        assert set(recs[0].query_qualities) == {t["mean_bq_left"]}, t["case"]
        has_sa = any(r.has_tag("SA") for r in recs) or bool(
            supplementary.get(t["qname"])
        )
        assert has_sa == t["has_supplementary"], t["case"]
        in_bam = (
            "fgbio"
            if recs[0].has_tag("aD")
            else "marianas" if t["qname"].startswith("Marianas:") else None
        )
        assert in_bam == t["family_source"], t["case"]
        first = recs[0] if t["r1_is_left"] else recs[-1]
        if in_bam == "fgbio":
            depths = t["consensus_depth_max"], t["consensus_depth_min"]
            assert (first.get_tag("cD"), first.get_tag("cM")) == depths, t["case"]
            assert first.get_tag("cE") == pytest.approx(t["consensus_error"], abs=1e-6)
        for r, side in zip(recs, ("left", "right")):
            if in_bam == "fgbio":
                counts = r.get_tag("aD"), r.get_tag("bD")
            elif in_bam == "marianas":
                # Read 1's start and counts come first. The reads start where the trim left
                # them, 3 bases after the name's position.
                w = t["qname"].split(":")[3 if r.is_read1 else 7 :]
                assert r.reference_start - 3 == int(w[0]) - 1, t["case"]
                counts = int(w[1]), int(w[2])
            else:
                counts = None, None
            want = t[f"family_pos_{side}"], t[f"family_neg_{side}"]
            assert counts == want, t["case"]
        if len(recs) == 2:
            assert recs[1].mapping_quality == t["mapq_right"], t["case"]
            assert set(recs[1].query_qualities) == {t["mean_bq_right"]}, t["case"]
            assert (
                recs[0].get_tag("MQ") == t["mapq_right"]
                and recs[1].get_tag("MQ") == t["mapq_left"]
            )


def test_gc_and_target_relation_recomputed_independently(sample):
    fasta = pysam.FastaFile(str(sample.reference))
    targets = [line.split("\t") for line in sample.targets.read_text().splitlines()]
    for t in sample.truth:
        if t["reference_available"]:
            s = fasta.fetch(t_chrom(t), t["start"], t["end"]).upper()
            acgt = sum(s.count(b) for b in "ACGT")
            want = None if acgt == 0 else (s.count("G") + s.count("C")) / acgt
            assert t["gc"] == want, t["case"]
        else:
            assert t["gc"] is None and t_chrom(t) not in fasta.references
        same = [(int(a), int(b)) for c, a, b in targets if c == t_chrom(t)]
        overlap = sum(max(0, min(t["end"], b) - max(t["start"], a)) for a, b in same)
        assert overlap == t["target_overlap_bp"], t["case"]
    rows = _rows(sample)
    assert (
        rows["target_abut"]["target_overlap_bp"] == 0
        and rows["target_abut"]["target_distance"] == 0
    )
    assert rows["target_overlap"]["target_overlap_bp"] > 0
    assert rows["target_far"]["target_distance"] > 10_000


def test_the_reference_cases_are_what_they_claim(sample, reads):
    primaries, _ = reads
    fasta = pysam.FastaFile(str(sample.reference))
    rows = _rows(sample)
    n = rows["all_n_insert"]
    assert set(fasta.fetch("chr1", n["start"], n["end"])) == {"N"}
    assert N_BLOCK[0] <= n["start"] and n["end"] <= N_BLOCK[1]
    assert n["gc"] is None
    chunk = sorted(
        primaries[rows["mate_in_next_chunk"]["qname"]], key=lambda r: r.reference_start
    )
    assert chunk[0].reference_start < CHUNK <= chunk[1].reference_start
    a, b = rows["identical_coords_a"], rows["identical_coords_b"]
    assert (a["start"], a["end"]) == (b["start"], b["end"]) and a["qname"] != b["qname"]
