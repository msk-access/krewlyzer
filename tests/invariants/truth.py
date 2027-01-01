"""A BAM whose every fragment is one named case with a known answer (#92).

The cases are the ones that extraction can get wrong: clips, indels, either mate
missing or of low MAPQ, a mate across a chunk boundary, N and mismatches in the
end 8-mers, supplementary alignments, fgbio tags and Marianas read names, target
relations, identical coordinates. Each carries the record a correct extraction
gives it: a row of the fragments file, every column of it. The fragment BED holds
chrom, start, end and gc, and ``score_bed`` compares those.

The truth is computed from the case, never read back from the BAM:
``test_truth_generator.py`` reads the BAM with pysam and checks that the two
agree, because a truth table that disagrees with its own BAM measures nothing.

Conventions decided here:

* ``read_kmer_right`` is the reverse complement of the right mate's last 8
  aligned bases: the end motif as read 5'->3' on the reverse strand.
  ``kmer_*_ref`` keep the reference orientation.
* Marianas names (``makeReadName``) hold read 1's start and family counts, then read
  2's, whichever lies left. A start is **1-based** and as aligned before Marianas
  deletes ``MARIANAS_TRIM`` bases from both ends of the consensus read. ``start`` and
  ``end`` are the fragment's before that, the spans and the k-mers the trimmed
  reads'; ``trim`` is what lies between.
* ``target_distance`` is the gap in bases to the nearest target, so an abutting
  fragment has distance 0 and overlap 0.
* ``gc`` is G+C over the A/C/G/T bases of the reference insert, and None, never
  0.0, when the insert has none.

``make_reference`` in ``synth.py`` is not reused: these cases need an N block, a
contig past the extractor's first chunk and a contig absent from the FASTA, and
changing its random sequence would change the fixtures of every test built on it.
"""

from __future__ import annotations

import gzip
import random
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pysam

from krewlyzer import _core

from .synth import R1_FWD, R1_REV, R2_FWD, R2_REV, Contig, _header

READ_LEN = 50
MARIANAS_TRIM = 3  # what Marianas deletes from each end of a consensus read
QUAL = 40  # 'I'
MIN_MAPQ = 20  # what extraction takes unless told otherwise

#: The extractor reads a contig in chunks of this many bases; CHUNK_CONTIG is
#: long enough to put a fragment's mates on either side of that boundary.
CHUNK = _core.extract_motif.CHUNK_BP
MAIN = Contig("chr1", 200_000)
CHUNK_CONTIG = Contig("chr2", CHUNK + 1_000)
ABSENT = Contig("chrZ", 10_000)  # in the BAM header, not in the FASTA
CONTIGS = (MAIN, CHUNK_CONTIG, ABSENT)

N_BLOCK = (150_000, 150_600)  # reference N run on chr1, for the all-N insert
TARGETS = (("chr1", 20_000, 20_200), ("chr1", 40_000, 40_200), ("chr1", 60_000, 60_200))

_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _other_base(b: str) -> str:
    return "ACGT"[("ACGT".index(b) + 1) % 4] if b in "ACGT" else "A"


@dataclass(frozen=True)
class Mate:
    """One mate, in terms of the fragment rather than the CIGAR.

    ``clip5`` is the soft clip at the mate's 5' end -- the **fragment end** --
    and ``clip3`` at its 3' end, the inner side; ``hard5`` and ``hard3`` are the
    hard clips there. ``ins``/``dele`` are
    ``(offset, length)`` from the mate's leftmost aligned base, reference
    orientation. ``kmer_edit`` is ``(kind, k)``: ``"N"`` or ``"mm"`` at the
    k-th aligned base counted inward from the fragment end.
    """

    aligned: int = READ_LEN  # aligned query bases (M)
    clip5: int = 0
    clip3: int = 0
    hard5: int = 0
    hard3: int = 0
    ins: Optional[Tuple[int, int]] = None
    dele: Optional[Tuple[int, int]] = None
    mapq: int = 60
    qual: int = QUAL
    kmer_edit: Optional[Tuple[str, int]] = None
    present: bool = True
    sa: bool = False  # carries an SA tag, and a supplementary record is written

    @property
    def ref_span(self) -> int:
        return self.aligned + (self.dele[1] if self.dele else 0)


@dataclass(frozen=True)
class Case:
    name: str
    chrom: str
    start: int  # outermost aligned base of the left mate, 0-based
    length: int  # end - start
    r1_left: bool = True
    left: Mate = field(default_factory=Mate)
    right: Mate = field(default_factory=Mate)
    #: ("marianas", umi, ps1, ns1, ps2, ns2), read 1's counts first, or
    #: ("fgbio", umi, aD, bD, cD, cM, cE), read 1's tags.
    family: Optional[Tuple] = None
    #: Read 2's fgbio tags, where they are not read 1's.
    family2: Optional[Tuple] = None
    #: How far the right read ends past the end that the template length gives.
    past: int = 0

    @property
    def end(self) -> int:
        return self.start + self.length

    @property
    def trim(self) -> int:
        """Bases missing from each end of its reads."""
        return MARIANAS_TRIM if self.family and self.family[0] == "marianas" else 0

    @property
    def outer_shift(self) -> Tuple[int, int]:
        """How far its reads reach past its start and its end."""
        return (
            min(0, self.length + self.past - self.right.ref_span),
            max(self.past, self.left.ref_span - self.length),
        )

    @property
    def joined(self) -> str:
        """How its two reads joined, as extraction counts it."""
        first, second = self.left, self.right
        if not self.r1_left:
            first, second = second, first
        for read, name in ((first, "first"), (second, "mate")):
            if not read.present:
                return f"{name}_absent"
            if read.mapq < MIN_MAPQ:
                return f"{name}_rejected"
        return "pairs_agree" if self.outer_shift == (0, 0) else "pairs_disagree"

    def families(self) -> Tuple[Tuple, Tuple]:
        """The (positive, negative) strand counts of the left read and the right one."""
        if not self.family:
            return (None, None), (None, None)
        first = self.family[2:4]
        if self.family[0] == "marianas":
            second = self.family[4:6]
        else:
            second = (self.family2 or self.family)[2:4]
        return (first, second) if self.r1_left else (second, first)


def _cases() -> List[Case]:
    """Positions are spread so that no two cases interact unless the case is
    about interaction."""
    c: List[Case] = []
    pos = iter(range(2_000, 140_000, 2_500))

    def at(name: str, length: int = 167, **kw) -> Case:
        return Case(name, MAIN.name, next(pos), length, **kw)

    c += [
        at("clean_r1_left"),
        at("clean_r1_right", r1_left=False),
        at("mate_missing", right=Mate(present=False)),
        at("softclip_end_left", left=Mate(aligned=45, clip5=5)),
        at("softclip_end_right", right=Mate(aligned=45, clip5=5)),
        at("softclip_inner_left", left=Mate(aligned=44, clip3=6)),
        at("hardclip_left", left=Mate(aligned=46, hard5=4)),
        at("insertion_left", left=Mate(aligned=47, ins=(25, 3))),
        at("deletion_right", right=Mate(aligned=50, dele=(20, 4))),
        at("mates_overlap", length=80),
        at("mate_low_mapq", right=Mate(mapq=5)),
        at("n_in_end_kmer_left", left=Mate(kmer_edit=("N", 2))),
        at("mismatch_in_end_kmer_right", right=Mate(kmer_edit=("mm", 1))),
        at("long_fragment", length=450),
        at("supplementary_left", left=Mate(sa=True)),
        at("fgbio_tagged", family=("fgbio", "ACGT-TTGA", 3, 2, 5, 2, 0.01)),
        at("marianas_duplex", family=("marianas", "ACG+TTA", 2, 1, 1, 2)),
        at("marianas_simplex", family=("marianas", "CCA+GTT", 3, 0, 3, 0)),
        at("marianas_singleton", family=("marianas", "GAT+CAG", 1, 0, 1, 0)),
        at(
            "marianas_r1_right",
            r1_left=False,
            family=("marianas", "TTC+GGA", 2, 2, 1, 3),
        ),
        # mate_missing and mate_low_mapq with the mates' roles exchanged: here R1 is
        # the one absent or of low MAPQ.
        at("r1_missing", r1_left=False, right=Mate(present=False)),
        at("r1_low_mapq", left=Mate(mapq=5)),
        # Both reads are longer than the fragment: one ends after it, the other starts before it.
        at("reads_run_past", length=80, left=Mate(aligned=85), right=Mate(aligned=90)),
        # The right read's first 8 bases lie outside the fragment that the template length gives.
        at("tlen_too_short", length=150, past=20),
        # Everything one read has and the other lacks, or has otherwise. Read 1 is the right one.
        at(
            "both_reads_differ",
            r1_left=False,
            left=Mate(
                dele=(20, 2), mapq=37, qual=35, kmer_edit=("mm", 3), hard3=3, sa=True
            ),
            right=Mate(aligned=45, ins=(20, 1), qual=30, clip3=4, hard5=2, hard3=1),
            family=("fgbio", "GATC-CTAG", 4, 1, 6, 1, 0.02),
            family2=("fgbio", "GATC-CTAG", 3, 2, 5, 3, 0.005),
        ),
    ]
    # Target relation: overlapping, abutting (end == target start), far.
    c += [
        Case("target_overlap", MAIN.name, 20_100, 167),
        Case("target_abut", MAIN.name, 40_000 - 167, 167),
        Case("target_far", MAIN.name, 100_500, 167),
    ]
    # Two fragments overlapping each other; two distinct ones at identical coordinates.
    c += [
        Case("overlapping_pair_a", MAIN.name, 142_000, 167),
        Case("overlapping_pair_b", MAIN.name, 142_080, 167),
        Case(
            "identical_coords_a",
            MAIN.name,
            145_000,
            167,
            family=("fgbio", "AAAA-CCCC", 2, 2, 4, 2, 0.0),
        ),
        Case(
            "identical_coords_b",
            MAIN.name,
            145_000,
            167,
            family=("fgbio", "GGGG-TTTT", 2, 2, 4, 2, 0.0),
        ),
    ]
    # Reference trouble: an insert of N only; a contig the FASTA lacks, or that ends too soon.
    c += [
        Case("all_n_insert", MAIN.name, N_BLOCK[0] + 100, 167),
        Case("contig_absent_from_fasta", ABSENT.name, 2_000, 167),
        # The right read's CIGAR reaches 3 bases past the contig's end.
        Case("read_past_the_contig", MAIN.name, MAIN.length - 164, 167),
    ]
    # A fragment whose mates straddle the extractor's chunk boundary.
    c.append(Case("mate_in_next_chunk", CHUNK_CONTIG.name, CHUNK - 200, 400))
    return c


CASES: Tuple[Case, ...] = tuple(_cases())


# --------------------------------------------------------------------------
# Reference
# --------------------------------------------------------------------------


def make_truth_reference(path: Path, seed: int = 11) -> Dict[str, str]:
    """FASTA for chr1 and chr2 (not chrZ), every second kilobase in lower case, as a soft-masked
    reference has its repeats. Returns the sequences, in upper case."""
    rng = random.Random(seed)
    seqs: Dict[str, str] = {}
    for contig in (MAIN, CHUNK_CONTIG):
        s = rng.choices("ACGT", k=contig.length)
        if contig is MAIN:
            s[N_BLOCK[0] : N_BLOCK[1]] = "N" * (N_BLOCK[1] - N_BLOCK[0])
        seqs[contig.name] = "".join(s)
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            masked = "".join(
                seq[i : i + 1_000].lower() if i % 2_000 else seq[i : i + 1_000]
                for i in range(0, len(seq), 1_000)
            )
            for i in range(0, len(masked), 60):
                fh.write(masked[i : i + 60] + "\n")
    pysam.faidx(str(path))
    return seqs


def _ref(seqs: Dict[str, str], chrom: str, a: int, b: int) -> str:
    # The absent contig has no sequence; a deterministic stand-in keeps the
    # reads well-formed, and the truth records that no reference exists.
    if chrom not in seqs:
        return ("ACGT" * ((b - a) // 4 + 1))[: b - a]
    return seqs[chrom][a:b].ljust(b - a, "N")  # past its end, it says no base


# --------------------------------------------------------------------------
# One mate: CIGAR, query sequence, and what the fragment end looks like
# --------------------------------------------------------------------------


@dataclass
class _Built:
    ref_start: int
    cigar: List[Tuple[int, int]]
    seq: str
    aligned_ref_orient: (
        str  # aligned query bases, reference orientation, no clips/insertions
    )
    nm: int

    @property
    def score(self) -> int:
        """Its ``AS`` tag."""
        return len(self.aligned_ref_orient) - 4 * self.nm


def _build(
    m: Mate, ref_start: int, reverse: bool, seqs: Dict[str, str], chrom: str
) -> _Built:
    """Lay one mate on the reference. Reference order: for a forward mate the
    5' side is on the left, for a reverse mate on the right."""
    ref = _ref(seqs, chrom, ref_start, ref_start + m.ref_span)
    q, cig, aligned, nm, r = [], [], [], 0, 0
    q_aligned_done = 0

    def match(n: int) -> None:
        nonlocal r, q_aligned_done, nm
        # A read says its bases where the reference does not.
        part = [_other_base(b) if b == "N" else b for b in ref[r : r + n]]
        nm += ref[r : r + n].count("N")
        q.extend(part)
        aligned.extend(part)
        cig.append((0, n))
        r += n
        q_aligned_done += n

    events = []
    if m.ins:
        events.append((m.ins[0], "I", m.ins[1]))
    if m.dele:
        events.append((m.dele[0], "D", m.dele[1]))
    events.sort()
    for off, kind, n in events:
        match(off - q_aligned_done)
        if kind == "I":
            q.extend("A" * n)
            cig.append((1, n))
        else:
            cig.append((2, n))
            r += n
        nm += n
    match(m.aligned - q_aligned_done)

    # The end k-mer edit, k bases inward from the fragment end.
    if m.kmer_edit:
        kind, k = m.kmer_edit
        idx_aligned = (len(aligned) - 1 - k) if reverse else k
        # Map aligned index to query index: no insertion precedes the first
        # or follows the last 8 aligned bases in any case defined above.
        idx_q = idx_aligned if not reverse else len(q) - 1 - k
        new = "N" if kind == "N" else _other_base(aligned[idx_aligned])
        aligned[idx_aligned] = new
        q[idx_q] = new
        nm += 1

    left_clip, right_clip = (m.clip3, m.clip5) if reverse else (m.clip5, m.clip3)
    left_hard, right_hard = (m.hard3, m.hard5) if reverse else (m.hard5, m.hard3)
    cigar = (
        [(5, left_hard)] * bool(left_hard)
        + [(4, left_clip)] * bool(left_clip)
        + cig
        + [(4, right_clip)] * bool(right_clip)
        + [(5, right_hard)] * bool(right_hard)
    )
    seq = "T" * left_clip + "".join(q) + "T" * right_clip
    return _Built(ref_start, cigar, seq, "".join(aligned), nm)


# --------------------------------------------------------------------------
# Truth
# --------------------------------------------------------------------------


def _target_relation(chrom: str, start: int, end: int) -> Tuple[int, int]:
    overlap, distance = 0, None
    for c, a, b in TARGETS:
        if c != chrom:
            continue
        overlap += max(0, min(end, b) - max(start, a))
        gap = max(0, a - end, start - b)
        distance = gap if distance is None else min(distance, gap)
    return overlap, (0 if overlap else distance)


def _gc(seqs: Dict[str, str], chrom: str, start: int, end: int) -> Optional[float]:
    if chrom not in seqs:
        return None
    s = seqs[chrom][start:end]
    acgt = sum(s.count(b) for b in "ACGT")
    return None if acgt == 0 else (s.count("G") + s.count("C")) / acgt


#: Bases at each end of a fragment that its GC count leaves out.
GC_TRIM = 10


def gc_count(seqs: Dict[str, str], chrom: str, start: int, end: int) -> Optional[int]:
    """G and C of the fragment without its outer ``GC_TRIM`` bases on each side: what the GC model
    looks a fragment up by. None where one of those bases is unknown, or fewer than 20 are left.
    """
    if chrom not in seqs or end - start < 2 * GC_TRIM + 20:
        return None
    counted = _ref(seqs, chrom, start, end)[GC_TRIM:-GC_TRIM]
    return None if "N" in counted else counted.count("G") + counted.count("C")


def _cigar_str(cigar: Sequence[Tuple[int, int]]) -> str:
    return "".join(f"{n}{'MIDNSHP=X'[op]}" for op, n in cigar)


def _kmer(bases: str) -> Optional[str]:
    return None if "N" in bases else bases


def _mismatches(read: str, reference: str, available: bool) -> Optional[int]:
    if "N" in read + reference or not available:
        return None
    return sum(a != b for a, b in zip(read, reference))


def _truth(case: Case, left: _Built, right: _Built, seqs: Dict[str, str]) -> Dict:
    lk_ref = left.aligned_ref_orient[:8]
    rk_ref = right.aligned_ref_orient[-8:]
    first, last = case.start + case.trim, case.end + case.past - case.trim
    ref_l = _ref(seqs, case.chrom, first, first + 8)
    ref_r = _ref(seqs, case.chrom, last - 8, last)
    overlap, distance = _target_relation(case.chrom, case.start, case.end)
    seen = case.right.present  # every case that drops a mate drops the right one
    fgbio = case.family[4:] if case.family and case.family[0] == "fgbio" else None
    family_left, family_right = case.families()

    def of_right(value):
        return value if seen else None

    def length(indel: Optional[Tuple[int, int]]) -> int:
        return indel[1] if indel else 0

    row = {
        "case": case.name,
        "chrom": case.chrom.removeprefix("chr"),
        "start": case.start,
        "end": case.end,
        "trim": case.trim,
        "past": case.past,
        "joined": case.joined,
        "outer_start_shift": of_right(case.outer_shift[0]),
        "outer_end_shift": of_right(case.outer_shift[1]),
        "left_span": case.left.ref_span - 2 * case.trim,
        "right_span": of_right(case.right.ref_span - 2 * case.trim),
        "ins_bp_left": length(case.left.ins),
        "ins_bp_right": of_right(length(case.right.ins)),
        "del_bp_left": length(case.left.dele),
        "del_bp_right": of_right(length(case.right.dele)),
        "r1_is_left": case.r1_left,
        "left_reverse": False,
        "right_reverse": of_right(True),
        "proper_pair": True,
        "is_duplicate": False,
        "has_supplementary": case.left.sa or case.right.sa,
        "mapq_left": case.left.mapq,
        "mapq_right": of_right(case.right.mapq),
        "nm_left": left.nm,
        "nm_right": of_right(right.nm),
        "as_left": left.score,
        "as_right": of_right(right.score),
        "mean_bq_left": case.left.qual,
        "mean_bq_right": of_right(case.right.qual),
        "soft_clip_end_left": case.left.clip5,
        "soft_clip_end_right": of_right(case.right.clip5),
        "soft_clip_inner_left": case.left.clip3,
        "soft_clip_inner_right": of_right(case.right.clip3),
        "hard_clip_end_left": case.left.hard5,
        "hard_clip_end_right": of_right(case.right.hard5),
        "hard_clip_inner_left": case.left.hard3,
        "hard_clip_inner_right": of_right(case.right.hard3),
        "kmer_left_ref": lk_ref,
        "kmer_right_ref": of_right(rk_ref),
        "read_kmer_left": _kmer(lk_ref),
        "read_kmer_right": of_right(_kmer(revcomp(rk_ref))),
        "end_mismatch_left": _mismatches(lk_ref, ref_l, case.chrom in seqs),
        "end_mismatch_right": of_right(_mismatches(rk_ref, ref_r, case.chrom in seqs)),
        "family_source": case.family[0] if case.family else None,
        "family_pos_left": family_left[0],
        "family_neg_left": family_left[1],
        "family_pos_right": of_right(family_right[0]),
        "family_neg_right": of_right(family_right[1]),
        "consensus_depth_max": fgbio[0] if fgbio else None,
        "consensus_depth_min": fgbio[1] if fgbio else None,
        "consensus_error": fgbio[2] if fgbio else None,
        "gc": _gc(seqs, case.chrom, case.start, case.end),
        "gc_count": gc_count(seqs, case.chrom, case.start, case.end),
        "captured_repeat": False,  # no run on it is given a list of them
        "target_overlap_bp": overlap,
        "target_distance": distance,
        "reference_available": case.chrom in seqs,
    }
    return row


# --------------------------------------------------------------------------
# BAM
# --------------------------------------------------------------------------


def _qname(case: Case, i: int) -> str:
    if case.family and case.family[0] == "marianas":
        _, umi, ps1, ns1, ps2, ns2 = case.family
        first, second = case.start, case.end - case.right.ref_span
        if not case.r1_left:
            first, second = second, first
        # Marianas DuplexUMIBamToCollapsedFastqSecondPass.makeReadName layout, read 1 first;
        # positions 1-based, before the trim (see module docstring).
        return f"Marianas:{umi}:{case.chrom}:{first + 1}:{ps1}:{ns1}:{case.chrom}:{second + 1}:{ps2}:{ns2}"
    return f"truth{i}_{case.name}"


@dataclass
class TruthSample:
    directory: Path
    reference: Path
    bam: Path
    targets: Path
    truth: List[Dict]


def make_truth_sample(directory: Path, cases: Sequence[Case] = CASES) -> TruthSample:
    directory.mkdir(parents=True, exist_ok=True)
    reference = directory / "truth_ref.fa"
    seqs = make_truth_reference(reference)
    targets = directory / "truth_targets.bed"
    targets.write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in TARGETS))

    tid = {c.name: i for i, c in enumerate(CONTIGS)}
    unsorted = directory / "truth.unsorted.bam"
    rows: List[Dict] = []
    with pysam.AlignmentFile(str(unsorted), "wb", header=_header(CONTIGS)) as bam:
        for i, case in enumerate(cases):
            left_mate, right_mate = (
                replace(m, aligned=m.aligned - 2 * case.trim)
                for m in (case.left, case.right)
            )
            left = _build(left_mate, case.start + case.trim, False, seqs, case.chrom)
            right_start = case.end + case.past - case.trim - right_mate.ref_span
            right = _build(right_mate, right_start, True, seqs, case.chrom)
            tlen = case.length - 2 * case.trim
            name = _qname(case, i)
            rows.append({**_truth(case, left, right, seqs), "qname": name})
            mates = [(left, case.left, False), (right, case.right, True)]
            for built, spec, is_right in mates:
                if not spec.present:
                    continue
                other = right if not is_right else left
                if is_right:
                    flag = R2_REV if case.r1_left else R1_REV
                else:
                    flag = R1_FWD if case.r1_left else R2_FWD
                # A missing mate keeps its partner's flags and TLEN: the case is a
                # mate absent from the BAM or filtered out, not one unmapped.
                rec = pysam.AlignedSegment()
                rec.query_name = name
                rec.flag = flag
                rec.reference_id = tid[case.chrom]
                rec.reference_start = built.ref_start
                rec.mapping_quality = spec.mapq
                rec.cigartuples = built.cigar
                rec.query_sequence = built.seq
                rec.query_qualities = pysam.qualitystring_to_array(
                    chr(spec.qual + 33) * len(built.seq)
                )
                rec.next_reference_id = tid[case.chrom]
                rec.next_reference_start = other.ref_start
                rec.template_length = tlen if not is_right else -tlen
                rec.set_tag("NM", built.nm)
                rec.set_tag("AS", built.score)
                other_spec = case.right if not is_right else case.left
                if other_spec.present:
                    rec.set_tag("MQ", other_spec.mapq)
                    rec.set_tag("MC", _cigar_str(other.cigar))
                if case.family and case.family[0] == "fgbio":
                    is_read1 = is_right != case.r1_left
                    tags = case.family if is_read1 else case.family2 or case.family
                    _, umi, aD, bD, cD, cM, cE = tags
                    rec.set_tag("RX", umi)
                    rec.set_tag("aD", aD)
                    rec.set_tag("bD", bD)
                    rec.set_tag("cD", cD)
                    rec.set_tag("cM", cM)
                    rec.set_tag("cE", float(cE))
                if spec.sa:
                    rec.set_tag(
                        "SA", f"{case.chrom},{built.ref_start + 50_001},+,30M20S,60,0;"
                    )
                bam.write(rec)
                if spec.sa:
                    sup = pysam.AlignedSegment()
                    sup.query_name = name
                    sup.flag = (flag | 0x800) & ~0x2
                    sup.reference_id = tid[case.chrom]
                    sup.reference_start = built.ref_start + 50_000
                    sup.mapping_quality = 60
                    sup.cigartuples = [(0, 30), (5, 20)]
                    sup.query_sequence = built.seq[:30]
                    sup.query_qualities = pysam.qualitystring_to_array(
                        chr(QUAL + 33) * 30
                    )
                    sup.next_reference_id = tid[case.chrom]
                    sup.next_reference_start = other.ref_start
                    sup.template_length = 0
                    bam.write(sup)

    bam_path = directory / "truth.bam"
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)
    return TruthSample(directory, reference, bam_path, targets, rows)


# --------------------------------------------------------------------------
# Scoring an extraction against the truth
# --------------------------------------------------------------------------


def read_bed(path: Path) -> List[Tuple[str, int, int, Optional[float]]]:
    opener = gzip.open if path.read_bytes()[:2] == b"\x1f\x8b" else open
    out = []
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gc = float(f[3]) if len(f) > 3 and f[3] not in ("", "NA", "nan") else None
            out.append((f[0].removeprefix("chr"), int(f[1]), int(f[2]), gc))
    return out


def score_bed(truth: Sequence[Dict], bed: Path) -> Tuple[Dict[str, Dict], int]:
    """Per case, the gc of every row the truth has at its interval (``expected``)
    and of every row the BED has there (``emitted``): two each where two cases
    share the interval. And the number of rows at an interval the truth lacks."""
    emitted: Dict[Tuple[str, int, int], List[Optional[float]]] = {}
    for c, s, e, gc in read_bed(bed):
        emitted.setdefault((c, s, e), []).append(gc)
    expected: Dict[Tuple[str, int, int], List[Optional[float]]] = {}
    for t in truth:
        expected.setdefault((t["chrom"], t["start"], t["end"]), []).append(t["gc"])
    cases = {}
    for t in truth:
        k = (t["chrom"], t["start"], t["end"])
        cases[t["case"]] = {"expected": expected[k], "emitted": emitted.get(k, [])}
    return cases, sum(len(v) for k, v in emitted.items() if k not in expected)
