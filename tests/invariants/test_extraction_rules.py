"""The extractor against its own rules, written a second time, on random BAMs.

``by_the_rules`` is a slow, plain extraction: pysam and Python, one read at a
time, nothing from ``_core`` but the chunk's size. The shipped extractor has to give the
same rows in the same order, the same motif and GC counts, and the same count of
how each fragment's two reads joined, for BAMs in which
everything a read can carry is drawn at random: clips, indels, flags, MAPQ, a
missing mate, a template length or mate position that is wrong, names used
twice, fragments over the chunk boundary, on a contig's first or last base, on a
contig shorter than a fragment or absent from the reference.

It states what extraction **does**, right or wrong; ``test_truth_baseline.py``
states where that is wrong. A change of rule changes ``by_the_rules`` in the same
commit, and a change that is meant to alter no rule leaves this file alone.
"""

from __future__ import annotations

import gzip
import math
import multiprocessing
import random
import resource
from collections import Counter, defaultdict
from copy import copy
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, Iterator, List, NamedTuple, Optional, Tuple

import pyarrow.parquet as pq
import pysam
import pytest

from krewlyzer import _core

from .synth import Contig, _header
from .truth import (
    ABSENT,
    CHUNK,
    CHUNK_CONTIG,
    MAIN,
    MARIANAS_TRIM,
    N_BLOCK,
    gc_count,
    make_truth_reference,
    revcomp,
)

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

MIN_MAPQ, MIN_LEN, MAX_LEN = 20, 65, 1000

#: Shorter than the longest fragment, so a fetch or a span can reach past both its ends.
SHORT = Contig("chr3", 700)
CONTIGS = (MAIN, CHUNK_CONTIG, SHORT, ABSENT)

#: Regions a fragment can miss, touch or cross: overlapping, nested, on the chunk boundary, on the
#: contig the reference lacks.
TARGETS = (
    ("chr1", 20_000, 20_200),
    ("chr1", 20_050, 20_100),
    ("chr1", 40_000, 40_200),
    ("chr2", CHUNK - 150, CHUNK - 50),
    ("chr2", CHUNK + 300, CHUNK + 400),
    ("chrZ", 5_000, 5_300),
)
BLACKLIST = (
    ("chr1", 20_600, 20_700),
    ("chr1", 20_620, 20_640),
    ("chr2", CHUNK - 500, CHUNK - 450),
    ("chrZ", 7_000, 7_100),
)


@dataclass(frozen=True)
class Settings:
    name: str
    require_proper_pair: bool = False
    skip_duplicates: bool = True
    kmer: int = 4
    targets: bool = True
    blacklist: bool = True
    prefix: str = "chr"  # how the region files name a contig
    names: str = ""  # what every read's name starts with


SETTINGS = (
    Settings("pipeline"),
    Settings("cli", require_proper_pair=True, targets=False, blacklist=False),
    Settings("duplicates_kept", skip_duplicates=False, kmer=5, targets=False),
    Settings("regions_without_chr", prefix=""),
    Settings("marianas", names="Marianas:"),
)


#: How a fragment's two reads joined: first those of the rows written, then of the fragments that
#: have no row, because a row is written from read 1 alone.
WRITTEN = ("pairs_agree", "pairs_disagree", "mate_absent", "mate_rejected")
JOINED = WRITTEN + ("first_absent", "first_rejected")


#: What is compared of the fragments file: what the BED holds, and the columns that the truth
#: sample's cases have alike. The truth sample has the others.
EXPORTED = (
    "chrom",
    "start",
    "end",
    "gc",
    "gc_count",
    "left_reverse",
    "right_reverse",
    "proper_pair",
    "is_duplicate",
)


def _counters() -> Tuple[Dict, Dict]:
    return Counter(), Counter()


@dataclass
class Extraction:
    """What an extraction gives. Each pair is (off-target, on-target)."""

    #: The BED's: contig, start, end, GC fraction, GC count.
    rows: List[Tuple[str, int, int, str, str]] = field(default_factory=list)
    #: The fragments file's, as the columns ``EXPORTED``.
    exported: List[Tuple] = field(default_factory=list)
    end_motifs: Tuple[Dict, Dict] = field(default_factory=_counters)
    bp_motifs: Tuple[Dict, Dict] = field(default_factory=_counters)
    gc: Tuple[Dict, Dict] = field(default_factory=_counters)
    count: int = 0
    counts: Dict[str, int] = field(default_factory=dict)


# --------------------------------------------------------------------------
# The random BAM
# --------------------------------------------------------------------------


def _length(rng: random.Random) -> int:
    if rng.random() < 0.1:  # either side of both limits
        return rng.choice((MIN_LEN - 1, MIN_LEN, MAX_LEN, MAX_LEN + 1))
    return rng.randint(40, 1_100)


def _place(rng: random.Random, length: int) -> Tuple[Contig, int, int]:
    """(contig, start, end) of a fragment, most of them where a rule can go wrong."""
    zone = rng.random()
    if zone < 0.30:
        contig, start = CHUNK_CONTIG, rng.randint(CHUNK - 1_200, CHUNK + 900)
    elif zone < 0.50:
        contig, start = MAIN, rng.randint(19_000, 21_000)
    elif zone < 0.60:  # one end exactly at a region's edge, or one base over it
        name, a, b = rng.choice(TARGETS + BLACKLIST)
        contig = next(c for c in CONTIGS if c.name == name)
        start = rng.choice((a - length, b)) + rng.choice((-1, 0, 1))
    elif zone < 0.68:  # many fragments sharing a start, some of them over the boundary
        contig, start = rng.choice(((MAIN, 90_000), (CHUNK_CONTIG, CHUNK - 60)))
    elif zone < 0.74:
        contig = rng.choice(CONTIGS)
        start = rng.choice((0, contig.length - length))
    elif zone < 0.80:
        contig, start = SHORT, rng.randint(0, SHORT.length)
    elif zone < 0.85:
        contig, start = ABSENT, rng.randint(4_000, 8_000)
    elif zone < 0.90:  # some of its bases unknown: none counted, some, or all
        a, b = N_BLOCK
        contig = MAIN
        start = rng.choice((a - length, b)) + rng.randint(-15, 15)
        if length < b - a and rng.random() < 0.2:
            start = rng.randint(a, b - length)
    else:
        contig, start = MAIN, rng.randint(0, MAIN.length)
    start = max(0, min(start, contig.length - length))
    return contig, start, min(start + length, contig.length)


def _cigar(rng: random.Random, span: int) -> List[Tuple[int, int]]:
    """A CIGAR over ``span`` reference bases: soft clips, one insertion, one deletion."""
    cigar = [(0, span)]
    if span > 10 and rng.random() < 0.1:
        a, gap = rng.randint(1, 4), rng.randint(1, 4)
        cigar = [(0, a), (2, gap), (0, span - a - gap)]
    elif span > 10 and rng.random() < 0.1:
        a = rng.randint(1, 4)
        cigar = [(0, a), (1, rng.randint(1, 4)), (0, span - a)]
    if rng.random() < 0.5:  # near the read's other end
        cigar.reverse()
    if rng.random() < 0.1:
        cigar.insert(0, (4, rng.randint(1, 8)))
    if rng.random() < 0.1:
        cigar.append((4, rng.randint(1, 8)))
    return cigar


def _reads(rng: random.Random, name: str) -> List[pysam.AlignedSegment]:
    """One fragment's reads: usually two that agree, often not."""
    contig, start, end = _place(rng, _length(rng))
    tid = CONTIGS.index(contig)
    length = end - start
    spans = [min(length, rng.randint(30, 60)) for _ in range(2)]
    if rng.random() < 0.01:  # fewer bases than the motif is long
        spans[rng.randrange(2)] = 3
    positions = (start, end - spans[1])
    first = rng.randrange(2)  # which read, left or right, is read 1
    proper = rng.random() < 0.9
    duplicate = rng.random() < 0.05
    missing = rng.randrange(2) if rng.random() < 0.1 else None

    reads = []
    for side in (0, 1):
        if side == missing:
            continue
        read = pysam.AlignedSegment()
        read.query_name = name
        read.reference_id = tid
        read.reference_start = positions[side]
        read.cigartuples = _cigar(rng, spans[side])
        bases = "ACGTN" if rng.random() < 0.05 else "ACGT"
        read.query_sequence = "".join(
            rng.choices(bases, k=sum(n for op, n in read.cigartuples if op != 2))
        )
        read.mapping_quality = rng.choice((60, 60, 60, 60, 60, 60, 0, 19, 20, 37))

        read.is_paired = True
        read.is_proper_pair = proper
        read.is_read1, read.is_read2 = side == first, side != first
        read.is_reverse = (side == 1) != (rng.random() < 0.05)
        read.is_duplicate = duplicate or rng.random() < 0.03
        read.is_qcfail = rng.random() < 0.02

        read.next_reference_id = tid
        read.next_reference_start = positions[1 - side]
        if rng.random() < 0.03:  # the mate's position is wrong
            moved = positions[1 - side] + rng.randint(-2_000, 2_000)
            read.next_reference_start = max(0, moved)
        elif rng.random() < 0.01:  # or its contig
            read.next_reference_id = (tid + 1) % len(CONTIGS)
        read.template_length = length if side == 0 else -length
        if rng.random() < 0.03:
            read.template_length += rng.randint(-30, 30)
        elif rng.random() < 0.02:
            read.template_length *= rng.choice((0, -1))
        reads.append(read)

        if rng.random() < 0.04:  # another record of this read, none of which counts
            other = copy(read)
            kind = rng.choice(("is_secondary", "is_supplementary", "is_unmapped"))
            setattr(other, kind, True)
            reads.append(other)
    return reads


def random_bam(
    directory: Path, seed: int, n_fragments: int = 4_000, names: str = ""
) -> Path:
    """A sorted, indexed BAM of ``n_fragments`` random fragments on ``CONTIGS``. Every read's name
    starts with ``names``; nothing else depends on it."""
    rng = random.Random(seed)
    unsorted, path = directory / "unsorted.bam", directory / f"seed{seed}.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=_header(CONTIGS)) as bam:
        name = ""
        for i in range(n_fragments):
            if i == 0 or rng.random() >= 0.01:  # 1% share the name before them
                name = f"{names}fragment{i}"
            for read in _reads(rng, name):
                bam.write(read)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


# --------------------------------------------------------------------------
# Today's rules
# --------------------------------------------------------------------------


def _hits(regions, contig: str, start: int, end: int) -> bool:
    return any(c == contig and start < b and end > a for c, a, b in regions)


class _Read(NamedTuple):
    """What joining asks of a read."""

    is_read1: bool
    position: int  # in the BAM
    start: int
    end: int
    fragment: Tuple[int, int]  # as this read alone places it
    passes: bool
    blacklisted: bool
    is_left: bool  # by its template length
    is_reverse: bool
    flags: Tuple[bool, bool]  # proper pair, duplicate


def _fragments(reads: List[_Read]) -> Iterator[Dict[bool, _Read]]:
    """One name's reads, in the BAM's order, as fragments: ``{is read 1: read}``. A read joins the
    one before it if that one is not joined yet, has the other role, and starts within the longest
    fragment."""
    waiting = None
    for read in reads:
        if waiting is None:
            waiting = read
        elif (
            waiting.is_read1 != read.is_read1
            and read.position - waiting.position <= MAX_LEN
        ):
            yield {waiting.is_read1: waiting, read.is_read1: read}
            waiting = None
        else:
            yield {waiting.is_read1: waiting}
            waiting = read
    if waiting is not None:
        yield {waiting.is_read1: waiting}


def _how_joined(first: Optional[_Read], second: Optional[_Read]) -> Optional[str]:
    if first is not None and first.passes:
        if first.blacklisted:
            return None
        if second is None:
            return "mate_absent"
        if not second.passes:
            return "mate_rejected"
        outermost = min(first.start, second.start), max(first.end, second.end)
        return "pairs_agree" if outermost == first.fragment else "pairs_disagree"
    if second is not None and second.passes and not second.blacklisted:
        return "first_absent" if first is None else "first_rejected"
    return None


def _exported(first: _Read, second: Optional[_Read]) -> Tuple:
    """Whether the left and the right read are reverse, and read 1's flags."""
    reverse = first.is_reverse, second.is_reverse if second is not None else None
    return (*(reverse if first.is_left else reverse[::-1]), *first.flags)


def by_the_rules(bam: Path, seqs: Dict[str, str], settings: Settings) -> Extraction:
    """What the extractor should give, one read at a time in the BAM's order."""
    out = Extraction()
    n_absent = n_restored = n_from_reference = 0
    context = math.ceil(settings.kmer / 2)
    rows: Dict[str, List[Tuple[int, int, Optional[str], Optional[int], _Read]]] = {
        c.name: [] for c in CONTIGS
    }
    named: Dict[Tuple[str, int, str], List[_Read]] = defaultdict(list)
    with pysam.AlignmentFile(str(bam)) as handle:
        for read in handle.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.is_qcfail:
                continue

            # The fragment is this read's outer end and the aligner's template length.
            length = abs(read.template_length)
            contig = read.reference_name
            first, last = read.reference_start, read.reference_end
            if read.template_length >= 0:
                start, end = first, first + length
            else:
                start, end = max(0, last - length), last

            # Marianas deleted 3 bases from both ends of every read it wrote. The fragment, and the
            # read, reach that much further, as far as the contig goes.
            trimmed = read.query_name.startswith("Marianas:")
            cut_short = (
                False  # whether the contig ends before the end this read was read from
            )
            if trimmed:
                size = handle.get_reference_length(contig)
                before = min(MARIANAS_TRIM, start)
                after = min(MARIANAS_TRIM, max(0, size - end))
                start, end, length = (
                    start - before,
                    end + after,
                    length + before + after,
                )
                cut_short = (
                    last + MARIANAS_TRIM > size
                    if read.is_reverse
                    else first < MARIANAS_TRIM
                )
                first = max(0, first - MARIANAS_TRIM)
                last = min(size, last + MARIANAS_TRIM)
            if not MIN_LEN <= length <= MAX_LEN:
                continue
            passes = (
                read.mapping_quality >= MIN_MAPQ
                and not (settings.skip_duplicates and read.is_duplicate)
                and (read.is_proper_pair or not settings.require_proper_pair)
            )
            blacklisted = settings.blacklist and _hits(BLACKLIST, contig, start, end)

            # Two reads are joined only inside one chunk: the one that holds the leftmost of a
            # read's own start and the one it reports for its mate, if that is near enough.
            owner, mate = read.reference_start, read.next_reference_start
            if mate >= 0 and abs(mate - owner) <= MAX_LEN:
                owner = min(owner, mate)
            this = _Read(
                read.is_read1,
                read.reference_start,
                first,
                last,
                (start, end),
                passes,
                blacklisted,
                read.template_length >= 0,
                read.is_reverse,
                (read.is_proper_pair, read.is_duplicate),
            )
            named[contig, owner // CHUNK, read.query_name].append(this)
            if blacklisted or not passes:
                continue
            on = int(settings.targets and _hits(TARGETS, contig, start, end))
            seq: Optional[str] = seqs.get(contig)

            # One row, one count and one GC observation per fragment, from read 1.
            if read.is_read1:
                out.count += 1
                n_restored += trimmed
                gc = None
                if seq is None:
                    n_absent += 1
                else:
                    insert = seq[start:end]
                    acgt = sum(insert.count(b) for b in "ACGT")
                    if acgt:
                        gc = (insert.count("G") + insert.count("C")) / acgt
                    length_bin = min(max(length - 60, 0) // 5, 67)
                    out.gc[on][length_bin, math.floor((gc or 0.0) * 100 + 0.5)] += 1
                shown = None if gc is None else f"{gc:.4f}"
                counted = gc_count(seqs, contig, start, end)
                rows[contig].append((start, end, shown, counted, this))

            # One end motif and one breakpoint motif per read, from its 5' end. A trimmed read no
            # longer holds the fragment's end: there the reference says what it was.
            bases = read.query_sequence
            if trimmed:
                bases = "" if cut_short or seq is None else seq[first:last]
            if len(bases) < settings.kmer:
                continue
            if read.is_reverse:
                motif = revcomp(bases[-settings.kmer :])
            else:
                motif = bases[: settings.kmer]
            out.end_motifs[on][motif] += 1
            # Of the motifs the tables keep: one with an N is in none.
            n_from_reference += trimmed and set(motif) <= set("ACGT")
            if seq is None:
                continue
            if read.is_reverse:
                at = last
                breakpoint_motif = motif[:context] + seq[at : at + context]
            else:
                at = first
                # Nothing lies before a contig's first base; that base is taken instead.
                before = seq[max(0, at - context) : at] or seq[0]
                breakpoint_motif = before + motif[:context]
            out.bp_motifs[on][breakpoint_motif] += 1

    fragments = [f for reads in named.values() for f in _fragments(reads)]
    second = {id(f[True]): f.get(False) for f in fragments if True in f}
    for contig in CONTIGS:  # the header's order; by start, ties in the BAM's order
        for start, end, shown, counted, first in sorted(
            rows[contig.name], key=lambda row: row[0]
        ):
            in_bed = "." if counted is None else str(counted)
            out.rows.append((contig.name, start, end, shown or "NA", in_bed))
            out.exported.append(
                (contig.name.removeprefix("chr"), start, end, shown, counted)
                + _exported(first, second[id(first)])
            )
    joined = Counter(_how_joined(f.get(True), f.get(False)) for f in fragments)
    out.counts = {how: joined[how] for how in JOINED}
    out.counts.update(
        fragments_on_missing_contig=n_absent,
        gc_fetch_failed=0,
        ends_restored=n_restored,
        end_motifs_from_reference=n_from_reference,
    )
    return out


# --------------------------------------------------------------------------
# The shipped extractor
# --------------------------------------------------------------------------


def _write_regions(path: Path, regions, prefix: str) -> str:
    path.write_text(
        "".join(f"{prefix}{c.removeprefix('chr')}\t{a}\t{b}\n" for c, a, b in regions)
    )
    return str(path)


BED, EXPORT = "fragments.bed.gz", "fragments.parquet"


def extracted(
    bam: Path,
    reference: Path,
    settings: Settings,
    directory: Path,
    threads: int = 1,
    export: bool = True,
) -> Extraction:
    bed = directory / BED
    targets = blacklist = None
    if settings.targets:
        targets = _write_regions(directory / "targets.bed", TARGETS, settings.prefix)
    if settings.blacklist:
        blacklist = _write_regions(
            directory / "blacklist.bed", BLACKLIST, settings.prefix
        )
    count, end, bp, gc, end_on, bp_on, gc_on, counts, *_ = (
        _core.extract_motif.process_bam_parallel(
            str(bam),
            str(reference),
            MIN_MAPQ,
            MIN_LEN,
            MAX_LEN,
            settings.kmer,
            threads,
            str(bed),
            "enable",  # count motifs
            _core.Blacklist.read(blacklist) if blacklist else None,
            _core.Targets.read(targets) if targets else None,
            settings.skip_duplicates,
            settings.require_proper_pair,
            True,  # silent
            output_fragments_path=str(directory / EXPORT) if export else None,
            fragments_settings={},
        )
    )
    rows = []
    with gzip.open(bed, "rt") as fh:
        for line in fh:
            contig, a, b, gc_text, counted = line.rstrip("\n").split("\t")
            rows.append((contig, int(a), int(b), gc_text, counted))
    exported = []
    if export:
        for row in pq.read_table(
            directory / EXPORT, columns=list(EXPORTED)
        ).to_pylist():
            shown = None if row["gc"] is None else f"{row['gc']:.4f}"
            exported.append(tuple({**row, "gc": shown}[name] for name in EXPORTED))
    return Extraction(
        rows, exported, (end, end_on), (bp, bp_on), (gc, gc_on), count, counts
    )


# --------------------------------------------------------------------------
# The comparison
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def reference(tmp_path_factory) -> Tuple[Path, Dict[str, str]]:
    """The truth's reference with one more contig, ``SHORT``."""
    path = tmp_path_factory.mktemp("reference") / "ref.fa"
    seqs = make_truth_reference(path)
    seqs[SHORT.name] = "".join(random.Random(5).choices("ACGT", k=SHORT.length))
    with open(path, "a") as fh:
        fh.write(f">{SHORT.name}\n{seqs[SHORT.name]}\n")
    pysam.faidx(str(path))
    return path, seqs


@pytest.fixture(scope="module", params=[1, 2, 3], ids="seed{}".format)
def bams(request, tmp_path_factory) -> Dict[str, Path]:
    """By what its read names start with."""
    return {
        names: random_bam(tmp_path_factory.mktemp("bam"), request.param, names=names)
        for names in {s.names for s in SETTINGS}
    }


@pytest.mark.parametrize("settings", SETTINGS, ids=lambda s: s.name)
def test_extraction_does_what_its_rules_say(settings, bams, reference, tmp_path):
    fasta, seqs = reference
    bam = bams[settings.names]
    want = by_the_rules(bam, seqs, settings)
    assert len(want.rows) > 500, "the random BAM holds too few usable fragments"
    assert min(want.counts[how] for how in JOINED) > 0, "it lacks a way to join"
    assert sum(want.counts[how] for how in WRITTEN) == len(want.rows)
    # An unknown base inside the counted part voids the count, not the fraction; one in the outer
    # bases voids neither; and where the reference says nothing there is neither.
    unknown = Counter((row[3] == "NA", row[4] == ".") for row in want.rows)
    assert (
        min(unknown[False, True], unknown[True, True]) > 0 and not unknown[True, False]
    )
    a, b = N_BLOCK
    assert any(
        row[0] == MAIN.name and row[1] < b and row[2] > a and row[4] != "."
        for row in want.rows
    ), "no fragment has an unknown base in its outer bases alone"
    assert extracted(bam, fasta, settings, tmp_path) == want

    # Without the export: nothing else changes.
    alone = tmp_path / "alone"
    alone.mkdir()
    got = extracted(bam, fasta, settings, alone, export=False)
    assert replace(got, exported=want.exported) == want
    assert (alone / BED).read_bytes() == (tmp_path / BED).read_bytes()
    assert not (alone / EXPORT).exists()


def _apart(function, *args):
    """``function(*args)`` in a process of its own, killed after a minute: the extractor's threads
    are made once per process, and a pass that hangs must not hold the suite."""
    with multiprocessing.get_context("spawn").Pool(1) as pool:
        return pool.apply_async(function, args).get(timeout=60)


def test_threads_change_nothing(bams, reference, tmp_path):
    """On several threads the chunks finish in any order."""
    fasta, _ = reference
    settings, apart = SETTINGS[0], tmp_path / "apart"
    bam = bams[settings.names]
    apart.mkdir()
    several = _apart(extracted, bam, fasta, settings, apart, 8)
    assert several == extracted(bam, fasta, settings, tmp_path)
    assert (apart / EXPORT).read_bytes() == (tmp_path / EXPORT).read_bytes()


def test_a_region_read_from_max_len_before_it_misses_no_fragment(
    bams, reference, tmp_path
):
    """The documented way to read a region ``[a, b)`` of the fragments file: rows are sorted by
    ``start``, and a fragment that reaches into the region starts at most ``max_len`` before it.
    """
    fasta, _ = reference
    extracted(bams[""], fasta, SETTINGS[0], tmp_path)
    path = tmp_path / EXPORT
    max_len = int(pq.read_metadata(path).metadata[b"max_len"])
    everything = pq.read_table(path).to_pylist()
    rng = random.Random(0)
    n_found = 0
    for _ in range(50):
        contig, a, _ = _place(rng, 100)
        b, chrom = a + rng.randint(1, 500), contig.name.removeprefix("chr")
        read = pq.read_table(
            path,
            filters=[
                ("chrom", "==", chrom),
                ("start", ">=", max(0, a - max_len)),
                ("start", "<", b),
            ],
        ).to_pylist()
        found = [row for row in read if row["end"] > a]
        assert found == [
            row
            for row in everything
            if row["chrom"] == chrom and row["start"] < b and row["end"] > a
        ]
        n_found += len(found)
    assert n_found > 500, "the regions hold too few fragments"


def test_rows_of_many_contigs_can_be_sorted_together(tmp_path):
    """A GRCh38 BAM can have hundreds of contigs. Each row group has its own list of contig names,
    and pyarrow puts them into one when it sorts, copies or joins rows."""
    contigs = [Contig(f"chr{i}", 1_000) for i in range(300)]
    bam, fasta = tmp_path / "contigs.bam", tmp_path / "contigs.fa"
    fasta.write_text("".join(f">{c.name}\n{'A' * c.length}\n" for c in contigs))
    pysam.faidx(str(fasta))
    with pysam.AlignmentFile(str(bam), "wb", header=_header(contigs)) as out:
        for tid, contig in enumerate(contigs):
            read = pysam.AlignedSegment()
            read.query_name, read.flag = contig.name, 0x1 | 0x40  # read 1 of a pair
            read.reference_id, read.reference_start = tid, tid
            read.query_sequence, read.cigartuples = "A" * 50, [(0, 50)]
            read.mapping_quality, read.template_length = 60, 167
            out.write(read)
    pysam.index(str(bam))

    extracted(bam, fasta, SETTINGS[0], tmp_path)
    last_first = pq.read_table(tmp_path / EXPORT).sort_by([("start", "descending")])
    assert last_first["chrom"].to_pylist() == [str(i) for i in range(299, -1, -1)]


def _the_error_on_a_full_disk(*args) -> Tuple[str, str]:
    resource.setrlimit(resource.RLIMIT_FSIZE, (2_000, 2_000))
    try:
        extracted(*args)
    except Exception as error:
        return type(error).__name__, str(error)
    return "", "no error"


@pytest.mark.parametrize(
    "n_fragments, export, named",
    [(16_000, False, BED), (1_000, False, BED), (50, True, EXPORT)],
    ids=["bed-while-reading", "bed-on-closing", "export"],
)
def test_a_file_that_cannot_be_written_is_an_error(
    n_fragments, export, named, reference, tmp_path
):
    """The disk fills with the first contig's rows, while the others are still being read, or
    only as the file is closed: until then a small BED is held in memory. 50 fragments' BED fits,
    and their fragments file does not."""
    fasta, _ = reference
    bam = random_bam(tmp_path, seed=4, n_fragments=n_fragments)
    kind, message = _apart(
        _the_error_on_a_full_disk, bam, fasta, SETTINGS[0], tmp_path, 1, export
    )
    assert kind == "OSError"
    # Named by its name alone: its folders are named for the sample.
    assert f"{named} cannot be written" in message
    assert str(tmp_path) not in message
    for name in (BED, EXPORT):
        assert not (tmp_path / name).exists(), f"{name} holds part of the sample"
