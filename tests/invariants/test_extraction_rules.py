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
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, List, NamedTuple, Optional, Tuple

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
    make_truth_reference,
    revcomp,
)

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

MIN_MAPQ, MIN_LEN, MAX_LEN = 20, 65, 1000

#: Shorter than the longest fragment, so a fetch or a span can reach past both its ends.
SHORT = Contig("chr3", 700)
CONTIGS = (MAIN, CHUNK_CONTIG, SHORT, ABSENT)

#: Regions a fragment can miss, touch or cross: overlapping, nested, on the chunk boundary, on the
#: contig the reference lacks. The blacklist also has a zero-length entry, which it accepts.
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
    ("chr1", 19_300, 19_300),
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


def _counters() -> Tuple[Dict, Dict]:
    return Counter(), Counter()


@dataclass
class Extraction:
    """What an extraction gives. Each pair is (off-target, on-target)."""

    rows: List[Tuple[str, int, int, str]] = field(default_factory=list)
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


def by_the_rules(bam: Path, seqs: Dict[str, str], settings: Settings) -> Extraction:
    """What the extractor should give, one read at a time in the BAM's order."""
    out = Extraction()
    n_absent = n_restored = n_from_reference = 0
    context = math.ceil(settings.kmer / 2)
    rows: Dict[str, List[Tuple[str, int, int, str]]] = {c.name: [] for c in CONTIGS}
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
            named[contig, owner // CHUNK, read.query_name].append(
                _Read(
                    read.is_read1,
                    read.reference_start,
                    first,
                    last,
                    (start, end),
                    passes,
                    blacklisted,
                )
            )
            if blacklisted or not passes:
                continue
            on = int(settings.targets and _hits(TARGETS, contig, start, end))
            seq: Optional[str] = seqs.get(contig)

            # One row, one count and one GC observation per fragment, from read 1.
            if read.is_read1:
                out.count += 1
                n_restored += trimmed
                gc = 0.0
                if seq is None:
                    n_absent += 1
                else:
                    insert = seq[start:end]
                    acgt = sum(insert.count(b) for b in "ACGT")
                    if acgt:
                        gc = (insert.count("G") + insert.count("C")) / acgt
                    length_bin = min(max(length - 60, 0) // 5, 67)
                    out.gc[on][length_bin, math.floor(gc * 100 + 0.5)] += 1
                rows[contig].append((contig, start, end, f"{gc:.4f}"))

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

    for contig in CONTIGS:  # the header's order; by start, ties in the BAM's order
        out.rows += sorted(rows[contig.name], key=lambda row: row[1])
    joined = Counter(
        _how_joined(fragment.get(True), fragment.get(False))
        for reads in named.values()
        for fragment in _fragments(reads)
    )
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


def extracted(
    bam: Path, reference: Path, settings: Settings, directory: Path, threads: int = 1
) -> Extraction:
    bed = directory / "fragments.bed.gz"
    targets = blacklist = None
    if settings.targets:
        targets = _write_regions(directory / "targets.bed", TARGETS, settings.prefix)
    if settings.blacklist:
        blacklist = _write_regions(
            directory / "blacklist.bed", BLACKLIST, settings.prefix
        )
    count, end, bp, gc, end_on, bp_on, gc_on, counts, _ = (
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
            blacklist,
            _core.Targets.read(targets) if targets else None,
            settings.skip_duplicates,
            settings.require_proper_pair,
            True,  # silent
        )
    )
    rows = []
    with gzip.open(bed, "rt") as fh:
        for line in fh:
            contig, a, b, gc_text = line.rstrip("\n").split("\t")
            rows.append((contig, int(a), int(b), gc_text))
    return Extraction(rows, (end, end_on), (bp, bp_on), (gc, gc_on), count, counts)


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
    assert extracted(bam, fasta, settings, tmp_path) == want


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


def _the_error_on_a_full_disk(*args) -> Tuple[str, str]:
    resource.setrlimit(resource.RLIMIT_FSIZE, (2_000, 2_000))
    try:
        extracted(*args)
    except Exception as error:
        return type(error).__name__, str(error)
    return "", "no error"


@pytest.mark.parametrize(
    "n_fragments", [16_000, 1_000], ids=["while-reading", "on-closing"]
)
def test_a_bed_that_cannot_be_written_is_an_error(n_fragments, reference, tmp_path):
    """The disk fills with the first contig's rows, while the others are still being read, or
    only as the file is closed: until then a small BED is held in memory."""
    fasta, _ = reference
    bam = random_bam(tmp_path, seed=4, n_fragments=n_fragments)
    kind, message = _apart(_the_error_on_a_full_disk, bam, fasta, SETTINGS[0], tmp_path)
    assert kind == "OSError"
    # Named by its name alone: its folders are named for the sample.
    assert "fragments.bed.gz cannot be written" in message
    assert str(tmp_path) not in message
    assert not (tmp_path / "fragments.bed.gz").exists(), "it holds part of the sample"
