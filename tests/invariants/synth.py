"""Synthetic cfDNA inputs with known ground truth.

Builds a reference FASTA, paired-end BAMs whose fragment lengths **and mate
orientation** are exactly controlled, and the small BED assets the pipeline
needs -- so the invariant suite runs offline, with no Git LFS assets.

Two properties the previous generator lacked, both of which hid real bugs:

**Orientation.** It emitted R1 forward every time (flags 99/147). Flags 83/163
-- R1 on the reverse strand -- appear nowhere in this repository's tests. The
BED writer computes ``pos() + |tlen|``, which is only correct when R1 is the
leftmost mate, so a whole branch of the coordinate logic was unreachable by any
test. ``reverse_r1_fraction`` defaults to 0.5 for that reason.

**The BED writer itself.** It passed ``None`` for the BED path, so the fragment
writer never ran at all. :func:`write_truth_bed` gives the expected intervals so
a test can diff against what extraction actually emits.
"""

from __future__ import annotations

import hashlib
import json
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pysam

# Flag combinations for a proper FR pair. Named because the numbers are
# opaque and getting them wrong silently produces the orientation you were
# trying to avoid testing.
R1_FWD, R2_REV = 99, 147  # R1 leftmost, forward
R1_REV, R2_FWD = 83, 163  # R1 rightmost, reverse -- the untested case

DEFAULT_READ_LEN = 50

# The CG-repeat block make_reference lays down on the first contig.
CPG_BLOCK_START = 100_000
CPG_BLOCK_LEN = 20_000

#: The header of a panel's gene BED in the bundled layout (`data/genes/GRCh37/xs1.genes.bed.gz`):
#: a file without it is the WGS layout, in which the panel parser finds no gene.
PANEL_GENE_HEADER = (
    "#chrom\tstart\tend\tgene\tname\ttranscript_id\texon_number\tstrand"
    "\tis_e1\tis_alt_e1\tis_first_captured"
)


@dataclass(frozen=True)
class FragmentSpec:
    """One fragment, with the orientation of its R1 pinned."""

    chrom: str
    start: int
    length: int
    r1_reverse: bool = False
    xm: Optional[str] = (
        None  # Bismark methylation tag, on both mates: see `bisulfite_fragments`
    )
    no_tlen: bool = False  # both reads give a template length of 0

    @property
    def end(self) -> int:
        return self.start + self.length


@dataclass(frozen=True)
class Contig:
    name: str
    length: int


@dataclass(frozen=True)
class SynthProfile:
    """A recipe for one synthetic sample.

    Profiles exist so tests can assert that two *different* inputs produce two
    different outputs -- the check that would have caught the NRL degeneracy.
    """

    name: str
    n_fragments: int = 400
    # (mean, sd, weight) mixture of fragment lengths
    length_mixture: Sequence[Tuple[int, int, float]] = ((167, 25, 1.0),)
    reverse_r1_fraction: float = 0.5
    stereotyped_ends: bool = False
    """Place every fragment on the CpG block so all 5' end motifs are CGCG.

    Gives the motif-diversity direction test a contrast: a sample whose
    cutting is maximally stereotyped must score lower on MDS than one with
    varied ends, and MDS scored the wrong way round in the docs for a year.
    """
    seed: int = 0
    read_len: int = DEFAULT_READ_LEN


BASELINE = SynthProfile("baseline", seed=1)
SHORT_SHIFTED = SynthProfile("short_shifted", length_mixture=((120, 20, 1.0),), seed=2)
ULTRA_LONG_HEAVY = SynthProfile(
    "ultra_long_heavy",
    length_mixture=((167, 25, 0.6), (600, 80, 0.4)),
    seed=3,
)
# A matched pair: identical seed, so identical fragments, differing *only* in
# which mate carries the R1 flag. Any difference in output is then attributable
# to orientation and nothing else -- which is the whole point of the pair, and
# is lost the moment the seeds diverge.
_ORIENTATION_SEED = 4
ALL_FORWARD = SynthProfile(
    "all_forward", reverse_r1_fraction=0.0, seed=_ORIENTATION_SEED
)
ALL_REVERSE = SynthProfile(
    "all_reverse", reverse_r1_fraction=1.0, seed=_ORIENTATION_SEED
)
STEREOTYPED_ENDS = SynthProfile("stereotyped_ends", stereotyped_ends=True, seed=6)
#: Enough fragments for extract to fit a GC model on each half of the genome
#: (`MIN_FIT_FRAGMENTS_ON_TARGET`, 100,000). At BASELINE's 400 it fits none, and every "GC-corrected" table is uncorrected, so a
#: test of GC correction on BASELINE passes whether or not anything corrects.
GC_FIT = SynthProfile(
    "gc_fit", n_fragments=240_000, length_mixture=((171, 1, 1.0),), seed=11
)


def make_reference(path: Path, contigs: Sequence[Contig], seed: int = 7) -> Path:
    """Reproducible reference. A CpG-rich block at 100k-120k on the first
    contig gives UXM something to classify."""
    rng = random.Random(seed)
    with open(path, "w") as fh:
        for contig in contigs:
            fh.write(f">{contig.name}\n")
            bases = []
            for i in range(contig.length):
                if contig.name == contigs[0].name and 100_000 <= i < 120_000:
                    bases.append("CG"[i % 2])
                else:
                    bases.append(rng.choice("ACGT"))
            seq = "".join(bases)
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")
    pysam.faidx(str(path))
    return path


def make_fragments(
    profile: SynthProfile, contigs: Sequence[Contig]
) -> List[FragmentSpec]:
    rng = random.Random(profile.seed)
    weights = [w for _, _, w in profile.length_mixture]
    frags: List[FragmentSpec] = []

    for i in range(profile.n_fragments):
        mean, sd, _ = rng.choices(profile.length_mixture, weights=weights)[0]
        length = max(65, min(1000, int(round(rng.gauss(mean, sd)))))
        contig = contigs[0] if profile.stereotyped_ends else contigs[i % len(contigs)]
        if profile.stereotyped_ends:
            # make_reference lays a CG dinucleotide repeat over 100k-120k, so
            # every even offset in it starts with the same CGCG 4-mer. Odd
            # offsets would give GCGC -- also uniform, but mixing the two would
            # halve the stereotypy for no reason.
            start = CPG_BLOCK_START + 2 * ((i * 7) % ((CPG_BLOCK_LEN - length) // 2))
        else:
            # Spread fragments out so interval-overlap tests are unambiguous,
            # and keep clear of the contig ends.
            span = contig.length - length - 2000
            start = 1000 + (i * 997) % max(span, 1)
        frags.append(
            FragmentSpec(
                chrom=contig.name,
                start=start,
                length=length,
                r1_reverse=rng.random() < profile.reverse_r1_fraction,
            )
        )
    return frags


def _header(contigs: Sequence[Contig]) -> Dict:
    return {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c.name, "LN": c.length} for c in contigs],
    }


def write_bam(
    path: Path,
    fragments: Sequence[FragmentSpec],
    contigs: Sequence[Contig],
    reference: Path,
    read_len: int = DEFAULT_READ_LEN,
    name: str = "frag",
    trim: int = 0,
) -> Path:
    """Write a coordinate-sorted, indexed PE BAM.

    Both mates are emitted for every fragment. Which mate is R1 is decided by
    ``FragmentSpec.r1_reverse``; the fragment occupies the *same* interval
    either way, which is what makes the placement test meaningful.

    Each read is named ``name`` and its fragment's number. ``trim`` bases are missing from both
    ends of each, which is what Marianas does to its consensus reads.
    """
    unsorted = path.with_suffix(".unsorted.sam")
    with pysam.FastaFile(str(reference)) as fasta:
        sequence = {c.name: fasta.fetch(c.name).upper() for c in contigs}
    span = read_len - 2 * trim
    quality = "I" * span

    # As text, which samtools reads: a third of the time of a record object for each read.
    with open(unsorted, "w") as sam:
        sam.write(str(pysam.AlignmentHeader.from_dict(_header(contigs))))
        for i, frag in enumerate(fragments):
            length = 0 if frag.no_tlen else frag.length - 2 * trim
            left, right = frag.start + trim, frag.end - trim - span
            # The leftmost mate is R1 unless the spec says otherwise.
            if frag.r1_reverse:
                mates = [(right, left, R1_REV, -length), (left, right, R2_FWD, length)]
            else:
                mates = [(left, right, R1_FWD, length), (right, left, R2_REV, -length)]
            bases = sequence[frag.chrom]
            tag = "" if frag.xm is None else f"\tXM:Z:{frag.xm}"
            for start, mate, flag, tlen in mates:
                sam.write(
                    f"{name}{i}\t{flag}\t{frag.chrom}\t{start + 1}\t60\t{span}M\t=\t{mate + 1}\t"
                    f"{tlen}\t{bases[start : start + span]}\t{quality}{tag}\n"
                )

    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def write_gc_model(
    path: Path, base: float = 1.0, per_gc: float = 0.0, **provenance
) -> Path:
    """A GC model in extraction's layout that weighs a fragment ``base + per_gc * gc``, where ``gc``
    is its count of G and C bases without the outer 10 at each end: a weight then names both the
    model and the count it was looked up at. Its provenance is of no genome, but for ``provenance``.
    """
    shape = {"min_len": 40, "max_len": 1000, "trim_k": 10}
    share, source = 0.995, "0" * 64
    windows = np.arange(shape["min_len"], shape["max_len"] + 1) - 2 * shape["trim_k"]
    length = np.repeat(windows + 2 * shape["trim_k"], windows + 1)
    gc = np.concatenate([np.arange(window + 1) for window in windows])
    support = (
        f"lengths={shape['min_len']}..={shape['max_len']} trim_k={shape['trim_k']} "
        f"share={share} expected_sha256={source}\n" + "1" * len(gc)
    )
    metadata = {
        "provenance": {
            "genome": "synthetic",
            "reference_sha256": source,
            "territory_sha256": source,
            "support_sha256": hashlib.sha256(support.encode()).hexdigest(),
            "trim_k": shape["trim_k"],
            "gc_definition_version": 1,
            "fit_version": 2,
            "fit_config": {
                "bandwidth_length_bp": 5.0,
                "bandwidth_gc": 0.02,
                "cap": 10.0,
                "min_fragments": 100_000,
                "fragments_behind": 2512.0,
            },
            "krewlyzer_version": "synthetic",
            **provenance,
        },
        "qc": {
            "fragments": 100_000,
            "fragments_outside_lengths": 0,
            "fragments_without_key": 0,
            "clamped_weight_share": 0.0,
            "capped_weight_share": 0.0,
            "smoothing_bias_mean": None,
            "smoothing_bias_p95": None,
            "lengths_unobserved": 0,
            "widened_fragment_share": 0.0,
        },
        "shape": shape,
        "support_share": share,
        "support_expected_sha256": source,
    }
    columns = {
        "length": pa.array(length, pa.uint16()),
        "gc": pa.array(gc, pa.uint16()),
        "weight": pa.array(base + per_gc * gc, pa.float64()),
        "in_support": pa.array(np.ones(len(gc), bool)),
        "capped": pa.array(np.zeros(len(gc), bool)),
        "bandwidth_bp": pa.array(np.full(len(gc), 5.0)),
        "fragments_behind": pa.array(np.full(len(gc), 2512.0)),
    }
    schema = pa.schema(
        [pa.field(name, column.type, False) for name, column in columns.items()],
        {f"krewlyzer.gc_model.{k}": json.dumps(v) for k, v in metadata.items()},
    )
    pq.write_table(pa.table(columns, schema=schema), path)
    return path


def gc_models_cell(folder: Path, sample: str) -> str:
    """The metadata cell ``gc_models`` of a PON whose donors were corrected as ``sample`` is: with
    models known by the same as those beside its BED in ``folder``."""
    from krewlyzer import _core
    from krewlyzer.core.gc_assets import POPULATIONS, gc_model_path

    models = {p: gc_model_path(folder, sample, p) for p in POPULATIONS}
    return json.dumps(
        {
            population: _core.gc.gc_model_identity(path)
            for population, path in models.items()
            if path.exists()
        }
    )


def write_truth_bed(path: Path, fragments: Sequence[FragmentSpec]) -> Path:
    """The intervals extraction *should* emit: leftmost to rightmost base of
    the pair, 0-based half-open, independent of which mate is R1."""
    rows = sorted((f.chrom, f.start, f.end) for f in fragments)
    with open(path, "w") as fh:
        for chrom, start, end in rows:
            fh.write(f"{chrom}\t{start}\t{end}\n")
    return path


@dataclass
class AssetBundle:
    """Minimal BED assets on the synthetic contigs.

    Built rather than borrowed so the suite never reaches for
    ``src/krewlyzer/data`` -- those are Git LFS pointers in a fresh clone, and
    a test that silently needs them is a test that silently skips.
    """

    bins: Path
    arms: Path
    targets: Path
    genes: Path
    alu: Path
    anchors: Path
    regions: Path
    #: The blacklist every run-all and CLI test passes explicitly. Without one they take the
    #: bundled hg19 blacklist, whose first entry, chr1:0-750100, holds the whole synthetic
    #: chr1: half the sample was dropped, and every chr1 row compared zeros with zeros.
    blacklist: Path


#: The one window the synthetic blacklist excludes: inside chr1, clear of its ends.
BLACKLIST_WINDOW = ("chr1", 145_000, 155_000)


def make_assets(directory: Path, contigs: Sequence[Contig]) -> AssetBundle:
    directory.mkdir(parents=True, exist_ok=True)
    bin_size = 100_000

    bins = directory / "bins.bed"
    with open(bins, "w") as fh:
        for c in contigs:
            for start in range(0, c.length, bin_size):
                fh.write(f"{c.name}\t{start}\t{min(start + bin_size, c.length)}\n")

    arms = directory / "arms.bed"
    with open(arms, "w") as fh:
        for c in contigs:
            mid = c.length // 2
            fh.write(f"{c.name}\t0\t{mid}\t{c.name}p\n")
            fh.write(f"{c.name}\t{mid}\t{c.length}\t{c.name}q\n")

    targets = directory / "targets.bed"
    genes = directory / "genes.bed"
    with open(targets, "w") as ft, open(genes, "w") as fg:
        for gi, c in enumerate(contigs):
            for ei in range(4):
                start = 5_000 + ei * 20_000
                end = start + 2_000
                ft.write(f"{c.name}\t{start}\t{end}\n")
                # 8-column WGS-style gene BED so strand is present.
                strand = "+" if gi % 2 == 0 else "-"
                fg.write(
                    f"{c.name}\t{start}\t{end}\tENST{gi:05d}\tNM_{gi:05d}\t"
                    f"GENE{gi}\t{ei}\t{strand}\n"
                )

    # BED7, the bundled background's layout: `parse_alu_regions` skips a line without the
    # seventh (subfamily) column, so a BED6 here gave WPS_background no Alus and no rows.
    alu = directory / "alu.bed"
    with open(alu, "w") as fh:
        for c in contigs:
            for start in range(20_000, c.length - 5_000, 10_000):
                fh.write(f"{c.name}\t{start}\t{start + 300}\tAluY\t0\t+\tAluY\n")

    anchors = directory / "anchors.bed"
    with open(anchors, "w") as fh:
        for c in contigs:
            for i, start in enumerate(range(30_000, c.length - 5_000, 25_000)):
                kind = "TSS" if i % 2 == 0 else "CTCF"
                fh.write(f"{c.name}\t{start}\t{start + 1}\t{kind}\t0\t+\n")

    regions = directory / "regions.bed"
    with open(regions, "w") as fh:
        for c in contigs:
            for start in range(40_000, c.length - 5_000, 30_000):
                fh.write(f"{c.name}\t{start}\t{start + 2_000}\tTISSUE_A\n")

    blacklist = directory / "blacklist.bed"
    chrom, start, end = BLACKLIST_WINDOW
    with open(blacklist, "w") as fh:
        if any(c.name == chrom and c.length >= end for c in contigs):
            fh.write(f"{chrom}\t{start}\t{end}\tSYNTHETIC\n")

    return AssetBundle(
        bins=bins,
        arms=arms,
        targets=targets,
        genes=genes,
        alu=alu,
        anchors=anchors,
        regions=regions,
        blacklist=blacklist,
    )


@dataclass
class SynthSample:
    profile: SynthProfile
    directory: Path
    reference: Path
    bam: Path
    bisulfite_bam: Optional[Path]  # None without the UXM marker's contig
    truth_bed: Path
    fragments: List[FragmentSpec]
    contigs: List[Contig]
    assets: AssetBundle


DEFAULT_CONTIGS = (Contig("chr1", 300_000), Contig("chr2", 300_000))

#: The one marker of the bundled hg19 UXM markers (`Markers.U250.hg19.bed.gz`) inside the
#: synthetic contigs. UXM reads the bundled markers whatever the BAM, so its table carries data on
#: the synthetic sample only through fragments over this marker.
UXM_MARKER = ("chr2", 191_755, 192_358)


def bisulfite_fragments(contigs: Sequence[Contig]) -> List[FragmentSpec]:
    """Fragments over `UXM_MARKER`, two of each class: M (4/4 CpGs), U (0/4) and X (2/4).

    A bisulfite BAM is a separate assay from the sample's own BAM, as in the pipeline's
    `meth_bam`. No read of the main BAM is over a marker, and UXM refuses it. Placed on the
    marker's contig under the sample's spelling (`chr2` or `2`); none when the sample has no such
    contig.
    """
    chrom, start, end = UXM_MARKER
    key = chrom.removeprefix("chr")
    named = [
        c.name for c in contigs if c.name.removeprefix("chr") == key and c.length >= end
    ]
    if not named:
        return []
    return [
        FragmentSpec(named[0], start + 100 + 20 * i, 200, xm=xm)
        for i, xm in enumerate(["ZZZZ", "ZZZZ", "zzzz", "zzzz", "ZZzz", "ZZzz"])
    ]


def make_sample(
    directory: Path,
    profile: SynthProfile = BASELINE,
    contigs: Sequence[Contig] = DEFAULT_CONTIGS,
) -> SynthSample:
    directory.mkdir(parents=True, exist_ok=True)
    reference = make_reference(directory / "ref.fa", contigs)
    fragments = make_fragments(profile, contigs)
    bam = write_bam(
        directory / f"{profile.name}.bam",
        fragments,
        contigs,
        reference,
        read_len=profile.read_len,
    )
    methylated = bisulfite_fragments(contigs)
    bisulfite_bam = (
        write_bam(
            directory / f"{profile.name}.bisulfite.bam",
            methylated,
            contigs,
            reference,
            read_len=profile.read_len,
        )
        if methylated
        else None
    )
    truth = write_truth_bed(directory / f"{profile.name}.truth.bed", fragments)
    assets = make_assets(directory / "assets", contigs)
    return SynthSample(
        profile=profile,
        directory=directory,
        reference=reference,
        bam=bam,
        bisulfite_bam=bisulfite_bam,
        truth_bed=truth,
        fragments=list(fragments),
        contigs=list(contigs),
        assets=assets,
    )
