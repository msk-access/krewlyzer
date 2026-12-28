"""A fragment whose reads Marianas trimmed gives what the whole fragment gives, by every reader.

Marianas deletes 3 bases from both ends of each consensus read, so its reads place a fragment 3
bases inside its own ends. The same fragments are written three times: whole, trimmed under
Marianas's names, and trimmed under another caller's, which nothing says are trimmed.
"""

from __future__ import annotations

import gzip
import logging
import random
import re
from pathlib import Path
from typing import Dict

import pysam
import pytest

from krewlyzer import _core

from .synth import (
    Contig,
    FragmentSpec,
    make_reference,
    write_bam,
    write_factor_table,
)
from .truth import MARIANAS_TRIM

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

CONTIGS = (Contig("chr1", 60_000), Contig("chr2", 20_000), Contig("chr3", 5_000))
MARIANAS = "Marianas:ACG+TTA:1:101:2:1:1:168:1:2:"
#: Half of chr1, what the fragments of the first SNV lie on, and one that only the last 2 bases of a
#: fragment reach: the fragments off and on target are counted apart.
TARGETS = "chr1\t0\t30000\nchr3\t1000\t1500\nchr3\t4000\t5000\n"
#: Of region MDS. Only the first or the last 2 bases of a fragment reach the last two, and none is at
#: the start of chr1.
REGIONS = (
    ("chr1", 1_000, 60_000),
    ("chr2", 0, 20_000),
    ("chr3", 0, 5_000),
    ("chr1", 9_900, 10_002),
    ("chr1", 10_165, 10_300),
)
#: Those fragments, and two that a length limit of 100 to 300 keeps and drops only by their whole length.
AT_AN_EDGE = (
    FragmentSpec("chr3", 3_835, 167),
    FragmentSpec("chr1", 10_000, 167),
    FragmentSpec("chr1", 20_000, 100),
    FragmentSpec("chr1", 20_000, 303),
)
#: On chr3, 0-based: each is 25 bases inside the reads that cover it.
SNVS = (1_025, 2_025, 3_025)


@pytest.fixture(scope="module")
def reference(tmp_path_factory) -> Path:
    return make_reference(tmp_path_factory.mktemp("reference") / "ref.fa", CONTIGS)


@pytest.fixture(scope="module")
def bams(reference, tmp_path_factory) -> Dict[str, Path]:
    rng, fragments = random.Random(3), list(AT_AN_EDGE)
    for i in range(300):
        contig, length = rng.choice(CONTIGS[:2]), rng.randint(80, 400)
        start = rng.randint(10, contig.length - length - 10)
        fragments.append(
            FragmentSpec(contig.name, start, length, r1_reverse=i % 2 == 0)
        )
    for snv in SNVS:
        for length in (120, 167, 300, 303):
            fragments.append(FragmentSpec("chr3", snv - 25, length))
            fragments.append(FragmentSpec("chr3", snv + 25 - length, length))
        # Its size is its read's length.
        fragments.append(FragmentSpec("chr3", snv - 25, 200, no_tlen=True))
    folder = tmp_path_factory.mktemp("bams")

    def write(kind: str, **how) -> Path:
        return write_bam(folder / f"{kind}.bam", fragments, CONTIGS, reference, **how)

    return {
        "whole": write("whole"),
        "trimmed": write("trimmed", name=MARIANAS, trim=MARIANAS_TRIM),
        "renamed": write("renamed", trim=MARIANAS_TRIM),
    }


def extract(bam: Path, reference: Path, directory: Path):
    """The fragment BED, the motifs and the GC observations, off and on target."""
    bed, targets = directory / "fragments.bed.gz", directory / "targets.bed"
    targets.write_text(TARGETS)
    result = _core.extract_motif.process_bam_parallel(
        str(bam),
        str(reference),
        max_len=1000,
        output_bed_path=str(bed),
        output_motif_prefix="enable",
        targets=_core.Targets.read(targets),
        silent=True,
    )
    with gzip.open(bed, "rt") as fh:
        return fh.read(), result[:7]


def region_mds(bam: Path, reference: Path, directory: Path):
    """The exon and the gene table."""
    genes, targets, exon, gene = (
        directory / name for name in ("genes.bed", "targets.bed", "exon", "gene")
    )
    targets.write_text(TARGETS)
    genes.write_text(
        "".join(
            f"{c}\t{s}\t{e}\tGENE{i}\texon_01\n" for i, (c, s, e) in enumerate(REGIONS)
        )
    )
    _core.region_mds.run_region_mds(
        *map(str, (bam, reference, genes, exon, gene)),
        min_len=100,
        max_len=300,
        silent=True,
        targets=_core.Targets.read(targets),
    )
    return exon.read_text(), gene.read_text()


def mfsd(bam: Path, reference: Path, directory: Path):
    """The table and the sizes for the three SNVs, each fragment weighted by its length and GC."""
    vcf, targets, table = (
        directory / name for name in ("snvs.vcf", "targets.bed", "mfsd.tsv")
    )
    targets.write_text(TARGETS)
    with pysam.FastaFile(str(reference)) as fasta:
        refs = [fasta.fetch("chr3", snv, snv + 1).upper() for snv in SNVS]
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(
            f"chr3\t{snv + 1}\t.\t{ref}\t{'A' if ref != 'A' else 'C'}\t.\t.\t.\n"
            for snv, ref in zip(SNVS, refs)
        )
    )
    _core.mfsd.calculate_mfsd(
        str(bam),
        str(vcf),
        str(table),
        "vcf",
        map_quality=20,
        min_frag_len=50,  # the length of a read, and so of a fragment without a TLEN
        max_frag_len=300,
        output_distributions=True,
        reference_path=str(reference),
        correction_factors_path=str(write_factor_table(directory / "off.tsv")),
        correction_ontarget_path=str(write_factor_table(directory / "on.tsv", 2.0)),
        targets=_core.Targets.read(targets),
        silent=True,
    )
    sizes = table.with_suffix(".distributions.tsv").read_text().splitlines()
    return table.read_text(), sorted(sizes)  # they are written in no fixed order


@pytest.mark.parametrize("tool", [extract, region_mds, mfsd])
def test_a_fragment_marianas_trimmed_gives_the_tables_of_the_whole_one(
    tool, bams, reference, tmp_path
):
    tables = {}
    for kind, bam in bams.items():
        (tmp_path / kind).mkdir()
        tables[kind] = tool(bam, reference, tmp_path / kind)
    assert tables["trimmed"] == tables["whole"]
    # Under another caller's names nothing is put back.
    assert tables["renamed"] != tables["whole"]


@pytest.mark.parametrize("tool, missing", [(extract, 4), (region_mds, 1)])
def test_a_trimmed_end_without_a_motif_is_counted_in_a_warning(
    tool, missing, reference, tmp_path, caplog
):
    """Reads that lie 2 bases from a contig's start or end: it has no third base to put back, so the
    end has no motif. Nor has either end on a contig that the reference lacks. Region MDS counts what
    a region loses, and no region holds the fragment at the start of chr1."""
    contigs = (*CONTIGS, Contig("decoy", 2_000))
    fragments = [
        FragmentSpec("chr1", 2, 167),
        FragmentSpec("chr3", 4_831, 167, r1_reverse=True),
        FragmentSpec("chr3", 1_000, 167),
        FragmentSpec("decoy", 500, 167),
    ]
    wide = make_reference(tmp_path / "wide.fa", contigs)
    bam = write_bam(tmp_path / "in.bam", fragments, contigs, wide, name=MARIANAS)
    with caplog.at_level(logging.WARNING):
        tool(bam, reference, tmp_path)
    said = [m for m in caplog.messages if "Marianas" in m]
    assert len(said) == 1 and re.search(rf"\b{missing} fragment", said[0]), said
