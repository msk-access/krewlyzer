"""A fragment whose reads Marianas trimmed gives what the whole fragment gives, by every reader.

Marianas deletes 3 bases from both ends of each consensus read, so its reads place a fragment 3
bases inside its own ends. The same fragments are written three times: whole, trimmed under
Marianas's names, and trimmed under another caller's, which nothing says are trimmed.
"""

from __future__ import annotations

import gzip
import random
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
#: Half of chr1, and what the fragments of the first SNV lie on: the fragments off and on target are
#: counted apart.
TARGETS = "chr1\t0\t30000\nchr3\t1000\t1500\n"
#: On chr3, 0-based: each is 25 bases inside the reads that cover it.
SNVS = (1_025, 2_025, 3_025)


@pytest.fixture(scope="module")
def reference(tmp_path_factory) -> Path:
    return make_reference(tmp_path_factory.mktemp("reference") / "ref.fa", CONTIGS)


@pytest.fixture(scope="module")
def bams(reference, tmp_path_factory) -> Dict[str, Path]:
    rng, fragments = random.Random(3), []
    for i in range(300):
        contig, length = rng.choice(CONTIGS[:2]), rng.randint(80, 400)
        start = rng.randint(10, contig.length - length - 10)
        fragments.append(
            FragmentSpec(contig.name, start, length, r1_reverse=i % 2 == 0)
        )
    for snv in SNVS:
        for length in (120, 167, 300):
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
        target_regions_path=str(targets),
        silent=True,
    )
    with gzip.open(bed, "rt") as fh:
        return fh.read(), result[:7]


def region_mds(bam: Path, reference: Path, directory: Path):
    """The exon and the gene table, over a region for each contig."""
    genes, exon, gene = (directory / name for name in ("genes.bed", "exon", "gene"))
    genes.write_text(
        "".join(f"{c.name}\t0\t{c.length}\tGENE{c.name}\texon_01\n" for c in CONTIGS)
    )
    _core.region_mds.run_region_mds(
        *map(str, (bam, reference, genes, exon, gene)),
        max_len=1000,
        silent=True,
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
        min_frag_len=40,
        max_frag_len=1000,
        output_distributions=True,
        reference_path=str(reference),
        correction_factors_path=str(write_factor_table(directory / "off.tsv")),
        correction_ontarget_path=str(write_factor_table(directory / "on.tsv", 2.0)),
        target_regions_path=str(targets),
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
