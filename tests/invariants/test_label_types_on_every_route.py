"""Label columns reach Parquet as text on the routes that convert a Rust table.

Each of these read its table back with pandas' type inference before writing the run's format.
``test_region_mds_label_types.py`` covers Region-MDS; the shared reader itself is covered in
``tests/unit/test_label_columns_read_as_text.py``.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest

from .pipeline import extract_to_bedgz
from .synth import BASELINE, Contig, make_sample

pytestmark = pytest.mark.invariant

#: pandas' C parser infers a type per chunk of rows: 32,768 at the width of FSC.regions (23
#: columns) and FSC.gene (17).
_CHUNK = 32_768


def _arrow_type(path: Path, column: str) -> str:
    return str(pq.read_schema(path).field(column).type)


def _fsc_bed(path: Path, rows, length: int) -> Path:
    """The layout `aggregate_by_gene` hands Rust: chrom start end gene name strand e1 alt_e1."""
    with open(path, "w") as fh:
        for chrom, start, gene, name in rows:
            fh.write(f"{chrom}\t{start}\t{start + length}\t{gene}\t{name}\t+\t.\t.\n")
    return path


@pytest.fixture(scope="module")
def fragments(tmp_path_factory):
    root = tmp_path_factory.mktemp("fsc_labels")
    sample = make_sample(
        root / "in",
        BASELINE,
        contigs=(Contig("chr1", 800_000), Contig("chrX", 300_000)),
    )
    return extract_to_bedgz(sample, root / "extract")


def test_fsc_regions_past_one_inference_chunk_write_parquet(fragments, tmp_path):
    """A gene BED on bare chromosome names, with X after a chunk of numbered rows: FSC keeps the
    BED's names, and the conversion to Parquet failed on the mixed column."""
    from krewlyzer.core.fsc_processor import aggregate_by_gene

    n_one = _CHUNK + 7_232  # 40,000
    rows = [
        ("1", 1_000 + 15 * i, f"G{i // 10}", f"G{i // 10}:{i}") for i in range(n_one)
    ]
    rows += [
        ("X", 1_000 + 15 * i, f"GX{i // 10}", f"GX{i // 10}:{i}") for i in range(100)
    ]
    bed = _fsc_bed(tmp_path / "genes.bed", rows, length=10)

    written = aggregate_by_gene(
        fragments,
        {},
        tmp_path / "S.FSC.regions",
        aggregate_by="region",
        gene_bed_path=bed,
        output_format="parquet",
    )

    assert written.name == "S.FSC.regions.parquet"
    for column in ("chrom", "gene", "region_name", "strand"):
        assert _arrow_type(written, column) == "string", column
    chroms = pd.read_parquet(written, columns=["chrom"])["chrom"]
    assert len(chroms) == len(rows)
    assert sorted(chroms.unique()) == ["1", "X"]


def test_fsc_gene_names_that_look_like_numbers_are_kept_as_written(fragments, tmp_path):
    """`01017` was written as the integer 1017, and its PON key no longer matched."""
    from krewlyzer.core.fsc_processor import aggregate_by_gene

    rows = [("chr1", 5_000 + 20_000 * e, "01017", f"01017:{e}") for e in range(4)]
    rows += [("chrX", 5_000 + 20_000 * e, "1018", f"1018:{e}") for e in range(4)]
    bed = _fsc_bed(tmp_path / "genes.bed", rows, length=2_000)

    written = aggregate_by_gene(
        fragments,
        {},
        tmp_path / "S.FSC.gene",
        aggregate_by="gene",
        gene_bed_path=bed,
        output_format="parquet",
    )

    assert _arrow_type(written, "gene") == "string"
    assert sorted(pd.read_parquet(written)["gene"]) == ["01017", "1018"]


def test_an_mds_sample_name_is_kept_as_written(tmp_path):
    """With both formats, the z-score append read the TSV back and rewrote the Parquet from it,
    so a sample called `01017` was recorded as 1017."""
    from types import SimpleNamespace

    from krewlyzer.core.sample_processor import extract_sample, write_motif_tables
    from krewlyzer.pon.model import MdsBaseline

    sample = make_sample(tmp_path / "in", BASELINE)
    extracted = extract_sample(
        input_path=sample.bam,
        reference=sample.reference,
        threads=1,
        target_regions=None,
        write_bed=False,
        output_dir=None,
        sample_name="01017",
        genome="hg19",
    )
    extracted = dataclasses.replace(extracted, sample_id="01017")
    pon = SimpleNamespace(
        mds_baseline=MdsBaseline(mds_mean=0.9, mds_std=0.05),
        mds_baseline_ontarget=None,
        breakpoint_motif_baseline=None,
        breakpoint_motif_baseline_ontarget=None,
    )

    _, outcomes = write_motif_tables(
        extracted, tmp_path, pon=pon, output_format="both", compress=False
    )

    assert outcomes["mds_z"].status == "ran"
    table = tmp_path / "01017.MDS.parquet"
    assert _arrow_type(table, "Sample") == "string"
    assert list(pd.read_parquet(table)["Sample"]) == ["01017"]
