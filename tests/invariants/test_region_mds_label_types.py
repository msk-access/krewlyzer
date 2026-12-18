"""Region-MDS label columns are strings, whatever their values look like.

Rust writes ``MDS.exon.tsv`` with ``chr`` stripped from every chromosome (``region_mds.rs``),
so the column holds ``1``..``22``, ``X``, ``Y``, ``M`` for every gene BED, prefixed or not.
Python read it back with pandas' type inference, which works in chunks (65,536 rows for this
eight-column table): on the WGS gene BED (210k exons) chunks covering chr1..chr20 came back
``int`` and the chunk holding chr21 onwards ``str``, and pyarrow refused the mixed column::

    Region-MDS failed: ("Could not convert '21' with type str: tried to convert to int64",
    'Conversion failed for column chrom with type object')

so ``region-mds`` on the default WGS gene BED, or any gene BED past one chunk, failed. A table
under one chunk did not fail but was typed by its contents: ``int64`` when every exon sat on a
numbered chromosome, string when an X row was present. A gene BED with numeric gene identifiers
likewise wrote ``gene`` as ``int64``, which the gene z-score, keyed on text, never matched.

The reader is the shared one (``output_utils.LABEL_COLUMNS``); these tests pin it on this route.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest
from krewlyzer.pon.provenance import MIN_PON_VERSION, format_version

from .synth import BASELINE, Contig, make_sample

pytestmark = pytest.mark.invariant

#: pandas' low_memory C parser infers a type per chunk of this many rows, for the
#: eight-column exon table (the same up to fifteen columns, fewer past that).
_CHUNK = 65_536

LABELS = ("gene", "name", "chrom", "strand")


def _string_columns(path: Path, columns) -> dict:
    """Arrow type of each label column, read from the file's schema, not through pandas."""
    schema = pq.read_schema(path)
    return {c: str(schema.field(c).type) for c in columns if c in schema.names}


def _gene_bed(path: Path, rows, length: int = 5) -> Path:
    """The 8-column WGS layout `make_assets` writes: chrom start end tx name gene exon strand."""
    with open(path, "w") as fh:
        for chrom, start, gene, exon in rows:
            fh.write(
                f"{chrom}\t{start}\t{start + length}\tENST{gene}\tNM_{gene}_{exon}\t"
                f"{gene}\t{exon}\t+\n"
            )
    return path


def _exon_pon(path: Path) -> Path:
    """A PON with gene and exon baselines, so both z-score readers run."""
    meta = {
        "table": "metadata",
        "schema_version": "1.0",
        "assay": "xs1",
        "n_samples": 21.0,
        "krewlyzer_version": format_version(MIN_PON_VERSION),
    }
    gene = {
        "table": "region_mds",
        "gene": "G0",
        "mds_mean": 0.9,
        "mds_std": 0.05,
        "mds_e1_mean": 0.9,
        "mds_e1_std": 0.06,
        "n_samples": 21,
    }
    exon = {
        "table": "region_mds_exon",
        "gene": "G0",
        "name": "G0:exon0",  # Rust names exons `{gene}:exon{n}`
        "mds_mean": 0.9,
        "mds_std": 0.05,
        "n_samples": 21,
    }
    pd.DataFrame([meta, gene, exon]).to_parquet(path)
    return path


def _run(sample, gene_bed: Path, out: Path, pon=None):
    from krewlyzer.region_mds import region_mds_stage

    return region_mds_stage(
        sample.bam,
        sample.reference,
        out,
        gene_bed=gene_bed,
        sample_name="S",
        pon_model=pon,
        skip_pon=pon is None,
        output_format="parquet",
        silent=True,
        target_regions=None,
        compress=False,
    )


@pytest.fixture(scope="module")
def wide_sample(tmp_path_factory):
    """A sample whose exon table spans more than one inference chunk, with the
    non-numeric chromosome only in the last one -- the WGS gene BED's shape."""
    root = tmp_path_factory.mktemp("wide")
    sample = make_sample(
        root / "in",
        BASELINE,
        contigs=(Contig("chr1", 800_000), Contig("chrX", 300_000)),
    )
    n_chr1 = _CHUNK + 4_464  # 70,000: one full chunk and part of a second
    rows = [("chr1", 1_000 + 10 * i, f"G{i // 10}", i % 10) for i in range(n_chr1)]
    rows += [("chrX", 1_000 + 10 * i, f"GX{i // 10}", i % 10) for i in range(200)]
    return sample, _gene_bed(root / "wide.genes.bed", rows), len(rows)


@pytest.mark.parametrize("with_pon", [False, True], ids=["skip_pon", "pon"])
def test_an_exon_table_past_one_inference_chunk_writes_parquet(
    tmp_path, wide_sample, with_pon
):
    sample, bed, n_rows = wide_sample
    out = tmp_path / "out"
    pon = _exon_pon(tmp_path / "r.pon.parquet") if with_pon else None

    n_regions, _, _ = _run(sample, bed, out, pon=pon)

    exon = out / "S.MDS.exon.parquet"
    assert n_regions == n_rows > _CHUNK
    assert _string_columns(exon, LABELS) == {c: "string" for c in LABELS}
    chroms = pd.read_parquet(exon, columns=["chrom"])["chrom"]
    assert sorted(chroms.unique()) == ["1", "X"]
    assert len(chroms) == n_rows
    if with_pon:  # the exon scorer wrote this table, not the plain conversion
        assert "mds_z" in pq.read_schema(exon).names


def test_a_table_on_numbered_chromosomes_keeps_chrom_a_string(tmp_path):
    """Under one chunk nothing fails; the column's type just followed its contents. On the
    synthetic chr1/chr2 sample `chrom` was int64, beside a string on any panel with an X.
    """
    sample = make_sample(tmp_path / "in", BASELINE)
    out = tmp_path / "out"
    _run(sample, sample.assets.genes, out)

    exon = out / "S.MDS.exon.parquet"
    assert _string_columns(exon, LABELS) == {c: "string" for c in LABELS}
    assert sorted(pd.read_parquet(exon)["chrom"].unique()) == ["1", "2"]


def test_numeric_gene_identifiers_stay_strings(tmp_path):
    """A gene BED keyed by numeric identifiers (Entrez-style) wrote `gene` as int64 in both
    tables, which a string-keyed PON baseline never matches."""
    sample = make_sample(tmp_path / "in", BASELINE)
    rows = [
        (chrom, 5_000 + 20_000 * e, str(1017 + gi), e)
        for gi, chrom in enumerate(("chr1", "chr2"))
        for e in range(4)
    ]
    # 2 kb exons, as `make_assets` lays down: a gene with no fragments has no gene row.
    bed = _gene_bed(tmp_path / "numeric.genes.bed", rows, length=2_000)
    out = tmp_path / "out"
    _run(sample, bed, out)

    assert _string_columns(out / "S.MDS.gene.parquet", ["gene"]) == {"gene": "string"}
    assert _string_columns(out / "S.MDS.exon.parquet", ["gene"]) == {"gene": "string"}
    genes = pd.read_parquet(out / "S.MDS.gene.parquet")["gene"]
    assert sorted(genes) == ["1017", "1018"]
