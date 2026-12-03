"""Label columns come back from every read as the text that was written.

Every table krewlyzer converts or aggregates is read back with pandas, which types a column by
its contents, and pyarrow then writes whatever pandas chose. For a column of names that went
wrong three ways:

- **A crash.** The C parser infers a type per chunk of rows (131,072 for the seven-column mFSD
  distributions, 32,768 for FSC.regions). A chromosome column holding ``1``..``20`` in one chunk and
  ``21``, ``X`` in the next comes back as a mix of int and str, and pyarrow refuses it:
  ``Could not convert '21' with type str: tried to convert to int64``.
- **A schema that depends on the data.** A small table on numbered chromosomes only wrote
  ``chrom`` as int64, beside a string wherever an X row was present.
- **Changed values.** A gene called ``01017`` read back as ``1017``, so its PON key no longer
  matched the sample's.

The shared reader now reads the columns in ``output_utils.LABEL_COLUMNS`` as text, from a TSV
and from a Parquet an earlier version wrote, and every TSV read in ``src/krewlyzer`` goes
through it. Parquet that Rust writes directly (WPS) is still read as it is; its name columns
are text already.

Every table is written with those columns as text, an empty one included, and a write that
would store a name as a number stops with ``NamesStoredAsNumbersError``.
"""

from __future__ import annotations

import ast
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

from krewlyzer.core.output_utils import (
    NamesStoredAsNumbersError,
    read_exact_table,
    read_table,
    write_table,
)

pytestmark = pytest.mark.unit

SRC = Path(__file__).resolve().parents[2] / "src" / "krewlyzer"

#: Values that pandas would type as numbers, and the text they must stay.
NUMERIC_LOOKING = ["01017", "1", "2"]
TEXT = ["TP53", "X", "chrY"]


def _tsv(path: Path, frame: pd.DataFrame) -> Path:
    frame.to_csv(path, sep="\t", index=False)
    return path


def _arrow_type(path: Path, column: str) -> str:
    return str(pq.read_schema(path).field(column).type)


# ---------------------------------------------------------------------------
# The shared reader
# ---------------------------------------------------------------------------


def _readers():
    from krewlyzer.core.fsc_processor import read_fsc_counts
    from krewlyzer.core.region_entropy_processor import load_entropy_tsv

    return {
        "read_exact_table": read_exact_table,
        "read_table": read_table,
        "read_fsc_counts": read_fsc_counts,
        "load_entropy_tsv": load_entropy_tsv,
    }


@pytest.mark.parametrize(
    "reader", ["read_exact_table", "read_table", "read_fsc_counts", "load_entropy_tsv"]
)
@pytest.mark.parametrize("labels", [NUMERIC_LOOKING, TEXT], ids=["numeric", "text"])
def test_labels_come_back_as_the_text_written(tmp_path, reader, labels):
    """Two tables, one of numeric-looking labels and one of text, both come back as text, and
    the values unchanged -- `01017` stays `01017`. The measurement beside them stays a number.
    """
    path = _tsv(
        tmp_path / "t.tsv",
        pd.DataFrame(
            {"chrom": labels, "gene": labels, "label": labels, "total": [1, 2, 3]}
        ),
    )
    frame = _readers()[reader](path)

    for column in ("chrom", "gene", "label"):
        assert list(frame[column]) == labels, column
    assert frame["total"].dtype.kind == "i"


def test_a_gzipped_tsv_is_read_the_same_way(tmp_path):
    path = tmp_path / "t.tsv"
    with gzip.open(f"{path}.gz", "wt") as handle:
        pd.DataFrame({"gene": NUMERIC_LOOKING}).to_csv(handle, sep="\t", index=False)
    assert list(read_table(path)["gene"]) == NUMERIC_LOOKING


@pytest.mark.parametrize("reader", ["read_exact_table", "read_table"])
def test_a_parquet_written_with_numeric_labels_reads_back_as_text(tmp_path, reader):
    """Before this, a table on numbered chromosomes went to Parquet as int64. A cohort mixing
    those outputs with new ones put `1017` and `"1017"` in two groups."""
    path = tmp_path / "t.parquet"
    pd.DataFrame({"gene": [1017, 7157], "mds": [0.8, 0.9]}).to_parquet(path)

    frame = _readers()[reader](
        path if reader == "read_exact_table" else tmp_path / "t.tsv"
    )

    assert list(frame["gene"]) == ["1017", "7157"]
    assert frame["mds"].dtype.kind == "f"


def test_a_nullable_integer_label_reads_back_without_a_decimal_point(tmp_path):
    path = tmp_path / "t.parquet"
    pd.DataFrame({"gene": pd.array([1017, None], dtype="Int64")}).to_parquet(path)

    genes = read_exact_table(path)["gene"]
    assert genes[0] == "1017" and pd.isna(genes[1])


def test_a_caller_s_own_dtype_is_kept(tmp_path):
    path = _tsv(tmp_path / "t.tsv", pd.DataFrame({"chrom": ["1"], "count": ["007"]}))
    frame = read_exact_table(path, dtype={"count": str})
    assert (frame.loc[0, "chrom"], frame.loc[0, "count"]) == ("1", "007")


def test_flags_and_coordinates_are_not_labels(tmp_path):
    """`is_e1` is a 0/1 flag the output contract declares numeric; `start` is a coordinate."""

    path = _tsv(
        tmp_path / "t.tsv",
        pd.DataFrame({"chrom": ["1"], "start": [100], "is_e1": [1], "is_alt_e1": [0]}),
    )
    frame = read_exact_table(path)
    assert [frame[c].dtype.kind for c in ("start", "is_e1", "is_alt_e1")] == ["i"] * 3


# ---------------------------------------------------------------------------
# The writer
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "frame, column",
    [
        (
            pd.DataFrame(columns=["chrom", "total"]),
            "chrom",
        ),  # as _write_empty_fsc builds it
        (pd.DataFrame({"gene": [np.nan, np.nan], "depth": [1.0, 2.0]}), "gene"),
        (
            pd.DataFrame(
                {"gene": pd.array([None, None], dtype="Int64"), "depth": [1.0, 2.0]}
            ),
            "gene",
        ),
    ],
    ids=["no-rows", "all-nan-float", "all-na-Int64"],
)
def test_a_name_column_without_values_is_stored_as_text(tmp_path, frame, column):
    write_table(frame, tmp_path / "t", output_format="parquet")
    assert _arrow_type(tmp_path / "t.parquet", column) == "string"


def test_a_header_only_table_converts_with_text_names(tmp_path):
    """The TFBS/ATAC on-target route: Rust writes a header and no rows."""
    raw = tmp_path / "t.tsv"
    raw.write_text("label\tentropy\n")
    write_table(read_exact_table(raw), tmp_path / "out", output_format="parquet")
    assert _arrow_type(tmp_path / "out.parquet", "label") == "string"


@pytest.mark.parametrize(
    "values",
    [[1017, 7157], ["01017", 1017], [1.0, np.nan], pd.Categorical([1, 2])],
    ids=["int", "mixed", "float", "categorical-of-numbers"],
)
@pytest.mark.parametrize("fmt", ["tsv", "parquet", "both"])
def test_a_name_column_holding_numbers_stops_the_write(tmp_path, values, fmt):
    with pytest.raises(
        NamesStoredAsNumbersError,
        match=r"^t: name column 'gene' holds \w[\w-]* values, not text",
    ):
        write_table(pd.DataFrame({"gene": values}), tmp_path / "t", output_format=fmt)
    assert list(tmp_path.iterdir()) == []  # nothing half-written


@pytest.mark.parametrize(
    "values",
    [
        ["01017", "TP53", None],
        pd.Categorical(["01017", None]),
        pd.array(["01017", None], dtype="string"),
    ],
    ids=["object", "categorical", "string-dtype"],
)
def test_text_names_are_written_as_given(tmp_path, values):
    """Positive control: the check passes text through unchanged, zeros included."""
    write_table(pd.DataFrame({"gene": values}), tmp_path / "t", output_format="parquet")
    back = pq.read_table(tmp_path / "t.parquet").column("gene").to_pylist()
    assert back[0] == "01017" and back[-1] is None


# ---------------------------------------------------------------------------
# The readers that convert a Rust table to the run's format
# ---------------------------------------------------------------------------


def test_an_mfsd_distribution_past_one_inference_chunk_converts_to_parquet(tmp_path):
    """`mfsd --output-distributions` writes variants x 4 categories x sizes, so a few hundred
    variants pass one chunk. A MAF on bare chromosome names put the X variants last."""
    from krewlyzer.core.output_utils import convert_rust_tsv

    path = tmp_path / "S.mFSD.distributions.tsv"
    n = 140_000  # past the 131,072-row chunk of a seven-column table
    with open(path, "w") as fh:
        fh.write("Chrom\tPos\tRef\tAlt\tCategory\tSize\tCount\n")
        for i in range(n):
            fh.write(f"{1 + i * 22 // n}\t{1000 + i}\tA\tT\tALT\t{100 + i % 300}\t1\n")
        for i in range(50):
            fh.write(f"X\t{5000 + i}\tC\tG\tREF\t167\t2\n")

    convert_rust_tsv(path, output_format="parquet", compress=False)

    out = tmp_path / "S.mFSD.distributions.parquet"
    assert _arrow_type(out, "Chrom") == "string"
    chroms = pd.read_parquet(out, columns=["Chrom"])["Chrom"]
    assert len(chroms) == n + 50
    assert {"1", "22", "X"} <= set(chroms)


def test_ocf_tissues_with_numeric_names_convert_as_text(tmp_path):
    from krewlyzer.core.ocf_processor import _write_ocf_output

    path = _tsv(
        tmp_path / "S.OCF.tsv",
        pd.DataFrame({"tissue": NUMERIC_LOOKING, "OCF": [0.1, 0.2, 0.3]}),
    )
    _write_ocf_output(path, "parquet", False)

    out = tmp_path / "S.OCF.parquet"
    assert _arrow_type(out, "tissue") == "string"
    assert list(pd.read_parquet(out)["tissue"]) == NUMERIC_LOOKING


# ---------------------------------------------------------------------------
# The PON build
# ---------------------------------------------------------------------------


def _exon_table(path: Path, gene, n_exons: int = 2, mds: float = 0.8) -> str:
    frame = pd.DataFrame(
        {
            "gene": [gene] * n_exons,
            "name": [f"{gene}:exon{e}" for e in range(n_exons)],
            "mds": [mds + 0.01 * e for e in range(n_exons)],
        }
    )
    if path.suffix == ".parquet":
        frame.to_parquet(path)
    else:
        frame.to_csv(path, sep="\t", index=False)
    return str(path)


def test_the_exon_baseline_keeps_a_gene_name_as_written(tmp_path):
    """A gene called `01017` was keyed `1017`, and the sample's lookup of `01017` missed."""
    from krewlyzer.pon.build import (
        MIN_SAMPLES_PER_KEY,
        _compute_region_mds_exon_baseline,
    )

    paths = [
        _exon_table(tmp_path / f"d{i}.MDS.exon.tsv", "01017", mds=0.8 + 0.01 * i)
        for i in range(MIN_SAMPLES_PER_KEY)
    ]
    baseline = _compute_region_mds_exon_baseline(paths)

    assert baseline is not None
    assert sorted(baseline.exon_baseline) == [
        ("01017", "01017:exon0"),
        ("01017", "01017:exon1"),
    ]


def test_the_exon_baseline_pools_donors_whose_tables_typed_a_gene_differently(tmp_path):
    """A `--from-outputs` cohort of donors run before and after this: the older ones wrote a
    numeric gene as int64, the newer as text. Grouped apart, each exon had half its donors and
    fell below the minimum."""
    from krewlyzer.pon.build import (
        MIN_SAMPLES_PER_KEY,
        _compute_region_mds_exon_baseline,
    )

    n_each = MIN_SAMPLES_PER_KEY - 1  # too few on either side alone
    old = [
        _exon_table(tmp_path / f"old{i}.MDS.exon.parquet", 1017, mds=0.8 + 0.01 * i)
        for i in range(n_each)
    ]
    new = [
        _exon_table(tmp_path / f"new{i}.MDS.exon.parquet", "1017", mds=0.85 + 0.01 * i)
        for i in range(n_each)
    ]
    baseline = _compute_region_mds_exon_baseline(old + new)

    assert baseline is not None
    entry = baseline.exon_baseline[("1017", "1017:exon0")]
    assert entry["n_samples"] == 2 * n_each


# ---------------------------------------------------------------------------
# One read path
# ---------------------------------------------------------------------------


def test_no_table_is_read_around_the_shared_reader():
    """A TSV read with pandas directly skips the label typing. The PON build's aggregation
    loop read nine tables that way."""
    calls = []
    for path in SRC.rglob("*.py"):
        if path.name == "output_utils.py":
            continue
        for node in ast.walk(ast.parse(path.read_text())):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and (
                    node.func.attr == "read_csv"
                    or (
                        node.func.attr == "read_table"
                        and isinstance(node.func.value, ast.Name)
                        and node.func.value.id in ("pd", "pandas")
                    )
                )
            ):
                calls.append(f"{path.relative_to(SRC)}:{node.lineno}")
    assert calls == []


def test_every_parquet_is_written_through_the_checked_writer():
    """A Parquet written with `to_parquet` directly skips the name check."""
    calls = []
    for path in SRC.rglob("*.py"):
        if path.name == "output_utils.py":
            continue
        for node in ast.walk(ast.parse(path.read_text())):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and (
                    node.func.attr == "to_parquet"
                    or (
                        node.func.attr == "write_table"
                        and isinstance(node.func.value, ast.Name)
                        and node.func.value.id in ("pq", "parquet")
                    )
                )
            ):
                calls.append(f"{path.relative_to(SRC)}:{node.lineno}")
    assert calls == []
