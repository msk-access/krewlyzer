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

The shared reader now reads the columns in ``output_utils.LABEL_COLUMNS`` from a TSV as text,
and refuses a Parquet an earlier version wrote with them as numbers; every TSV read in
``src/krewlyzer`` goes through it. Parquet that Rust writes directly (WPS) is still read as it is; its name columns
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
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from krewlyzer.core.output_utils import (
    LABEL_COLUMNS,
    NamesStoredAsNumbersError,
    read_exact_table,
    read_table,
    write_parquet,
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
@pytest.mark.parametrize(
    "gene",
    [[1017, 7157], pd.array([1017, None], dtype="Int64"), [1017.0, np.nan]],
    ids=["int64", "nullable-Int64", "float"],
)
def test_a_parquet_with_names_stored_as_numbers_is_refused(tmp_path, reader, gene):
    """An older krewlyzer wrote a numeric-looking name to Parquet as a number, and a leading
    zero with it: `01017` became 1017. Converting it back would key the gene as `1017`.
    """
    path = tmp_path / "t.parquet"
    pd.DataFrame({"gene": gene, "mds": [0.8, 0.9]}).to_parquet(path)
    with pytest.raises(
        NamesStoredAsNumbersError,
        match=r"^t\.parquet: name column 'gene' is stored as numbers .*re-run run-all for this sample",
    ):
        _readers()[reader](path if reader == "read_exact_table" else tmp_path / "t.tsv")


@pytest.mark.parametrize(
    "frame, stored_as",
    [
        (pd.DataFrame(columns=["chrom", "total"]), "null"),
        (pd.DataFrame({"chrom": [np.nan, np.nan], "total": [1, 2]}), "double"),
    ],
    ids=["no-rows", "all-nan-float"],
)
def test_a_parquet_whose_name_column_has_no_values_is_read(tmp_path, frame, stored_as):
    """An older krewlyzer stored a name column with no values untyped; nothing in it can be wrong."""
    path = tmp_path / "t.parquet"
    frame.to_parquet(path)
    assert _arrow_type(path, "chrom") == stored_as  # the old shape, not today's
    assert len(read_exact_table(path)) == len(frame)


_NA_TABLE = (
    "chrom\tgene\tlabel\ttotal\n"
    "1\tNA\tNA\t1\n1\tNone\tNone\tNaN\n1\tnull\tnull\tnan\n1\tnan\tnan\tNA\n"
    "1\tTP53\tCTCF\t\n1\t\t\t2\n"
)


@pytest.mark.parametrize(
    "reader", ["read_exact_table", "read_table", "read_fsc_counts", "load_entropy_tsv"]
)
def test_names_spelled_like_missing_values_keep_their_text(tmp_path, reader):
    """pandas reads `NA`, `None`, `null` and `nan` as missing, so a gene or TF named that way
    vanished. In a name column only an empty field is missing; a number column keeps the usual set.
    """
    path = tmp_path / "t.tsv"
    path.write_text(_NA_TABLE)
    frame = _readers()[reader](path)
    for column in ("gene", "label"):
        assert list(frame[column][:4]) == ["NA", "None", "null", "nan"], column
        assert pd.isna(frame[column].iloc[5]), column  # an empty field is still missing
    assert frame["total"].isna().tolist() == [False, True, True, True, True, False]


def test_a_caller_s_own_na_values_are_kept(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text(_NA_TABLE)
    frame = read_exact_table(path, na_values=["NA"], keep_default_na=False)
    assert pd.isna(frame["label"].iloc[0]) and frame["label"].iloc[1] == "None"


def test_a_pre_0_9_gzip_with_a_footer_keeps_na_names(tmp_path):
    """krewlyzer 0.8.3 and earlier appended a plain-text footer after the gzip member."""
    path = tmp_path / "t.tsv"
    with open(f"{path}.gz", "wb") as handle:
        handle.write(gzip.compress(_NA_TABLE.encode()) + b"# sample\tP-0000000\n")
    assert list(read_table(path)["label"][:4]) == ["NA", "None", "null", "nan"]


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
        (
            pd.DataFrame(
                {"gene": pd.array([None, None], dtype="boolean"), "depth": [1.0, 2.0]}
            ),
            "gene",
        ),
        (
            pd.DataFrame(
                {"gene": pd.array([None, None], dtype="Float64"), "depth": [1.0, 2.0]}
            ),
            "gene",
        ),
        (
            pd.DataFrame(
                {
                    "gene": pd.Series([None, None], dtype=pd.ArrowDtype(pa.null())),
                    "depth": [1.0, 2.0],
                }
            ),
            "gene",
        ),
    ],
    ids=[
        "no-rows",
        "all-nan-float",
        "all-na-Int64",
        "all-na-boolean",
        "all-na-Float64",
        "arrow-null",
    ],
)
def test_a_name_column_without_values_is_stored_as_text(tmp_path, frame, column):
    """Stored as text, and readable back: a nullable type recorded in the file's pandas metadata
    made every reader fail on the string column it describes."""
    before = frame.copy()
    write_table(frame, tmp_path / "t", output_format="parquet")
    assert _arrow_type(tmp_path / "t.parquet", column) == "string"
    for back in (
        read_exact_table(tmp_path / "t.parquet"),
        pd.read_parquet(tmp_path / "t.parquet"),
    ):
        assert len(back) == len(frame)
        assert back[column].isna().all()
    pd.testing.assert_frame_equal(frame, before)  # the caller's frame is untouched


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
# The list of name columns
# ---------------------------------------------------------------------------


def test_every_text_column_in_the_output_contract_is_a_name_column():
    """A name column missing from the list is read with pandas' guessing and written as numbers."""
    from krewlyzer.validate.contract import COMPLETION_MARKER, CONTRACT, Kind

    missing = sorted(
        (rule.suffix, column.name)
        for rule in CONTRACT
        if rule.suffix != COMPLETION_MARKER  # provenance, not names
        for column in rule.columns
        if column.kind is Kind.STRING and column.name not in LABEL_COLUMNS
    )
    assert missing == []


def test_the_pon_arm_is_a_name_column(tmp_path):
    """The PON's FSD region key: `1p`, `13q`, never a quantity."""
    with pytest.raises(NamesStoredAsNumbersError, match=r"name column 'arm'"):
        write_parquet(pd.DataFrame({"arm": [11, 12]}), tmp_path / "p.parquet")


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


# ---------------------------------------------------------------------------
# One read path
# ---------------------------------------------------------------------------


#: What the scans below forbid outside `output_utils`: these methods on any object, and these
#: functions however they are reached.
_READS = (("read_csv",), ("pandas.read_csv", "pandas.read_table"))
_WRITES = (("to_parquet",), ("pyarrow.parquet.write_table",))


def _bypasses(source: str, any_receiver, qualified) -> list:
    """Lines of *source* that call a method in *any_receiver*, or a function in *qualified*
    however it was reached: `pd.read_csv`, `pandas.read_csv`, `from pandas import read_csv`,
    an alias of either, `pyarrow.parquet.write_table`."""
    tree = ast.parse(source)
    bound = {}  # local name -> the dotted name it was imported as
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.asname:
                    bound[alias.asname] = alias.name
                else:  # `import pyarrow.parquet` binds `pyarrow`
                    top = alias.name.split(".")[0]
                    bound[top] = top
        elif isinstance(node, ast.ImportFrom) and node.module:
            for alias in node.names:
                bound[alias.asname or alias.name] = f"{node.module}.{alias.name}"

    def dotted(node):
        if isinstance(node, ast.Name):
            return bound.get(node.id)
        if isinstance(node, ast.Attribute):
            base = dotted(node.value)
            return f"{base}.{node.attr}" if base else None
        return None

    lines = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        method = node.func.attr if isinstance(node.func, ast.Attribute) else None
        if method in any_receiver or dotted(node.func) in qualified:
            lines.append(node.lineno)
    return lines


def _scan(forbidden) -> list:
    return [
        f"{path.relative_to(SRC)}:{line}"
        for path in SRC.rglob("*.py")
        if path.name != "output_utils.py"
        for line in _bypasses(path.read_text(), *forbidden)
    ]


def test_no_table_is_read_around_the_shared_reader():
    """A TSV read with pandas directly skips the label typing. The PON build's aggregation
    loop read nine tables that way."""
    assert _scan(_READS) == []


def test_every_parquet_is_written_through_the_checked_writer():
    """A Parquet written with `to_parquet` directly skips the name check."""
    assert _scan(_WRITES) == []


@pytest.mark.parametrize(
    "source, forbidden, caught",
    [
        ("import pandas as pd\npd.read_csv(p)", _READS, True),
        ("import pandas\npandas.read_table(p)", _READS, True),
        ("from pandas import read_csv\nread_csv(p)", _READS, True),
        ("from pandas import read_table as rt\nrt(p)", _READS, True),
        ("import pandas as P\nP.read_table(p)", _READS, True),
        (
            "from krewlyzer.core.output_utils import read_table\nread_table(p)",
            _READS,
            False,
        ),
        ("import pyarrow.parquet as pq\npq.read_table(p)", _READS, False),
        ("frame.to_parquet(p)", _WRITES, True),
        ("import pyarrow.parquet as pq\npq.write_table(t, p)", _WRITES, True),
        ("import pyarrow.parquet\npyarrow.parquet.write_table(t, p)", _WRITES, True),
        ("from pyarrow.parquet import write_table\nwrite_table(t, p)", _WRITES, True),
        ("from pyarrow import parquet as q\nq.write_table(t, p)", _WRITES, True),
        (
            "from krewlyzer.core.output_utils import write_parquet\nwrite_parquet(f, p)",
            _WRITES,
            False,
        ),
    ],
)
def test_the_scans_catch_every_spelling(source, forbidden, caught):
    """The scans matched only `pd.read_csv(...)`-style calls, so `from pandas import read_csv`
    passed them. A function is now caught however it was imported; the shared reader and writer,
    and pyarrow's Parquet reader, are not."""
    assert bool(_bypasses(source, *forbidden)) is caught


def test_every_reader_of_an_older_table_gives_one_reason_and_one_remedy(tmp_path):
    """The read refusal, validate-output's WRONG_KIND and the PON donor screen each said it their
    own way, with three remedies. One sentence now, from `number_column_reason`, and one remedy.
    """
    from krewlyzer.core.output_utils import (
        REGENERATE_SAMPLE,
        NamesStoredAsNumbersError,
        number_column_reason,
        read_table,
    )
    from krewlyzer.pon.from_outputs import names_reason
    from krewlyzer.validate.gate import check_sample

    sample = "P-0000000"
    folder = tmp_path / sample
    folder.mkdir()
    path = folder / f"{sample}.MDS.gene.parquet"
    # As an older krewlyzer wrote it: digit-only gene names stored as integers.
    pd.DataFrame({"gene": [1017, 7157], "mds": [0.8, 0.9]}).to_parquet(
        path, index=False
    )
    said = f"{number_column_reason('gene', 'integer')} {REGENERATE_SAMPLE}"

    with pytest.raises(NamesStoredAsNumbersError) as refused:
        read_table(path)
    assert str(refused.value) == f"{path.name}: {said}"
    findings, _ = check_sample(sample, folder)
    assert [f.message for f in findings if f.id == "MDS.gene.WRONG_KIND.gene"] == [said]
    assert names_reason(folder, sample) == f"{path.name}: {said}"
