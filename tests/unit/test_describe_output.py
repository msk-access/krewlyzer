"""`krewlyzer describe-output` — shape, content, and what it must never print.

The report exists to answer "what are these files?" without opening them, and
is meant to be hosted. That second part is why the redaction tests matter more
than the formatting ones.

Sample directories in this project are named for the patient, and several
tables carry the sample id as a *column value*. The first version of this
report was generated from deliberately renamed files and still leaked a real
identifier through the `Sample` and `sample_id` example values — the filenames
were clean and the contents were not.
"""

from __future__ import annotations

import re
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pyarrow.parquet as pq
import pytest

from krewlyzer.validate.describe import (
    markdown_renderer_available,
    render_html_page,
    REDACTED,
    _column_facts,
    describe_sample,
    human_bytes,
    is_identifier_column,
    render_markdown,
)

SAMPLE = "P-0000000-T01-XS1"

#: A *different* placeholder, written into `metadata.sample_id`.
#:
#: Three constraints meet here. It must differ from the directory name, or the
#: redaction test passes merely because the two coincide. It must be
#: identifier-shaped, or the leak regex below matches nothing and the test is
#: vacuous. And it must use the sanctioned `P-0000000` prefix -- a realistic
#: fake was the first thing tried, and the PHI pre-commit hook rejected it,
#: correctly: an invented-but-plausible id is indistinguishable from a real one
#: to everyone downstream of the person who invented it.
OTHER_SAMPLE = "P-0000000-T09-XS2"

#: Shape of an MSK-ACCESS identifier, excluding the all-zero placeholder.
#:
#: Written as a negative lookahead rather than by filtering matches afterwards,
#: so the pattern itself encodes "a real one", and this file never has to
#: contain an example of one to test against.
_IDENTIFIER = re.compile(r"P-(?!0000000)0\d{6}-[A-Z]\d{2}|C-[0-9A-Z]{6}-[A-Z]\d{3}")


@pytest.fixture
def sample_dir(tmp_path: Path) -> Path:
    """A minimal but realistic output directory.

    `Sample` and `sample_id` deliberately carry a *different* placeholder from
    the directory name, so a test asserting redaction cannot pass merely
    because the two happen to match.
    """
    d = tmp_path / SAMPLE
    d.mkdir()
    pd.DataFrame(
        {
            "region": ["chr1:0-100000", "chr2:0-100000"],
            "total": [1234.5, 2345.6],
            "65-69": [1.0, 2.0],
        }
    ).to_parquet(d / f"{SAMPLE}.FSD.parquet")
    pd.DataFrame(
        {
            "Motif": ["AAAA", "CCCC"],
            "Frequency": [0.25, 0.75],
        }
    ).to_parquet(d / f"{SAMPLE}.EndMotif.parquet")
    pd.DataFrame(
        {
            "sample_id": [OTHER_SAMPLE],
            "total_fragments": [8_200_000],
        }
    ).to_parquet(d / f"{SAMPLE}.metadata.parquet")
    return d


def test_it_finds_the_tables_that_are_there(sample_dir):
    report = describe_sample(sample_dir)
    families = {t.family for t in report.present}
    assert {"FSD", "EndMotif", "metadata"} <= families


def test_absent_tables_are_reported_not_skipped(sample_dir):
    """A missing table is the interesting case; silence would hide it."""
    report = describe_sample(sample_dir)
    assert report.missing, "nothing reported missing from a 3-table directory"
    assert "FSC" in {t.family for t in report.missing}


def test_a_table_with_names_stored_as_numbers_is_reported_not_raised(sample_dir):
    """An older krewlyzer's gene table, gene 01017 stored as 1017: named in the report, with
    what to do, rather than a traceback that stops the whole report."""
    pd.DataFrame({"gene": [1017, 7157], "total": [10.0, 20.0]}).to_parquet(
        sample_dir / f"{SAMPLE}.FSC.gene.parquet"
    )
    report = describe_sample(sample_dir)

    table = next(t for t in report.tables if t.family == "FSC.gene")
    assert table not in report.present
    assert "stored as numbers" in (table.error or "")
    assert "stored as numbers" in render_markdown(report)


def test_a_table_that_cannot_be_read_is_reported_not_raised(sample_dir):
    """A zero-byte table stopped the whole report with an ``ArrowInvalid`` traceback that named
    no file."""
    (sample_dir / f"{SAMPLE}.ATAC.parquet").write_bytes(b"")
    report = describe_sample(sample_dir)

    table = next(t for t in report.tables if t.family == "ATAC")
    assert table not in report.present
    assert (table.error or "").startswith(f"{SAMPLE}.ATAC.parquet: cannot be read (")
    assert "`ATAC`: not read." in render_markdown(report)


def test_describe_output_does_not_count_an_unreadable_table_as_absent(sample_dir):
    """Its console line counted a table on disk but unreadable among the absent ones."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    (sample_dir / f"{SAMPLE}.ATAC.parquet").write_bytes(b"")
    result = CliRunner().invoke(app, ["describe-output", str(sample_dir)])
    assert result.exit_code == 0, (result.output, result.exception)
    assert "absent or could not be read" in " ".join(result.output.split())


def test_a_read_failure_reaches_the_html_page_as_text(sample_dir, tmp_path):
    """pyarrow names a zero-byte file's source `'<Buffer>'`. The rendered page passed that
    through as a tag, so the browser showed the read failure with a gap where the source was.
    Nothing in this report is meant as raw HTML, so all of it is text on the page."""
    pytest.importorskip("markdown")
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    (sample_dir / f"{SAMPLE}.ATAC.parquet").write_bytes(b"")
    out = tmp_path / "described.html"
    result = CliRunner().invoke(
        app, ["describe-output", str(sample_dir), "-o", str(out)]
    )
    assert result.exit_code == 0, (result.output, result.exception)
    page = out.read_text(encoding="utf-8")
    assert "Buffer" in page, "precondition: pyarrow no longer names the source <Buffer>"
    assert "&lt;Buffer&gt;" in page
    assert "<Buffer>" not in page


def test_a_completion_marker_that_cannot_be_read_is_still_the_marker(sample_dir):
    """Downstream counts a sample complete when its metadata file exists. One that stores a name
    as a number is refused here and named under Absent; the report said the file was missing
    and the sample dropped, which is false on both counts."""
    pd.DataFrame({"sample_id": [123], "total_fragments": [8_200_000]}).to_parquet(
        sample_dir / f"{SAMPLE}.metadata.parquet"
    )
    report = describe_sample(sample_dir)
    assert report.has_completion_marker
    text = render_markdown(report)
    assert "This sample has no" not in text
    assert "`metadata`: not read." in text and "stored as numbers" in text


def test_shape_is_measured_from_the_file(sample_dir):
    report = describe_sample(sample_dir)
    fsd = next(t for t in report.present if t.family == "FSD")
    assert (fsd.n_rows, fsd.n_cols) == (2, 3)
    assert fsd.size_bytes and fsd.size_bytes > 0


def test_a_table_with_a_row_a_fragment_is_read_in_part(
    sample_dir, tmp_path, monkeypatch
):
    """It can hold 60 million rows. The report still gives their number, and the page is made
    without reading them: here all but the first 100,000 cannot be read."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    n = 300_000
    export = sample_dir / f"{SAMPLE}.fragments.parquet"
    pd.DataFrame({"chrom": ["1"] * n, "start": range(n)}).to_parquet(
        export, row_group_size=100_000
    )
    footer = pq.read_metadata(export)
    rest = footer.row_group(1).column(0).dictionary_page_offset
    with export.open("r+b") as fh:
        fh.seek(rest)
        fh.write(b"\xff" * (export.stat().st_size - footer.serialized_size - 8 - rest))
    with pytest.raises(OSError):
        pq.ParquetFile(export).read()
    read_in_full = []
    in_full = pd.read_parquet
    monkeypatch.setattr(
        pd,
        "read_parquet",
        lambda path, **kw: read_in_full.append(Path(path).name) or in_full(path, **kw),
    )

    report = describe_sample(sample_dir)

    fragments = next(t for t in report.present if t.family == "fragments")
    assert (fragments.n_rows, fragments.n_cols) == (n, 2)
    start = next(c for c in fragments.columns if c.name == "start")
    assert fragments.truncated and start.maximum < 10_000
    page = tmp_path / "page.html"
    result = CliRunner().invoke(app, ["report", str(sample_dir), "--output", str(page)])
    assert result.exit_code == 0, result.output
    assert "300,000" in page.read_text()
    assert f"{SAMPLE}.FSD.parquet" in read_in_full
    assert f"{SAMPLE}.fragments.parquet" not in read_in_full


def test_numeric_ranges_are_reported(sample_dir):
    report = describe_sample(sample_dir)
    fsd = next(t for t in report.present if t.family == "FSD")
    total = next(c for c in fsd.columns if c.name == "total")
    assert total.minimum == pytest.approx(1234.5)
    assert total.maximum == pytest.approx(2345.6)


def test_consumption_status_comes_from_the_contract(sample_dir):
    """Not a hand-kept list: it follows `TableRule.consumed` automatically."""
    report = describe_sample(sample_dir)
    assert next(t for t in report.present if t.family == "FSD").consumed is True


def test_a_table_with_rules_that_kreview_does_not_read_is_checked(sample_dir):
    """UXM: its values are checked like any table's; only its absence is not a fault.

    It used to be "inventory — never gates a run", which stopped being true once it had rules.
    """
    pd.DataFrame(
        {
            "region": ["chr1:100-700", "chr1:900-1500"],
            "total": [2, 0],
            "U": [0.5, float("nan")],
            "X": [0.0, float("nan")],
            "M": [0.5, float("nan")],
        }
    ).to_parquet(sample_dir / f"{SAMPLE}.UXM.parquet")

    report = describe_sample(sample_dir)

    uxm = next(t for t in report.present if t.family == "UXM")
    assert (uxm.consumed, uxm.checked) == (False, True)
    assert {c.name: c.declared_vary for c in uxm.columns} == {
        "region": "never",
        "total": "cross",
        "U": "cross",
        "X": "cross",
        "M": "cross",
    }
    fsd = next(t for t in report.present if t.family == "FSD")
    assert (fsd.consumed, fsd.checked) == (True, True)
    contents = [
        line for line in render_markdown(report).splitlines() if line.startswith("| [`")
    ]
    assert next(line for line in contents if "`UXM`" in line).endswith("| checked |")
    assert next(line for line in contents if "`FSD`" in line).endswith("| gated |")


# ---------------------------------------------------------------------------
# Redaction -- the tests that decide whether this is safe to host
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name", ["sample", "Sample", "sample_id", "SAMPLE_ID", "patient", "subject", "id"]
)
def test_identifier_columns_are_recognised(name):
    assert is_identifier_column(name)


@pytest.mark.parametrize("name", ["total", "Frequency", "mds_e1", "region", "chrom"])
def test_measurement_columns_are_not_redacted(name):
    """Over-redaction would gut the report; the set is deliberately narrow."""
    assert not is_identifier_column(name)


def test_an_identifier_in_a_column_value_never_reaches_the_report(sample_dir):
    """The exact leak. Filenames were clean; the contents were not.

    `metadata.parquet` carries a sample id as a value, and printing it as an
    "example" put a real patient identifier into a document intended for
    hosting.
    """
    text = render_markdown(describe_sample(sample_dir))
    assert OTHER_SAMPLE not in text, (
        f"{OTHER_SAMPLE} reached the report from metadata.sample_id -- the "
        "exact leak this redaction exists to prevent"
    )
    leaked = _IDENTIFIER.findall(text)
    assert not leaked, f"identifier(s) leaked into the report: {sorted(set(leaked))}"
    assert REDACTED in text, "the identifier column should be shown as redacted"


def test_the_column_is_still_described_after_redaction(sample_dir):
    """Redacting the value must not hide that the column exists.

    Knowing `metadata` carries a `sample_id` is the useful fact; which id it is
    is the part that must not leave the machine.
    """
    report = describe_sample(sample_dir)
    meta = next(t for t in report.present if t.family == "metadata")
    col = next(c for c in meta.columns if c.name == "sample_id")
    assert col.example == REDACTED
    assert col.n_distinct == 1 and col.n_null == 0


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------


def test_the_report_names_the_completion_marker_when_absent(tmp_path):
    """A sample without it is dropped from the cohort silently, so the report
    is the last place it can be said."""
    d = tmp_path / SAMPLE
    d.mkdir()
    pd.DataFrame({"Motif": ["AAAA"], "Frequency": [1.0]}).to_parquet(
        d / f"{SAMPLE}.EndMotif.parquet"
    )
    text = render_markdown(describe_sample(d))
    assert "metadata.parquet" in text and "silently" in text


def test_an_empty_directory_produces_a_report_rather_than_an_error(tmp_path):
    d = tmp_path / SAMPLE
    d.mkdir()
    report = describe_sample(d)
    assert report.present == []
    assert "0 of" in render_markdown(report)


@pytest.mark.parametrize(
    "n,expected", [(None, "—"), (0, "—"), (512, "512 B"), (2048, "2.0 KB")]
)
def test_human_bytes(n, expected):
    assert human_bytes(n) == expected


def test_a_numeric_identifier_column_is_redacted_too():
    """Redacting `example` alone was not enough.

    The renderer prefers a min…max range over the example whenever one exists,
    so a numeric identifier — an accession, an integer patient key — was printed
    in full by the very branch meant to hide it. A range over one distinct value
    *is* the value.
    """
    facts = _column_facts(pd.Series([88123456, 88123456]), "patient_id", {})
    assert facts.example == REDACTED
    assert facts.minimum is None and facts.maximum is None


def test_redaction_does_not_cost_the_column_its_shape():
    """Knowing a column holds an identifier is the useful fact; which one is not."""
    facts = _column_facts(pd.Series([1, 2, 3]), "sample_id", {})
    assert facts.dtype.startswith("int")
    assert facts.n_distinct == 3
    assert facts.n_null == 0


def test_a_numeric_measurement_still_reports_its_range():
    """The guard is on the name, not on being numeric — ranges are the point."""
    facts = _column_facts(pd.Series([0.1, 0.9]), "short_long_log2", {})
    assert facts.minimum == pytest.approx(0.1)
    assert facts.maximum == pytest.approx(0.9)


# ---------------------------------------------------------------------------
# `-o page.html` must produce HTML, or say why it did not
# ---------------------------------------------------------------------------


class _NoMarkdown:
    """Meta-path hook that makes `import markdown` fail, as a real install does."""

    def find_module(self, name, path=None):
        return self if name == "markdown" else None

    def load_module(self, name):
        raise ImportError("markdown is not installed")


@pytest.fixture
def without_markdown(monkeypatch):
    import sys

    monkeypatch.delitem(sys.modules, "markdown", raising=False)
    monkeypatch.setattr(sys, "meta_path", [_NoMarkdown(), *sys.meta_path])


_REPORT = SimpleNamespace(sample_id="P-0000000")
_MARKDOWN = "## Heading\n\n| col | type |\n|---|---|\n| a | int |\n"
_BANNER = '<p class="krw-notice"'


def test_html_output_is_actually_rendered(request):
    """The point of `-o page.html`: tables as tables, not as pipes.

    `markdown` is declared in the `report` extra, so this is the supported
    path. It was declared nowhere at all, which is why every install silently
    took the fallback below.
    """
    pytest.importorskip("markdown")
    page = render_html_page(_REPORT, _MARKDOWN)

    assert "<tbody>" in page, "the Markdown table did not become an HTML table"
    assert "<h2" in page
    assert "|---|---|" not in page, "raw Markdown leaked into the rendered page"
    assert _BANNER not in page, "the missing-renderer banner must not appear"


def test_the_rendered_page_shows_markup_in_its_text_as_text():
    """Both of the renderer's raw-HTML handlers are off: the inline one (a tag inside a line, as
    in a read failure) and the block one (a line that starts with a tag, as a multi-line exception
    message can). The Markdown holds no HTML on purpose, so none is passed through."""
    pytest.importorskip("markdown")
    page = render_html_page(
        _REPORT, "- not read: source '<Buffer>'\n\n<div>source</div>\n"
    )
    assert "&lt;Buffer&gt;" in page and "<Buffer>" not in page
    assert "&lt;div&gt;" in page and "<div>" not in page


def test_without_the_renderer_the_page_says_so(without_markdown):
    """A silent fallback is the whole defect, not the fallback itself.

    Asking for `.html` and getting Markdown is confusing precisely because the
    file *is* valid HTML -- doctype, head, styles -- so nothing looks wrong
    except the contents. `krewlyzer report` states in each chart when plotly is
    absent; this now does the same.
    """
    page = render_html_page(_REPORT, _MARKDOWN)

    assert "<pre>" in page, "expected the escaped-source fallback"
    assert "<tbody>" not in page
    assert _BANNER in page, "the fallback must announce itself in the page"
    assert "krewlyzer[report]" in page, "and must say how to fix it"


def test_the_predicate_agrees_with_what_the_page_contains(without_markdown):
    """One predicate drives both the page and the CLI warning.

    Two independent try/except blocks could disagree, and then the CLI would
    promise rendered HTML while the file held a <pre>.
    """
    assert markdown_renderer_available() is False
    assert _BANNER in render_html_page(_REPORT, _MARKDOWN)
