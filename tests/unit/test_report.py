"""`krewlyzer report` — the verdict, the charts, and what neither may claim.

Two properties matter more than the rest, and both are about restraint:

**Absence is never disagreement.** An axis without a PON z-score is *not
assessable*. Counting it as "does not agree" would make a thinner run read as a
healthier one, which is the most dangerous direction for this error.

**A missing measurement is never drawn as a value.** Several columns use zero to
mean "nothing was observed" — `ALT_MeanSize` when no ALT fragment exists,
`mds_e1` before it became NaN. On axes where lower is more abnormal, plotting
that zero puts a fabricated point at the most tumour-like end.
"""

from __future__ import annotations

import re
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from krewlyzer.validate import plots
from krewlyzer.validate.describe import describe_sample
from krewlyzer.validate.verdict import (
    DEFAULT_Z_THRESHOLD,
    Support,
    compute_verdict,
)

SAMPLE = "P-0000000-T01-XS1"


def _write(directory: Path, suffix: str, frame: pd.DataFrame) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(directory / f"{SAMPLE}{suffix}")


@pytest.fixture
def sample_dir(tmp_path: Path) -> Path:
    d = tmp_path / SAMPLE
    _write(
        d,
        ".MDS.parquet",
        pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.81], "mds_z": [-3.2]}),
    )
    _write(
        d,
        ".OCF.offtarget.parquet",
        pd.DataFrame(
            {"tissue": ["Liver", "Tcell"], "OCF": [1.1, 0.4], "ocf_z": [2.9, -1.0]}
        ),
    )
    _write(
        d,
        ".ATAC.parquet",
        pd.DataFrame(
            {
                "label": ["LUAD", "COAD"],
                "count": [10, 20],
                "mean_size": [166.0, 167.0],
                "entropy": [6.9, 6.8],
                "z_score": [0.4, 0.2],
            }
        ),
    )
    _write(
        d, ".FSR.parquet", pd.DataFrame({"region": ["1:0-1"], "short_long_log2": [0.1]})
    )
    return d


# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------


def test_all_four_axes_are_reported(sample_dir):
    names = [a.name for a in compute_verdict(sample_dir).axes]
    assert names == [
        "Fragment size",
        "Nuclease cutting",
        "Tissue shedding",
        "Chromatin accessibility",
    ]


def test_direction_is_respected_per_axis(sample_dir):
    """MDS agrees when it goes *down*; OCF when it goes *up*.

    A single shared comparison would have marked `mds_z = -3.2` as opposing —
    the exact inversion that had MDS documented backwards for a year.
    """
    by = {a.name: a for a in compute_verdict(sample_dir).axes}
    assert (
        by["Nuclease cutting"].support is Support.AGREES
    ), "lower MDS is the tumour direction"
    assert (
        by["Tissue shedding"].support is Support.AGREES
    ), "higher OCF is the tumour direction"
    assert by["Chromatin accessibility"].support is Support.QUIET


def test_an_axis_moving_the_wrong_way_is_reported_not_hidden(tmp_path):
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"mds_z": [4.0]}))
    axis = {a.name: a for a in compute_verdict(d).axes}["Nuclease cutting"]
    assert axis.support is Support.OPPOSES


def test_a_missing_axis_is_not_assessable_rather_than_disagreeing(tmp_path):
    """The most dangerous error to get wrong, so it gets its own test."""
    d = tmp_path / SAMPLE
    d.mkdir()
    verdict = compute_verdict(d)
    assert all(a.support is Support.NOT_ASSESSABLE for a in verdict.axes)
    assert verdict.assessable == []
    assert "no axis had the inputs it needs" in verdict.summary
    assert verdict.headline == "No axis could be assessed"


def _old_atac(sample_dir: Path) -> None:
    """The ATAC table as an older krewlyzer could leave it: labels stored as numbers."""
    path = sample_dir / f"{SAMPLE}.ATAC.parquet"
    atac = pd.read_parquet(path)
    atac["label"] = [1, 2]
    atac.to_parquet(path)


def test_an_axis_whose_table_stores_names_as_numbers_is_not_assessable(sample_dir):
    before = {a.name: a for a in compute_verdict(sample_dir).axes}
    _old_atac(sample_dir)
    after = {a.name: a for a in compute_verdict(sample_dir).axes}

    axis = after["Chromatin accessibility"]
    assert axis.support is Support.NOT_ASSESSABLE
    assert "stored as numbers" in (axis.reason or "")
    for name in ("Fragment size", "Nuclease cutting", "Tissue shedding"):
        assert after[name] == before[name], name  # the control


def _report_run(sample_dir: Path, output: Path) -> tuple:
    """`report`'s console text, with Rich's line wrapping collapsed, and the page it wrote."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    result = CliRunner().invoke(app, ["report", str(sample_dir), "-o", str(output)])
    assert result.exit_code == 0, (result.output, result.exception)
    return " ".join(result.output.split()), output.read_text()


def _report_html(sample_dir: Path, output: Path) -> str:
    return _report_run(sample_dir, output)[1]


def _section(html: str, section_id: str) -> str:
    """The text of one ``<section id=...>`` of the page, or "" when the page has none."""
    found = re.search(rf'<section id="{section_id}">(.*?)</section>', html, re.S)
    return found.group(1) if found else ""


def test_the_report_command_writes_a_report_past_an_old_table(sample_dir, tmp_path):
    """`report` read every described table again, the refused one included, and stopped. The
    page then said the table "was not produced" and filed its chart under charts without data,
    though the file is on disk: the reason belongs where the table is listed."""
    _old_atac(sample_dir)
    html = _report_html(sample_dir, tmp_path / "report.html")
    absent = _section(html, "t-missing")
    assert "ATAC" in absent
    assert "stored as numbers" in absent and "re-run run-all" in absent
    assert "could not be read" in absent
    assert "Accessibility by cancer type" not in _section(html, "t-absent")


def test_the_report_does_not_call_a_refused_completion_marker_missing(
    sample_dir, tmp_path
):
    """Downstream counts a sample complete when its metadata file exists, so a refused one is
    not "no .metadata.parquet", and the sample is not dropped."""
    note = "No <code>.metadata.parquet</code>"
    assert note in _report_html(sample_dir, tmp_path / "without.html")  # control

    pd.DataFrame({"sample_id": [123]}).to_parquet(
        sample_dir / f"{SAMPLE}.metadata.parquet"
    )
    html = _report_html(sample_dir, tmp_path / "refused.html")
    assert note not in html
    assert "stored as numbers" in _section(html, "t-missing")


def test_a_table_that_cannot_be_read_is_named_and_the_report_still_written(
    sample_dir, tmp_path
):
    """A zero-byte table, as a full disk or a killed rerun leaves one, made `report` and the
    verdict exit with an ``ArrowInvalid`` traceback that named no file."""
    before = {a.name: a for a in compute_verdict(sample_dir).axes}
    (sample_dir / f"{SAMPLE}.ATAC.parquet").write_bytes(b"")
    after = {a.name: a for a in compute_verdict(sample_dir).axes}

    axis = after["Chromatin accessibility"]
    assert axis.support is Support.NOT_ASSESSABLE
    assert f"{SAMPLE}.ATAC.parquet: cannot be read (ArrowInvalid" in (axis.reason or "")
    for name in ("Fragment size", "Nuclease cutting", "Tissue shedding"):
        assert after[name] == before[name], name  # the control

    absent = _section(_report_html(sample_dir, tmp_path / "report.html"), "t-missing")
    assert f"{SAMPLE}.ATAC.parquet: cannot be read" in absent


def _ontarget_ocf(sample_dir: Path) -> None:
    """An on-target OCF table that ranks a different tissue first, so a swap shows."""
    _write(
        sample_dir,
        ".OCF.ontarget.parquet",
        pd.DataFrame(
            {"tissue": ["Tcell", "Liver"], "OCF": [0.9, 0.2], "ocf_z": [5.5, 0.1]}
        ),
    )


def test_an_unreadable_preferred_ocf_table_leaves_tissue_not_assessable(sample_dir):
    """The verdict took the first OCF table it could read, so with the off-target table on disk
    but unreadable, Tissue shedding came from the on-target table under the same label and with
    no reason: a substitute reported as the measurement. A table never written still falls
    through to the next."""
    _ontarget_ocf(sample_dir)

    def tissue():
        return {a.name: a for a in compute_verdict(sample_dir).axes}["Tissue shedding"]

    assert tissue().value == 2.9  # the off-target table, which is preferred

    offtarget = sample_dir / f"{SAMPLE}.OCF.offtarget.parquet"
    offtarget.write_bytes(b"")
    axis = tissue()
    assert axis.support is Support.NOT_ASSESSABLE
    assert f"{offtarget.name}: cannot be read" in (axis.reason or "")

    offtarget.unlink()
    assert tissue().value == 5.5  # the control: never written, so on-target is read


def test_the_report_draws_no_tissue_chart_from_a_substitute_table(sample_dir, tmp_path):
    """The tissue chart made the same swap as the verdict, and was filed under the on-target
    table while the off-target one was listed as absent."""
    _ontarget_ocf(sample_dir)
    (sample_dir / f"{SAMPLE}.OCF.offtarget.parquet").write_bytes(b"")
    html = _report_html(sample_dir, tmp_path / "report.html")
    assert '<h3 class="figtitle">Tissue shedding</h3>' not in _section(
        html, "t-ocf-ontarget"
    )
    assert f"{SAMPLE}.OCF.offtarget.parquet: cannot be read" in _section(
        html, "t-missing"
    )


def test_the_gc_curve_is_not_drawn_as_applied_when_the_record_cannot_be_read(
    sample_dir, tmp_path
):
    """Whether the factors were applied is read from the sample's record. With the record on
    disk but unreadable the curve was drawn as "the weight applied to each fragment", as if the
    record had said so."""
    _write(
        sample_dir,
        ".correction_factors.parquet",
        pd.DataFrame(
            {"gc_percent": [30, 50, 70], "correction_factor": [0.9, 1.0, 1.2]}
        ),
    )
    html = _report_html(sample_dir, tmp_path / "readable.html")
    assert '<div class="plot">' in _section(html, "t-correction-factors")  # control

    (sample_dir / f"{SAMPLE}.metadata.parquet").write_bytes(b"")
    section = _section(
        _report_html(sample_dir, tmp_path / "unreadable.html"), "t-correction-factors"
    )
    assert '<div class="plot">' not in section
    assert f"{SAMPLE}.metadata.parquet: cannot be read" in section


def test_a_table_that_cannot_be_read_is_not_reported_as_an_input_the_run_lacked(
    sample_dir, tmp_path
):
    """An mFSD table on disk but unreadable was reported as an input the run did not have: the
    console said mFSD "needs a variant list", and the run facts left it out of the optional
    inputs, which reads as no variants given."""
    (sample_dir / f"{SAMPLE}.mFSD.parquet").write_bytes(b"")
    console, html = _report_run(sample_dir, tmp_path / "report.html")
    assert "needs a variant list" not in console
    assert f"{SAMPLE}.mFSD.parquet: cannot be read" in console
    assert "mFSD (could not be read)" in html


def test_the_report_console_prints_a_reason_as_written(
    sample_dir, tmp_path, monkeypatch
):
    """A read failure carries the exception's own text. Printed as Rich markup, a "[string]" in
    it vanished and a "[/data]" stopped `report` after the page was written."""
    real = plots.build_charts

    def with_brackets(*args, **kwargs):
        charts = real(*args, **kwargs)
        i = next(i for i, c in enumerate(charts) if not c.drawn)
        charts[i] = replace(charts[i], reason="x [/data] y [string] z")
        return charts

    monkeypatch.setattr(plots, "build_charts", with_brackets)
    console, _ = _report_run(sample_dir, tmp_path / "report.html")
    assert "x [/data] y [string] z" in console


def test_a_pon_whose_tables_cannot_be_read_is_unknown_not_absent(sample_dir, tmp_path):
    """With every table that would show a PON unreadable, the page said no PON was used and
    told the reader to re-run with one. The output cannot say whether one was used."""
    for t in describe_sample(sample_dir).present:
        if t.meaning and t.meaning.pon_columns:
            (sample_dir / f"{SAMPLE}{t.suffix}").write_bytes(b"")
    html = _report_html(sample_dir, tmp_path / "report.html")
    assert "--pon-model" not in html
    assert "No panel of normals" not in html
    assert "<dt>Panel of normals</dt><dd>unknown" in html


def test_a_run_without_a_pon_stays_without_one_when_another_table_cannot_be_read(
    tmp_path,
):
    """The control for the case above: mFSD never shows a PON, so an unreadable one leaves a
    run without a PON called that."""
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.8]}))
    (d / f"{SAMPLE}.mFSD.parquet").write_bytes(b"")
    html = _report_html(d, tmp_path / "report.html")
    assert "No panel of normals in this run" in html
    assert "<dt>Panel of normals</dt><dd>none</dd>" in html


def _record(directory: Path, pon_applied: bool, sample_id=SAMPLE, **stages) -> None:
    """The sample's record, saying whether run-all scored it against a PON, and what each
    z-score stage named in *stages* did (``mds_z="not_requested"``)."""
    record = {"sample_id": [sample_id], "pon_applied": [pon_applied]}
    record.update({f"{stage}_status": [status] for stage, status in stages.items()})
    _write(directory, ".metadata.parquet", pd.DataFrame(record))


def test_the_record_says_no_pon_where_an_unreadable_table_cannot(tmp_path):
    """The page guessed from columns, so one unreadable table made it "unknown" for a sample
    whose own record says it was not scored -- as validate-output reads it."""
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.8]}))
    (d / f"{SAMPLE}.ATAC.parquet").write_bytes(b"")
    _record(d, False)
    html = _report_html(d, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>none</dd>" in html
    assert "No panel of normals in this run" in html


def test_the_record_says_a_pon_was_used_where_unreadable_tables_cannot(
    sample_dir, tmp_path
):
    for t in describe_sample(sample_dir).present:
        if t.meaning and t.meaning.pon_columns:
            (sample_dir / f"{SAMPLE}{t.suffix}").write_bytes(b"")
    _record(sample_dir, True)
    html = _report_html(sample_dir, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>used</dd>" in html
    assert "No panel of normals" not in html and "cannot be told" not in html


def test_a_table_rewritten_without_its_pon_column_is_not_called_a_run_without_a_pon(
    tmp_path,
):
    """`motif --skip-pon` rewrote MDS without `mds_z` in a sample run-all scored: the record keeps
    `pon_applied=True` and says `mds_z=not_requested`. The page said no PON was used and to
    re-run with one, while validate-output fails the sample for exactly this. The page now says
    the two disagree, and names the column."""
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.8]}))
    _record(d, True, mds_z="not_requested")
    html = _report_html(d, tmp_path / "report.html")
    assert (
        "<dt>Panel of normals</dt><dd>used — but MDS lacks mds_z; validate-output checks this"
        in html
    )
    # The run-wide remedy is gone. The MDS axis still says its z-score "needs --pon-model",
    # which is right for that one table: it was written without a PON.
    assert "for anything comparative" not in html and "No panel of normals" not in html
    assert "validate-output" in html
    assert "disagree about the panel of normals" in html


def test_a_pon_with_no_baseline_for_a_table_is_not_a_disagreement(tmp_path):
    """The PON had no MDS baseline, so the stage was `unavailable` and MDS has no `mds_z`:
    validate-output passes this, and the page does not call it a disagreement either."""
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.8]}))
    _record(d, True, mds_z="unavailable")
    html = _report_html(d, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>used</dd>" in html
    assert "disagree about the panel of normals" not in html


def test_a_run_without_a_pon_keeps_its_note_on_columns_written_anyway(tmp_path):
    """FSR writes its normalised columns with or without a PON; without one they hold raw values.
    Their presence is not a PON, so a run the record says was not scored is not called a
    disagreement, and FSR keeps its note that those columns mean nothing without one."""
    d = tmp_path / SAMPLE
    columns = ["short_norm", "long_norm", "short_long_ratio", "short_long_log2"]
    _write(
        d,
        ".FSR.parquet",
        pd.DataFrame({"region": ["chr1:0-100000"], **{c: [1.0] for c in columns}}),
    )
    _record(d, False)
    html = _report_html(d, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>none</dd>" in html
    assert "disagree about the panel of normals" not in html
    assert "No panel of normals was used.</strong> long_norm, short_long_log2" in html


def test_a_record_saying_no_pon_owes_no_pon_column(tmp_path):
    """OCF written without `ocf_z`, as a run without a PON writes it, beside a record that says
    no PON: validate-output requires no z-score here, and the page names no disagreement.
    """
    d = tmp_path / SAMPLE
    _write(
        d, ".OCF.offtarget.parquet", pd.DataFrame({"tissue": ["Liver"], "OCF": [1.1]})
    )
    _record(d, False)
    html = _report_html(d, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>none</dd>" in html
    assert "disagree about the panel of normals" not in html


def test_a_record_the_report_cannot_read_does_not_answer_for_the_pon(
    sample_dir, tmp_path
):
    """A record refused for storing a name as a number is not used for the PON either, as it
    is not used for the GC curve: with the PON tables unreadable too, the answer is unknown.
    """
    for t in describe_sample(sample_dir).present:
        if t.meaning and t.meaning.pon_columns:
            (sample_dir / f"{SAMPLE}{t.suffix}").write_bytes(b"")
    _record(sample_dir, True, sample_id=123)
    html = _report_html(sample_dir, tmp_path / "report.html")
    assert "<dt>Panel of normals</dt><dd>unknown" in html


def test_not_assessable_axes_are_excluded_from_the_denominator(sample_dir):
    """ "2 of 4" when two cannot be judged would understate agreement."""
    verdict = compute_verdict(sample_dir)
    assert len(verdict.assessable) == 4
    assert verdict.headline == "2 of 4 assessable axes agree"


def test_one_agreeing_axis_is_called_a_hypothesis(tmp_path):
    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"mds_z": [-5.0]}))
    assert "hypothesis" in compute_verdict(d).summary


def test_the_threshold_is_an_argument_not_a_constant(sample_dir):
    """It is conventional and tunable, and the report says so."""
    loose = compute_verdict(sample_dir, z_threshold=0.1)
    strict = compute_verdict(sample_dir, z_threshold=10.0)
    assert len(loose.agreeing) > len(strict.agreeing)
    assert strict.agreeing == []
    assert DEFAULT_Z_THRESHOLD == 2.0


def test_the_verdict_never_claims_a_clinical_finding(sample_dir):
    """It reports convergence between measurements, nothing more."""
    text = compute_verdict(sample_dir).summary.lower()
    for word in ("diagnos", "positive for", "patient has", "malignan"):
        assert word not in text


# ---------------------------------------------------------------------------
# Charts refuse rather than approximate
# ---------------------------------------------------------------------------


def test_a_constant_column_is_reported_not_plotted():
    """A flat line looks like a measurement; "constant" does not."""
    fsr = pd.DataFrame({"short_long_log2": [0.5] * 40})
    chart = plots.short_long_spread(fsr)
    assert not chart.drawn
    assert "constant" in chart.reason


def test_an_absent_table_gives_a_reason_not_an_empty_axis():
    chart = plots.fragment_size_density(None)
    assert not chart.drawn and chart.reason
    chart = plots.short_long_spread(pd.DataFrame({"region": ["1:0-1"]}))
    assert "pon-model" in chart.reason.lower()


def test_the_gc_curve_is_not_shown_as_applied_when_the_record_says_it_was_not():
    """A factor table beside the record is no proof that any feature used it: a refit no
    extraction wrote, for one. The chart captioned "the weight applied to each fragment" says so
    instead of drawing it."""
    factors = pd.DataFrame(
        {
            "gc_percent": [30, 50, 70, 30, 50, 70],
            "correction_factor": [0.9, 1.0, 1.2, 0.8, 1.0, 1.3],
        }
    )
    reason = "none:beside the BED but not extraction's, whose record says it wrote none"
    record = pd.DataFrame(
        [
            {
                "gc_correction_applied_offtarget": False,
                "gc_factors_offtarget": reason,
            }
        ]
    )
    chart = plots.gc_correction_curve(factors, record)
    assert not chart.drawn
    assert "not applied" in chart.reason and "not extraction's" in chart.reason
    tables = {".correction_factors.parquet": factors, ".metadata.parquet": record}
    (built,) = [
        c
        for c in plots.build_charts(tables)
        if c.suffix == ".correction_factors.parquet"
    ]
    assert not built.drawn and "not applied" in built.reason


@pytest.mark.parametrize(
    "reason", ["none:gc correction disabled", "none:not found beside the BED"]
)
def test_the_gc_curve_says_absent_when_there_is_no_table(reason):
    """No table and a record saying none was applied, as `extract --no-gc-correct` or a panel whose
    off-target table could not be fitted leaves: the chart says the factors are absent, never that
    a table was found."""
    record = pd.DataFrame(
        [{"gc_correction_applied_offtarget": False, "gc_factors_offtarget": reason}]
    )
    for chart in (
        plots.gc_correction_curve(None, record),
        *[
            c
            for c in plots.build_charts({".metadata.parquet": record})
            if c.suffix == ".correction_factors.parquet"
        ],
    ):
        assert not chart.drawn
        assert chart.reason == "correction factors absent", chart.reason


def test_charts_are_tagged_with_the_table_they_explain():
    """They render inside that table's section, not in a gallery."""
    for chart in plots.build_charts({}):
        assert chart.suffix.startswith(".") and chart.suffix.endswith(".parquet")


def test_every_act_of_the_report_structure_is_covered():
    """The plan is a five-act structure; earlier revisions covered seven of it."""
    suffixes = {c.suffix for c in plots.build_charts({})}
    for expected in (
        ".FSD.parquet",
        ".FSC.parquet",
        ".FSR.parquet",
        ".mFSD.parquet",
        ".EndMotif.parquet",
        ".EndMotif1mer.parquet",
        ".MDS.gene.parquet",
        ".WPS_background.parquet",
        ".ATAC.parquet",
        ".TFBS.parquet",
        ".UXM.parquet",
    ):
        assert expected in suffixes, f"no chart for {expected}"


def test_a_drawn_chart_renders_its_title():
    """Titles were only emitted on the not-drawn branch.

    Every figure that worked arrived without a heading, leaving the reader to
    infer from the caption what they were looking at.
    """
    from krewlyzer.validate.htmlreport import _figure_html

    drawn = plots.fragment_size_density(
        pd.DataFrame({"region": ["chr1"], "65-69": [10.0], "70-74": [20.0]})
    )
    assert drawn.drawn
    assert "Fragment size distribution" in _figure_html(drawn, 0)

    absent = plots.fragment_size_density(None)
    assert "Fragment size distribution" in _figure_html(absent, 1)


# ---------------------------------------------------------------------------
# mFSD: the zero that is not a measurement
# ---------------------------------------------------------------------------


def _mfsd(rows) -> pd.DataFrame:
    return pd.DataFrame(rows)


def test_a_variant_with_no_alt_fragment_is_never_placed_on_the_size_axis():
    """`ALT_MeanSize` is 0 when nothing was observed.

    `0 - REF` is about -190 bp, which on this axis is the most tumour-like
    value there is. It has to be shown off-scale or not at all.
    """
    df = _mfsd(
        [
            dict(Chrom="17", Pos=1, REF_MeanSize=190.0, ALT_MeanSize=0.0, ALT_Count=0),
            dict(
                Chrom="5", Pos=2, REF_MeanSize=190.0, ALT_MeanSize=196.0, ALT_Count=58
            ),
        ]
    )
    chart = plots.mutant_fragment_sizes(df)
    assert chart.drawn
    measured, unobserved = chart.figure.data[0], chart.figure.data[1]
    assert list(measured.x) == [6.0], "only the observed variant is on the size axis"
    assert list(unobserved.x) == [0] and list(unobserved.y) == [0]
    assert "not a measurement" in unobserved.hovertemplate


def test_unobserved_variants_are_shown_rather_than_dropped():
    """Their absence is a finding; silently omitting them hides it."""
    df = _mfsd(
        [
            dict(Chrom="1", Pos=1, REF_MeanSize=190.0, ALT_MeanSize=0.0, ALT_Count=0),
            dict(
                Chrom="2", Pos=2, REF_MeanSize=190.0, ALT_MeanSize=170.0, ALT_Count=30
            ),
        ]
    )
    chart = plots.mutant_fragment_sizes(df)
    assert "no ALT-supporting fragment" in chart.caption
    assert len(chart.figure.data) == 2


def test_mfsd_scales_to_many_variants_without_growing_unboundedly():
    """One row per variant made a 12,000-pixel figure at n=300."""
    many = _mfsd(
        [
            dict(
                Chrom="1",
                Pos=i,
                REF_MeanSize=190.0,
                ALT_MeanSize=180.0 + i % 20,
                ALT_Count=10 + i,
            )
            for i in range(300)
        ]
    )
    few = _mfsd(
        [dict(Chrom="1", Pos=1, REF_MeanSize=190.0, ALT_MeanSize=180.0, ALT_Count=10)]
    )
    tall, short = (
        plots.mutant_fragment_sizes(many).figure.layout.height,
        plots.mutant_fragment_sizes(few).figure.layout.height,
    )
    assert tall == short, "height must not scale with variant count"
    assert tall < 600


def test_a_log_axis_is_not_used_when_it_would_hide_the_zero_points():
    """Zero cannot be drawn on a log axis, so those markers would vanish."""
    with_zero = _mfsd(
        [
            dict(Chrom="1", Pos=1, REF_MeanSize=190.0, ALT_MeanSize=0.0, ALT_Count=0),
            dict(Chrom="2", Pos=2, REF_MeanSize=190.0, ALT_MeanSize=170.0, ALT_Count=5),
            dict(
                Chrom="3", Pos=3, REF_MeanSize=190.0, ALT_MeanSize=175.0, ALT_Count=5000
            ),
        ]
    )
    assert plots.mutant_fragment_sizes(with_zero).figure.layout.yaxis.type != "log"


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------


def test_the_report_renders_end_to_end(sample_dir):
    from krewlyzer.core.output_utils import read_table
    from krewlyzer.validate.htmlreport import render_html

    described = describe_sample(sample_dir)
    tables = {
        t.suffix: read_table(sample_dir / f"{SAMPLE}{t.suffix}")
        for t in described.tables
    }
    html = render_html(
        described, compute_verdict(sample_dir), plots.build_charts(tables), tables
    )

    assert html.startswith("<!doctype html>") and html.rstrip().endswith("</html>")
    assert 'data-mode="dark"' in html, "theme toggle missing"
    assert "no panel of normals" in html.lower() or "Panel of normals" in html


def test_the_report_does_not_claim_what_kreview_reads(sample_dir):
    """That is a fact about another repository, kept in sync by nothing.

    The report says what *this* repo gates on instead, which is true by
    construction.
    """
    from krewlyzer.validate.htmlreport import render_html

    html = render_html(describe_sample(sample_dir), compute_verdict(sample_dir), [], {})
    assert "read downstream" not in html
    assert ">gated<" in html or ">inventory<" in html


def test_a_run_without_a_pon_is_flagged_prominently(tmp_path):
    """Without one, most of the interpretable surface is absent."""
    from krewlyzer.validate.htmlreport import detect_pon, render_html

    d = tmp_path / SAMPLE
    _write(d, ".MDS.parquet", pd.DataFrame({"Sample": [SAMPLE], "MDS": [0.8]}))
    described = describe_sample(d)
    assert detect_pon(described) == "none"
    html = render_html(described, compute_verdict(d), [], {})
    assert "No panel of normals in this run" in html


def test_a_pon_run_is_detected_from_its_output(sample_dir):
    from krewlyzer.validate.htmlreport import detect_pon

    assert detect_pon(describe_sample(sample_dir)) == "used"


# ---------------------------------------------------------------------------
# Whole-genome runs
# ---------------------------------------------------------------------------
#
# A panel run splits OCF into on- and off-target; a whole-genome run writes
# neither and emits a plain `.OCF.parquet`. Every reader here originally looked
# only for the panel pair, so a WGS sample reported OCF absent with the file
# sitting in the directory -- and losing an axis makes the verdict *look*
# stronger, because the denominator shrinks with it.


def _wgs_ocf(tmp_path: Path) -> Path:
    d = tmp_path / SAMPLE
    _write(
        d,
        ".OCF.parquet",
        pd.DataFrame(
            {
                "tissue": ["Liver", "Tcell", "Lung"],
                "OCF": [12.0, 4.0, 6.0],
                "ocf_z": [3.4, -0.2, 0.8],
            }
        ),
    )
    return d


def test_a_whole_genome_ocf_table_is_read(tmp_path):
    directory = _wgs_ocf(tmp_path)
    axis = next(
        a for a in compute_verdict(directory).axes if a.name == "Tissue shedding"
    )
    assert axis.support is Support.AGREES, axis.reason
    assert axis.value == pytest.approx(3.4)
    assert "Liver" in (axis.detail or "")


def test_a_whole_genome_run_keeps_the_tissue_axis_in_the_denominator(tmp_path):
    """The failure mode is silent: fewer axes, so a higher fraction agreeing."""
    verdict = compute_verdict(_wgs_ocf(tmp_path))
    assert "Tissue shedding" in {a.name for a in verdict.assessable}


def test_the_panel_split_still_wins_when_both_exist(tmp_path):
    """Off-target is the unbiased view where capture applies, so it ranks first."""
    directory = _wgs_ocf(tmp_path)
    _write(
        directory,
        ".OCF.offtarget.parquet",
        pd.DataFrame({"tissue": ["Colon"], "OCF": [9.0], "ocf_z": [5.5]}),
    )
    axis = next(
        a for a in compute_verdict(directory).axes if a.name == "Tissue shedding"
    )
    assert axis.value == pytest.approx(5.5)
    assert "Colon" in (axis.detail or "")


def test_the_ocf_chart_reads_the_whole_genome_table(tmp_path):
    """verdict and plots must not disagree about which file exists."""
    directory = _wgs_ocf(tmp_path)
    described = describe_sample(directory)
    from krewlyzer.core.output_utils import read_table

    tables = {
        t.suffix: read_table(directory / f"{described.sample_id}{t.suffix}")
        for t in described.tables
    }
    ocf_charts = [c for c in plots.build_charts(tables) if "OCF" in c.suffix]
    assert ocf_charts, "no chart is tagged with an OCF table"
    assert all(c.drawn for c in ocf_charts), [c.reason for c in ocf_charts]


def test_every_optional_output_can_be_interpreted():
    """An ungated table still gets a section, so it still needs a meaning.

    All six shipped without one: `report` drew the mFSD chart and put no
    explanation beside it, because the registry test keyed on CONTRACT alone.
    """
    from krewlyzer.validate.contract import NOT_CONSUMED
    from krewlyzer.validate.meaning import MEANINGS

    missing = sorted(s for s in NOT_CONSUMED if s not in MEANINGS)
    assert not missing, f"optional outputs with no interpretation: {missing}"
