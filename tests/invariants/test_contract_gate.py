"""The gate must fail on bad input.

On real output the gate currently only ever reports the same four findings, so
without deliberately broken fixtures an assertion that it "passes" would be
indistinguishable from `return True`. Everything here builds a directory that
is wrong in one specific way and checks the gate says so.
"""

from __future__ import annotations

import pandas as pd
import pytest

from krewlyzer.validate import EXIT_PASS, EXIT_STRUCTURAL, EXIT_VIOLATION, run
from krewlyzer.validate.contract import (
    CONTRACT,
    FRAGMENTS_TABLE,
    NOT_CONSUMED,
    ColumnRule,
    Kind,
    Vary,
)
from krewlyzer.validate.findings import Category, Severity
from krewlyzer.validate.gate import check_sample

from .synth_outputs import write_cohort

pytestmark = pytest.mark.invariant


def _ids(result, category=None):
    return {f.id for f in result.findings if category is None or f.category is category}


@pytest.mark.parametrize(
    "alike",
    [
        {},
        {
            "has_supplementary": 0,
            "soft_clip_end_left": 0,
            "soft_clip_end_right": 0,
            "soft_clip_inner_left": 0,
            "soft_clip_inner_right": 0,
        },
        {"mean_bq_left": float("nan"), "mean_bq_right": float("nan")},
    ],
    ids=[
        "varied",
        "an_aligner_that_neither_splits_nor_clips_a_read",
        "bams_without_base_qualities",
    ],
)
def test_wellformed_cohort_passes(alike, tmp_path):
    """``alike``: columns of the fragments file that hold this in every sample, and may."""
    for sample in write_cohort(tmp_path, n_samples=3):
        path = tmp_path / sample / f"{sample}{FRAGMENTS_TABLE}"
        pd.read_parquet(path).assign(**alike).to_parquet(path)
    result = run(tmp_path)
    assert result.exit_code == EXIT_PASS, [
        f.message for f in result.findings if f.severity is Severity.ERROR
    ]


def test_a_skip_pon_cohort_passes_without_the_pon_columns(tmp_path):
    """`--skip-pon` is a legitimate run, not a broken one.

    A run with no PON, one whose PON the version guard refused, and a
    deliberate `--skip-pon` all produce output with no z-scores. Requiring the
    PON-derived columns unconditionally would fail all three.
    """
    write_cohort(tmp_path, n_samples=3, pon_applied=False)
    result = run(tmp_path)
    assert result.exit_code == EXIT_PASS, [
        f.message for f in result.findings if f.severity is Severity.ERROR
    ]


def test_pon_scoring_that_vanished_is_caught(tmp_path):
    """The gap this closes.

    Twice in 0.9.0 the WPS scoring was written somewhere nothing reads -- once
    to a `.WPS.tsv`, once to `{sample}.parquet` after `with_suffix` ate the
    `.WPS`. Both times a raw `.WPS.parquet` shipped and passed every check,
    because the contract declared none of the columns PON scoring produces.

    Now a sample that says it was scored must show the evidence.
    """
    write_cohort(tmp_path, n_samples=3)
    for sample in ("S0", "S1", "S2"):
        path = tmp_path / sample / f"{sample}.WPS.parquet"
        frame = pd.read_parquet(path)
        frame.drop(
            columns=[c for c in frame.columns if c.startswith("wps_nuc_z")]
        ).to_parquet(path, index=False)

    result = run(tmp_path)
    assert result.exit_code != EXIT_PASS, "scoring vanished and the gate passed"
    ids = _ids(result)
    assert "WPS.MISSING_COLUMN.wps_nuc_z" in ids, ids
    message = next(f.message for f in result.findings if "wps_nuc_z" in f.message)
    assert "pon_applied=True" in message, (
        "the finding must say why the column was expected, or a reader cannot "
        "tell it from a --skip-pon run"
    )


def test_an_unscored_sample_claiming_otherwise_is_caught(tmp_path):
    """The marker and the tables must agree.

    `pon_applied=True` with no z-scores anywhere is the shape of a run whose
    scoring step failed after the metadata was stamped.
    """
    write_cohort(tmp_path, n_samples=2, pon_applied=False)
    for sample in ("S0", "S1"):
        marker = tmp_path / sample / f"{sample}.metadata.parquet"
        frame = pd.read_parquet(marker)
        frame["pon_applied"] = True
        frame.to_parquet(marker, index=False)

    result = run(tmp_path)
    assert result.exit_code != EXIT_PASS
    ids = _ids(result)
    assert any(i.startswith("WPS.MISSING_COLUMN.") for i in ids), ids
    assert any(i.startswith("FSD.MISSING_COLUMN.") for i in ids), ids


@pytest.mark.parametrize(
    "pon_applied, severity",
    [(True, Severity.ERROR), (False, Severity.SKIP)],
    ids=["scored", "unscored"],
)
def test_an_empty_z_score_is_by_design_only_in_an_unscored_cohort(
    tmp_path, pon_applied, severity
):
    """TFBS's `z_score` is NaN with no PON, and also when the PON that scored the sample holds no
    TFBS baseline (`process_region_entropy`). Only the first is by design: the second is scoring
    that is missing from every sample, and must not pass as a SKIP."""
    for sample in write_cohort(tmp_path, n_samples=3, pon_applied=pon_applied):
        path = tmp_path / sample / f"{sample}.TFBS.parquet"
        pd.read_parquet(path).assign(z_score=float("nan")).to_parquet(path, index=False)

    found = [
        f.severity for f in run(tmp_path).findings if f.id == "TFBS.DEGENERACY.z_score"
    ]
    assert found == [severity]


def test_a_directory_with_no_provenance_is_reported(tmp_path):
    """A cohort you cannot identify is a cohort you cannot bless.

    0.9.0 changed what several columns mean, so "which build wrote this?" is
    not optional metadata. A directory from an older build says nothing, and
    the gate says so rather than assuming.
    """
    write_cohort(tmp_path, n_samples=2)
    for sample in ("S0", "S1"):
        marker = tmp_path / sample / f"{sample}.metadata.parquet"
        frame = pd.read_parquet(marker)
        frame.drop(columns=["krewlyzer_version"]).to_parquet(marker, index=False)

    result = run(tmp_path)
    assert result.exit_code != EXIT_PASS
    assert "metadata.MISSING_COLUMN.krewlyzer_version" in _ids(result)


def test_missing_completion_marker_is_an_error(tmp_path):
    write_cohort(tmp_path, n_samples=3)
    (tmp_path / "S1" / "S1.metadata.parquet").unlink()

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    marker = [f for f in result.findings if f.category is Category.COMPLETION]
    assert (
        marker
    ), "a sample without .metadata.parquet is dropped from the cohort silently"
    assert marker[0].samples == ["S1"]


def test_constant_column_is_a_degeneracy_error(tmp_path):
    """The WPS_background failure mode, reproduced deliberately."""
    write_cohort(tmp_path, n_samples=3)
    for sample in ("S0", "S1", "S2"):
        path = tmp_path / sample / f"{sample}.WPS_background.parquet"
        df = pd.read_parquet(path)
        df["nrl_bp"] = 150.0
        df.to_parquet(path, index=False)

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    assert "WPS_background.DEGENERACY.nrl_bp" in _ids(result, Category.DEGENERACY)


def test_single_sample_skips_rather_than_passes_degeneracy(tmp_path):
    """One sample cannot demonstrate variation; SKIP is the honest verdict."""
    write_cohort(tmp_path, n_samples=1)

    result = run(tmp_path, min_samples=3)

    skipped = [
        f
        for f in result.findings
        if f.category is Category.DEGENERACY and f.severity is Severity.SKIP
    ]
    assert skipped, "cross-sample degeneracy must not silently pass at n=1"
    assert not [
        f
        for f in result.findings
        if f.category is Category.DEGENERACY and f.severity is Severity.ERROR
    ], "a single sample cannot prove a column is constant either"


def test_min_samples_cannot_be_lowered_below_two(tmp_path):
    """--min-samples 1 must not turn every column into a false positive.

    With a single sample every signature is trivially identical, so an
    unclamped floor would report the entire cohort as degenerate.
    """
    write_cohort(tmp_path, n_samples=1)

    result = run(tmp_path, min_samples=1)

    assert not [
        f
        for f in result.findings
        if f.category is Category.DEGENERACY and f.severity is Severity.ERROR
    ], "one sample cannot establish that anything is constant"


def test_unreadable_parquet_is_structural_not_a_violation(tmp_path):
    """Exit 2 means 'not comparable' so a caller can retry instead of paging."""
    write_cohort(tmp_path, n_samples=3)
    (tmp_path / "S1" / "S1.FSC.parquet").write_bytes(b"not a parquet file")

    result = run(tmp_path)

    assert result.exit_code == EXIT_STRUCTURAL
    assert any(f.category is Category.STRUCTURAL for f in result.findings)


def test_empty_directory_is_structural(tmp_path):
    result = run(tmp_path)
    assert result.exit_code == EXIT_STRUCTURAL
    assert "INPUT.NO_SAMPLES" in _ids(result)


def test_stray_numeric_column_in_fsd_is_caught(tmp_path):
    """Consumers treat every unexpected numeric FSD column as a size bucket."""
    write_cohort(tmp_path, n_samples=3)
    path = tmp_path / "S0" / "S0.FSD.parquet"
    df = pd.read_parquet(path)
    df["mean_gc"] = 0.41
    df.to_parquet(path, index=False)

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    assert "FSD.FSD_ONLY_SIZE_BINS" in _ids(result, Category.DOMAIN)


def test_bare_chromosome_names_are_caught(tmp_path):
    write_cohort(tmp_path, n_samples=3)
    path = tmp_path / "S0" / "S0.FSC.parquet"
    df = pd.read_parquet(path)
    df["chrom"] = [c.removeprefix("chr") for c in df["chrom"]]
    df.to_parquet(path, index=False)

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    assert "FSC.CHR_PREFIXED" in _ids(result, Category.DOMAIN)


def _wrong_kind(result, finding_id):
    return [f for f in result.findings if f.id == finding_id]


def test_a_declared_name_column_stored_as_numbers_says_to_regenerate(tmp_path):
    """As an older krewlyzer left gene 01017: the integer 1017. One finding, with what to do."""
    write_cohort(tmp_path, n_samples=3)
    path = tmp_path / "S0" / "S0.FSC.gene.parquet"
    df = pd.read_parquet(path)
    df["gene"] = range(1017, 1017 + len(df))
    df.to_parquet(path, index=False)

    result = run(tmp_path)

    found = _wrong_kind(result, "FSC.gene.WRONG_KIND.gene")
    assert len(found) == 1, [f.id for f in result.findings]
    assert found[0].severity is Severity.ERROR
    assert found[0].category is Category.SCHEMA
    assert "re-run run-all for this sample" in found[0].message
    assert result.exit_code == EXIT_VIOLATION


@pytest.mark.parametrize("suffix", [".FSC.regions", ".MDS.exon"])
def test_an_undeclared_name_column_stored_as_numbers_is_caught(tmp_path, suffix):
    """The contract declares no `chrom` in either table, so the gate never read it."""
    write_cohort(tmp_path, n_samples=3)
    path = tmp_path / "S0" / f"S0{suffix}.parquet"
    df = pd.read_parquet(path)
    df["chrom"] = 17  # int64
    df.to_parquet(path, index=False)

    result = run(tmp_path)

    found = _wrong_kind(result, f"{suffix[1:]}.WRONG_KIND.chrom")
    assert len(found) == 1, [f.id for f in result.findings]
    assert found[0].severity is Severity.ERROR
    assert "re-run run-all for this sample" in found[0].message


def test_a_gc_field_of_the_record_stored_as_the_wrong_kind_is_caught(tmp_path):
    """Every field an extraction records on its GC models: a hash read back as a number, or a count
    or share as text, names no model and cannot be compared."""
    from krewlyzer.core.gc_assets import gc_model_fields

    fields = gc_model_fields({}, None)
    wrong = {
        name: 1017 if isinstance(value, str) else "many"
        for name, value in fields.items()
    }
    (name,) = write_cohort(tmp_path, n_samples=1)
    path = tmp_path / name / f"{name}.metadata.parquet"
    row = pd.read_parquet(path)

    def caught(values) -> set:
        row.assign(**values).to_parquet(path, index=False)
        found = check_sample(name, tmp_path / name)[0]
        return {f.column for f in found if ".WRONG_KIND." in f.id}

    assert caught(fields) == set()
    assert caught(wrong) == set(fields)


def test_a_cohort_with_text_names_has_no_wrong_kind_finding(tmp_path):
    """The control: the synthetic cohort stores every name as text."""
    write_cohort(tmp_path, n_samples=3)
    assert not [i for i in _ids(run(tmp_path)) if ".WRONG_KIND." in i]


def test_missing_consumed_table_is_an_error(tmp_path):
    write_cohort(tmp_path, n_samples=3)
    (tmp_path / "S2" / "S2.MDS.gene.parquet").unlink()

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    assert any(
        f.category is Category.MISSING
        and f.severity is Severity.ERROR
        and f.table == ".MDS.gene.parquet"
        for f in result.findings
    )


def test_scatter_gather_matches_a_single_pass(tmp_path):
    """Per-sample fingerprints plus a gather must equal the monolithic run.

    This is the property the Nextflow split depends on: the scatter step never
    sees another sample, so degeneracy has to survive the round trip through
    fingerprints intact.
    """
    from krewlyzer.validate.gate import Fingerprint, check_sample, evaluate_cohort

    write_cohort(tmp_path, n_samples=3)
    for sample in ("S0", "S1", "S2"):
        path = tmp_path / sample / f"{sample}.WPS_background.parquet"
        df = pd.read_parquet(path)
        df["nrl_bp"] = 150.0
        df.to_parquet(path, index=False)

    fps = []
    for sample in ("S0", "S1", "S2"):
        sample_findings, fp = check_sample(sample, tmp_path / sample)
        assert not [f for f in sample_findings if f.severity is Severity.ERROR], (
            "a constant column is invisible to a single sample -- that is why "
            "the cohort step exists"
        )
        out = tmp_path / f"{sample}.fingerprint.json"
        fp.save(out)
        fps.append(Fingerprint.load(out))

    cohort = evaluate_cohort(fps)

    assert any(
        f.id == "WPS_background.DEGENERACY.nrl_bp" and f.severity is Severity.ERROR
        for f in cohort
    ), "the gather step must catch what no single sample can"


def test_run_all_validation_artifacts(tmp_path):
    """Pins the composition run-all uses, so a signature change can't break it.

    run-all writes both artifacts on every Parquet run and never changes its
    exit code without --strict-validation. The fingerprint in particular has to
    land: it is what makes validate-cohort affordable later.
    """
    from krewlyzer.validate.gate import Result, check_sample
    from krewlyzer.validate.report import to_json

    from .synth_outputs import write_sample

    write_sample(tmp_path, "S0", 0)
    sample_dir = tmp_path / "S0"

    findings, fingerprint = check_sample("S0", sample_dir)
    fingerprint.save(sample_dir / "S0.fingerprint.json")
    to_json(
        Result(findings=findings, samples=["S0"], fingerprints=[fingerprint]),
        sample_dir / "S0.validation.json",
        "0.8.3",
    )

    assert (sample_dir / "S0.fingerprint.json").exists()
    assert (sample_dir / "S0.validation.json").exists()
    assert not [f for f in findings if f.severity is Severity.ERROR]


@pytest.mark.parametrize("stale", ["1", "2"])
def test_fingerprint_version_mismatch_is_rejected(tmp_path, stale):
    """A stale fingerprint must not be silently compared against a fresh one.

    Version 1 hashed only a column's first 2000 rows; version 2 reduced a list column with a plain
    mean, so one NaN bin made the row NaN. Either signs the same table differently from the
    current version; compared, they would hide a degenerate column. The refusal says how to
    regenerate one.
    """
    from krewlyzer.validate.gate import Fingerprint

    path = tmp_path / "old.json"
    path.write_text(
        f'{{"fingerprint_version": "{stale}", "sample": "S0", "observations": {{}}}}'
    )

    with pytest.raises(ValueError, match="fingerprint version.*--fingerprint-out"):
        Fingerprint.load(path)


def test_a_signature_covers_every_row():
    """Two columns equal over their first 2000 rows had one signature: only the head was hashed."""
    from krewlyzer.validate.degeneracy import column_signature

    first = pd.Series([1.0] * 2500)
    second = first.copy()
    second.iloc[2400] = 2.0

    assert column_signature(first, Kind.NUMERIC) != column_signature(
        second, Kind.NUMERIC
    )


def test_declaring_a_column_constant_requires_a_reason():
    """Silencing a degeneracy finding must cost a written justification."""
    with pytest.raises(ValueError, match="constant_reason"):
        ColumnRule("nrl_bp", Kind.NUMERIC, Vary.NEVER)

    ok = ColumnRule("group_id", Kind.STRING, Vary.NEVER, constant_reason="a key")
    assert ok.vary is Vary.NEVER


def test_contract_covers_the_consumer_surface():
    """Guards against a table quietly leaving the contract."""
    suffixes = {r.suffix for r in CONTRACT}
    for required in (
        ".metadata.parquet",
        ".WPS_background.parquet",
        ".MDS.gene.parquet",
        ".FSC.gene.parquet",
        ".EndMotif.parquet",
        ".OCF.ontarget.parquet",
    ):
        assert required in suffixes, f"{required} dropped out of the contract"
    assert len(suffixes) == len(CONTRACT), "duplicate suffix in CONTRACT"


def test_a_table_is_declared_once():
    """A table with column rules says on its rule whether kreview reads it (`consumed`).

    `NOT_CONSUMED` is the tables with no rules yet. `.OCF.parquet` was in both, so an absent one
    was an ERROR and a WARN at once, and `describe-output` contradicted the gate.
    """
    assert not {r.suffix for r in CONTRACT} & set(NOT_CONSUMED)


# -- Tables kreview does not read: values checked, absence not a fault ------------------------

_UXM_REGIONS = [f"chr1:{start}-{start + 600}" for start in range(0, 600_000, 200)]


def _uxm_table(**columns) -> pd.DataFrame:
    return pd.DataFrame({"region": _UXM_REGIONS, **columns})


def test_a_uxm_table_that_counted_nothing_is_degenerate(tmp_path):
    """No marker with a classified read, in every sample: `total` 0 and the shares `NaN`, as UXM
    writes a marker with none.

    UXM now refuses such a run, but the gate must still catch the table. It passed, because only
    the tables kreview reads had their values checked. kreview does not read UXM;
    `features.json` does, and UXM ships in Parquet. (A table from before `total` existed, which
    wrote 0 0 0, is `test_a_uxm_table_without_total_is_an_error`.)
    """
    nan = float("nan")
    names = write_cohort(tmp_path, n_samples=3)
    for name in names:
        _uxm_table(total=0, U=nan, X=nan, M=nan).to_parquet(
            tmp_path / name / f"{name}.UXM.parquet", index=False
        )

    result = run(tmp_path)

    assert result.exit_code == EXIT_VIOLATION
    errors = {f.id for f in result.findings if f.severity is Severity.ERROR}
    wanted = {f"UXM.DEGENERACY.{column}" for column in ("total", "U", "X", "M")}
    assert wanted <= errors, sorted(errors)


def test_a_uxm_table_without_total_is_an_error(tmp_path):
    """A table written before `total` existed. `features.json` reads whatever UXM table is there."""
    (name,) = write_cohort(tmp_path, n_samples=1)
    n = len(_UXM_REGIONS)
    _uxm_table(U=[0.5] * n, X=[0.25] * n, M=[0.25] * n).to_parquet(
        tmp_path / name / f"{name}.UXM.parquet", index=False
    )

    findings, _ = check_sample(name, tmp_path / name)

    assert ("UXM.MISSING_COLUMN.total", Severity.ERROR) in {
        (f.id, f.severity) for f in findings
    }


def test_an_absent_genome_wide_ocf_table_is_one_error(tmp_path):
    """It was declared both read and unread, so its absence was an ERROR and a WARN at once.

    kreview does not read it, but every run with OCF writes it, as it does the genome-wide `.sync`
    table: an absent one is a table the run dropped.
    """
    (name,) = write_cohort(tmp_path, n_samples=1)
    (tmp_path / name / f"{name}.OCF.parquet").unlink()

    findings, _ = check_sample(name, tmp_path / name)

    assert [(f.id, f.severity) for f in findings if f.table == ".OCF.parquet"] == [
        ("OCF.ABSENT", Severity.ERROR)
    ]


def test_uxm_tables_alike_only_where_nothing_was_measured_are_not_degenerate(tmp_path):
    """A capture panel covers few markers, so the first 2000 can be uncovered in every sample.

    Those rows are `total` 0 and `NaN` everywhere; the samples differ only further down. Hashing
    the first 2000 rows reported them as one table.
    """
    names = write_cohort(tmp_path, n_samples=3)
    n = len(_UXM_REGIONS)
    assert n > 2000
    for i, name in enumerate(names):
        covered = range(2100 + 10 * i, 2150 + 10 * i)
        frame = _uxm_table(
            total=[2 + i if row in covered else 0 for row in range(n)],
            U=[0.5 if row in covered else float("nan") for row in range(n)],
            X=[0.25 if row in covered else float("nan") for row in range(n)],
            M=[0.25 if row in covered else float("nan") for row in range(n)],
        )
        frame.to_parquet(tmp_path / name / f"{name}.UXM.parquet", index=False)

    result = run(tmp_path)

    assert not [
        f.id
        for f in result.findings
        if f.table == ".UXM.parquet" and f.severity is Severity.ERROR
    ]


_NAN = float("nan")
_UXM_ERRORS = "UXM.UXM_SHARES_FOLLOW_TOTAL"


def _one_uxm_sample(tmp_path, **columns) -> str:
    """One sample whose UXM table holds only the markers given."""
    (name,) = write_cohort(tmp_path, n_samples=1)
    rows = len(columns["total"])
    pd.DataFrame({"region": _UXM_REGIONS[:rows], **columns}).to_parquet(
        tmp_path / name / f"{name}.UXM.parquet", index=False
    )
    return name


def _uxm_errors(result) -> list:
    return [
        f.id
        for f in result.findings
        if f.table == ".UXM.parquet" and f.severity is Severity.ERROR
    ]


@pytest.mark.parametrize(
    "restored, total, source, problem",
    [
        pytest.param(0, 1_000_000, "reads", None, id="another-caller"),
        pytest.param(1_000_000, 1_000_000, "reference", None, id="marianas"),
        pytest.param(999_999, 1_000_000, "reference", "999999 of 1000000", id="some"),
        pytest.param(
            0, 1_000_000, "reference", "'reference'", id="none-from-the-reference"
        ),
        pytest.param(1_000_000, 1_000_000, "reads", "'reads'", id="all-from-the-reads"),
        pytest.param(
            1_000_000, 1_000_000, "mixed", "'mixed'", id="a-motif-from-a-read"
        ),
        pytest.param(0, 1_000_000, "mixed", "'mixed'", id="a-motif-from-the-reference"),
        pytest.param(1_000_000, 1_000_000, "none", None, id="no-motif"),
        pytest.param(
            999_999, 1_000_000, "none", "999999 of 1000000", id="some-and-no-motif"
        ),
        pytest.param(0, 0, "reference", None, id="motifs-of-read-2s-alone"),
        pytest.param(0, 0, "mixed", "'mixed'", id="read-2s-of-two-callers"),
        pytest.param("many", 1_000_000, "reference", "not a count", id="a-word"),
        pytest.param(None, 1_000_000, "reference", "not a count", id="no-value"),
        pytest.param(0, float("inf"), "reads", "not a count", id="no-end"),
        pytest.param(1.5, 1.5, "reference", "not a count", id="a-fraction"),
    ],
)
def test_a_record_restores_every_fragments_ends_or_none(
    tmp_path, restored, total, source, problem
):
    """One caller makes a BAM: all its reads are Marianas's or none is. A record in between comes
    from a BAM of two callers, whose motif tables mix letters of the reads and of the reference.
    No motif, or no fragment, says nothing of a second caller.
    A record that cannot be read is reported, and does not end the check of the cohort.
    """
    (name,) = write_cohort(tmp_path, n_samples=1)
    path = tmp_path / name / f"{name}.metadata.parquet"
    row = pd.read_parquet(path).assign(
        total_fragments=total, ends_restored=restored, end_motif_source=source
    )
    row.to_parquet(path, index=False)

    findings, _ = check_sample(name, tmp_path / name)

    found = [f for f in findings if f.id == "metadata.ENDS_RESTORED_ALL_OR_NONE"]
    assert [f.severity for f in found] == ([Severity.ERROR] if problem else [])
    if problem:
        assert problem in found[0].message and found[0].samples == [name]


@pytest.mark.parametrize(
    "columns",
    [
        pytest.param(
            dict(total=[2, 2], U=[1.0, 0.0], X=[0.0, 0.5], M=[0.0, 0.5]),
            id="equal-counts",
        ),
        pytest.param(
            dict(total=[2, 3], U=[1.0, 1.0], X=[0.0, 0.0], M=[0.0, 0.0]),
            id="equal-shares",
        ),
    ],
)
def test_uxm_markers_that_agree_are_not_flat(tmp_path, columns):
    """A custom marker file of a few markers, every one covered: markers can share a count or a
    share. That is biology, not a defect, and it was a `FLAT` ERROR."""
    _one_uxm_sample(tmp_path, **columns)

    assert not _uxm_errors(run(tmp_path))


@pytest.mark.parametrize(
    "columns, problem",
    [
        pytest.param(
            dict(total=[0], U=[_NAN], X=[_NAN], M=[_NAN]),
            "no marker has a classified read",
            id="counted-nothing",
        ),
        pytest.param(
            dict(total=[0, 2], U=[0.0, 0.5], X=[0.0, 0.5], M=[0.0, 0.0]),
            "where `total` is 0",
            id="zero-for-nan",
        ),
        pytest.param(
            dict(total=[2], U=[2.0], X=[0.0], M=[0.0]),
            "do not sum to 1",
            id="counts-as-shares",
        ),
        pytest.param(
            dict(total=[3, 4], U=[0.0, 0.0], X=[0.0, 0.0], M=[0.0, 0.0]),
            "do not sum to 1",
            id="round-zeros",
        ),
        pytest.param(
            dict(total=[3], U=[0.333334], X=[0.333334], M=[0.333334]),
            "do not sum to 1",
            id="near-miss",
        ),
        pytest.param(
            dict(total=[2], U=[1.0], X=[_NAN], M=[_NAN]),
            "do not sum to 1",
            id="nan-where-counted",
        ),
    ],
)
def test_a_uxm_table_that_breaks_its_promise_is_an_error(tmp_path, columns, problem):
    """`total` counts the classified reads; U, X and M are their shares, `NaN` where `total` is 0.

    A one-marker table that counted nothing passed: `FLAT` does not judge a one-row table. The
    check runs per sample, so run-all reports it too.
    """
    name = _one_uxm_sample(tmp_path, **columns)

    findings, _ = check_sample(name, tmp_path / name)

    found = [f for f in findings if f.id == _UXM_ERRORS]
    assert [f.severity for f in found] == [Severity.ERROR], [f.message for f in found]
    assert problem in found[0].message


@pytest.mark.parametrize(
    "columns",
    [
        pytest.param(
            dict(
                total=[25000, 3],
                U=[0.99996, 0.333333],
                X=[0.00004, 0.333333],
                M=[0.0, 0.333333],
            ),
            id="deep-marker",
        ),
        pytest.param(
            dict(total=[3], U=[0.333333], X=[0.333333], M=[0.333333]),
            id="thirds",
        ),
    ],
)
def test_a_uxm_table_as_uxm_writes_it_keeps_its_promise(tmp_path, columns):
    """Shares as UXM writes them, at six decimals: thirds sum to 0.999999. A share under 1e-4
    reads back as `4e-05`, which once made the check assume full precision, and fail the thirds.
    """
    name = _one_uxm_sample(tmp_path, **columns)

    findings, _ = check_sample(name, tmp_path / name)

    assert _UXM_ERRORS not in {f.id for f in findings}


@pytest.mark.parametrize(
    "columns",
    [
        pytest.param(
            dict(total=["2", "3"], U=[0.5, 1.0], X=[0.5, 0.0], M=[0.0, 0.0]),
            id="total-as-text",
        ),
        pytest.param(
            {
                c: pd.Series([], dtype="int64" if c == "total" else "float64")
                for c in ("total", "U", "X", "M")
            },
            id="no-rows",
        ),
    ],
)
def test_a_malformed_uxm_table_is_reported_by_its_rules_not_the_share_check(
    tmp_path, columns
):
    """Text in `total` is `WRONG_KIND`, and no rows is `ROWS`. The share check must not raise
    over either, or the whole sample is lost to a traceback."""
    name = _one_uxm_sample(tmp_path, **columns)

    findings, _ = check_sample(name, tmp_path / name)

    assert findings and _UXM_ERRORS not in {f.id for f in findings}


@pytest.mark.xfail(
    strict=True,
    reason="degeneracy is judged on too little data (#110): a few markers whose shares "
    "saturate at 0 or 1 look alike in every sample",
)
def test_a_cohort_of_a_few_saturated_uxm_markers_is_not_degenerate(tmp_path):
    names = write_cohort(tmp_path, n_samples=3)
    for i, name in enumerate(names):
        pd.DataFrame(
            {
                "region": _UXM_REGIONS[:2],
                "total": [2 + i, 3 + i],
                "U": [1.0, 1.0],
                "X": [0.0, 0.0],
                "M": [0.0, 0.0],
            }
        ).to_parquet(tmp_path / name / f"{name}.UXM.parquet", index=False)

    assert not _uxm_errors(run(tmp_path))


def test_the_nextflow_stub_writes_the_current_fingerprint_version():
    """A `-stub` run writes a placeholder fingerprint, which `validate-cohort` refuses if its
    version is not the gate's."""
    from pathlib import Path

    from krewlyzer.validate.gate import FINGERPRINT_VERSION

    module = (
        Path(__file__).parents[2] / "nextflow/modules/local/krewlyzer/validate_sample"
    )
    stub = (module / "main.nf").read_text()
    assert f'"fingerprint_version": "{FINGERPRINT_VERSION}"' in stub


def test_validate_cohort_refuses_a_version_1_fingerprint_and_says_how_to_regenerate(
    tmp_path,
):
    """run-all has written a version-1 `{sample}.fingerprint.json` beside every Parquet sample."""
    import json

    from typer.testing import CliRunner

    from krewlyzer.cli import app

    folder = tmp_path / "fingerprints"
    folder.mkdir()
    (folder / "S0.fingerprint.json").write_text(
        '{"fingerprint_version": "1", "sample": "S0", "observations": {}}'
    )
    report = tmp_path / "cohort.json"

    outcome = CliRunner().invoke(
        app, ["validate-cohort", str(folder), "--json-report", str(report)]
    )

    assert outcome.exit_code == EXIT_STRUCTURAL, outcome.output
    findings = json.loads(report.read_text())["findings"]
    (unreadable,) = [f for f in findings if f["id"] == "FINGERPRINT.UNREADABLE"]
    assert "--fingerprint-out" in unreadable["message"]
