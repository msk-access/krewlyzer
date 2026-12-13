"""The cohort report as a few printable lines, for the pipeline to show as WARNs.

The pipeline's cohort step only reports; it never fails the run. Its findings would then be
seen only by someone who opens the JSON, so the pipeline prints them. The lines are made here,
not in the workflow: an exception while Nextflow parses JSON in a `subscribe` ends the run, and
the caps on what is printed are then unit-tested, where CI runs them.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from krewlyzer.cli import app
from krewlyzer.validate.findings import Category, Finding, Severity
from krewlyzer.validate.gate import Fingerprint, Result, reconcile_fingerprints
from krewlyzer.validate.report import (
    MAX_FINDINGS_PRINTED,
    MAX_SAMPLES_PRINTED,
    warning_lines,
)

pytestmark = pytest.mark.unit


def _finding(i: int, samples, severity=Severity.ERROR) -> Finding:
    return Finding(
        id=f"TEST.F{i:02d}",
        severity=severity,
        category=Category.DEGENERACY,
        message=f"finding {i}",
        samples=list(samples),
    )


def test_warning_lines_cap_samples_and_findings():
    samples = [f"sample_{i:02d}" for i in range(MAX_SAMPLES_PRINTED + 3)]
    findings = [_finding(i, samples) for i in range(MAX_FINDINGS_PRINTED + 2)]
    lines = warning_lines(Result(findings=findings, samples=samples))

    finding_lines = lines[:MAX_FINDINGS_PRINTED]
    assert all(line.startswith("ERROR TEST.F") for line in finding_lines)
    for line in finding_lines:
        assert sum(name in line for name in samples) == MAX_SAMPLES_PRINTED
        assert line.endswith("and 3 more)")
    assert lines[MAX_FINDINGS_PRINTED] == (
        "... and 2 more finding(s); every one is in the report"
    )
    assert lines[-1] == (
        f"{MAX_FINDINGS_PRINTED + 2} error(s), 0 warning(s) across "
        f"{len(samples)} sample(s)"
    )
    assert len(lines) == MAX_FINDINGS_PRINTED + 2


def test_warning_lines_name_every_sample_under_the_cap():
    lines = warning_lines(Result(findings=[_finding(1, ["sample_01", "sample_02"])]))
    assert lines[0] == "ERROR TEST.F01: finding 1 (sample_01, sample_02)"


def test_warning_lines_leave_out_skip():
    """SKIP means "could not be judged" (too few samples, say): worth the report, not a WARN."""
    skipped = _finding(1, ["sample_01"], severity=Severity.SKIP)
    assert warning_lines(Result(findings=[skipped], samples=["sample_01"])) == []


def test_warning_lines_put_errors_before_warnings():
    lines = warning_lines(
        Result(
            findings=[
                _finding(1, [], severity=Severity.WARN),
                _finding(2, [], severity=Severity.ERROR),
            ]
        )
    )
    assert [line.split()[0] for line in lines[:2]] == ["ERROR", "WARN"]
    assert lines[-1] == "1 error(s), 1 warning(s) across 0 sample(s)"


def test_a_short_and_a_complete_cohort_give_different_lines():
    """Invariant 1 on what the pipeline prints."""
    short = warning_lines(
        Result(
            findings=reconcile_fingerprints(["sample_01", "sample_02"], ["sample_01"])
        )
    )
    complete = warning_lines(
        Result(findings=reconcile_fingerprints(["sample_01"], ["sample_01"]))
    )
    assert complete == []
    assert short and "EXPECTED.NO_FINGERPRINT" in short[0] and "sample_02" in short[0]


def test_validate_cohort_writes_the_warning_lines(tmp_path: Path):
    folder = tmp_path / "fingerprints"
    Fingerprint(sample="sample_01").save(folder / "sample_01.fingerprint.json")
    listing = tmp_path / "expected.txt"
    listing.write_text("sample_01\nsample_02\n")
    lines_out = tmp_path / "cohort.warnings.txt"
    outcome = CliRunner().invoke(
        app,
        [
            "validate-cohort",
            str(folder),
            "--expect",
            str(listing),
            "--warnings-out",
            str(lines_out),
            "--json-report",
            str(tmp_path / "cohort.json"),
            "--exit-zero",
        ],
    )
    assert outcome.exit_code == 0, outcome.output
    written = lines_out.read_text().splitlines()
    assert any(
        "EXPECTED.NO_FINGERPRINT" in line and "sample_02" in line for line in written
    )
    assert json.loads((tmp_path / "cohort.json").read_text())["exit_code"] == 1


FIXTURE_PON = Path(__file__).parents[1] / "data" / "fixtures" / "test.pon.parquet"


def _cohort(tmp_path: Path) -> Path:
    folder = tmp_path / "fingerprints"
    Fingerprint(sample="sample_01").save(folder / "sample_01.fingerprint.json")
    return folder


@pytest.mark.parametrize(
    "command, target, unit, checked",
    [
        ("validate-pon", lambda tmp: FIXTURE_PON, "models", [FIXTURE_PON.name]),
        ("validate-cohort", _cohort, "samples", ["sample_01"]),
    ],
)
def test_the_json_report_counts_what_it_checked(
    tmp_path: Path, command, target, unit, checked
):
    """validate-pon checks models, not samples: its report said ``n_samples: 0`` of every PON
    it checked (#99)."""
    report = tmp_path / "report.json"
    outcome = CliRunner().invoke(
        app, [command, str(target(tmp_path)), "--json-report", str(report)]
    )
    assert report.exists(), outcome.output
    payload = json.loads(report.read_text())
    other = {"models": "samples", "samples": "models"}[unit]
    assert payload[f"n_{unit}"] == len(checked) and payload[unit] == checked, payload
    assert f"n_{other}" not in payload and other not in payload, payload
