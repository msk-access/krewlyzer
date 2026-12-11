"""A sample that produced nothing is invisible, and there are two ways to vanish.

Everything else in the gate validates the samples it *finds*. Two failure modes
leave nothing to find, and both leave the cohort quietly smaller than intended:

* no output directory -- the job never ran, or died before creating one;
* a directory holding no Parquet -- ``discover_samples`` requires at least one
  ``{sample}.*.parquet``, so a job killed between mkdir and the first write is
  skipped exactly like a sample nobody submitted.

Only the third case, Parquet present but no completion marker, was ever caught.
At a handful of samples the other two are obvious; across 16,000 they are not,
and the consumer reads a short cohort without knowing it was short.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import json

from typer.testing import CliRunner

from krewlyzer.cli import app
from krewlyzer.validate.cli import read_expected
from krewlyzer.validate.gate import (
    Fingerprint,
    reconcile_expected,
    reconcile_fingerprints,
)

pytestmark = pytest.mark.unit

# Deliberately NOT identifier-shaped. Only the two documented placeholders are
# allowlisted in .gitleaks.toml, so a set of *distinct* ids in the real patient
# format -- which is what this test first used, varying the final digit -- is
# precisely what the PHI guard exists to stop, and the pre-commit hook rejected
# them. Reconciliation is plain string matching, so a realistic shape buys this
# test nothing and costs it a guard violation.
SAMPLES = [f"sample_{i:02d}" for i in range(1, 6)]


def _ids(findings, finding_id):
    for f in findings:
        if f.id == finding_id:
            return f.samples
    return None


def test_a_sample_with_no_directory_is_reported(tmp_path: Path):
    (tmp_path / SAMPLES[0]).mkdir()
    findings = reconcile_expected(tmp_path, SAMPLES[:2], [SAMPLES[0]])
    assert _ids(findings, "EXPECTED.NO_OUTPUT_DIRECTORY") == [SAMPLES[1]]


def test_a_directory_with_no_tables_is_reported_separately(tmp_path: Path):
    """Distinct from "never ran" because the remedies differ.

    An empty directory means the job started and died, so its logs exist and
    the failure is diagnosable. No directory at all usually means the job was
    never submitted. Collapsing them would send someone hunting for logs that
    were never written.
    """
    (tmp_path / SAMPLES[0]).mkdir()  # exists, discovery found nothing in it
    findings = reconcile_expected(tmp_path, SAMPLES[:1], [])
    assert _ids(findings, "EXPECTED.DIRECTORY_HAS_NO_TABLES") == [SAMPLES[0]]
    assert _ids(findings, "EXPECTED.NO_OUTPUT_DIRECTORY") is None


def test_an_unexpected_sample_warns_rather_than_fails(tmp_path: Path):
    """A WARN, because it does not corrupt anything -- but it must be visible.

    The usual cause is an identifier that does not round-trip between the
    samplesheet and the pipeline, and that makes every other count here wrong.
    """
    findings = reconcile_expected(tmp_path, SAMPLES[:1], [SAMPLES[0], "sample_99"])
    unexpected = [f for f in findings if f.id == "EXPECTED.UNEXPECTED_SAMPLE"]
    assert unexpected and unexpected[0].severity.value == "warn"
    assert unexpected[0].samples == ["sample_99"]


def test_a_complete_cohort_reports_nothing(tmp_path: Path):
    assert reconcile_expected(tmp_path, SAMPLES, list(SAMPLES)) == []


def test_duplicate_ids_do_not_inflate_the_denominator(tmp_path: Path):
    """A samplesheet listing a sample twice must not report it missing twice."""
    findings = reconcile_expected(tmp_path, [SAMPLES[0], SAMPLES[0]], [])
    missing = [f for f in findings if f.id == "EXPECTED.NO_OUTPUT_DIRECTORY"]
    assert missing[0].samples == [SAMPLES[0]]
    assert missing[0].evidence["expected"] == 1


def test_reads_the_sample_column_of_a_samplesheet(tmp_path: Path):
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "sample,bam,mfsd_bam,assay\n"
        + "".join(f"{s},/x/{s}.bam,/x/{s}.d.bam,xs1\n" for s in SAMPLES)
    )
    assert read_expected(sheet) == SAMPLES


def test_comment_and_blank_lines_in_a_samplesheet_are_not_samples(tmp_path: Path):
    """The pipeline skips ``#`` lines and lines of empty fields, before the
    header too; the gate checking its output must skip the same lines, or each
    comment is a sample reported missing."""
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "# cohort, batch 1\n\nsample,bam\n# a comment\n"
        + "".join(f"{s},/x/{s}.bam\n" for s in SAMPLES)
        + ",\n   \n"
    )
    assert read_expected(sheet) == SAMPLES


@pytest.mark.parametrize(
    "header",
    [",,\nsample,bam", " sample , bam", "﻿sample,bam"],
    ids=["a line of empty fields first", "spaces around names", "a byte-order mark"],
)
def test_reads_a_samplesheet_as_the_pipeline_does(tmp_path: Path, header: str):
    """The pipeline runs each of these sheets; Excel's "CSV UTF-8" writes the
    byte-order mark. Refused here, a good run could not be blessed."""
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        header + "\n" + "".join(f"{s},/x/{s}.bam\n" for s in SAMPLES), encoding="utf-8"
    )
    assert read_expected(sheet) == SAMPLES


def test_reads_the_samples_the_pipeline_runs_from_the_shipped_samplesheet():
    """The example users copy has five comment lines. Read as rows, they were
    five samples missing from a good run, an ERROR at the blessing gate."""
    shipped = Path(__file__).resolve().parents[2] / "nextflow" / "samplesheet.csv"
    assert read_expected(shipped) == [
        "ACCESS_V1_001",
        "ACCESS_V1_002",
        "ACCESS_V2_001",
        "WGS_001",
        "CUSTOM_001",
        "RERUN_001",
    ]


def test_reads_a_plain_list_ignoring_comments(tmp_path: Path):
    listing = tmp_path / "ids.txt"
    listing.write_text("# cohort\n" + "\n".join(SAMPLES) + "\n\n")
    assert read_expected(listing) == SAMPLES


@pytest.mark.parametrize(
    "layout",
    ["{ids}", "sample,bam\n{rows}"],
    ids=["plain list", "samplesheet"],
)
def test_ids_are_trimmed_as_the_pipeline_trims_them(tmp_path: Path, layout: str):
    """The pipeline trims each value with Groovy's `trim()`, which drops every
    character at or below U+0020 and nothing else, and runs the sample under what is
    left. Trimmed any other way, a sample that ran is reported missing beside an
    unexpected one: Python's `strip()` takes a non-breaking space off the end of an id
    and leaves a control character on it."""
    ids = ["\x01 S_ONE\t", "S_TWO "]
    listing = tmp_path / "ids.txt"
    listing.write_text(
        layout.format(
            ids="\n".join(ids) + "\n",
            rows="".join(f"{s},/x/a.bam\n" for s in ids),
        ),
        encoding="utf-8",
    )
    assert read_expected(listing) == ["S_ONE", "S_TWO "]


def test_a_csv_without_a_sample_column_is_an_error(tmp_path: Path):
    """Never guess at the first column.

    Reconciling against the wrong field reports every sample missing, which
    reads as a catastrophic run failure rather than a malformed input -- the
    most expensive possible way to be wrong here.
    """
    sheet = tmp_path / "wrong.csv"
    sheet.write_text("sample_id,bam\nsample_01,/x/a.bam\n")
    with pytest.raises(Exception, match="no 'sample' column"):
        read_expected(sheet)


def test_reconcile_expected_unexpected_text_is_unchanged(tmp_path: Path):
    """Regression guard: the UNEXPECTED finding is now built by a helper shared with the
    fingerprint reconciliation, and its id, severity and words must not move with it."""
    findings = reconcile_expected(tmp_path, SAMPLES[:1], [SAMPLES[0], "sample_99"])
    (unexpected,) = [f for f in findings if f.id == "EXPECTED.UNEXPECTED_SAMPLE"]
    assert unexpected.severity.value == "warn"
    assert unexpected.category.value == "completion"
    assert unexpected.message == (
        "1 sample(s) produced output but are not in the expected list. Usually an "
        "identifier that does not round-trip between the samplesheet and the pipeline, "
        "which makes the missing count above unreliable"
    )
    assert unexpected.evidence == {"unexpected": 1}


# -- The cohort step's half: fingerprints, not folders ----------------------------------
#
# The pipeline's cohort check never sees the results folder. It sees one fingerprint per
# sample whose run-all finished, so a sample whose run-all was refused, failed or ignored
# is simply absent from its inputs -- and the cohort passed without it.


def test_a_cohort_missing_a_fingerprint_names_it():
    findings = reconcile_fingerprints(SAMPLES[:2], [SAMPLES[0]])
    (missing,) = [f for f in findings if f.id == "EXPECTED.NO_FINGERPRINT"]
    assert missing.severity.value == "error"
    assert missing.category.value == "completion"
    assert missing.samples == [SAMPLES[1]]
    assert missing.evidence == {"expected": 2, "missing": 1}


def test_the_missing_fingerprint_message_names_every_cause():
    """No fingerprint does not mean the task failed. run-all catches a crash of its own output
    check, logs it and exits 0 with every table written, so a broken checker names every
    sample while the trace shows every task COMPLETED. The message must send the reader to
    that log line too, or a cohort-wide checker bug reads as a cohort-wide failure."""
    (missing,) = reconcile_fingerprints(SAMPLES[:2], [SAMPLES[0]])
    assert "did not finish or failed" in missing.message
    assert "Output validation failed to run" in missing.message
    assert "FINGERPRINT.UNREADABLE" in missing.message


def test_a_complete_cohort_has_no_fingerprint_finding():
    """With the test above, the invariant-1 pair: a short and a complete cohort differ."""
    assert reconcile_fingerprints(SAMPLES[:2], SAMPLES[:2]) == []


def test_a_fingerprint_not_expected_is_a_warning():
    findings = reconcile_fingerprints(SAMPLES[:1], [SAMPLES[0], "sample_99"])
    (unexpected,) = [f for f in findings if f.id == "EXPECTED.UNEXPECTED_SAMPLE"]
    assert unexpected.severity.value == "warn"
    assert unexpected.samples == ["sample_99"]
    assert not [f for f in findings if f.id == "EXPECTED.NO_FINGERPRINT"]


def test_a_repeated_expected_id_is_counted_once():
    findings = reconcile_fingerprints([SAMPLES[0], SAMPLES[0], SAMPLES[1]], [])
    (missing,) = [f for f in findings if f.id == "EXPECTED.NO_FINGERPRINT"]
    assert missing.samples == SAMPLES[:2]
    assert missing.evidence == {"expected": 2, "missing": 2}


def _cohort(tmp_path: Path, fingerprinted, expected):
    folder = tmp_path / "fingerprints"
    folder.mkdir()
    for sample in fingerprinted:
        Fingerprint(sample=sample).save(folder / f"{sample}.fingerprint.json")
    listing = tmp_path / "expected.txt"
    listing.write_text("\n".join(expected) + "\n")
    return folder, listing


def _validate_cohort(*args):
    outcome = CliRunner().invoke(app, ["validate-cohort", *map(str, args)])
    return outcome


def _report_ids(report: Path):
    payload = json.loads(report.read_text())
    return payload, {f["id"]: f["samples_affected"] for f in payload["findings"]}


def test_validate_cohort_expect_reports_the_missing_sample(tmp_path: Path):
    folder, listing = _cohort(tmp_path, SAMPLES[:2], SAMPLES[:3])
    report = tmp_path / "cohort.json"
    outcome = _validate_cohort(folder, "--expect", listing, "--json-report", report)
    assert outcome.exit_code == 1, outcome.output
    _, ids = _report_ids(report)
    assert ids["EXPECTED.NO_FINGERPRINT"] == [SAMPLES[2]]


def test_validate_cohort_exit_zero_keeps_the_verdict_in_the_report(tmp_path: Path):
    folder, listing = _cohort(tmp_path, SAMPLES[:2], SAMPLES[:3])
    report = tmp_path / "cohort.json"
    outcome = _validate_cohort(
        folder, "--expect", listing, "--json-report", report, "--exit-zero"
    )
    assert outcome.exit_code == 0, outcome.output
    payload, ids = _report_ids(report)
    assert payload["exit_code"] == 1
    assert ids["EXPECTED.NO_FINGERPRINT"] == [SAMPLES[2]]


def test_validate_cohort_with_no_fingerprints_and_expect_names_every_sample(
    tmp_path: Path,
):
    """Every run-all failed: the step still runs, and the report names every sample rather
    than saying only that it found no fingerprints."""
    folder, listing = _cohort(tmp_path, [], SAMPLES[:2])
    report = tmp_path / "cohort.json"
    outcome = _validate_cohort(folder, "--expect", listing, "--json-report", report)
    assert outcome.exit_code == 2, outcome.output  # FINGERPRINT.NONE is structural
    _, ids = _report_ids(report)
    assert "FINGERPRINT.NONE" in ids
    assert ids["EXPECTED.NO_FINGERPRINT"] == SAMPLES[:2]


def test_validate_cohort_without_expect_is_unchanged(tmp_path: Path):
    """Regression guard: without --expect, nothing is reconciled."""
    folder, _ = _cohort(tmp_path, SAMPLES[:2], SAMPLES[:3])
    report = tmp_path / "cohort.json"
    _validate_cohort(folder, "--json-report", report)
    _, ids = _report_ids(report)
    assert not [i for i in ids if i.startswith("EXPECTED.")]
