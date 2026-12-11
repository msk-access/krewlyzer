"""The pipeline's cohort check names a sample that produced nothing, and never fails the run.

A sample whose run-all was refused, failed or ignored after its retries emits no fingerprint, and
the cohort check saw only the fingerprints it was given: the run ended 0, the check passed on the
rest, and nothing said the cohort was short. Its report was not published either.

The user's decisions (9 Dec): the check reports and never fails the run, under
``--strict_validation`` too, because "the point of validation is to know what is happening". So
the step is given the samples meant to run, is told to exit 0 once its report is written, has a
retry-then-ignore policy of its own in every profile, and what it found is printed as WARNs.

These read the pipeline's text. ``tests/nextflow_stub/test_cohort_validation.py`` runs it.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_NEXTFLOW = Path(__file__).resolve().parents[2] / "nextflow"
_MODULE = _NEXTFLOW / "modules/local/krewlyzer/validate_cohort/main.nf"
_WORKFLOW = _NEXTFLOW / "workflows/krewlyzer/main.nf"
_CONFIG = _NEXTFLOW / "nextflow.config"

#: The two values for which run-all writes Parquet, and with it a fingerprint. It treats any
#: other value as ``tsv``.
_PARQUET_VALUES = "params.output_format in ['parquet', 'both']"


def _braced(text: str, opening: str) -> str:
    """The text between the braces that close the first match of ``opening`` (a regex ending
    in ``{``). Brace-matched, because the blocks hold closures and ``${...}``."""
    m = re.search(opening, text, re.M)
    assert m, f"nothing matches {opening!r}"
    depth = 1
    for i in range(m.end(), len(text)):
        depth += {"{": 1, "}": -1}.get(text[i], 0)
        if depth == 0:
            return text[m.end() : i]
    raise AssertionError(f"unbalanced braces after {opening!r}")


@pytest.fixture(scope="module")
def module() -> str:
    return _MODULE.read_text()


@pytest.fixture(scope="module")
def workflow() -> str:
    return _WORKFLOW.read_text()


@pytest.fixture(scope="module")
def cohort_if(workflow: str) -> str:
    return _braced(workflow, r"^\s*if \(params\.use_runall && writes_parquet\) \{")


def test_the_command_makes_the_folder_then_reports_without_gating(module: str):
    """An empty fingerprint list stages nothing and creates no folder, so the step makes it;
    then it reconciles, writes the lines, and exits 0 whatever it found."""
    script = _braced(module, r"^\s*script:\s*$")
    assert script.index("mkdir -p fingerprints") < script.index(
        "krewlyzer validate-cohort"
    )
    for option in (
        "--expect ${expected}",
        "--warnings-out cohort.validation.warnings.txt",
        "--exit-zero",
    ):
        assert option in script, f"the command lacks {option}"
    assert re.search(r"^\s*path expected\s*$", module, re.M)


def test_the_report_is_published_to_pipeline_info_alone(module: str):
    publish = re.search(r"^\s*publishDir .*$", module, re.M)
    assert publish, "the report is never published"
    line = publish.group(0)
    assert '"${params.outdir}/pipeline_info"' in line
    assert "filename == 'cohort.validation.json' ? filename : null" in line


def test_the_config_retries_three_times_then_ignores():
    """The same policy in every profile: a lost node is retried, and a check that cannot run
    is ignored rather than failing a run whose samples are already done."""
    block = _braced(_CONFIG.read_text(), r"withName: 'KREWLYZER_VALIDATE_COHORT' \{")
    assert "errorStrategy = { task.attempt <= 3 ? 'retry' : 'ignore' }" in block
    assert re.search(r"^\s*maxRetries\s*=\s*3\s*$", block, re.M)


def test_the_step_runs_only_where_run_all_writes_fingerprints(workflow: str):
    assert f"def writes_parquet = {_PARQUET_VALUES}" in workflow
    assert "KREWLYZER_VALIDATE_COHORT(" in _braced(
        workflow, r"^\s*if \(params\.use_runall && writes_parquet\) \{"
    )


def test_the_tsv_warning_is_the_exact_complement(workflow: str):
    warning = _braced(workflow, r"^\s*if \(!writes_parquet\) \{")
    assert "log.warn" in warning and "${params.output_format}" in warning


def test_tool_level_mode_says_no_cohort_check_runs(workflow: str):
    tool_level = _braced(workflow, r"^\s*\} else \{\s*$")
    assert re.search(
        r"log\.warn .*tool-level mode runs no cohort validation", tool_level
    )
    assert "--expect" in tool_level


def test_the_expected_ids_are_the_rows_sample_values(cohort_if: str):
    assert re.search(r"\brows\s*\.map \{ row -> row\.sample \}", cohort_if)
    assert (
        "collectFile(name: 'expected_samples.txt', newLine: true, sort: true)"
        in cohort_if
    )
    assert "ch_fingerprints.collect(sort: true).ifEmpty([])" in cohort_if


def test_the_lines_are_printed_inside_try_catch(cohort_if: str):
    """An exception in a subscribe closure ends the run."""
    subscriber = _braced(
        cohort_if, r"KREWLYZER_VALIDATE_COHORT\.out\.warnings\.subscribe \{"
    )
    body = _braced(subscriber, r"try \{")
    assert "log.warn" in body
    assert re.search(r"\}\s*catch \(Exception \w+\) \{", subscriber)


def test_no_report_is_said(cohort_if: str):
    assert "ch_cohort_report.count().subscribe" in cohort_if
    assert "wrote no report in this run" in cohort_if


def test_nothing_outside_the_if_reads_the_step(workflow: str, cohort_if: str):
    """The step's outputs exist only when it is called: a reference outside the `if` fails the
    launch in every run that does not call it."""
    outside = workflow.replace(cohort_if, "")
    assert (
        re.findall(r"KREWLYZER_VALIDATE_COHORT\b(?!\s*\})", outside) == []
    ), "the step is read outside the if that calls it"
    assert re.search(r"^\s*ch_cohort_report = Channel\.empty\(\)\s*$", outside, re.M)
    assert re.search(r"^\s*cohort_report = ch_cohort_report\s*$", outside, re.M)
