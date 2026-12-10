"""The pipeline's cohort check, run through the pipeline itself. Local only.

A sample whose run-all failed and was ignored emits no fingerprint. Before, the cohort check
saw only the fingerprints it was given, passed on the rest, and the run ended 0 with nothing
saying the cohort was short; the report was not published, and a failing check was ignored
after its retries, so its report was lost too.

A stand-in launch: ``krewlyzer`` on ``PATH`` is a script whose ``run-all`` writes a fingerprint,
or fails for the samples named in ``STANDIN_FAIL``, and whose ``validate-cohort`` runs the real
command from this checkout (local tasks inherit the launch environment, ``PYTHONPATH``
included). Its config gives every process the institutional profile's policy, three retries then
``ignore``, and resources a laptop can grant. The cohort step's own policy is the pipeline's.

Blind spot: a container run, whose image is the last release's (see the CHANGELOG), and Slurm,
where an ignored refused submission hangs Nextflow before 26.11.0-edge (docs/nextflow/index.md).

Set ``KREWLYZER_NEXTFLOW`` as for ``test_samplesheet_rows``, with ``NXF_VER`` 26.04 or later.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

import pytest

from krewlyzer.validate.gate import FINGERPRINT_VERSION

from .test_boolean_params import Launch, _launch
from .test_samplesheet_rows import _HEADER

_SRC = Path(__file__).resolve().parents[2] / "src"
_SHEET = [_HEADER, "S_ONE,{i}/s.bam,,,,,,,,,", "S_TWO,{i}/m.bam,,,,,,,,,"]
_NO_REPORT = "Cohort validation wrote no report in this run"

_STAND_IN = """#!/bin/bash
case "$1" in
  --version) echo "krewlyzer version: 0.0.0-standin" ;;
  run-all)
    name=""
    while [ $# -gt 0 ]; do [ "$1" = "--sample-name" ] && name=$2; shift; done
    case " $STANDIN_FAIL " in *" $name "*) echo "stand-in: run-all fails for $name" >&2; exit 1 ;; esac
    : > "$name.bed.gz"
    printf '{"fingerprint_version": "%s", "sample": "%s", "observations": {}}' \\
        "{version}" "$name" > "$name.fingerprint.json" ;;
  validate-cohort)
    case "$STANDIN_COHORT" in
      crash) echo "stand-in: validate-cohort crashes" >&2; exit 3 ;;
      unreadable-lines) echo '{}' > cohort.validation.json; mkdir cohort.validation.warnings.txt ;;
      *) exec "{python}" -c 'import sys; from krewlyzer.cli import app; sys.argv[0] = "krewlyzer"; app()' "$@" ;;
    esac ;;
  *) echo "stand-in: unhandled $1" >&2; exit 3 ;;
esac
"""

#: The institutional profile's policy for every process, with resources a laptop can grant.
#: `withName`, because it outranks the labels; a request the machine cannot meet is refused
#: outright and ends the run, retries or not. It sets no `errorStrategy`, so the cohort step's
#: own `withName` policy still applies to it. `_launch` reads the stand-in's config by this name.
_CONFIG = """process {
    errorStrategy = { task.attempt <= 3 ? 'retry' : 'ignore' }
    maxRetries = 3
    withName: '.*' {
        cpus = 1
        memory = 1.GB
    }
}
"""


@pytest.fixture(scope="module")
def stand_in(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("cohort_stand_in")
    tool = folder / "krewlyzer"
    tool.write_text(
        _STAND_IN.replace("{version}", FINGERPRINT_VERSION).replace(
            "{python}", sys.executable
        )
    )
    tool.chmod(0o755)
    (folder / "ignore.config").write_text(_CONFIG)
    return folder


def _run(
    nextflow: str,
    inputs: Path,
    stand_in: Path,
    folder: Path,
    *,
    fail: str = "",
    cohort: str = "",
    params: Optional[dict] = None,
    resume: bool = False,
    sheet: List[str] = _SHEET,
) -> Launch:
    env: Dict[str, Optional[str]] = {
        "STANDIN_FAIL": fail,
        "STANDIN_COHORT": cohort,
        "PYTHONPATH": str(_SRC),
    }
    return _launch(
        nextflow,
        inputs,
        folder,
        sheet,
        params=params,
        stand_in=stand_in,
        env=env,
        args=("-resume",) if resume else (),
        again=resume,
    )


def _report(folder: Path) -> Dict[str, List[str]]:
    payload = json.loads(
        (folder / "out/pipeline_info/cohort.validation.json").read_text()
    )
    return {f["id"]: f["samples_affected"] for f in payload["findings"]}


def _warnings(folder: Path) -> List[str]:
    return [
        line
        for line in (folder / ".nextflow.log").read_text().splitlines()
        if " WARN " in line and "Cohort validation" in line
    ]


def test_a_dropped_sample_is_named_and_the_run_ends_0(
    nextflow, inputs, stand_in, tmp_path
):
    run = _run(nextflow, inputs, stand_in, tmp_path / "run", fail="S_TWO")
    assert run.exit == 0, run.log
    assert _report(tmp_path / "run")["EXPECTED.NO_FINGERPRINT"] == ["S_TWO"]
    named = [w for w in _warnings(tmp_path / "run") if "EXPECTED.NO_FINGERPRINT" in w]
    assert named and "S_TWO" in named[0] and "S_ONE" not in named[0]


def test_a_complete_cohort_prints_no_completion_warning(
    nextflow, inputs, stand_in, tmp_path
):
    """With the test above, invariant 1: a short and a complete cohort differ."""
    run = _run(nextflow, inputs, stand_in, tmp_path / "run")
    assert run.exit == 0, run.log
    assert not [i for i in _report(tmp_path / "run") if i.startswith("EXPECTED.")]
    assert _warnings(tmp_path / "run") == []


def test_every_sample_failing_still_writes_the_report(
    nextflow, inputs, stand_in, tmp_path
):
    run = _run(nextflow, inputs, stand_in, tmp_path / "run", fail="S_ONE S_TWO")
    assert run.exit == 0, run.log
    report = _report(tmp_path / "run")
    assert "FINGERPRINT.NONE" in report
    assert report["EXPECTED.NO_FINGERPRINT"] == ["S_ONE", "S_TWO"]


def test_a_sample_id_holding_a_comma_never_reaches_the_cohort_step(
    nextflow, inputs, stand_in, tmp_path
):
    """The cohort step is handed its ids one per line, and `read_expected` takes a
    first line holding a comma for a CSV header. That is safe only because no id can
    hold a comma: the samplesheet is read with `splitCsv` and no `quote`, so a quoted
    comma splits the field, and the row is refused for its width before any task runs.
    Reading quotes there would need an unambiguous list for the cohort step first."""
    sheet = [_HEADER, '"A,B",{i}/s.bam,,,,,,,,,', "S_TWO,{i}/m.bam,,,,,,,,,"]
    run = _run(nextflow, inputs, stand_in, tmp_path / "run", sheet=sheet)
    assert run.exit == 1, run.log
    assert "line 2: 12 fields under a header of 11" in run.log
    assert not run.tasks


def test_a_crashed_cohort_check_is_reported(nextflow, inputs, stand_in, tmp_path):
    run = _run(nextflow, inputs, stand_in, tmp_path / "run", cohort="crash")
    assert run.exit == 0, run.log
    assert not (tmp_path / "run/out/pipeline_info/cohort.validation.json").exists()
    assert [w for w in _warnings(tmp_path / "run") if _NO_REPORT in w]


def test_a_malformed_lines_file_does_not_end_the_run(
    nextflow, inputs, stand_in, tmp_path
):
    """A folder where the lines file should be: reading it raises, inside the subscribe that
    prints the lines, where an uncaught exception would end the run."""
    run = _run(nextflow, inputs, stand_in, tmp_path / "run", cohort="unreadable-lines")
    assert run.exit == 0, run.log
    assert [
        w for w in _warnings(tmp_path / "run") if "could not read its findings" in w
    ]


def test_resume_after_the_sample_is_fixed_updates_the_report(
    nextflow, inputs, stand_in, tmp_path
):
    folder = tmp_path / "run"
    first = _run(nextflow, inputs, stand_in, folder, fail="S_TWO")
    assert first.exit == 0, first.log
    assert _report(folder)["EXPECTED.NO_FINGERPRINT"] == ["S_TWO"]

    again = _run(nextflow, inputs, stand_in, folder, resume=True)
    assert again.exit == 0, again.log
    assert "EXPECTED.NO_FINGERPRINT" not in _report(folder)


def test_tool_level_mode_warns_that_cohort_validation_does_not_run(
    nextflow, inputs, stand_in, tmp_path
):
    run = _run(
        nextflow, inputs, stand_in, tmp_path / "run", params={"use_runall": False}
    )
    assert run.exit == 0, run.log
    assert "tool-level mode runs no cohort validation" in run.log
    assert not [t for t in run.tasks if t.startswith("KREWLYZER_VALIDATE_COHORT")]
