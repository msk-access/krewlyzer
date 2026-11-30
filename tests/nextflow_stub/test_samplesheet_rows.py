"""The samplesheet's rows, run through the pipeline itself with ``-stub``. Local only.

``tests/unit/test_nextflow_samplesheet.py`` reads the Nextflow code as text,
because Nextflow is installed neither here nor in CI, and a text test can pass
on code that behaves wrongly: a review found four one-line changes that brought
back "exit 0, nothing ran" (``error`` written ``log.error``, the mode negated, a
duplicate's bookkeeping deleted, records counted in place of lines), and every
text test then passed on all four. These run the pipeline and assert on what it
did.

Set ``KREWLYZER_NEXTFLOW`` to a ``nextflow`` executable to run them, once with
``NXF_VER`` set to each supported line (25.10 and 26.04 parse differently).
Unset, they skip. ``-stub`` runs no tool, so the inputs are empty files.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set

import pytest

ENV_VAR = "KREWLYZER_NEXTFLOW"

_ROOT = Path(__file__).resolve().parents[2]
_MAIN = _ROOT / "nextflow" / "main.nf"
_EXAMPLE = _ROOT / "nextflow" / "samplesheet.csv"
_HEADER = "sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets"

#: What a BED reaches without extraction, in tool-level mode.
_BED_TOOLS = {
    "KREWLYZER_FSC",
    "KREWLYZER_FSR",
    "KREWLYZER_FSD",
    "KREWLYZER_WPS",
    "KREWLYZER_OCF",
    "KREWLYZER_REGION_ENTROPY",
}

#: A submitted task. 25.10 logs "Submitted process > A:B:NAME (tag)"; 26.04
#: logs "[PROCESS ab/cdef12] A:B:NAME (tag)".
_TASK = re.compile(
    r"(?:Submitted process > |\[PROCESS [0-9a-f]+/[0-9a-f]+\] )(?:\w+:)*(\w+)(?: \(([^)\n]*)\))?"
)


@dataclass
class Run:
    exit: int
    tasks: Dict[str, Set[str]]  # sample (the task's tag) -> the processes it ran
    repeats: List[str]  # `sample: process` submitted more than once
    refusals: List[str]  # the samplesheet refusal's lines, in order
    log: str


@pytest.fixture(scope="module")
def nextflow() -> str:
    exe = os.environ.get(ENV_VAR)
    if not exe:
        pytest.skip(f"{ENV_VAR} is not set (local-only gate; see this module)")
    if not os.access(exe, os.X_OK):
        pytest.skip(f"{ENV_VAR}={exe} is not executable")
    return exe


@pytest.fixture(scope="module")
def inputs(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("inputs")
    (folder / "ref.fa").write_text(">chr1\nACGT\n")
    for name in (
        "s.bam",
        "s.bam.bai",
        "m.bam",
        "m.bam.bai",
        "f.bed.gz",
        "v.maf",
        "v.vcf",
    ):
        (folder / name).write_bytes(b"")
    (folder / "t.bed").write_text("chr1\t0\t4\n")
    (folder / "pon.parquet").write_bytes(b"")
    return folder


def _run(
    nextflow: str,
    inputs: Path,
    folder: Path,
    lines: List[str],
    *,
    runall: bool,
    params: Optional[dict] = None,
) -> Run:
    """Stub-run one samplesheet, `{i}` in its lines standing for the inputs folder. Each run
    launches from its own folder: two runs sharing one would share `.nextflow/`."""
    folder.mkdir()
    sheet = folder / "samplesheet.csv"
    sheet.write_text("\n".join(lines).replace("{i}", str(inputs)) + "\n")
    (folder / "params.json").write_text(
        json.dumps({"use_runall": runall, **(params or {})})
    )
    done = subprocess.run(
        [
            nextflow, "run", str(_MAIN), "-stub", "-profile", "local",
            "--samplesheet", str(sheet), "--ref", str(inputs / "ref.fa"),
            "--outdir", str(folder / "out"), "-work-dir", str(folder / "work"),
            "-params-file", str(folder / "params.json"),
        ],
        cwd=folder,
        env={**os.environ, "NXF_OFFLINE": "true", "NXF_ANSI_LOG": "false"},
        capture_output=True,
        text=True,
        timeout=900,
    )  # fmt: skip
    log = done.stdout + done.stderr
    tasks: Dict[str, Set[str]] = defaultdict(set)
    submitted: Counter = Counter()
    for m in _TASK.finditer(log):
        tasks[m.group(2) or ""].add(m.group(1))
        submitted[f"{m.group(2) or ''}: {m.group(1)}"] += 1
    refusals = []
    if "cannot run:" in log:
        for line in log.split("cannot run:", 1)[1].splitlines()[1:]:
            m = re.match(r"\s+(line \d+: .*|no sample rows)\s*$", line)
            if not m:
                break
            refusals.append(m.group(1))
    repeats = sorted(task for task, n in submitted.items() if n > 1)
    return Run(done.returncode, dict(tasks), repeats, refusals, log)


def _lines_named(run: Run) -> List[str]:
    return [r.split(":", 1)[0] for r in run.refusals]


def test_run_all_refuses_each_row_it_cannot_run_by_its_line(nextflow, inputs, tmp_path):
    """One error naming every row, before any task: the PON check included."""
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [
            "# a comment, with a comma, before the header",  # 1
            _HEADER,  # 2
            "",  # 3
            "S_BAM,{i}/s.bam,,,,,,,,,",  # 4
            "S_BED,,,,,{i}/f.bed.gz,,,,,",  # 5: no bam, in run-all mode
            ",,,,,,,,,,",  # 6: not a row
            "S_BAM,{i}/m.bam,,,,,,,,,",  # 7: S_BAM again
            "S_WIDE,{i}/s.bam,,,,,,{i}/v.maf,false,XS2,,",  # 8: 12 fields
            "S_NONE,,,,,,,,,,",  # 9: nothing to run
            "S_SHORT,{i}/s.bam",  # 10: 2 fields
        ],
        runall=True,
        params={"pon_model": str(inputs / "pon.parquet")},
    )
    assert run.exit != 0, run.log[-3000:]
    assert not run.tasks, run.tasks
    assert _lines_named(run) == [
        "line 5",
        "line 7",
        "line 8",
        "line 9",
        "line 10",
    ], run.refusals
    assert "has no bam" in run.refusals[0]
    assert "also on line 4" in run.refusals[1]
    assert "12 fields under a header of 11" in run.refusals[2]
    assert "nothing to run" in run.refusals[3]
    # A short row may leave out only its trailing empty fields, or one in the middle: the
    # refusal cannot tell, so it gives the remedy rather than a reason.
    assert "2 fields under a header of 11" in run.refusals[4]
    assert all("empty ones included" in run.refusals[i] for i in (2, 4)), run.refusals


def test_tool_level_runs_each_row_through_the_tools_it_names(
    nextflow, inputs, tmp_path
):
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [
            "# every kind of row tool-level mode runs",
            _HEADER,
            "S_BAM,{i}/s.bam,,,,,,,,,",
            "S_BED,,,,,{i}/f.bed.gz,,,,,",
            "S_METH,,,{i}/m.bam,,,,,,,",
            "S_BEDMETH,,,{i}/m.bam,,{i}/f.bed.gz,,,,,",
            "S_BAMBED,{i}/s.bam,,,,{i}/f.bed.gz,,,,,",
            "S_MFSD,,{i}/s.bam,,,,{i}/v.maf,true,,,",
            # Spaces around values: a BED-only row, its blank fields blank.
            "S_SPACES , , , , , {i}/f.bed.gz , , , , , ",
        ],
        runall=False,
    )
    assert run.exit == 0, run.log[-3000:]
    # A set of processes per sample cannot see a row sent to one tool twice (its BED tools
    # once on the extracted BED and once on the given one, into one folder): count them.
    assert not run.repeats, run.repeats
    tasks = run.tasks
    assert "KREWLYZER_EXTRACT" in tasks["S_BAM"], tasks
    assert tasks["S_BAMBED"] == tasks["S_BAM"], tasks
    assert tasks["S_BED"] == _BED_TOOLS, tasks
    assert tasks["S_SPACES"] == _BED_TOOLS, tasks
    assert tasks["S_METH"] == {"KREWLYZER_UXM"}, tasks
    assert tasks["S_BEDMETH"] == _BED_TOOLS | {"KREWLYZER_UXM"}, tasks
    assert tasks["S_MFSD"] == {"KREWLYZER_MFSD"}, tasks
    assert "S_BAMBED: both bam and bed are set" in run.log


def test_tool_level_refuses_variants_without_a_bam_and_a_row_with_nothing(
    nextflow, inputs, tmp_path
):
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [_HEADER, "S_BEDMAF,,,,,{i}/f.bed.gz,{i}/v.maf,true,,,", "S_NONE,,,,,,,,,,"],
        runall=False,
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == ["line 2", "line 3"], run.refusals
    assert "neither a bam nor an mfsd_bam" in run.refusals[0]
    assert "nothing to run" in run.refusals[1]


def test_the_header_names_only_known_columns_and_is_reported_alone(
    nextflow, inputs, tmp_path
):
    """A misspelled column was read as absent: UXM never ran, exit 0. No row
    under such a header can be read, so its refusals would only follow from the
    header's (the row's meth_bam is under ``methbam``, so it reads as "nothing
    to run"): the header is reported alone."""
    misspelled = _HEADER.replace("meth_bam", "methbam")
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [misspelled, "S_METH,,,{i}/m.bam,,,,,,,"],
        runall=False,
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == ["line 1"], run.refusals
    assert "'methbam'" in run.refusals[0], run.refusals


def test_the_header_comes_once(nextflow, inputs, tmp_path):
    """Two samplesheets joined end to end ran their second header as a sample
    named "sample"."""
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [_HEADER, "S_BAM,{i}/s.bam,,,,,,,,,", _HEADER],
        runall=False,
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == ["line 3"], run.refusals
    assert "repeats the header" in run.refusals[0], run.refusals


def test_a_trailing_comma_on_the_header_is_named(nextflow, inputs, tmp_path):
    """A trailing comma is a column with no name, whose values would be
    ignored; the refusal says so rather than naming an empty string."""
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [_HEADER + ",", "S_BAM,{i}/s.bam,,,,,,,,,,"],
        runall=False,
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == ["line 1"], run.refusals
    assert "a column with no name" in run.refusals[0], run.refusals


def test_a_column_named_twice_is_refused(nextflow, inputs, tmp_path):
    """Two columns of one name: only the last one's value was read, so a
    BAM given under the first ``bam`` was never extracted."""
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [_HEADER + ",bam", "S_BAM,{i}/s.bam,,,,,,,,,,"],
        runall=False,
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == ["line 1"], run.refusals
    assert "'bam' more than once" in run.refusals[0], run.refusals


def test_a_samplesheet_with_no_rows_is_refused(nextflow, inputs, tmp_path):
    run = _run(
        nextflow, inputs, tmp_path / "run", [_HEADER, "# only a comment"], runall=True
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert run.refusals == ["no sample rows"], run.refusals


def test_run_all_runs_a_bam_row_and_says_a_bed_beside_it_is_ignored(
    nextflow, inputs, tmp_path
):
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [
            _HEADER,
            "S_BAM,{i}/s.bam,,,,,,,,,",
            "S_BAMBED,{i}/s.bam,,,,{i}/f.bed.gz,,,,,",
        ],
        runall=True,
    )
    assert run.exit == 0, run.log[-3000:]
    assert not run.repeats, run.repeats
    assert "KREWLYZER_RUNALL" in run.tasks.get("S_BAM", set()), run.tasks
    assert "KREWLYZER_RUNALL" in run.tasks.get("S_BAMBED", set()), run.tasks
    assert "S_BAMBED: both bam and bed are set" in run.log


def _shipped_example(inputs: Path) -> List[str]:
    """The example users copy, its placeholder paths pointed at the stub inputs."""
    text = _EXAMPLE.read_text()
    for pattern, name in (
        (r"/path/to/[^,\n]*\.bed\.gz", "f.bed.gz"),
        (r"/path/to/[^,\n]*_targets\.bed", "t.bed"),
        (r"/path/to/[^,\n]*\.bam", "s.bam"),
        (r"/path/to/[^,\n]*\.maf", "v.maf"),
        (r"/path/to/[^,\n]*\.vcf", "v.vcf"),
        (r"/path/to/[^,\n]*\.parquet", "pon.parquet"),
    ):
        text = re.sub(pattern, str(inputs / name), text)
    assert "/path/to/" not in text, text
    return text.splitlines()


def test_the_shipped_samplesheet_runs_in_tool_level_mode(nextflow, inputs, tmp_path):
    lines = _shipped_example(inputs)
    run = _run(nextflow, inputs, tmp_path / "run", lines, runall=False)
    assert run.exit == 0, run.log[-3000:]
    samples = [ln.split(",")[0] for ln in lines[1:] if ln and not ln.startswith("#")]
    assert not run.repeats, run.repeats
    assert set(run.tasks) >= set(samples), (samples, sorted(run.tasks))
    assert run.tasks["RERUN_001"] == _BED_TOOLS, run.tasks["RERUN_001"]


def test_run_all_names_the_shipped_samplesheet_s_bed_row(nextflow, inputs, tmp_path):
    lines = _shipped_example(inputs)
    bed_row = next(n for n, ln in enumerate(lines, 1) if ln.startswith("RERUN_001,"))
    run = _run(nextflow, inputs, tmp_path / "run", lines, runall=True)
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == [f"line {bed_row}"], run.refusals
    assert "use_runall to false" in run.refusals[0]
