"""The samplesheet's rows, run through the pipeline itself with ``-stub``. Local only.

``tests/unit/test_nextflow_samplesheet.py`` reads the Nextflow code as text,
because no test job has Nextflow, here or in CI (CI's ``nextflow-lint`` job only
lints), and a text test can pass on code that behaves wrongly: a review found
four one-line changes that brought back "exit 0, nothing ran" (``error`` written
``log.error``, the mode negated, a duplicate's bookkeeping deleted, records
counted in place of lines), and every text test then passed on all four. These
run the pipeline and assert on what it did.

Set ``KREWLYZER_NEXTFLOW`` to a ``nextflow`` executable to run them, with
``NXF_VER`` 26.04 or later, the pipeline's floor. Unset, they skip. ``-stub``
runs no tool, so the inputs are empty files.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Dict, List, Optional, Set

import pytest

if TYPE_CHECKING:
    from .test_boolean_params import Launch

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
    head = re.search(r"cannot run the samplesheet [^\n]*:\n", log)
    if head:
        for line in log[head.end() :].splitlines():
            m = re.match(r"\s+(line \d+: .*|--\w+ .*|no sample rows)\s*$", line)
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


def test_a_row_naming_what_it_cannot_read_is_refused(nextflow, inputs, tmp_path):
    """Each of these passed the launch, and its task failed (under retry-then-ignore, the sample
    was dropped and the run reported success), made UXM count nothing, or ran an unknown
    assay with no PON or gene tables. All are refused in one error, a run-level path with them;
    a row refused for its shape (12 fields) or its content (assay XS3) is not also checked for
    its paths."""
    run = _run(
        nextflow,
        inputs,
        tmp_path / "run",
        [
            _HEADER,  # 1
            "S_OK,{i}/s.bam,,,,,,,,,",  # 2
            "S_NOBAM,{i}/missing.bam,,,,,,,,,",  # 3
            "S_NOINDEX,{i}/n.bam,,,,,,,,,",  # 4
            "S_NOMFSD,{i}/s.bam,{i}/missing.bam,,,,{i}/v.maf,true,,,",  # 5
            "S_METH,,,{i}/n.bam,,,,,,,",  # 6
            "S_NOMAF,{i}/s.bam,,,,,{i}/missing.maf,true,,,",  # 7
            "S_NOVCF,{i}/s.bam,,,{i}/missing.vcf,,,,,,",  # 8
            "S_NOBED,,,,,{i}/missing.bed.gz,,,,,",  # 9
            "S_NOPON,{i}/s.bam,,,,,,,,{i}/missing.parquet,",  # 10
            "S_XS3,{i}/missing.bam,,,,,,,xs3,,",  # 11
            "S_WIDE,{i}/missing.bam,,,,,,,,,,",  # 12: 12 fields
        ],
        runall=False,
        params={"targets": str(inputs / "missing.targets.bed")},
    )
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == [f"line {n}" for n in range(3, 13)] + [
        "--targets does not exist"
    ], run.refusals
    r = run.refusals
    assert "bam does not exist" in r[0] and "missing.bam" in r[0], r[0]
    assert "no index" in r[1] and "n.bam.bai" in r[1] and "samtools index" in r[1], r[1]
    assert "mfsd_bam does not exist" in r[2], r[2]
    assert "meth_bam" in r[3] and "no index" in r[3], r[3]
    assert "maf does not exist" in r[4], r[4]
    assert "vcf does not exist" in r[5], r[5]
    assert "bed does not exist" in r[6], r[6]
    assert "pon does not exist" in r[7], r[7]
    assert (
        "'XS3'" in r[8] and "XS1, XS2, WGS" in r[8] and "does not exist" not in r[8]
    ), r[8]
    assert "12 fields" in r[9] and "does not exist" not in r[9], r[9]
    assert "missing.targets.bed" in r[10], r[10]


def _staged(run_folder: Path, name: str, process: str = "") -> Set[Path]:
    """What every staged input called ``name`` in the run's work folder points at, a link to a
    missing file included; with ``process``, in that process's tasks only."""
    found = set()
    for task in (run_folder / "work").glob("*/*"):
        script = task / ".command.run"
        if process and f":{process} (" not in (
            script.read_text() if script.exists() else ""
        ):
            continue
        staged = task / name
        if staged.is_symlink() or staged.exists():
            found.add(staged.resolve())
    return found


def test_tool_level_runs_a_row_whose_unread_paths_are_missing(
    nextflow, inputs, tmp_path
):
    """Only what a row's route reads must exist: a vcf beside a maf, a bed beside a bam, an
    mfsd_bam with no variants, and a pon and targets on a row no BAM or BED tool reads are
    ignored, so a missing one does not stop the run. An index is found under either name, beside
    a BAM in a folder named ``x.bam/`` too, and the index found is the one staged. Case is
    ignored in an assay, and a WGS row runs no region-MDS whichever case it is written in.
    """
    folder = tmp_path / "run"
    run = _run(
        nextflow,
        inputs,
        folder,
        [
            _HEADER,
            "S_VCFMAF,{i}/s.bam,,,{i}/missing.vcf,,{i}/v.maf,true,,,",
            "S_BAMBED,{i}/s.bam,,,,{i}/missing.bed.gz,,,,,",
            "S_MFSDNOVAR,{i}/s.bam,{i}/missing.bam,,,,,,,,",
            "S_METHPON,,,{i}/m.bam,,,,,,{i}/missing.parquet,{i}/missing.bed",
            "S_KBAI,{i}/k.bam,,,,,,,,,",
            "S_DIRBAM,{i}/d.bam/k.bam,,,,,,,,,",
            "S_GLOB,{i}/g[1].bam,,,,,,,,,",
            "S_LOWER,{i}/s.bam,,,,,,,xs1,,",
            "S_WGS,{i}/s.bam,,,,,,,wgs,,",
        ],
        runall=False,
    )
    assert run.exit == 0, run.log[-3000:]
    assert not run.repeats, run.repeats
    tasks = run.tasks
    assert "KREWLYZER_MFSD" in tasks["S_VCFMAF"], tasks
    for sample in ("S_BAMBED", "S_MFSDNOVAR", "S_KBAI", "S_DIRBAM", "S_GLOB"):
        assert "KREWLYZER_EXTRACT" in tasks[sample], (sample, tasks)
    assert "KREWLYZER_MFSD" not in tasks["S_MFSDNOVAR"], tasks
    assert tasks["S_METHPON"] == {"KREWLYZER_UXM"}, tasks
    assert "KREWLYZER_REGION_MDS" in tasks["S_LOWER"], tasks
    assert "KREWLYZER_REGION_MDS" not in tasks["S_WGS"], tasks
    assert _staged(folder, "k.bai") >= {
        (inputs / "k.bai").resolve(),
        (inputs / "d.bam" / "k.bai").resolve(),
    }, _staged(folder, "k.bai")
    assert (inputs / "g[1].bam.bai").resolve() in _staged(folder, "g[1].bam.bai")


def test_run_all_runs_a_row_whose_unread_paths_are_missing(nextflow, inputs, tmp_path):
    """Run-all: a pon and targets under their skip flags, a skipped ``--targets``, a vcf beside a
    maf and an mfsd_bam with no variants are not read, so a missing one does not stop the run;
    nor is the mfsd_bam staged, so a run that copies its inputs does not fail on it.
    """
    folder = tmp_path / "run"
    run = _run(
        nextflow,
        inputs,
        folder,
        [
            _HEADER,
            "S_SKIP,{i}/s.bam,,,,,,,,{i}/missing.parquet,{i}/missing.bed",
            "S_VCFMAF,{i}/s.bam,,,{i}/missing.vcf,,{i}/v.maf,true,,,",
            "S_MFSDNOVAR,{i}/s.bam,{i}/missing.bam,,,,,,,,",
        ],
        runall=True,
        params={
            "skip_pon": True,
            "skip_target_regions": True,
            "targets": str(inputs / "missing.targets.bed"),
        },
    )
    assert run.exit == 0, run.log[-3000:]
    assert not run.repeats, run.repeats
    for sample in ("S_SKIP", "S_VCFMAF", "S_MFSDNOVAR"):
        assert "KREWLYZER_RUNALL" in run.tasks.get(sample, set()), (sample, run.tasks)
    assert not _staged(folder, "missing.bam"), _staged(folder, "missing.bam")


def test_run_all_stages_the_index_of_every_bam_it_reads(nextflow, inputs, tmp_path):
    """htslib looks for an index beside the name it is given, and in a task that name is the
    staged link, so an index not staged is an index not found. Run-all staged none for the
    ``meth_bam``, and UXM counted nothing and exited 0."""
    folder = tmp_path / "run"
    run = _run(
        nextflow,
        inputs,
        folder,
        [_HEADER, "S_ALL,{i}/s.bam,{i}/k.bam,{i}/m.bam,,,{i}/v.maf,true,,,"],
        runall=True,
    )
    assert run.exit == 0, run.log[-3000:]
    assert "KREWLYZER_RUNALL" in run.tasks.get("S_ALL", set()), run.tasks
    for name in ("s.bam.bai", "k.bai", "m.bam.bai"):
        staged = _staged(folder, name, "KREWLYZER_RUNALL")
        assert staged == {(inputs / name).resolve()}, (name, staged)


def test_run_all_names_the_shipped_samplesheet_s_bed_row(nextflow, inputs, tmp_path):
    lines = _shipped_example(inputs)
    bed_row = next(n for n, ln in enumerate(lines, 1) if ln.startswith("RERUN_001,"))
    run = _run(nextflow, inputs, tmp_path / "run", lines, runall=True)
    assert run.exit != 0 and not run.tasks, (run.exit, run.tasks)
    assert _lines_named(run) == [f"line {bed_row}"], run.refusals
    assert "--use_runall false" in run.refusals[0]


# ---------------------------------------------------------------------------
# The PON check, before any sample
# ---------------------------------------------------------------------------
# Each sample loads its PON before any work and stops on one it cannot score against. Refused by
# every sample under the institutional profile's policy, three retries then `ignore`, that was a
# run that ended 0 with no samples. `KREWLYZER_CHECK_PON` makes the refusal once for each setting
# a row with a BAM or a BED runs with, its assay argument, its PON and its targets, before any
# sample starts.
#
# A stand-in launch, not `-stub`: a stub check always succeeds, so no refusal could be seen.
# `krewlyzer` on `PATH` is a script whose `check-pon` refuses when the file name of any of its
# words is in `STANDIN_REFUSE` and accepts otherwise, and whose every other command fails; its
# config gives every process the institutional policy. A sample task submitted at all is a
# sample that started; the stand-in's failing it is beside the point.
#
# Blind spot: what `check-pon` itself refuses, which `test_pon_version_guard` runs, and a
# container run, whose image is the last release's (see the CHANGELOG).

_STAND_IN = """#!/bin/bash
case "$1" in
  --version) echo "krewlyzer version: 0.0.0-standin" ;;
  check-pon)
    for word in "${@:2}"; do
      case " $STANDIN_REFUSE " in
        *" $(basename -- "$word") "*) echo "stand-in: $(basename -- "$word") is refused" >&2; exit 1 ;;
      esac
    done ;;
  *) echo "stand-in: $1 fails" >&2; exit 3 ;;
esac
"""

#: Two samples on one PON and a third on another, each PON named on its row; a fourth on the
#: first PON and targets of its own; two more of one assay, spelled two ways, with no PON:
#: krewlyzer resolves the bundled PON and targets for them.
_PON_SHEET = [
    _HEADER,
    "S_ONE,{i}/s.bam,,,,,,,,{i}/a.pon.parquet,",
    "S_TWO,{i}/m.bam,,,,,,,,{i}/a.pon.parquet,",
    "S_THREE,{i}/k.bam,,,,,,,,{i}/b.pon.parquet,",
    "S_SIX,{i}/k.bam,,,,,,,,{i}/a.pon.parquet,{i}/t.targets.bed",
    "S_FOUR,{i}/s.bam,,,,,,,XS1,,",
    "S_FIVE,{i}/m.bam,,,,,,,xs1,,",
]
_PON_SAMPLES = {"S_ONE", "S_TWO", "S_THREE", "S_SIX", "S_FOUR", "S_FIVE"}
_CHECK = "KREWLYZER_CHECK_PON"
#: The tags of the checks on `_PON_SHEET` whose command lines hold each word a refusal names.
_CHECK_TAGS = {
    "a.pon.parquet": (
        "no assay, a.pon.parquet, no targets named",
        "no assay, a.pon.parquet, t.targets.bed",
    ),
    "b.pon.parquet": ("no assay, b.pon.parquet, no targets named",),
    "t.targets.bed": ("no assay, a.pon.parquet, t.targets.bed",),
    "xs1": ("xs1, no PON named, no targets named",),
}

#: A config whose own `withName` outranks the pipeline's for the check, as a site's might.
_OUTRANKED = "process {\n    withName: '%s' { errorStrategy = 'ignore' }\n}\n" % _CHECK


def _pon_stand_in(folder: Path, config: str) -> Path:
    tool = folder / "krewlyzer"
    tool.write_text(_STAND_IN)
    tool.chmod(0o755)
    (folder / "ignore.config").write_text(config)
    return folder


@pytest.fixture(scope="module")
def pon_stand_in(tmp_path_factory) -> Path:
    from .test_cohort_validation import _CONFIG  # here: it imports this module

    return _pon_stand_in(tmp_path_factory.mktemp("pon_check_stand_in"), _CONFIG)


@pytest.fixture(scope="module")
def pon_outranked(tmp_path_factory) -> Path:
    from .test_cohort_validation import _CONFIG  # here: it imports this module

    return _pon_stand_in(
        tmp_path_factory.mktemp("pon_check_outranked"), _CONFIG + _OUTRANKED
    )


@pytest.fixture(scope="module")
def pons(inputs) -> Path:
    for name in (
        "a.pon.parquet",
        "b.pon.parquet",
        "c.pon.parquet",
        "d.pon.parquet",
        "t.targets.bed",
        "u.targets.bed",
    ):
        (inputs / name).write_bytes(b"")
    return inputs


def _checked_run(
    nextflow,
    inputs,
    stand_in,
    folder,
    sheet=None,
    *,
    refuse="",
    mode="runall",
    params=None,
) -> "Launch":
    from .test_boolean_params import _launch  # here: it imports this module

    return _launch(
        nextflow,
        inputs,
        folder,
        sheet or _PON_SHEET,
        params={**({"use_runall": False} if mode == "tool" else {}), **(params or {})},
        stand_in=stand_in,
        env={"STANDIN_REFUSE": refuse},
    )


def _started(run: "Launch") -> Set[str]:
    """The samples a task was submitted for, by the tag of each task that is not a check."""
    return {
        t.split("(")[1][:-1].split(",")[0]
        for t in run.tasks
        if not t.startswith(_CHECK) and "(" in t
    }


def _check_words(run: "Launch", tag: str) -> List[str]:
    words = run.commands[f"{_CHECK} ({tag})"]
    return list(words[words.index("check-pon") + 1 :])


@pytest.mark.parametrize("mode", ["runall", "tool"])
@pytest.mark.parametrize("refuse", sorted(_CHECK_TAGS))
@pytest.mark.parametrize(
    "policy, says",
    [
        ("pipeline", "stand-in: {refuse} is refused"),
        # The check ignored after its retries: the count still holds every sample.
        ("outranked", "{n} of 4 PON checks failed, so no sample starts"),
    ],
)
def test_a_refused_pon_setting_stops_the_run_before_any_sample(
    nextflow, pons, pon_stand_in, pon_outranked, tmp_path, mode, refuse, policy, says
):
    """Any one setting refused stops every sample, those with other settings included: `b`
    is one row's PON, and `t` one row's targets. `xs1` is the default ACCESS launch: XS rows,
    no `pon`, no `targets`, no `--asset_dir`, each sample given `--assay xs1` and the bundled
    PON and targets krewlyzer resolves for it."""
    folder = pon_stand_in if policy == "pipeline" else pon_outranked
    run = _checked_run(
        nextflow, pons, folder, tmp_path / "run", refuse=refuse, mode=mode
    )
    assert run.exit != 0, run.log[-3000:]
    assert says.format(refuse=refuse, n=len(_CHECK_TAGS[refuse])) in run.log, run.log[
        -3000:
    ]
    assert any(f"{_CHECK} ({tag})" in run.tasks for tag in _CHECK_TAGS[refuse]), sorted(
        run.tasks
    )
    assert not _started(run), sorted(run.tasks)


@pytest.mark.parametrize("mode", ["runall", "tool"])
def test_each_pon_setting_is_checked_once_and_then_the_samples_start(
    nextflow, pons, pon_stand_in, tmp_path, mode
):
    """With the test above, invariant 1: the same run with a setting refused and with none
    refused differs, in whether any sample starts. One check per setting, counted by work
    folder: `XS1` and `xs1` rows are both given `--assay xs1`, so two checks of them would
    share one name. A row's own targets are another setting: `a` is checked on each. The xs1
    check is given what those samples are: no PON, no targets, the assay."""
    run = _checked_run(nextflow, pons, pon_stand_in, tmp_path / "run", mode=mode)
    checks = {t: n for t, n in run.folders.items() if t.startswith(_CHECK)}
    tags = {tag for of_word in _CHECK_TAGS.values() for tag in of_word}
    assert checks == {f"{_CHECK} ({tag})": 1 for tag in tags}, checks
    assert _check_words(run, "xs1, no PON named, no targets named") == [
        "--assay",
        "xs1",
        "--genome",
        "hg19",
    ]
    assert _PON_SAMPLES <= _started(run), sorted(run.tasks)


@pytest.mark.parametrize("mode", ["runall", "tool"])
@pytest.mark.parametrize(
    "assay, row_targets, params, targets",
    [
        pytest.param("XS2", "", {}, None, id="xs2"),
        pytest.param("wgs", "", {}, None, id="wgs"),
        pytest.param("XS2", "t.targets.bed", {}, "t.targets.bed", id="row-targets"),
        pytest.param(
            "XS2", "", {"targets": "u.targets.bed"}, "u.targets.bed", id="run-targets"
        ),
        pytest.param(
            "XS2",
            "t.targets.bed",
            {"skip_target_regions": True},
            None,
            id="skip-targets",
        ),
        pytest.param("XS2", "", {"skip_pon": True}, None, id="skip-pon"),
    ],
)
def test_the_check_is_given_what_each_sample_is_given(
    nextflow, pons, pon_stand_in, tmp_path, mode, assay, row_targets, params, targets
):
    """`--pon_model`, `--pon_variant` and the targets reach the check as they reach run-all, or
    under `--use_runall false` every tool that scores, and the row's assay as they get it:
    `XS2` as `--assay xs2`, `wgs` (read as `WGS`) as no assay. The targets are the row's
    `targets`, else `--targets`, and none under `--skip_target_regions`; with neither,
    krewlyzer resolves the assay's own, and an `--asset_dir` laid out as the pipeline once
    read it is not read for them. A tool given fewer than the check compares its PON with
    other targets, and refuses the sample the check passed. Under `--skip_pon` no PON is
    given, and `--skip-pon` is: the targets are still resolved.
    """
    assets = tmp_path / "assets"
    (assets / "targets" / "GRCh37").mkdir(parents=True)
    (assets / "targets" / "GRCh37" / "xs2.targets.bed").write_text("1\t100\t200\n")
    row = f"S_ONE,{{i}}/s.bam,,,,,,,{assay},,{'{i}/' + row_targets if row_targets else ''}"
    run = _checked_run(
        nextflow,
        pons,
        pon_stand_in,
        tmp_path / "run",
        [_HEADER, row],
        mode=mode,
        params={
            "pon_model": str(pons / "c.pon.parquet"),
            "pon_variant": "duplex",
            "asset_dir": str(assets),
            **{k: str(pons / v) if k == "targets" else v for k, v in params.items()},
        },
    )
    options = (
        "--pon-model",
        "--assay",
        "--pon-variant",
        "--genome",
        "--target-regions",
    )

    def given(words):
        named = {w: words[i + 1] for i, w in enumerate(words) if w in options}
        flags = ("--skip-target-regions", "--skip-pon")
        return {**named, **{flag: flag in words for flag in flags}}

    checks = [t for t in run.commands if t.startswith(_CHECK)]
    scoring = {
        t: given(list(words))
        for t, words in run.commands.items()
        if ("--pon-model" in words or "--skip-pon" in words)
        and not t.startswith(_CHECK)
    }
    if mode == "runall":
        assert list(scoring) == ["KREWLYZER_RUNALL (S_ONE)"], sorted(run.tasks)
    elif (
        assay == "XS2"
    ):  # Region-MDS runs only for a sample with an assay, as in run-all
        assert "KREWLYZER_REGION_MDS (S_ONE)" in scoring, sorted(run.tasks)
    assert len(checks) == 1, sorted(run.tasks)
    to_check = given(_check_words(run, checks[0].split("(", 1)[1][:-1]))
    assert to_check.get("--target-regions") == targets, to_check
    assert to_check["--skip-target-regions"] == bool(params.get("skip_target_regions"))
    assert to_check["--skip-pon"] == bool(params.get("skip_pon"))
    differs = {t: to_tool for t, to_tool in scoring.items() if to_tool != to_check}
    assert not differs, f"the check is given {to_check}; {differs}"


def test_only_rows_that_are_scored_have_their_pon_checked(
    nextflow, pons, pon_stand_in, tmp_path
):
    """A `meth_bam`-only row runs UXM alone, which reads no PON: its `pon` is not checked, and
    a PON no row is scored against does not stop the run. A BED-only row is scored."""
    run = _checked_run(
        nextflow,
        pons,
        pon_stand_in,
        tmp_path / "run",
        [
            _HEADER,
            "S_METH,,,{i}/m.bam,,,,,,{i}/c.pon.parquet,",
            "S_BED,,,,,{i}/f.bed.gz,,,,{i}/d.pon.parquet,",
        ],
        refuse="c.pon.parquet",
        mode="tool",
    )
    checks = sorted(t for t in run.tasks if t.startswith(_CHECK))
    assert checks == [f"{_CHECK} (no assay, d.pon.parquet, no targets named)"], run.log[
        -3000:
    ]
    assert "KREWLYZER_UXM (S_METH)" in run.tasks, sorted(run.tasks)


def test_under_skip_pon_each_setting_is_checked_for_its_targets(
    nextflow, pons, pon_stand_in, tmp_path
):
    """Under `--skip_pon` no sample is scored, but each resolves its targets before any work and
    stops on targets it cannot resolve (an XS1 row's on hg38, a targets file it cannot read).
    So each setting a row with a BAM or a BED names, its assay or its targets, is checked with
    `--skip-pon` and no PON, as run-all is given them; a row whose only setting was its PON
    names none.
    """
    run = _checked_run(
        nextflow, pons, pon_stand_in, tmp_path / "run", params={"skip_pon": True}
    )
    checks = sorted(t for t in run.tasks if t.startswith(_CHECK))
    assert checks == [
        f"{_CHECK} (no assay, no PON named, t.targets.bed)",
        f"{_CHECK} (xs1, no PON named, no targets named)",
    ], sorted(run.tasks)
    for check in checks:
        words = _check_words(run, check.split("(", 1)[1][:-1])
        assert "--skip-pon" in words and "--pon-model" not in words, words
    assert _PON_SAMPLES <= _started(run), sorted(run.tasks)
