"""Booleans given on the command line, run through the pipeline itself. Local only.

Nextflow 26.04's strict parser, its default, does not convert a command-line value. Without a
type, ``--skip_pon false`` reached the pipeline as the String ``"false"``, which Groovy reads as
true and which is not ``== false``: every boolean the pipeline reads came out wrong for
``false``, twelve turned on and five left on, and the run exited 0. A ``-params-file`` is typed
on every version, and ``test_samplesheet_rows`` gives its params that way, so it never saw this.
The typed ``params {}`` block in ``main.nf`` has Nextflow convert a command-line value by its
type, and refuse one that is not of it.

Two kinds of launch. A stand-in launch runs without ``-stub``, with a ``krewlyzer`` on ``PATH``
that exits 3 (``check-pon`` accepts) and ``errorStrategy 'ignore'``. Each task created has, in
``.command.sh``, the ``krewlyzer`` command line its module built (a stub task's holds the stub). A
task fed by another task's output is not created, as the stand-in writes none: in tool-level mode
the BED tools after EXTRACT, so the tool-level samplesheet has a BED row for them. A boolean read
only there would compare nothing. The cohort validation after run-all is created with no
fingerprints (``test_cohort_validation`` runs it). A stub launch is enough for a refusal, and its
trace records each task's queue.

Blind spot: what the pipeline put on each command line, staged and submitted, not what a tool
then did with a flag. That the tools honour their flags is for their own tests.

Set ``KREWLYZER_NEXTFLOW`` as for ``test_samplesheet_rows``, with ``NXF_VER`` 26.04 or later.
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, FrozenSet, List, Optional, Sequence, Tuple

import pytest

from .test_samplesheet_rows import _HEADER, _MAIN, _TASK

_CONFIG = _MAIN.parent / "nextflow.config"

#: One BAM row, which both modes run.
_RUNALL_SHEET = [_HEADER, "S_BAM,{i}/s.bam,,,,,,,,,"]
#: Every tool-level route that reads a boolean: a BAM with a bisulfite BAM, a single-sample MAF
#: and an assay; and a BED.
_TOOL_SHEET = [
    _HEADER,
    "S_ALL,{i}/s.bam,,{i}/m.bam,,,{i}/v.maf,true,XS2,,",
    "S_BED,,,,,{i}/f.bed.gz,,,,,",
]

#: The words each boolean puts on a ``krewlyzer`` command line, in the modules that read it.
#: ``skip_pon`` and ``skip_target_regions`` also decide what is staged and validated.
_FLAGS: Dict[str, Tuple[str, ...]] = {
    "gc_correct": ("--no-gc-correct",),
    "skip_duplicates": ("--no-skip-duplicates",),
    "require_proper_pair": ("--no-require-proper-pair",),
    "duplex": ("--duplex",),
    "no_tfbs": ("--no-tfbs",),
    "no_atac": ("--no-atac",),
    "skip_pon": ("--skip-pon", "--pon-model"),
    "skip_target_regions": ("--skip-target-regions", "--target-regions"),
    "disable_e1_aggregation": ("--disable-e1-aggregation",),
    "region_mds_e1_only": ("--region-mds-e1-only",),
    "verbose": ("--verbose", "--debug"),
    "silent": ("--silent",),
    "generate_json": ("--generate-json",),
    "strict_validation": ("--strict-validation",),
    "compress_tsv": ("--compress",),
    "fragment_export": ("--fragment-export",),
}
#: Booleans that decide what runs rather than a flag, each launched alone: whether anything
#: runs, and in which mode.
_ALONE = ("help", "use_runall")
#: Booleans launched on their own, in both modes, with what a launch-time rule needs held
#: fixed: `--gc_correct false` needs `--skip_pon` (`main.nf`), so in the launch that gives every
#: flag at once, its `false` stopped the whole launch.
_HELD: Dict[str, Tuple[str, ...]] = {"gc_correct": ("--skip_pon", "true")}
_BOOLEANS = [*_ALONE, *_FLAGS]


@dataclass
class Launch:
    exit: int
    log: str
    tasks: FrozenSet[str]  # "PROCESS (tag)", each task submitted
    commands: Dict[
        str, Tuple[str, ...]
    ]  # task -> its krewlyzer command line, word by word
    staged: Dict[str, FrozenSet[str]]  # task -> the names staged into its folder
    queues: Dict[str, str]  # task -> its queue, as the trace records it
    # task -> its work folders, one per attempt: two tasks of one name and tag are two folders
    # under one name in `tasks` and `commands`
    folders: Counter[str]


def _launch(
    nextflow: str,
    inputs: Path,
    folder: Path,
    sheet: List[str],
    *,
    args: Sequence[str] = (),
    params: Optional[dict] = None,
    stand_in: Optional[Path] = None,
    profile: str = "local",
    env: Optional[Dict[str, Optional[str]]] = None,
    again: bool = False,
) -> Launch:
    """Launch the pipeline on ``sheet`` (``{i}`` standing for the inputs folder) from its own
    folder, with ``-stub`` unless ``stand_in`` names the stand-in's folder. In ``env``, None
    removes a variable. ``again`` launches in a folder an earlier launch made, as ``-resume``
    needs; otherwise an existing folder is an error, so no two launches share one."""
    folder.mkdir(exist_ok=again)
    (folder / "samplesheet.csv").write_text(
        "\n".join(sheet).replace("{i}", str(inputs)) + "\n"
    )
    (folder / "params.json").write_text(json.dumps(params or {}))
    command = [
        nextflow, "run", str(_MAIN), "-profile", profile,
        "--samplesheet", str(folder / "samplesheet.csv"), "--ref", str(inputs / "ref.fa"),
        "--outdir", str(folder / "out"), "-work-dir", str(folder / "work"),
        "-params-file", str(folder / "params.json"), *args,
    ]  # fmt: skip
    environment: Dict[str, Optional[str]] = {
        **os.environ,
        "NXF_OFFLINE": "true",
        "NXF_ANSI_LOG": "false",
        **(env or {}),
    }
    if stand_in is None:
        command.insert(3, "-stub")
    else:
        command += ["-c", str(stand_in / "ignore.config")]
        environment["PATH"] = f"{stand_in}:{environment['PATH']}"
    done = subprocess.run(
        command,
        cwd=folder,
        env={k: v for k, v in environment.items() if v is not None},
        capture_output=True,
        text=True,
        timeout=900,
    )
    log = done.stdout + done.stderr
    tasks = frozenset(f"{m.group(1)} ({m.group(2) or ''})" for m in _TASK.finditer(log))
    commands, staged, folders = {}, {}, Counter()
    for run in (folder / "work").glob("*/*/.command.run"):
        # The header quotes the name with ' under 26.04 and with " under 26.10.
        name = re.search(
            r"^### name: ['\"](?:\w+:)*(\w+)(?: \(([^)]*)\))?['\"]",
            run.read_text(),
            re.M,
        )
        assert name, run
        task = f"{name.group(1)} ({name.group(2) or ''})"
        folders[task] += 1
        body = (run.parent / ".command.sh").read_text().split("cat <<-END_VERSIONS")[0]
        if "krewlyzer" in body:
            commands[task] = tuple(body.replace("\\\n", " ").split())
        staged[task] = frozenset(p.name for p in run.parent.iterdir() if p.is_symlink())
    queues = {}
    trace = folder / "out" / "pipeline_info" / "execution_trace.txt"
    if trace.exists():
        for row in csv.DictReader(trace.read_text().splitlines(), delimiter="\t"):
            queues[row["name"].rsplit(":", 1)[-1]] = row["queue"]
    return Launch(done.returncode, log, tasks, commands, staged, queues, folders)


def _observed(name: str, launch: Launch):
    """What ``name`` decided in ``launch``: the words it put on each command line; for
    ``skip_pon`` and ``skip_target_regions`` also where their file was staged (and the PON
    validated); for ``verbose`` the samplesheet's log line; for ``help`` whether the help
    printed and anything ran; for ``use_runall`` which processes ran."""
    assert launch.exit == 0, launch.log[-3000:]
    if name == "help":
        return "K R E W L Y Z E R" in launch.log, sorted(launch.tasks)
    if name == "use_runall":
        return sorted({task.split(" ")[0] for task in launch.tasks})
    seen: Dict[str, object] = {}
    for task, words in launch.commands.items():
        flags = [w for w in words if w in _FLAGS[name]]
        if flags:
            seen[task] = flags
    if name == "skip_pon":
        seen["staged"] = sorted(
            t for t, s in launch.staged.items() if "pon.parquet" in s
        )
        seen["validated"] = sorted(t for t in launch.tasks if "VALIDATE_PON" in t)
    if name == "skip_target_regions":
        seen["staged"] = sorted(t for t, s in launch.staged.items() if "t.bed" in s)
    if name == "verbose":
        seen["logged"] = bool(re.search(r"Processing S_\w+: ASSAY=", launch.log))
    return seen


@pytest.fixture(scope="module")
def stand_in(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("stand_in")
    tool = folder / "krewlyzer"
    # `check-pon` accepts, or the PON check would stop each launch before any sample.
    tool.write_text(
        '#!/bin/bash\n[ "$1" = check-pon ] && exit 0\n'
        'echo "stand-in krewlyzer $*" >&2\nexit 3\n'
    )
    tool.chmod(0o755)
    (folder / "ignore.config").write_text("process.errorStrategy = 'ignore'\n")
    return folder


Launched = Callable[[str, str, str, bool], Launch]


@pytest.fixture(scope="module")
def launched(nextflow, inputs, stand_in, tmp_path_factory) -> Launched:
    """Each stand-in launch the tests below compare, made once. ``which`` is ``help`` or
    ``use_runall`` alone, on the run-all samplesheet; a boolean in ``_HELD`` alone, with its held
    arguments; or ``flags``: every other boolean in ``_FLAGS`` at once, as each puts its own
    words on the command line, in ``mode`` (``use_runall`` given in the ``-params-file``, typed
    on every version). ``source`` is ``cli`` or ``params-file``.
    """
    root = tmp_path_factory.mktemp("launched")
    made: Dict[tuple, Launch] = {}

    def get(which: str, mode: str, source: str, value: bool) -> Launch:
        key = (which, mode, source, value)
        if key not in made:
            names = (
                [n for n in _FLAGS if n not in _HELD] if which == "flags" else [which]
            )
            params = {"use_runall": False} if mode == "tool" else {}
            args = ["--pon_model", str(inputs / "pon.parquet")]
            args += ["--targets", str(inputs / "t.bed")]
            args += _HELD.get(which, ())
            if source == "cli":
                for name in names:
                    args += [f"--{name}", "true" if value else "false"]
            else:
                params.update({name: value for name in names})
            made[key] = _launch(
                nextflow,
                inputs,
                root / "-".join(str(k) for k in key),
                _TOOL_SHEET if mode == "tool" else _RUNALL_SHEET,
                args=args,
                params=params,
                stand_in=stand_in,
            )
        return made[key]

    return get


def _cells(name: str) -> Tuple[str, Tuple[str, ...]]:
    """The launch ``name`` is read from, and its modes."""
    if name in _ALONE:
        return name, ("runall",)
    return (name if name in _HELD else "flags"), ("runall", "tool")


def _booleans_declared() -> set:
    block = re.search(r"^params\s*\{(.*?)^\}", _CONFIG.read_text(), re.M | re.S)
    assert block, "no top-level params block in nextflow.config"
    return set(re.findall(r"^\s{4}(\w+)\s*=\s*(?:true|false)\b", block.group(1), re.M))


def test_the_tests_name_every_boolean_the_config_declares():
    """A boolean with no row below is not tested; a declared boolean nothing reads (as
    ``monochrome_logs`` was) cannot be given one, since it changes nothing."""
    assert _booleans_declared() == set(_BOOLEANS)


@pytest.mark.parametrize("name", _BOOLEANS)
def test_a_command_line_boolean_means_what_a_params_file_says(launched, name):
    """``--x false`` on the command line and ``x: false`` in a ``-params-file`` are the same
    value, and so are the two ``true``: the same flags on every command line, the same files
    staged, the same tasks. Without the type, ``false`` was the String ``"false"``."""
    which, modes = _cells(name)
    differ = []
    for mode in modes:
        for value in (False, True):
            cli = _observed(name, launched(which, mode, "cli", value))
            params_file = _observed(name, launched(which, mode, "params-file", value))
            if cli != params_file:
                differ.append((mode, value, cli, params_file))
    assert not differ, differ


@pytest.mark.parametrize("name", _BOOLEANS)
def test_each_boolean_changes_what_runs(launched, name):
    """``false`` and ``true``, both from the command line, launch differently, in one mode at
    least. Without the type, ``"false"`` is true, and launched as ``true`` did."""
    which, modes = _cells(name)
    seen = {
        mode: [_observed(name, launched(which, mode, "cli", v)) for v in (False, True)]
        for mode in modes
    }
    assert any(false != true for false, true in seen.values()), seen


@pytest.mark.parametrize(
    "args, params",
    [
        (["--skip_pon", "no"], None),
        (["--skip_pon", "yes"], None),
        (["--skip_pon", "1"], None),
        (["--skip_pon", "maybe"], None),
        ([], {"skip_pon": "no"}),
        ([], {"skip_pon": 1}),
    ],
    ids=["cli-no", "cli-yes", "cli-1", "cli-maybe", "params-file-no", "params-file-1"],
)
def test_a_boolean_that_is_not_true_or_false_stops_the_run(
    nextflow, inputs, tmp_path, args, params
):
    """``no`` was read as true on every version: the PON was skipped, exit 0."""
    launch = _launch(
        nextflow,
        inputs,
        tmp_path / "run",
        _RUNALL_SHEET,
        args=["--pon_model", str(inputs / "pon.parquet"), *args],
        params=params,
    )
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert (
        "Parameter `skip_pon` with type Boolean cannot be assigned to" in launch.log
    ), launch.log[-3000:]


@pytest.fixture(scope="module")
def skip_pon_from_a_params_file(
    nextflow, inputs, stand_in, tmp_path_factory
) -> Dict[bool, Launch]:
    root = tmp_path_factory.mktemp("skip_pon")
    return {
        value: _launch(
            nextflow,
            inputs,
            root / str(value),
            _RUNALL_SHEET,
            args=["--pon_model", str(inputs / "pon.parquet")],
            params={"skip_pon": value},
            stand_in=stand_in,
        )
        for value in (False, True)
    }


@pytest.mark.parametrize(
    "value, meaning",
    [("True", True), ("TRUE", True), ("False", False), ("FALSE", False), ("", True)]
    + [(None, True)],
    ids=["True", "TRUE", "False", "FALSE", "empty", "bare"],
)
def test_each_spelling_the_docs_accept_means_what_they_say(
    nextflow, inputs, stand_in, tmp_path, skip_pon_from_a_params_file, value, meaning
):
    """``docs/nextflow/parameters.md``: either case, and an empty value or a bare flag is true,
    as Nextflow reads a flag with no value."""
    args = ["--pon_model", str(inputs / "pon.parquet"), "--skip_pon"]
    if value is not None:
        args.append(value)
    launch = _launch(
        nextflow, inputs, tmp_path / "run", _RUNALL_SHEET, args=args, stand_in=stand_in
    )
    expected = {
        v: _observed("skip_pon", skip_pon_from_a_params_file[v]) for v in (False, True)
    }
    assert expected[False] != expected[True], expected
    assert _observed("skip_pon", launch) == expected[meaning]


@pytest.mark.parametrize(
    "args, params, named",
    [
        (["--skip-pon", "true"], None, "skipPon"),
        (["--skip_ponn", "true"], None, "skip_ponn"),
        ([], {"skip_ponn": True}, "skip_ponn"),
    ],
    ids=["cli-hyphen", "cli-misspelt", "params-file-misspelt"],
)
def test_a_parameter_the_pipeline_does_not_declare_stops_the_run(
    nextflow, inputs, tmp_path, args, params, named
):
    """A misspelt name was ignored, the PON used, exit 0."""
    launch = _launch(
        nextflow,
        inputs,
        tmp_path / "run",
        _RUNALL_SHEET,
        args=["--pon_model", str(inputs / "pon.parquet"), *args],
        params=params,
    )
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert (
        f"Parameter `{named}` was specified on the command line or params file but is not "
        "declared" in launch.log
    ), launch.log[-3000:]


@pytest.mark.parametrize(
    "parser, profile, message",
    [
        (
            "v1",
            True,
            "Parameter `samplesheet` was specified on the command line or params file but is "
            "not declared in the script or config",
        ),
        (
            "v2",
            False,
            "Parameter `isolated` is required but was not specified on the command line, "
            "params file, or config",
        ),
        (
            "v2",
            True,
            "Nextflow version 25.10.4 does not match workflow required version: >=26.04.0",
        ),
    ],
    ids=["v1", "v2", "v2-isolated-given"],
)
def test_nextflow_25_10_stops_before_any_task(
    nextflow, inputs, tmp_path, parser, profile, message
):
    """25.10's default parser cannot read the typed block, and refuses a param given, though
    the config declares it. Its strict parser reads the block, but only ``main.nf`` sees the
    types: the modules would read ``--skip_pon false`` as true. Under it a Boolean with no
    default is required, and ``--isolated`` and ``--preemptable`` have none in the pipeline;
    given them, as the institutional profile's params, the floor stops it. The Nextflow page
    quotes each message."""
    home = Path(os.environ.get("NXF_HOME") or Path.home() / ".nextflow")
    if not (home / "framework" / "25.10.4").is_dir():
        pytest.skip("Nextflow 25.10.4 is not cached, and the gate runs offline")
    launch = _launch(
        nextflow,
        inputs,
        tmp_path / "run",
        _RUNALL_SHEET,
        args=["--skip_pon", "false"]
        + (["--isolated", "false", "--preemptable", "false"] if profile else []),
        env={"NXF_VER": "25.10.4", "NXF_SYNTAX_PARSER": parser},
    )
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert message in launch.log, launch.log[-3000:]


def test_the_old_parser_stops_before_any_task(nextflow, inputs, tmp_path):
    """A site that exports ``NXF_SYNTAX_PARSER=v1`` gets 26.04's old parser, which cannot read
    the block. The Nextflow page quotes this message and gives the remedy."""
    launch = _launch(
        nextflow,
        inputs,
        tmp_path / "run",
        _RUNALL_SHEET,
        args=["--skip_pon", "false"],
        env={"NXF_SYNTAX_PARSER": "v1"},
    )
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert "Unknown method invocation `params`" in launch.log, launch.log[-3000:]


@pytest.fixture(scope="module")
def site(tmp_path_factory) -> Path:
    """An institutional config served as nf-core/configs serves one: ``custom_config_base``
    names its folder, whose ``nfcore_custom.config`` names the profile. Like the real one, its
    queue is a closure on params it declares itself, evaluated for each task."""
    folder = tmp_path_factory.mktemp("site")
    (folder / "conf").mkdir()
    (folder / "nfcore_custom.config").write_text(
        "profiles {\n"
        '    site { includeConfig "${params.custom_config_base}/conf/site.config" }\n'
        "}\n"
    )
    (folder / "conf" / "site.config").write_text(
        "params {\n"
        "    isolated = false\n"
        "    preemptable = false\n"
        "}\n"
        "process {\n"
        "    queue = { params.preemptable ? 'preempt_q'\n"
        "                  : params.isolated ? params.partition : 'shared_q' }\n"
        "}\n"
    )
    return folder


@pytest.mark.parametrize(
    "args, queue",
    [
        ([], "shared_q"),
        (["--isolated", "false"], "shared_q"),
        (["--isolated", "true"], "part_a"),
        (["--preemptable", "false"], "shared_q"),
        (["--preemptable", "true"], "preempt_q"),
    ],
    ids=[
        "default",
        "isolated-false",
        "isolated-true",
        "preemptable-false",
        "preemptable-true",
    ],
)
def test_the_institutional_profile_reads_its_booleans_as_given(
    nextflow, inputs, site, tmp_path, args, queue
):
    """The launch script passes ``--isolated``, and the docs ``--preemptable``. Both are read by
    the institutional profile, in a queue closure, which sees the value each task is given:
    without a type, ``--isolated false`` sent every task to the isolated queue. The profile is
    included the way the pipeline includes the real one, so ``NXF_OFFLINE`` is unset here.
    """
    launch = _launch(
        nextflow,
        inputs,
        tmp_path / "run",
        _RUNALL_SHEET,
        args=["--custom_config_base", str(site), "--partition", "part_a", *args],
        profile="local,site",
        env={"NXF_OFFLINE": None, "NXF_DISABLE_CHECK_LATEST": "true"},
    )
    assert launch.exit == 0, launch.log[-3000:]
    # FILTER_MAF has no queue of its own, so the profile's closure sets it.
    assert launch.queues.get("FILTER_MAF (S_BAM)") == queue, launch.queues


#: Every number param run-all reads, at its default: untyped, the String "20" is not 20, so each
#: was put on the command line as if it had been changed.
_NUMBERS = {
    "mapq": 20,
    "minlen": 65,
    "maxlen": 1000,
    "min_baseq": 20,
}


@pytest.fixture(scope="module")
def launched_numbers(
    nextflow, inputs, stand_in, tmp_path_factory
) -> Tuple[Launch, Launch]:
    root = tmp_path_factory.mktemp("numbers")
    args = [w for name, value in _NUMBERS.items() for w in (f"--{name}", str(value))]
    return (
        _launch(
            nextflow, inputs, root / "cli", _RUNALL_SHEET, args=args, stand_in=stand_in
        ),
        _launch(
            nextflow,
            inputs,
            root / "params-file",
            _RUNALL_SHEET,
            params=dict(_NUMBERS),
            stand_in=stand_in,
        ),
    )


def test_a_command_line_number_means_what_a_params_file_says(launched_numbers):
    cli, params_file = launched_numbers
    assert cli.commands == params_file.commands
    assert cli.commands, cli.log[-3000:]


@pytest.mark.parametrize(
    "source, cap",
    [("cli", 25), ("params-file", 15), ("c-config", 50)],
    ids=["cli", "params-file", "c-config-does-not-reach-it"],
)
def test_queue_size_sets_filter_maf_s_cap(nextflow, inputs, tmp_path, source, cap):
    """FILTER_MAF runs at most half of ``--queue_size`` at once. Halved in its module, the
    launch script's ``--queue_size 200`` was the String "200" there, typed or not, as a
    directive is evaluated when its module is included: "Unknown method invocation `intdiv` on
    String type". The config halves it (``tests/unit/test_nextflow_directives.py``), as it is
    parsed: a ``-c`` config's value comes later, and the default's half stands, as
    ``docs/nextflow/parameters.md`` says. Nextflow logs each process's ``maxForks``."""
    (tmp_path / "qs.config").write_text("params.queue_size = 7\n")
    given = {
        "cli": dict(args=["--queue_size", "50"]),
        "params-file": dict(params={"queue_size": 30}),
        "c-config": dict(args=["-c", str(tmp_path / "qs.config")]),
    }[source]
    launch = _launch(nextflow, inputs, tmp_path / "run", _RUNALL_SHEET, **given)
    assert launch.exit == 0, launch.log[-3000:]
    assert "FILTER_MAF (S_BAM)" in launch.tasks, launch.tasks
    log = (tmp_path / "run" / ".nextflow.log").read_text()
    assert re.findall(r"FILTER_MAF': maxForks=(\d+)", log) == [str(cap)]


def _integers_declared() -> set:
    block = re.search(r"^params\s*\{(.*?)^\}", _CONFIG.read_text(), re.M | re.S)
    assert block, "no top-level params block in nextflow.config"
    return set(re.findall(r"^\s{4}(\w+)\s*=\s*\d+\b", block.group(1), re.M))


@pytest.mark.parametrize(
    "name, value",
    [(name, "lots") for name in sorted(_integers_declared() - {"queue_size"})]
    + [("mapq", "20.5"), ("mapq", ""), ("mapq", None)],
    ids=lambda v: "bare" if v is None else (v or "empty"),
)
def test_a_number_that_is_not_a_whole_number_stops_the_run(
    nextflow, inputs, tmp_path, name, value
):
    """Untyped, ``--mapq lots`` reached every task's command line, and each tool refused it
    after the launch. An empty value and a bare flag are ``true`` to Nextflow. ``queue_size``
    is the config's to refuse, below."""
    args = [f"--{name}"] + ([] if value is None else [value])
    launch = _launch(nextflow, inputs, tmp_path / "run", _RUNALL_SHEET, args=args)
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert (
        f"Parameter `{name}` with type Integer cannot be assigned to {value or 'true'}"
        in launch.log
    ), launch.log[-3000:]


@pytest.mark.parametrize("value", ["lots", "20.5"])
def test_a_queue_size_that_is_not_a_number_stops_the_run(
    nextflow, inputs, tmp_path, value
):
    """The config reads it, so the message is the config's, and does not name it."""
    launch = _launch(
        nextflow, inputs, tmp_path / "run", _RUNALL_SHEET, args=["--queue_size", value]
    )
    assert launch.exit != 0 and not launch.tasks, (launch.exit, launch.tasks)
    assert "Unable to parse config file" in launch.log, launch.log[-3000:]
