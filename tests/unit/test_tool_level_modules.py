"""The tool-level Nextflow modules give each tool what run-all gives that stage, and publish.

`--use_runall false` runs each tool as its own process. Measured on 22 Nov, it could not produce a
sample: eight modules required a `.tsv` output under the Parquet default, `motif` was handed the
BED where it takes a BAM, nothing was published, and five tools were given no assay, the
pipeline-wide targets or PON instead of the sample's, or no `--skip-pon`. So a panel sample's
tables, had any been written, would not have been run-all's (invariant #6).

Text checks (no test job has Nextflow; `tests/nextflow_modules.py`). What the tools actually write
against these declarations is `tests/invariants/test_tool_level_outputs.py`.
"""

from __future__ import annotations

import fnmatch
import re

import pytest
import typer.main

import nextflow_modules as nf
from krewlyzer.cli import app

pytestmark = pytest.mark.unit

_CLI = typer.main.get_command(app)


def _options(command: str) -> set:
    """Every option `krewlyzer {command}` takes, under its long and its short names."""
    params = _CLI.commands[command].params
    return {
        o
        for p in params
        for o in (*getattr(p, "opts", []), *getattr(p, "secondary_opts", []))
        if o.startswith("-")
    }


@pytest.mark.parametrize("module, command", nf.TOOL_MODULES, ids=lambda v: str(v))
def test_every_option_run_all_gives_a_stage_the_module_gives_its_tool(module, command):
    """Each option run-all's module passes and the tool takes, the tool's module passes too."""
    expected = nf.flags(nf.script("runall")) & _options(command)
    missing = sorted(expected - nf.flags(nf.script(module)))
    assert not missing, (
        f"{module} does not pass {missing}, which run-all's module passes and "
        f"`krewlyzer {command}` takes: the tool-level table would differ from run-all's"
    )


#: Settings run-all takes per sample (`INPUT_CHECK` resolves them from the samplesheet and the
#: assay), never pipeline-wide.
_PIPELINE_WIDE = (
    "params.targets",
    "params.pon_model",
    "params.wps_anchors",
    "params.assay",
)


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_a_sample_setting_comes_from_the_sample(module):
    used = [
        p for p in _PIPELINE_WIDE if re.search(rf"{re.escape(p)}\b", nf.script(module))
    ]
    assert not used, (
        f"{module} reads {used}: run-all takes these per sample, so a sample whose samplesheet "
        "row or assay names another one would be computed differently"
    )


def _assay_rule(module: str) -> str:
    found = re.findall(r"^\s*def assay_arg = (.*)$", nf.script(module), re.M)
    return found[0].strip() if found else ""


@pytest.mark.parametrize(
    "module",
    [m for m, c in nf.TOOL_MODULES if "--assay" in _options(c)],
)
def test_the_assay_is_given_as_run_all_gives_it(module):
    """`meta.assay`, lower-cased, and none for UNKNOWN or WGS."""
    assert _assay_rule("runall"), "run-all's module no longer builds assay_arg"
    assert _assay_rule(module) == _assay_rule("runall")


def test_motif_is_given_the_bam():
    """`krewlyzer motif` reads a BAM. It was handed the BED, in a tuple one item short."""
    assert re.search(
        r"tuple val\(meta\), path\(bam\), path\(bai\)", nf.text("motif")
    ), "motif's input is no longer the BAM"
    subworkflow = nf.TOOL_LEVEL.read_text()
    call = re.search(r"KREWLYZER_MOTIF\(\s*(\w+)", subworkflow)
    assert call, "tool_level no longer calls KREWLYZER_MOTIF"
    source = re.search(rf"^\s*{call.group(1)}\s*=\s*(.*)$", subworkflow, re.M)
    # A word match: `ch_extracted`, the BED channel, contains `ch_extract`.
    assert source and re.search(
        r"\bch_extract\b", source.group(1)
    ), f"KREWLYZER_MOTIF is given {call.group(1)}, which is not built from the BAM channel"


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_no_required_output_names_one_format(module):
    """Under `--output-format parquet` (the default) a required `*.X.tsv` fails the task."""
    single = [
        o.glob
        for o in nf.outputs(module)
        if not o.optional and re.search(r"\.tsv(\.gz)?$", o.glob)
    ]
    assert not single, f"{module} requires {single}, which only a TSV run writes"


def test_every_emit_the_subworkflow_reads_is_declared():
    """A renamed emit is found only when Nextflow runs; Groovy resolves `.out.x` at runtime."""
    declared = {
        m: {o.emit for o in nf.outputs(m)} | {"versions"} for m, _ in nf.TOOL_MODULES
    }
    reads = re.findall(r"KREWLYZER_(\w+)\.out\.(\w+)", nf.TOOL_LEVEL.read_text())
    assert reads, "tool_level reads no module output"
    for process, emit in reads:
        assert (
            emit in declared[process.lower()]
        ), f"tool_level reads {process}.out.{emit}, which the module does not declare"


_RUN_ALL_PUBLISH = nf.publish_dir("runall")


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES if m != "extract"])
def test_every_tool_publishes_into_the_sample_folder_as_run_all_does(module):
    """No tool-level module published: a green run left `--outdir` empty."""
    assert _RUN_ALL_PUBLISH, "run-all's module no longer publishes"
    assert nf.publish_dir(module) == _RUN_ALL_PUBLISH


def test_extract_publishes_everything_but_its_record():
    """`{sample}.metadata.parquet` is downstream's completion marker. Extraction's record has
    no `krewlyzer_version` or `pon_applied`, and would appear before any feature table.
    """
    line = nf.publish_dir("extract")
    assert line.startswith(_RUN_ALL_PUBLISH.split("saveAs")[0]), line
    assert "filename.contains('.metadata.') ? null" in line, line
    assert any(".metadata." in o.glob for o in nf.outputs("extract"))


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES if m != "extract"])
def test_no_tool_declares_the_record(module):
    """Only extraction's record exists in tool-level mode, and it is not the marker."""
    assert not [o.glob for o in nf.outputs(module) if ".metadata." in o.glob]


def _stub(module: str) -> str:
    source = nf.text(module)
    return source[source.index("\n    stub:") :]


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_the_stub_writes_every_required_output(module):
    """`nextflow -stub-run` fails a task whose stub leaves a required output unwritten, and the
    stub is the only end-to-end check of the wiring that runs without the data."""
    files = [
        "S." + name for name in re.findall(r"\$\{prefix\}\.([\w.]+)", _stub(module))
    ]
    missing = [
        o.glob
        for o in nf.outputs(module)
        if not o.optional and not any(o.matches(f) for f in files)
    ]
    assert not missing, f"{module}'s stub writes nothing matching {missing}"


def test_region_mds_runs_only_for_a_sample_with_an_assay():
    """run-all runs Region-MDS only with an assay (its gene BED). Without `--assay` the tool falls
    back to the WGS gene BED, so tool-level wrote `MDS.exon/gene` that run-all never writes.
    """
    subworkflow = nf.TOOL_LEVEL.read_text()
    call = subworkflow[subworkflow.index("KREWLYZER_REGION_MDS(") :]
    call = call[: call.index("\n    )")]
    assert ".filter" in call and "'UNKNOWN'" in call and "'WGS'" in call, call


#: What run-all's module declares that no tool-level module does, deliberately, with the reason.
_RUN_ALL_ONLY = {
    # Written by run-all's own stamp and validation; tool-level has neither (the record and
    # the marker are the finalize step's).
    "*.features.json": "run-all's summary",
    "*.validation.json": "run-all's own validation",
    "*.fingerprint.json": "run-all's cohort fingerprint",
    # The single tool writes no `.sync` tables in the run's format (msk-access/krewlyzer#100).
    "*.TFBS.sync.*": "#100",
    "*.TFBS.ontarget.sync.*": "#100",
    "*.ATAC.sync.*": "#100",
    "*.ATAC.ontarget.sync.*": "#100",
}


def test_every_table_run_all_declares_a_tool_module_declares():
    """Read from the declarations, not from a run: a table that only some data produces
    (`OCF.ontarget`, which needs on-target fragments in an OCR) is never written by the
    synthetic sample, so the drift test cannot see it undeclared.
    """
    tools = [o for m, _ in nf.TOOL_MODULES for o in nf.outputs(m)]
    uncovered = [
        name
        for name in (o.glob.replace("*", "S") for o in nf.outputs("runall"))
        if not any(t.matches(name) for t in tools)
        and not any(fnmatch.fnmatchcase(name, g) for g in _RUN_ALL_ONLY)
    ]
    assert not uncovered, (
        f"run-all's module declares {uncovered}, which no tool-level module does: "
        "tool-level mode would write them and drop them from --outdir"
    )


def _items(listing: str) -> int:
    """How many items a Groovy list literal's body has, counting only top-level commas."""
    depth, count = 0, 1
    for ch in listing:
        depth += ch in "[({"
        depth -= ch in "])}"
        count += ch == "," and depth == 0
    return count


def _last_list(expression: str) -> str:
    """The body of the last `-> [ ... ]` a closure in `expression` returns."""
    start = expression.rindex("-> [") + len("-> [")
    depth = 1
    for i, ch in enumerate(expression[start:], start):
        depth += ch == "["
        depth -= ch == "]"
        if depth == 0:
            return expression[start:i]
    raise ValueError(f"unclosed list in {expression!r}")


def _channel_size(subworkflow: str, argument: str) -> int:
    """The tuple size of the channel `argument` names, or builds inline."""
    filtered = re.fullmatch(r"(\w+)\s*\.filter\s*\{[^{}]*\}", argument.strip())
    if (
        filtered
    ):  # A filter passes each row on unchanged: the size is the input channel's.
        return _channel_size(subworkflow, filtered.group(1))
    if "-> [" in argument:
        return _items(_last_list(argument))
    defined = re.search(
        rf"^\s*{argument}\s*=(.*?)(?=^\s*$|^\s*//|^\s*KREWLYZER_)",
        subworkflow,
        re.M | re.S,
    )
    if defined:
        # The refusal passes each row on unchanged: the size is the input channel's.
        first = defined.group(1).strip().splitlines()[0].strip()
        passed = re.fullmatch(r"(\w+)\.map\(refuse_a_published_record\)", first)
        if passed:
            return _channel_size(subworkflow, passed.group(1))
        return _items(_last_list(defined.group(1)))
    take = re.search(rf"^\s*{argument}\s*//\s*\[([^\]]*)\]", subworkflow, re.M)
    assert take, f"cannot tell what {argument} carries"
    return _items(take.group(1))


def _call_arguments(subworkflow: str, process: str) -> list:
    """The arguments of the one `KREWLYZER_<process>(...)` call, split at its top-level commas.
    Comments go first: a call written in one is not the call, and was read as if it were.
    """
    code = re.sub(
        r"(?m)(^|\s)//.*$", r"\1", re.sub(r"/\*.*?\*/", "", subworkflow, flags=re.S)
    )
    calls = [m.end() for m in re.finditer(rf"\bKREWLYZER_{process}\(", code)]
    assert len(calls) == 1, f"tool_level calls KREWLYZER_{process} {len(calls)} times"
    found, begin, depth = [], calls[0], 0
    for i, ch in enumerate(code[calls[0] :], calls[0]):
        if ch in "[({":
            depth += 1
        elif ch in "])}":
            if depth == 0:
                return found + [code[begin:i].strip()]
            depth -= 1
        elif ch == "," and depth == 0:
            found.append(code[begin:i].strip())
            begin = i + 1
    raise ValueError(process)


def _call_argument(subworkflow: str, process: str) -> str:
    """The first argument of `KREWLYZER_<process>(...)`."""
    return _call_arguments(subworkflow, process)[0]


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_each_process_is_given_a_tuple_of_its_input_size(module):
    """motif was given a 2-tuple where it takes three. Groovy finds that only when it runs."""
    expected = len(
        re.findall(
            r"\b(?:val|path)\(",
            re.search(r"^\s*tuple (.*)$", nf.text(module), re.M).group(1),
        )
    )
    subworkflow = nf.TOOL_LEVEL.read_text()
    given = _channel_size(subworkflow, _call_argument(subworkflow, module.upper()))
    assert given == expected, f"{module} takes a {expected}-tuple and is given {given}"


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_each_process_is_called_with_one_argument_per_input(module):
    """Nextflow refuses a call whose arguments do not match the process's inputs, at launch and
    under `nextflow lint`, which CI's `nextflow-lint` job runs. This finds the same mistake (an
    input removed from a module with its argument left in the call) without Nextflow, wherever
    pytest runs."""
    subworkflow = nf.TOOL_LEVEL.read_text()
    given = len(_call_arguments(subworkflow, module.upper()))
    declared = len(nf.inputs(module))
    assert given == declared, (
        f"KREWLYZER_{module.upper()} declares {declared} inputs and tool_level "
        f"calls it with {given} arguments"
    )


#: A path input a module's command never names, and why it need not: the tool looks for it beside
#: another input, which the entry names. It is exempt only in a tuple that declares that input:
#: `gc_factors` in a module that reads no BED is dead.
_FOUND_BESIDE = {
    "bai": ("bam", "the BAM's index: htslib looks for it beside the BAM"),
    "gc_factors": (
        "bed",
        "extract's GC factor tables: the tool looks beside the BED, and through a linked BED "
        "beside extraction's own (`gc_assets.resolve_gc_factors`), never by name",
    ),
}


def _named(name: str, source: str) -> bool:
    """Whether `source` names the Groovy variable `name`: `$name`, `${name}` or a bare `name`,
    but not the `pon` of `--pon-model`, the `fasta` of `params.fasta` or the `bed` of `.bed.gz`.
    """
    return re.search(rf"(?<![\w.-]){re.escape(name)}(?!\w)", source) is not None


def _command(module: str) -> str:
    """The module's shell command, and the value of every `def` it names, and of every `def`
    those name. Not Groovy comments, whole-line shell comments, or the versions heredoc's
    `krewlyzer --version`."""
    source = re.sub(r"(?m)(^|\s)//.*$", r"\1", _command_line(module))
    start, end = source.index('"""'), source.rindex('"""')
    reached = re.sub(r"(?m)^\s*#.*$", "", source[start:end])
    defs = dict(re.findall(r"^\s*def (\w+) = (.*)$", source[:start], re.M))
    while True:
        named = [d for d in defs if _named(d, reached)]
        if not named:
            return reached
        reached += "\n" + "\n".join(defs.pop(d) for d in named)


def _unnamed_paths(module: str) -> list:
    """`(name, the names declared with it)` for each path input the module's command never
    names."""
    command = _command(module)
    return [
        (name, {n for _, n in declaration})
        for declaration in nf.inputs(module)
        for qualifier, name in declaration
        if qualifier == "path" and not _named(name, command)
    ]


def _found_beside(name: str, declared_with: set) -> bool:
    return name in _FOUND_BESIDE and _FOUND_BESIDE[name][0] in declared_with


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_every_path_a_module_takes_reaches_its_command(module):
    """`ocf`, `region_entropy` and `uxm` took the reference FASTA and passed it to nothing: their
    tools take no reference. Every task of the three staged one, and each module read as if its
    tool used it. A path input the command never names is dead, unless the tool looks for it
    beside another input (`_FOUND_BESIDE`).

    It reads names, not flags: an input passed under an option that means something else (a
    FASTA as OCF's `-r`, which is `--ocr-input`) passes here, and passes
    `test_every_flag_a_module_passes_its_tool_takes` too, since OCF does take a `-r`.
    """
    dead = [
        name
        for name, beside in _unnamed_paths(module)
        if not _found_beside(name, beside)
    ]
    assert not dead, f"{module} takes {dead}, and its command never names them"


def test_every_found_beside_entry_is_still_needed():
    """An entry no module's unnamed input uses, beside the input it names, is stale."""
    stale = [
        name
        for name in _FOUND_BESIDE
        if not any(
            n == name and _found_beside(n, beside)
            for m, _ in nf.TOOL_MODULES
            for n, beside in _unnamed_paths(m)
        )
    ]
    assert not stale, f"_FOUND_BESIDE entries no longer needed: {stale}"


_INPUT_CHECK = nf.TOOL_LEVEL.parents[1] / "input_check" / "main.nf"


def _maf_channel(name: str) -> str:
    source = _INPUT_CHECK.read_text()
    start = source.index(f"{name} = ch_parsed")
    return source[start : source.index("\n\n", start)]


@pytest.mark.parametrize("channel", ["ch_maf_multi", "ch_maf_single"])
def test_mfsd_reads_the_dedicated_mfsd_bam_as_run_all_does(channel):
    """Run-all reads mFSD from the samplesheet's `mfsd_bam` (the duplex BAM) when given, with
    duplex weighting on. Tool-level read the main BAM, with it off."""
    body = _maf_channel(channel)
    # Not `mfsd_bai ?: bai`: an unindexed duplex BAM would be given the main BAM's index.
    assert "mfsd_bam ?: bam" in body and "mfsd_bam ? mfsd_bai : bai" in body, body
    assert "mfsd_duplex" in body, body
    assert "meta.mfsd_duplex" in nf.script("mfsd")


def test_mfsd_writes_no_table_run_all_does_not():
    """Run-all calls mFSD with `output_distributions=False`."""
    assert "--output-distributions" not in nf.script("mfsd")


def _conditions(module: str) -> dict:
    """``{flag: the condition under which the module passes it}``, for `def x_arg = c ? "--f"`."""
    found = re.findall(
        r'^\s*def \w+_arg = (.+?) \? "(--[a-z][a-z0-9-]*)', nf.script(module), re.M
    )
    return {flag: condition.strip() for condition, flag in found}


#: A tool module that passes a flag under another condition than run-all's, with the reason.
_OWN_CONDITION = {
    # Run-all switches duplex on inside the CLI when given `--mfsd-bam`; `krewlyzer mfsd` is
    # given that BAM as its only input, so the module says so.
    ("mfsd", "--duplex"): "run-all decides it in the CLI from --mfsd-bam",
}


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_a_flag_is_passed_under_run_alls_condition(module):
    """Passing the flag is not enough: `wps` passed `--bait-padding` only when it was truthy, so
    `--bait_padding 0` reached run-all and not the tool, which then used 50."""
    run_all = _conditions("runall")
    differ = {
        flag: (condition, run_all[flag])
        for flag, condition in _conditions(module).items()
        if flag in run_all
        and condition != run_all[flag]
        and (module, flag) not in _OWN_CONDITION
    }
    assert (
        not differ
    ), f"{module} passes {differ} (tool, run-all) under other conditions"


#: How run-all's CLI spells an option its tool spells otherwise: the same setting, so the same
#: parity holds, under run-all's name.
_RUN_ALL_SPELLING = {
    "--verbose": "--debug",  # run-all's logging flag
    "--background": "--wps-background",  # `krewlyzer wps -B`
}

#: A flag a tool module passes that run-all's module does not, deliberately, with the reason.
_TOOL_ONLY = {
    (
        "region_mds",
        "--silent",
    ): "logging only; run-all has no quiet mode, and no table changes",
    # Run-all hands mFSD the factor tables its feature pass chose, inside the CLI, and takes the
    # reference as `-r`, which `flags` does not read.
    ("mfsd", "--correction-factors"): "run-all hands mFSD the feature pass's tables",
    ("mfsd", "--correction-factors-ontarget"): "as --correction-factors",
    ("mfsd", "--reference"): "run-all's module passes the reference as `-r`",
}


def _command_line(module: str) -> str:
    """The module's script without the versions heredoc, whose `krewlyzer --version` is not an
    option the module passes."""
    return re.sub(
        r"cat <<-END_VERSIONS.*?END_VERSIONS", "", nf.script(module), flags=re.S
    )


def _command_flags(module: str) -> set:
    """The `--long` options the module's `krewlyzer` command line passes."""
    return nf.flags(_command_line(module))


@pytest.mark.parametrize("module", [m for m, _ in nf.TOOL_MODULES])
def test_every_flag_a_tool_module_passes_run_alls_module_passes(module):
    """The other direction of `test_every_option_run_all_gives_a_stage_the_module_gives_its_tool`.

    `fsc`, `fsr`, `ocf` and `wps` passed `--no-gc-correct` under `--gc_correct false`, and run-all's
    module passed nothing (its CLI had no such option): the parameter was ignored in run-all mode
    and one sample's tool-level tables mixed corrected and uncorrected. Every flag a tool module
    passes, run-all's module passes too, under the same condition, or is listed with its reason.
    """
    run_all, run_all_when = _command_flags("runall"), _conditions("runall")
    ours = _conditions(module)
    missing, differ = [], {}
    for flag in sorted(_command_flags(module)):
        if (module, flag) in _TOOL_ONLY:
            continue
        theirs = _RUN_ALL_SPELLING.get(flag, flag)
        if theirs not in run_all:
            missing.append(flag)
        elif (module, flag) not in _OWN_CONDITION and ours.get(
            flag
        ) != run_all_when.get(
            theirs
        ):  # None: passed unconditionally
            differ[flag] = (ours.get(flag), run_all_when.get(theirs))
    assert not missing, (
        f"{module} passes {missing}, which run-all's module does not: the setting reaches "
        "the tool and not run-all, so the two modes write different tables"
    )
    assert (
        not differ
    ), f"{module} passes {differ} (tool, run-all) under other conditions"


def test_every_tool_only_flag_is_still_passed():
    """An entry for a flag the module stopped passing, or that run-all's now passes, is stale."""
    run_all = _command_flags("runall")
    stale = [
        (m, f)
        for m, f in _TOOL_ONLY
        if f not in _command_flags(m) or _RUN_ALL_SPELLING.get(f, f) in run_all
    ]
    assert not stale, f"_TOOL_ONLY entries no longer needed: {stale}"


@pytest.mark.parametrize(
    "module, command", [*nf.TOOL_MODULES, ("runall", "run-all")], ids=str
)
def test_every_flag_a_module_passes_its_tool_takes(module, command):
    """A module passing an option its CLI lacks fails the task at once; one passing nothing
    because the CLI has no option ignores the parameter. Both start here. Short flags too:
    `wps` passed `-r`, which `krewlyzer wps` lacks, while only `--long` ones were read, so
    tool-level mode failed WPS on every run (the pipeline requires `--ref`)."""
    passed = _command_flags(module) | nf.short_flags(_command_line(module))
    unknown = sorted(passed - _options(command))
    assert not unknown, f"{module} passes {unknown}; `krewlyzer {command}` takes none"


def test_gc_correct_reaches_run_all_and_every_tool_that_takes_it():
    """`--gc_correct false`, as `fsc` passes it, from run-all's module and from each module whose
    tool has the option; mFSD has none, and is handed no factors to correct with."""
    rule = _conditions("fsc").get("--no-gc-correct")
    assert rule == "params.gc_correct == false", rule
    takes = [m for m, c in nf.TOOL_MODULES if "--no-gc-correct" in _options(c)]
    assert {"extract", "fsd", "region_entropy"} <= set(takes), takes
    wrong = {
        m: _conditions(m).get("--no-gc-correct")
        for m in ("runall", *takes)
        if _conditions(m).get("--no-gc-correct") != rule
    }
    assert not wrong, f"not passed as `fsc` passes it: {wrong}"


def _main_block(source: str) -> str:
    return source[source.index("\n    main:") : source.index("\n    emit:")]


def _refusal() -> str:
    main = _main_block(nf.TOOL_LEVEL.read_text())
    check = main[main.index("def refuse_a_published_record") :]
    return check[: check.index("\n    }\n") + 6]


def test_tool_level_refuses_a_sample_run_all_published():
    """Every module publishes into `{outdir}/{sample}/`, so over a run-all sample tool-level mode
    replaced the BED, the factor tables and the feature tables under run-all's record, which
    still said `ran`. Each task starts in an empty work folder and never sees the published
    folder, so the CLI's refusal cannot fire: the subworkflow lists that folder for a record, in
    every format the record is written in, and stops when it finds one."""
    from krewlyzer.core.output_utils import TABLE_EXTENSIONS

    check = _refusal()
    # The folder every module publishes into, taken literally as `publishDir` takes it.
    assert '"${params.outdir}/${meta.id}"' in _RUN_ALL_PUBLISH
    assert 'file("${params.outdir}/${meta.id}", glob: false)' in check
    # Any record there, whatever prefix run-all named it with, in every format.
    # Only an existing folder is walked: a fresh --outdir has none, and `eachFile` on a missing
    # one throws. `isFile()` or `!isDirectory()` here would never refuse, or crash every first run.
    listed = re.search(
        r"if \(folder\.isDirectory\(\)\) \{\s*"
        r"folder\.eachFile \{ (\w+) ->\s*if \(\1\.name ==~ /(.*)/\) \{\s*records\.add\(\1\)",
        check,
    )
    assert listed, "the folder's files are not what is searched"
    pattern = re.compile(listed.group(2))
    for ext in TABLE_EXTENSIONS:
        assert pattern.fullmatch(f"P-0000000.metadata{ext}"), ext
    for other in (
        "P-0000000.FSD.parquet",
        "P-0000000.metadata.json",
        "P-0000000.bed.gz",
    ):
        assert not pattern.fullmatch(other), other
    assert re.search(r"if \(records\) \{\s*error ", check), "found, and not refused"
    assert re.search(
        r"return row\s*\}$", check
    ), "a passed row is not passed on unchanged"


def test_the_refusal_uses_nothing_a_supported_nextflow_deprecates():
    """The pipeline accepts Nextflow 26.04.0 and later, which deprecates `Path.listFiles()`, so
    the folder is walked with `eachFile`. 26.04's strict parser, the default, also deprecates the
    implicit closure parameter `it`: every closure names its parameter, and none is called `it`,
    so none can lean on the implicit one."""
    check = _refusal()
    assert "listFiles" not in check
    assert not re.search(r"\bit\b", check), "the refusal uses `it`"


@pytest.mark.parametrize("channel", ["ch_extract", "ch_beds", "ch_methyl", "ch_mfsd"])
def test_every_sample_entering_tool_level_is_checked_first(channel):
    """A sample on any input channel publishes into its folder, a pre-extracted BED's included.
    Each channel the subworkflow takes is read once, through the refusal, and the body uses only
    what the refusal passed on."""
    source = nf.TOOL_LEVEL.read_text()
    main = _main_block(source)
    raw = f"{channel}_in"
    assert re.search(rf"^\s*{raw}\b", source[: source.index("\n    main:")], re.M)
    assert re.findall(rf"\b{raw}\b", main) == [raw]
    assert re.search(
        rf"^\s*{channel}\s*=\s*{raw}\.map\(refuse_a_published_record\)", main, re.M
    )


def test_main_refuses_gc_correct_false_without_skip_pon_before_any_task():
    """Every PON's baselines are GC-corrected, so the CLI refuses `--no-gc-correct` with a PON, and
    `-A xs1` loads the bundled one without `-P`. In the pipeline that refusal came per sample, which
    the retry-then-ignore strategy dropped: a run that "finished" with no samples, or, tool-level,
    with every corrected table missing. `main.nf` stops it at launch, under the modules' condition,
    as it does an unknown genome."""
    text = (nf.TOOL_LEVEL.parents[3] / "main.nf").read_text()
    entry = text[text.index("workflow NFCORE_KREWLYZER") :]
    check = entry[: entry.index("KREWLYZER(")]
    rule = _conditions("fsc").get("--no-gc-correct")
    found = re.search(
        r"if \(" + re.escape(rule) + r" && !params\.skip_pon\) \{(.*?)\n    \}",
        check,
        re.S,
    )
    assert found, f"main.nf does not refuse `{rule}` without params.skip_pon at launch"
    assert "System.exit(1)" in found.group(1) and "--skip_pon" in found.group(1)
