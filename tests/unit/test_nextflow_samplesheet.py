"""Every samplesheet row must reach the tools it names, in both pipeline modes, or stop the run.

The ``vcf`` column: ``INPUT_CHECK`` parsed it and built ``variants = maf ?:
(vcf ?: [])`` -- in an emit, ``runall``, that the main workflow never read.
Run-all mode built its tuple from ``maf_for_filter``, which carried the MAF
only, so a VCF-only sample went to FILTER_MAF's header-only placeholder.
Tool-level mode selected mFSD samples by their MAF, so it dropped them too.
Nothing failed: the sample ran and simply had no mFSD.

The rows: nothing checked them, and the parsed rows were picked by slot number.
A BED-only row, a row with no inputs, and in run-all mode every row without a
BAM ran nothing and exited 0; a ``meth_bam``-only row crashed a task with a
null BED; a row wider or narrower than the header was misread; two rows of one
sample wrote into one folder.

Pure text analysis, like the other Nextflow tests here: Nextflow is not
installed in CI. That makes these structural checks, so each one names the
behaviour it stands for.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Iterator, List, Tuple

import pytest

_ROOT = Path(__file__).resolve().parents[2]
_NEXTFLOW = _ROOT / "nextflow"
_INPUT_CHECK = _NEXTFLOW / "subworkflows" / "local" / "input_check" / "main.nf"
_WORKFLOW = _NEXTFLOW / "workflows" / "krewlyzer" / "main.nf"
_ENTRY = _NEXTFLOW / "main.nf"
_EXAMPLE_SAMPLESHEET = _NEXTFLOW / "samplesheet.csv"

pytestmark = [
    pytest.mark.unit,
    pytest.mark.skipif(
        not _NEXTFLOW.is_dir(), reason="nextflow/ not present in this checkout"
    ),
]


def _block(text: str, pattern: str) -> str:
    """The brace-balanced body following the first match of ``pattern``."""
    m = re.search(pattern, text)
    assert m, f"pattern not found: {pattern}"
    start = text.index("{", m.start())
    depth = 0
    for i in range(start, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1 : i]
    raise AssertionError(f"unbalanced braces after: {pattern}")


def _statement(text: str, lhs: str) -> str:
    """``lhs = ...`` up to the next blank line: one channel definition."""
    m = re.search(rf"^\s*{re.escape(lhs)}\s*=(.*?)(?:\n\s*\n)", text, re.M | re.S)
    assert m, f"no assignment to {lhs}"
    return m.group(1)


def _strip_comments(text: str) -> str:
    # A whole-line comment goes with its line: left blank, it would end the
    # `_statement` it sits in, which runs to the next blank line.
    text = re.sub(r"^[ \t]*//[^\n]*\n", "", text, flags=re.M)
    return re.sub(r"//[^\n]*", "", text)


def _code(text: str) -> str:
    """Code only: block comments, line comments and string literals removed, so prose in a
    comment or a message ("to run it") is not read as code."""
    text = _strip_comments(re.sub(r"/\*.*?\*/", "", text, flags=re.S))
    text = re.sub(r'"(?:\\.|[^"\\\n])*"', '""', text)
    return re.sub(r"'(?:\\.|[^'\\\n])*'", "''", text)


def _input_check() -> str:
    return _strip_comments(_INPUT_CHECK.read_text())


def _check_function() -> str:
    """The body of the function that reads and checks the samplesheet."""
    return _block(_input_check(), r"\bdef samplesheetRows\s*\(")


def _workflow() -> str:
    return _strip_comments(_WORKFLOW.read_text())


def _runall_mode() -> str:
    return _block(_workflow(), r"if\s*\(\s*params\.use_runall\s*\)\s*\{")


def _tool_level_mode() -> str:
    wf = _workflow()
    runall = _runall_mode()
    after = wf.index(runall) + len(runall)
    return _block(wf[after:], r"else\s*\{")


def _parse_map() -> str:
    """The map that turns each samplesheet row into the tuple ``ch_parsed`` carries."""
    return _block(_input_check(), r"\.map\s*\{\s*row\s*->")


def _parsed_slots() -> List[str]:
    """Names of the positions in the tuple ``ch_parsed`` carries.

    Read from the parse map's own output list, so the names the closures take
    are checked against the tuple rather than against a list copied here.
    """
    tuples = re.findall(r"^\s*\[(meta,[^\]]*)\]\s*$", _parse_map(), re.M)
    assert tuples, "parse map has no output tuple"
    return [s.strip() for s in tuples[-1].split(",")]


def _emit_section() -> str:
    return _input_check().split("emit:", 1)[1]


def _emits() -> List[str]:
    return re.findall(r"^\s*(\w+)\s*=", _emit_section(), re.M)


def _emitted_as(channel: str) -> str:
    m = re.search(rf"^\s*(\w+)\s*=\s*{re.escape(channel)}\s*$", _emit_section(), re.M)
    assert m, f"{channel} is not emitted by INPUT_CHECK"
    return m.group(1)


def _map_output(statement: str) -> str:
    """The tuple a ``ch_parsed.filter{}.map{}`` channel emits, whitespace-free."""
    body = _block(statement, r"\.map\s*\{")
    out = re.findall(r"^\s*(\[[^\n]*\])\s*$", body, re.M)
    assert out, "map has no output tuple"
    return re.sub(r"\s+", "", out[-1])


def test_every_input_check_emit_is_read_by_the_workflow():
    """An emit nothing reads is logic that looks wired and is not.

    ``runall`` carried the only code that routed a VCF to mFSD, so the column
    was parsed, documented and ignored. The general rule catches the next one.
    """
    wf = _workflow()
    unread = [name for name in _emits() if f"INPUT_CHECK.out.{name}" not in wf]
    assert not unread, (
        f"INPUT_CHECK emits {unread} but the main workflow never reads them. "
        "Wire them in or delete them."
    )


def test_runall_mode_gives_a_vcf_only_sample_its_vcf():
    """Run-all: a sample with a VCF and no MAF must reach RUNALL with the VCF.

    Three things have to hold. The VCF rides through ``maf_for_filter`` in the
    meta, as every other path there does (the workflow is join-free). The split
    sends it down its own branch, AFTER the MAF branch: ``branch`` takes the
    first match, which is what makes a MAF win over a VCF. And that branch goes
    straight into the RUNALL tuple, not into FILTER_MAF, which only knows MAF
    and would replace the VCF with its header-only placeholder.
    """
    maf_for_filter = re.search(r"maf_for_filter:(.*?)\[new_meta", _input_check(), re.S)
    assert maf_for_filter, "no maf_for_filter branch in INPUT_CHECK"
    assert re.search(
        r"_vcf\s*:\s*vcf\b", maf_for_filter.group(1)
    ), "maf_for_filter's meta does not carry the samplesheet vcf"

    runall = _runall_mode()
    split = _block(runall, r"INPUT_CHECK\.out\.maf_for_filter\s*\.branch\s*\{")
    labels = re.findall(r"^\s*(\w+)\s*:\s*(.+?)\s*$", split, re.M)
    names = [n for n, _ in labels]
    vcf_labels = [n for n, cond in labels if "_vcf" in cond]
    assert vcf_labels, "the MAF split has no branch for samples with a VCF"
    vcf_label = vcf_labels[0]
    maf_label = next(n for n, cond in labels if re.fullmatch(r"maf", cond))
    assert names.index(maf_label) < names.index(
        vcf_label
    ), "the VCF branch precedes the MAF branch, so a VCF would beat a MAF"

    filter_calls = re.findall(r"FILTER_MAF\(([^)]*)\)", runall)
    assert not any(
        vcf_label in c for c in filter_calls
    ), "VCF samples are sent to FILTER_MAF, which only reads MAF"

    runall_tuple = _statement(runall, "ch_runall")
    assert (
        f".{vcf_label}" in runall_tuple and "meta._vcf" in runall_tuple
    ), "the VCF branch does not feed the RUNALL tuple with meta._vcf"


def test_tool_level_mode_sends_a_vcf_only_sample_to_mfsd():
    """Tool-level: a sample with a VCF and no MAF must reach KREWLYZER_MFSD.

    Its BAM is chosen exactly as the MAF channels choose theirs, so mFSD does
    not read a different BAM depending on which variant format a row used.
    That comparison is deliberate: if the MAF channels change how they pick
    the BAM, this fails until the VCF channel follows.
    """
    ic = _input_check()

    vcf_channels = []
    for m in re.finditer(
        r"^\s*(ch_\w+)\s*=\s*ch_parsed\s*\.filter\s*\{([^}]*)\}", ic, re.M
    ):
        # The condition, after the slot names the closure takes.
        cond = m.group(2).split("->", 1)[-1]
        if re.search(r"\bvcf\b", cond) and re.search(
            r"(\bmaf\s*==\s*null|!\s*maf\b)", cond
        ):
            vcf_channels.append(m.group(1))
    assert vcf_channels, "no ch_parsed channel selects samples with a vcf and no maf"
    vcf_channel = vcf_channels[0]
    emitted = _emitted_as(vcf_channel)

    mfsd_all = _statement(_tool_level_mode(), "ch_mfsd_all")
    assert (
        f"INPUT_CHECK.out.{emitted}" in mfsd_all
    ), f"INPUT_CHECK.out.{emitted} is not mixed into the mFSD input"

    vcf_out = _map_output(_statement(ic, vcf_channel))
    maf_out = _map_output(_statement(ic, "ch_maf_single"))
    assert vcf_out == re.sub(r"\bmaf\]$", "vcf]", maf_out), (
        f"VCF channel emits {vcf_out}, MAF channels emit {maf_out}: the BAM "
        "mFSD reads must not depend on the variant format"
    )


def test_a_row_with_both_maf_and_vcf_says_which_one_was_used():
    """MAF wins over VCF; the VCF being ignored is said once, in the log."""
    assert re.search(
        r"if\s*\(\s*(maf\s*&&\s*vcf|vcf\s*&&\s*maf)\s*\)\s*\{?\s*log\.warn",
        _parse_map(),
    ), "a row with both maf and vcf uses the MAF without saying so"


# --- Rows: every row reaches the tools it names, or the run stops -----------------------------


def _closures_over_parsed_rows() -> List[Tuple[str, str]]:
    """(operator, the text after its ``{``) for every operator closure applied to
    the parsed rows: all INPUT_CHECK does between ``.set { ch_parsed }`` and
    ``emit:``."""
    ic = _input_check()
    start = re.search(r"\.set\s*\{\s*ch_parsed\s*\}", ic).end()
    region = ic[start : ic.index("emit:", start)]
    return [
        (m.group(1), region[m.end() :])
        for m in re.finditer(r"\.(branch|filter|map|multiMap)\s*\{", region)
    ]


def test_no_closure_over_the_parsed_rows_reads_a_slot_by_position():
    """A row was picked by slot number, and one number went stale.

    ``mfsd_bam`` was added as slot 3. ``ch_methyl``'s filter moved to the new
    slot; the branch did not, so it read ``meth_bam`` as the BED: a BED-only
    row was dropped, and a ``meth_bam``-only row sent a null BED to the BED
    tools. Named parameters move with the tuple, so nothing in INPUT_CHECK
    takes ``it``, by slot or at all.
    """
    assert not re.search(
        r"\bit\b", _code(_INPUT_CHECK.read_text())
    ), "INPUT_CHECK reads a row through `it`"


def test_every_closure_over_the_parsed_rows_names_its_slots_in_order():
    """Names bind by position too: a closure taking ``bed`` where the tuple has
    ``mbam`` reads the wrong column under the right name. So each closure takes
    exactly the parse map's output names, in their order."""
    slots = _parsed_slots()
    closures = _closures_over_parsed_rows()
    assert {op for op, _ in closures} >= {"branch", "filter", "map", "multiMap"}
    for op, after in closures:
        m = re.match(r"\s*([\w\s,]+?)\s*->", after)
        assert m, f".{op} over the parsed rows takes no named slots"
        names = [n.strip() for n in m.group(1).split(",")]
        assert names == slots, f".{op} takes {names}; the tuple is {slots}"


def test_the_branch_routes_by_the_bam_and_bed_columns():
    """A row with a BAM is extracted, whatever else it names; a row with a BED
    and no BAM goes to the BED tools. ``branch`` takes the first match, so the
    BAM comes first."""
    branch = _block(_input_check(), r"ch_parsed\s*\.branch\s*\{")
    labels = re.findall(r"^\s*(\w+)\s*:\s*(.+?)\s*$", branch, re.M)
    assert labels == [
        ("bam_samples", "bam != null"),
        ("bed_samples", "bed != null"),
    ], labels


def test_each_filter_over_the_parsed_rows_reads_the_column_it_selects():
    """The branch is not the only closure that picks rows by a column. A filter
    taking the right names can still test the wrong one: ``ch_methyl`` testing
    ``bed`` would send every BED row to UXM. The VCF channel's filter is held by
    ``test_tool_level_mode_sends_a_vcf_only_sample_to_mfsd``."""
    found = {
        m.group(1): " ".join(m.group(2).split("->", 1)[-1].split())
        for m in re.finditer(
            r"^\s*(ch_\w+)\s*=\s*ch_parsed\s*\.filter\s*\{([^}]*)\}",
            _input_check(),
            re.M,
        )
    }
    expected = {
        "ch_methyl": "mbam != null",
        "ch_maf_multi": "maf != null && !single",
        "ch_maf_single": "maf != null && single",
    }
    wrong = {
        ch: found.get(ch) for ch, cond in expected.items() if found.get(ch) != cond
    }
    assert not wrong, f"filters testing another column: {wrong}"


def test_the_rows_reach_the_tools_only_through_the_check():
    """The samplesheet is read once, by the check, while the workflow is built.

    Checked inside a channel, the rows could flow on to the tools beside a check
    that reads a copy: on a small sheet that looks the same, and on a 3,001-row
    one tasks started and published before the error. So the entry builds the
    rows channel from what the check returns, the main workflow hands it on,
    and INPUT_CHECK parses it without reading any file.
    """
    entry = _code(_ENTRY.read_text())
    built = re.search(r"(\w+)\s*=\s*Channel\.fromList\(\s*samplesheetRows\(", entry)
    assert built, "the entry does not build its rows from samplesheetRows()"
    assert re.search(
        rf"KREWLYZER\(\s*{built.group(1)}\s*,", entry
    ), "the entry does not hand the checked rows to KREWLYZER"

    wf = _workflow()
    taken = re.search(r"take:\s*(\w+)", wf).group(1)
    assert re.search(
        rf"INPUT_CHECK\(\s*{taken}\s*\)", wf
    ), "KREWLYZER does not hand its rows to INPUT_CHECK"

    ic = _input_check()
    body = ic[ic.index("workflow INPUT_CHECK") :]
    rows = re.search(r"take:\s*(\w+)", body).group(1)
    assert re.search(
        rf"^\s*{rows}\s*\.map\s*\{{\s*row\s*->", body, re.M
    ), "INPUT_CHECK does not parse the rows it takes"
    assert (
        "splitCsv" not in body and "readLines" not in body
    ), "INPUT_CHECK reads the samplesheet itself"


def test_a_row_the_pipeline_cannot_run_is_refused():
    """Each kind of row that ran nothing, crashed a task, or was misread stops
    the run instead, named by its line (a refused row may have no sample name),
    all of them in one error. A row with nothing to run is told so in either
    mode, not sent to the other one."""
    fn = _check_function()
    refusals = {
        "as many fields as the header": r"fields\.size\(\)\s*!=\s*header\.size\(\)",
        "a sample name": r"if\s*\(\s*!\s*sample\s*\)",
        "one row per sample": r"if\s*\(\s*first_line_of\[\s*sample\s*\]\s*\)\s*\{\s*problems\s*<<",
        "a bam in run-all mode": r"params\.use_runall\s*&&\s*!\s*given\(row,\s*'bam'\)",
        "something to run": (
            r"!\s*given\(row,\s*'bam'\)\s*&&\s*!\s*given\(row,\s*'bed'\)\s*&&\s*!\s*given\(row,\s*'meth_bam'\)"
            r"\s*&&\s*!\s*\(\s*given\(row,\s*'mfsd_bam'\)\s*&&\s*variants\s*\)"
        ),
        "a BAM for its variants": (
            r"variants\s*&&\s*!\s*given\(row,\s*'bam'\)\s*&&\s*!\s*given\(row,\s*'mfsd_bam'\)"
        ),
        "at least one row": r"if\s*\(\s*!\s*rows\s*&&\s*!\s*problems\s*\)",
    }
    missing = [what for what, pattern in refusals.items() if not re.search(pattern, fn)]
    assert not missing, f"samplesheetRows does not require: {missing}"
    at = {what: re.search(pattern, fn).start() for what, pattern in refusals.items()}
    assert (
        at["something to run"] < at["a bam in run-all mode"]
    ), "a row with nothing to run is told to try tool-level mode"

    added = re.findall(r"problems\s*<<\s*(\"[^\n]*)", fn)
    assert added, "samplesheetRows records no refusal"
    unnamed = [
        a for a in added if not a.startswith('"${at}') and "no sample rows" not in a
    ]
    assert not unnamed, f"refusals not named by their line: {unnamed}"
    assert re.search(
        r"\berror\b[^\n]*\n?[^\n]*problems\.join", fn
    ), "the refusals are not raised together, as one error"


def test_the_check_reads_the_mode_as_the_workflow_does():
    """The check refuses a BAM-less row in run-all mode, so it must agree with
    the workflow on the mode. On 26.04 a command-line ``--use_runall false``
    arrives as the String "false", which is true: a check reading it as false
    while the workflow ran run-all would pass the row, and it would vanish."""
    mode = re.search(r"if\s*\(\s*(params\.use_runall\b[^)]*?)\s*\)\s*\{", _workflow())
    assert mode, "the workflow no longer picks its mode with if (params.use_runall)"
    uses = re.findall(r"params\.use_runall\b[\w.()]*", _check_function())
    assert uses and all(u == mode.group(1) for u in uses), (uses, mode.group(1))


def test_comment_and_blank_lines_are_not_rows():
    """``#`` lines are comments (the documented example has them, and one
    holding a comma crashed the parse); a line of blank fields is not a sample
    (spreadsheet exports add them). Both are set aside before the width check,
    which a comment holding a comma would otherwise fail."""
    fn = _check_function()
    comment = re.search(r"fields\[0\]\?\.trim\(\)\?\.startsWith\('#'\)", fn)
    blank = re.search(r"fields\.every\s*\{\s*(\w+)\s*->\s*!\s*\1\?\.trim\(\)\s*\}", fn)
    width = re.search(r"fields\.size\(\)\s*!=\s*header\.size\(\)", fn)
    assert comment and blank and width, (comment, blank, width)
    assert comment.start() < width.start() and blank.start() < width.start()


def test_a_row_with_both_bam_and_bed_says_which_one_was_used():
    """The BAM is extracted and the BED ignored; that is said once, in the log."""
    assert re.search(
        r"if\s*\(\s*(bam\s*&&\s*bed|bed\s*&&\s*bam)\s*\)\s*\{?\s*log\.warn",
        _parse_map(),
    ), "a row with both bam and bed uses the BAM without saying so"


def _example_samplesheets() -> Iterator[Tuple[str, List[str], List[List[str]]]]:
    """(where, header, rows) for every example samplesheet in the repo: each CSV
    block in docs/ that opens with a ``sample`` header, and
    nextflow/samplesheet.csv. Comment and blank lines are left out, as the
    pipeline leaves them out."""
    sources = [
        (path, re.findall(r"```csv\n(.*?)```", path.read_text(), re.S))
        for path in sorted((_ROOT / "docs").rglob("*.md"))
    ]
    sources.append((_EXAMPLE_SAMPLESHEET, [_EXAMPLE_SAMPLESHEET.read_text()]))
    for path, blocks in sources:
        for block in blocks:
            lines = list(csv.reader(block.splitlines()))
            if not lines or not lines[0] or lines[0][0] != "sample":
                continue
            rows = [
                fields
                for fields in lines[1:]
                if fields
                and not fields[0].strip().startswith("#")
                and any(v.strip() for v in fields)
            ]
            yield str(path.relative_to(_ROOT)), lines[0], rows


def test_every_example_samplesheet_matches_its_header():
    """Users copy these. A row one field off was misread with no message: a
    12-field row under the 11-column header put the MAF into
    ``single_sample_maf``, so mFSD was skipped. The pipeline now refuses such a
    row, so an example holding one fails whoever copies it. A BED belongs in
    ``bed``: the example pre-extracted-BED row had it under ``maf``."""
    examples = list(_example_samplesheets())
    assert len(examples) >= 5, f"only {len(examples)} example samplesheets found"
    wrong = []
    for where, header, rows in examples:
        for fields in rows:
            if len(fields) != len(header):
                wrong.append(
                    f"{where}: {fields[0]} has {len(fields)} fields, the header {len(header)}"
                )
            wrong += [
                f"{where}: {fields[0]} has a .bed.gz under {column}"
                for column, value in zip(header, fields)
                if value.strip().endswith(".bed.gz") and column != "bed"
            ]
    assert not wrong, "\n".join(wrong)
