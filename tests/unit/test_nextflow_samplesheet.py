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

Pure text analysis, like the other Nextflow tests here: CI's test jobs have
no Nextflow (only its ``nextflow-lint`` job does, and it only lints). That
makes these structural checks, so each one names the behaviour it stands for.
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
    mode, not sent to the other one.

    Each pattern is a whole condition, opened by ``if (`` and followed by the
    refusal, so a negated mode or a deleted refusal does not still match: a
    review found both passing the looser patterns this test once used."""
    fn = _check_function()
    refusals = {
        "only documented columns": r"if\s*\(\s*unknown\s*\)\s*\{\s*problems\s*<<",
        "each column once": r"if\s*\(\s*twice\s*\)\s*\{\s*problems\s*<<",
        "the header once": r"if\s*\(\s*fields\*\.trim\(\)\s*==\s*header\s*\)\s*\{\s*problems\s*<<",
        "as many fields as the header": (
            r"if\s*\(\s*fields\.size\(\)\s*!=\s*header\.size\(\)\s*\)\s*\{\s*problems\s*<<"
        ),
        "a sample name": r"if\s*\(\s*!\s*sample\s*\)\s*\{\s*problems\s*<<",
        "one row per sample": r"if\s*\(\s*first_line_of\[\s*sample\s*\]\s*\)\s*\{\s*problems\s*<<",
        "something to run": (
            r"if\s*\(\s*!\s*row\.bam\s*&&\s*!\s*row\.bed\s*&&\s*!\s*row\.meth_bam"
            r"\s*&&\s*!\s*\(\s*row\.mfsd_bam\s*&&\s*variants\s*\)\s*\)\s*\{\s*problems\s*<<"
        ),
        "a bam in run-all mode": (
            r"if\s*\(\s*params\.use_runall\s*&&\s*!\s*row\.bam\s*\)\s*\{\s*problems\s*<<"
        ),
        "a BAM for its variants": (
            r"if\s*\(\s*variants\s*&&\s*!\s*row\.bam\s*&&\s*!\s*row\.mfsd_bam\s*\)"
            r"\s*\{\s*problems\s*<<"
        ),
        "a known assay": (
            r"if\s*\(\s*row\.assay\s*&&\s*!\s*\(\s*row\.assay\s+in\s+assays\s*\)\s*\)"
            r"\s*\{\s*problems\s*<<"
        ),
        "at least one row": r"if\s*\(\s*!\s*rows\s*&&\s*!\s*problems\s*\)\s*problems\s*<<",
    }
    missing = [what for what, pattern in refusals.items() if not re.search(pattern, fn)]
    assert not missing, f"samplesheetRows does not require: {missing}"
    # A duplicate is found only if each sample's first line is recorded.
    assert re.search(
        r"if\s*\(\s*sample\s*&&\s*!\s*first_line_of\[\s*sample\s*\]\s*\)"
        r"\s*first_line_of\[\s*sample\s*\]\s*=\s*line_of\[\s*k\s*\]",
        fn,
    ), "each sample's first line is not recorded, so a duplicate passes"
    at = {what: re.search(pattern, fn).start() for what, pattern in refusals.items()}
    assert (
        at["something to run"] < at["a bam in run-all mode"]
    ), "a row with nothing to run is told to try tool-level mode"

    added = re.findall(r"problems\s*<<\s*(\"[^\n]*)", fn)
    assert added, "samplesheetRows records no refusal"
    # A row's refusal names its line through `at`; the header's, the header's line; a run-level
    # path's, its parameter.
    named = ('"${at}', '"line ${line_of[at_header]}', '"--${name}')
    unnamed = [
        a for a in added if not a.startswith(named) and "no sample rows" not in a
    ]
    assert not unnamed, f"refusals not named by their line: {unnamed}"
    # `error` as a statement of its own: `log.error` prints the same text and
    # lets the run go on, which is the silent "exit 0, nothing ran" again.
    assert re.search(
        r"^\s*error\s+\"The pipeline cannot run the samplesheet[^\n]*\n[^\n]*problems\.join",
        fn,
        re.M,
    ), "the refusals are not raised together, as one error"


def test_a_refusal_names_the_line_a_person_sees():
    """``splitCsv`` skips empty lines, so its k-th record is the k-th non-empty
    line of the file, and that line's number is what a refusal names. Counting
    records instead names the wrong line after any blank one."""
    fn = _check_function()
    assert re.search(
        r"readLines\(\)\.eachWithIndex\s*\{\s*line\s*,\s*i\s*->\s*"
        r"if\s*\(\s*line\s*!=\s*''\s*\)\s*line_of\s*<<\s*i\s*\+\s*1\s*\}",
        fn,
    ), "line numbers are not taken from the file's non-empty lines"
    assert re.search(
        r"def\s+at\s*=\s*\"line \$\{line_of\[k\]\}\"", fn
    ), "a row is not named by its line"
    header_refusals = re.findall(r"problems\s*<<\s*\"line \$\{([^}]*)\}", fn)
    assert header_refusals and all(
        h == "line_of[at_header]" for h in header_refusals
    ), header_refusals


def test_the_check_reads_the_mode_as_the_workflow_does():
    """The check refuses a BAM-less row in run-all mode, so it must agree with
    the workflow on the mode. Untyped, a command-line ``--use_runall false``
    arrived on 26.04 as the String "false", which is true: a check reading it
    as false while the workflow ran run-all would pass the row, and it would
    vanish. ``main.nf`` types it now; reading it one way still keeps the two
    together."""
    mode = re.search(r"if\s*\(\s*(params\.use_runall\b[^)]*?)\s*\)\s*\{", _workflow())
    assert mode, "the workflow no longer picks its mode with if (params.use_runall)"
    # With any negation in front: `!params.use_runall` reads the mode inverted.
    uses = re.findall(r"!?\s*params\.use_runall\b[\w.()]*", _check_function())
    assert uses and all(u == mode.group(1) for u in uses), (uses, mode.group(1))


def test_comment_and_blank_lines_are_not_rows():
    """``#`` lines are comments (the documented example has them, and one
    holding a comma crashed the parse); a line of blank fields is not a sample
    (spreadsheet exports add them). Either may come before the header, which is
    the first line that is neither, and neither reaches the width check, which
    a comment holding a comma would otherwise fail."""
    ic = _input_check()
    rule = _block(ic, r"\bdef notARow\s*\(\s*fields\s*\)")
    assert re.search(r"fields\[0\]\?\.trim\(\)\?\.startsWith\('#'\)", rule), rule
    assert re.search(
        r"fields\.every\s*\{\s*(\w+)\s*->\s*!\s*\1\?\.trim\(\)\s*\}", rule
    ), rule
    fn = _check_function()
    header = re.search(
        r"findIndexOf\s*\{\s*(\w+)\s*->\s*!\s*notARow\(\s*\1\s*\)\s*\}", fn
    )
    skip = re.search(
        r"if\s*\(\s*k\s*<=\s*at_header\s*\|\|\s*notARow\(\s*fields\s*\)\s*\)\s*return",
        fn,
    )
    width = re.search(r"fields\.size\(\)\s*!=\s*header\.size\(\)", fn)
    assert header and skip and width, (header, skip, width)
    assert skip.start() < width.start()


def test_the_header_names_only_the_documented_columns():
    """A column the pipeline does not read is refused: a misspelled one
    (``methbam``) was read as absent, so UXM never ran for any sample, with no
    message. So is a column named twice, of which only the last value was
    read. The columns the check knows are the documented ones, in order."""
    fn = _check_function()
    listed = re.search(r"def\s+columns\s*=\s*\[([^\]]*)\]", fn)
    assert listed, "samplesheetRows lists no columns"
    columns = re.findall(r"'(\w+)'", listed.group(1))
    documented = re.search(
        r"## Columns\s*```csv\n([^\n]*)\n",
        (_ROOT / "docs/nextflow/samplesheet.md").read_text(),
    ).group(1)
    shipped = _EXAMPLE_SAMPLESHEET.read_text().splitlines()[0]
    assert columns == documented.split(",") == shipped.split(","), (
        columns,
        documented,
        shipped,
    )
    # `--help` and the schema say the same: `--help` once left out `mfsd_bam`.
    for where in (_ENTRY, _NEXTFLOW / "nextflow_schema.json"):
        listed_there = re.search(r"CSV with columns: ([\w, ]+)", where.read_text())
        assert listed_there, f"{where.name} does not list the columns"
        assert [
            c.strip() for c in listed_there.group(1).split(",")
        ] == columns, where.name
    assert re.search(
        r"def\s+header\s*=[^\n]*records\[\s*at_header\s*\]\*\.trim\(\)", fn
    ), "the header is not read from the first line that is a row, trimmed"
    assert re.search(
        r"def\s+twice\s*=\s*columns\.findAll\s*\{\s*(\w+)\s*->\s*header\.count\(\s*\1\s*\)\s*>\s*1\s*\}",
        fn,
    ), "a column named twice in the header is not found"


def test_a_header_it_cannot_read_is_reported_alone():
    """Under a header naming a column the pipeline does not read, or one column
    twice, no row can be read: a BAM under the first of two ``bam`` columns
    read as "nothing to run". The header's refusal is the whole error, not the
    first of a list of refusals that follow from it."""
    fn = _check_function()
    readable = re.search(
        r"def\s+readable\s*=\s*!\s*problems\s*\n\s*records\.eachWithIndex\s*\{\s*fields\s*,\s*k\s*->"
        r"\s*if\s*\(\s*!\s*readable\s*\)\s*return",
        fn,
    )
    assert readable, "rows are read under a header the check refused"
    header_refusals = [
        re.search(r"if\s*\(\s*unknown\s*\)\s*\{", fn),
        re.search(r"if\s*\(\s*twice\s*\)\s*\{", fn),
    ]
    assert all(m and m.start() < readable.start() for m in header_refusals)


def test_the_check_hands_on_trimmed_values():
    """A value with a space around it passed the check and then failed the run
    with no line named (``file(' /x.bam')``); a lone space counted as given.
    The check trims every value once, and every reader gets the trimmed row."""
    fn = _check_function()
    assert re.search(
        r"header\.eachWithIndex\s*\{\s*column\s*,\s*i\s*->\s*row\[\s*column\s*\]\s*=\s*fields\[\s*i\s*\]\?\.trim\(\)\s*\}",
        fn,
    ), "the rows are not built from trimmed fields"
    assert not re.search(r"\.trim\(\)", _parse_map()), "the parse trims again"


# --- Inputs: what a row reads exists, and its assay is one the pipeline knows -------------------


def _assays() -> List[str]:
    listed = re.search(r"def\s+assays\s*=\s*\[([^\]]*)\]", _check_function())
    assert listed, "samplesheetRows lists no assays"
    return re.findall(r"'(\w+)'", listed.group(1))


def test_the_assays_the_check_knows_are_the_documented_ones():
    """``xs3`` passed the launch: every task failed, or, given targets, the sample ran with no
    PON, genome-wide WPS anchors and no gene tables, and exited 0. The check refuses an assay it
    does not know, so its list is the one the docs and ``--help`` give. Pinned here:
    ``validate/claims.py`` reads Python and Rust constants, not a Nextflow list.
    """
    assays = _assays()
    cell = re.search(
        r"^\| `assay` \|[^\n]*\|([^|\n]*)\|\s*$",
        (_ROOT / "docs/nextflow/samplesheet.md").read_text(),
        re.M,
    )
    assert cell, "docs/nextflow/samplesheet.md has no `assay` column row"
    documented = re.findall(r"`([A-Z0-9]+)`", cell.group(1))
    codes = re.search(
        r"Assay Codes[^\n]*\n((?:[ \t]+[A-Z0-9]+[ \t]+\S[^\n]*\n)+)", _ENTRY.read_text()
    )
    assert codes, "--help lists no assay codes"
    helped = re.findall(r"^[ \t]+([A-Z0-9]+)[ \t]", codes.group(1), re.M)
    assert assays == documented == helped, (assays, documented, helped)
    looked_up = set(re.findall(r"^\s*'(\w+)'\s*:\s*'GRCh", _input_check(), re.M))
    assert looked_up and looked_up <= set(assays), (looked_up, assays)


def test_the_assays_the_check_knows_are_the_bundled_ones():
    """The assays the Python CLI knows are those with a bundled gene table. This reads the
    package, which the text-only CI job (``quick-checks.yml``) does not install; the ``test``
    job, which does, runs it."""
    assets = pytest.importorskip(
        "krewlyzer.assets",
        reason="the krewlyzer package is not installed (text-only job)",
    )
    bundled = sorted(
        a.upper() for a in assets.AssetManager("hg19").list_available_assays()
    )
    assert sorted(_assays()) == bundled, (_assays(), bundled)


def test_the_assay_is_upper_cased_once_in_the_check():
    """The modules pass ``--assay`` for anything but ``WGS``, and the PON, targets and anchors
    are looked up by upper-case codes: a ``wgs`` row ran region-MDS and recorded ``assay=wgs``,
    which a ``WGS`` row does not. The check hands the code on in upper case, before refusing an
    unknown one, and nothing after it changes the case."""
    fn = _check_function()
    upper = re.search(
        r"if\s*\(\s*row\.assay\s*\)\s*row\.assay\s*=\s*row\.assay\.toUpperCase\(\)", fn
    )
    refusal = re.search(r"row\.assay\s+in\s+assays", fn)
    assert upper and refusal and upper.start() < refusal.start(), (upper, refusal)
    assert len(re.findall(r"toUpperCase", fn)) == 1
    assert "toUpperCase" not in _parse_map()


def _reads() -> dict:
    """The check's ``reads`` map: which columns the row's route reads, as written."""
    m = re.search(r"def\s+reads\s*=\s*\[(.*?)\]\s*\n", _check_function(), re.S)
    assert m, "samplesheetRows has no `reads` map"
    pairs = re.findall(r"(\w+)\s*:\s*([^,]+?)\s*(?:,|$)", m.group(1).strip())
    return {column: " ".join(read.split()) for column, read in pairs}


def test_the_check_requires_what_a_row_reads_to_exist():
    """A missing BAM, MAF or index passed the launch, and the task reading it failed: under a
    retry-then-ignore profile the sample was dropped and the run reported success, and a
    meth_bam with no index made UXM count nothing, exit 0. A path the row's route does
    not read is not looked at: a vcf beside a maf, a bed beside a bam, an mfsd_bam with no
    variants, a pon or targets on a row no BAM or BED tool reads or under its skip flag.
    """
    fn = _check_function()
    assert re.search(r"def\s+tools\s*=\s*row\.bam\s*\|\|\s*row\.bed\b", fn)
    assert _reads() == {
        "bam": "true",
        "mfsd_bam": "variants",
        "meth_bam": "true",
        "maf": "true",
        "vcf": "!row.maf",
        "bed": "!row.bam",
        "pon": "tools && !params.skip_pon",
        "targets": "tools && !params.skip_target_regions",
    }
    skip = re.search(
        r"if\s*\(\s*!\s*read\s*\|\|\s*!\s*row\[\s*column\s*\]\s*\)\s*return", fn
    )
    lookup = re.search(r"\bindexNames\(", fn)
    assert (
        skip and lookup and skip.start() < lookup.start()
    ), "an unread path is looked at"
    assert re.search(
        r"if\s*\(\s*!\s*path\.exists\(\)\s*\)\s*\{\s*problems\s*<<[^\n]*\n\s*return\b",
        fn,
    ), "a path the row reads is not required to exist"
    assert re.search(
        r"if\s*\(\s*!\s*row\[\s*column\s*\+\s*'_index'\s*\]\s*\)\s*problems\s*<<", fn
    ), "a BAM the row reads is not required to have an index"


def test_an_mfsd_bam_is_staged_only_beside_variants():
    """mFSD is an mfsd_bam's only reader, and only with a maf or vcf (the check's ``reads``).
    Staged without them, a missing one failed a run that copies its inputs; and it is ignored
    with a warning, as a vcf beside a maf and a bed beside a bam are."""
    assert _reads()["mfsd_bam"] == "variants"
    assert re.search(
        r"def\s+variants\s*=\s*row\.maf\s*\|\|\s*row\.vcf\b", _check_function()
    )
    parse = _parse_map()
    assert re.search(
        r"def\s+mfsd_bam\s*=\s*row\.mfsd_bam\s*&&\s*\(\s*row\.maf\s*\|\|\s*row\.vcf\s*\)\s*\?",
        parse,
    ), "an mfsd_bam is staged on a row with no variants"
    assert re.search(
        r"if\s*\(\s*row\.mfsd_bam\s*&&\s*!\s*mfsd_bam\s*\)\s*\{?\s*log\.warn\b", parse
    ), "an mfsd_bam ignored for want of variants leaves no trace"


def test_run_all_stages_every_bam_with_its_index():
    """htslib looks for an index beside the name it is given, in a task the staged link. Run-all
    staged the meth_bam alone, so UXM found no index and counted nothing, exit 0. In the RUNALL
    tuple each BAM is followed by its index, and both ride the run-all meta.
    """
    module = _strip_comments(
        (_NEXTFLOW / "modules/local/krewlyzer/runall/main.nf").read_text()
    )
    inputs = re.search(r"input:\s*\n\s*tuple\s+val\(meta\),([^\n]*)", module)
    assert inputs, "RUNALL has no input tuple"
    slots = re.findall(r"path\((\w+)\)", inputs.group(1))
    for bam, bai in (
        ("bam", "bai"),
        ("mfsd_bam", "mfsd_bai"),
        ("bisulfite_bam", "bisulfite_bai"),
    ):
        assert bam in slots and slots[slots.index(bam) + 1] == bai, (bam, slots)
    # Only on a row with a meth_bam: meta is hashed, and a key on every row re-ran FILTER_MAF
    # and SPLIT_MAF for every sample on -resume (26.04).
    assert re.search(
        r"\+\s*\(\s*mbam\s*\?\s*\[\s*_bisulfite_bai\s*:\s*mbai\s*\]\s*:\s*\[:\]\s*\)",
        _input_check(),
    ), "the meth_bam index is not in the run-all meta, or is on every row's"
    assert re.search(
        r"meta\._bisulfite\s*\?:\s*\[\]\s*,\s*meta\._bisulfite_bai\s*\?:\s*\[\]",
        _runall_mode(),
    ), "ch_runall does not hand RUNALL the meth_bam index"


def test_only_a_row_that_passed_the_checks_is_checked_for_its_paths():
    """A row refused for its shape or content may be misread (a field in the wrong column), so
    its paths are not checked: a missing file there would be a refusal that follows from the
    first."""
    fn = _check_function()
    before = re.search(r"def\s+before\s*=\s*problems\.size\(\)", fn)
    chain = re.search(r"if\s*\(\s*!\s*sample\s*\)", fn)
    guard = re.search(r"if\s*\(\s*problems\.size\(\)\s*==\s*before\s*\)\s*\{", fn)
    reads = re.search(r"def\s+reads\s*=", fn)
    assert before and chain and guard and reads, (before, chain, guard, reads)
    assert before.start() < chain.start() < guard.start() < reads.start()


def test_every_input_path_resolves_one_way():
    """``file()`` reads ``[``, ``*``, ``?`` and ``{`` in a path as a glob and returns a list,
    on which ``.exists()`` throws rather than refusing; and the check and the staging must
    resolve one path to one file. So every input path goes through ``inputFile``."""
    ic = _code(_INPUT_CHECK.read_text())
    rule = _block(ic, r"\bdef inputFile\s*\(\s*path\s*\)")
    assert re.fullmatch(
        r"\s*return\s+file\(\s*path\s*,\s*glob\s*:\s*false\s*\)\s*", rule
    ), rule
    bare = [m.start() for m in re.finditer(r"(?<![\w.])file\(", ic)]
    assert len(bare) == 1, "input_check resolves a path with file(), not inputFile()"


def test_a_run_level_path_is_read_as_a_name_everywhere():
    """The check tests a run-level path as a name; a ``file()`` or ``Channel.fromPath`` that
    reads the same parameter as a glob elsewhere stages something else (``bg[1].bed`` passes
    the check, and the task gets ``bg1.bed`` or nothing)."""
    calls = []
    for nf in sorted(_NEXTFLOW.rglob("*.nf")):
        text = _strip_comments(re.sub(r"/\*.*?\*/", "", nf.read_text(), flags=re.S))
        for m in re.finditer(
            r"\b(?:file|fromPath)\(\s*(?:params\.\w+|\"\$\{params\.)[^)\n]*\)", text
        ):
            calls.append((nf.relative_to(_ROOT).as_posix(), m.group(0)))
    assert len(calls) >= 5, calls  # samplesheet, ref, wps_background, pon_model, outdir
    globbed = [c for c in calls if not re.search(r"\bglob\s*:\s*false\b", c[1])]
    assert not globbed, globbed


def test_the_index_checked_is_the_index_staged():
    """The check looks up each BAM's index once and hands it on in the row; INPUT_CHECK stages
    that file and looks up none itself. Two lookups could disagree, and a refusal would name a
    file the run does not stage. Only a trailing ``.bam`` gives the second name: replacing every
    ``.bam`` sent a BAM under a folder named ``x.bam/`` to ``x.bai/``, and a name with no ``.bam``
    to the BAM itself."""
    ic = _code(_INPUT_CHECK.read_text())
    assert "get_index" not in ic
    rule = _block(ic, r"\bdef indexNames\s*\(")
    assert re.search(r"endsWith\(''\)", rule) and ".replace" not in rule, rule
    raw_rule = _block(_input_check(), r"\bdef indexNames\s*\(")
    assert "'.bam'" in raw_rule and "'.bai'" in raw_rule, raw_rule
    uses = re.findall(r"\bindexNames\(", ic)
    assert len(uses) == 2 and "indexNames(" in _check_function(), uses
    # Under `<column>_index`, the key the parse reads back (`row.bam_index`).
    assert re.search(
        r"row\[\s*column\s*\+\s*'_index'\s*\]\s*=\s*names\.collect", _check_function()
    ), "the index is not handed on under the key the parse reads"
    parse = _parse_map()
    for slot, column in (
        ("bai", "bam"),
        ("mfsd_bai", "mfsd_bam"),
        ("mbai", "meth_bam"),
    ):
        assert re.search(
            rf"def\s+{slot}\s*=\s*row\.{column}_index\s*\?:\s*\[\]", parse
        ), f"INPUT_CHECK does not stage the {column} index the check found"


def test_the_run_level_paths_are_checked_with_the_rows():
    """``--targets``, ``--wps_anchors``, ``--wps_background`` and ``--asset_dir`` reached every
    task unchecked: a missing ``--targets`` failed every sample. They are refused in the rows'
    error, not by ``checkIfExists``, which throws at once and would hide the rows' refusals
    until the next launch; ``--targets`` only when ``--skip_target_regions`` does not skip it.
    """
    fn = _check_function()
    paths = re.search(r"def\s+run_paths\s*=\s*\[(.*?)\]\s*\n", fn, re.S)
    assert paths, "samplesheetRows lists no run-level paths"
    listed = {
        name: " ".join(value.split())
        for name, value in re.findall(
            r"(\w+)\s*:\s*([^,]+?)\s*(?:,|$)", paths.group(1).strip()
        )
    }
    assert listed == {
        "targets": "params.skip_target_regions ? null : params.targets",
        "wps_anchors": "params.wps_anchors",
        "wps_background": "params.wps_background",
        "asset_dir": "params.asset_dir",
    }, listed
    refusal = re.search(
        r"run_paths\.each\s*\{\s*name\s*,\s*path\s*->\s*"
        r"if\s*\(\s*path\s*&&\s*!\s*inputFile\(\s*path\s*\)\.exists\(\)\s*\)\s*problems\s*<<",
        fn,
    )
    no_rows = re.search(r"if\s*\(\s*!\s*rows\s*&&\s*!\s*problems\s*\)", fn)
    assert refusal and no_rows and no_rows.start() < refusal.start(), (refusal, no_rows)
    assert "checkIfExists" not in fn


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
