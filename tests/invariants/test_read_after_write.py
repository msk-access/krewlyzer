"""After writing a file, read *that* file — not whatever resolves.

`read_table` is deliberately parquet-first: given `x.FSD.tsv` it prefers
`x.FSD.parquet`. That is correct when asking "what was produced for this
output", and wrong immediately after writing a specific file.

The Rust backends write plain TSV and Python reads it back to honour
`--output-format`. Where a `.parquet` sibling from an earlier run sat in the
directory, `read_table` preferred it and the freshly computed values were
discarded — silently, with every column keeping its name.

It has cost real data twice:

- **FSD** lost its log-ratios this way (`c92ed86`): computed, logged as
  "41 arms normalized", then overwritten by the pre-normalisation table.
- **Region entropy** would have emitted a *previous* run's z-scores on any
  re-run into the same directory — which is exactly what a Nextflow retry or
  `-resume` produces.

`read_exact_table` is the counterpart, and this module pins both the helper's
behaviour and the structural rule that no read-after-write uses the resolving
reader.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pandas as pd
import pytest

from krewlyzer.core.output_utils import read_exact_table, read_table

_SRC = Path(__file__).resolve().parents[2] / "src" / "krewlyzer"

pytestmark = pytest.mark.invariant


# ---------------------------------------------------------------------------
# the helper
# ---------------------------------------------------------------------------


def test_the_resolving_reader_prefers_a_stale_parquet(tmp_path):
    """Not a defect in read_table -- the documented behaviour this exists for.

    Pinned so the two readers cannot quietly converge and make
    read_exact_table redundant-looking.
    """
    pd.DataFrame({"v": [1]}).to_csv(tmp_path / "t.tsv", sep="\t", index=False)
    pd.DataFrame({"v": [999]}).to_parquet(tmp_path / "t.parquet")
    assert read_table(tmp_path / "t.tsv")["v"].iloc[0] == 999


def test_the_exact_reader_ignores_the_sibling(tmp_path):
    pd.DataFrame({"v": [1]}).to_csv(tmp_path / "t.tsv", sep="\t", index=False)
    pd.DataFrame({"v": [999]}).to_parquet(tmp_path / "t.parquet")
    assert read_exact_table(tmp_path / "t.tsv")["v"].iloc[0] == 1
    assert read_exact_table(tmp_path / "t.parquet")["v"].iloc[0] == 999


def test_the_exact_reader_returns_none_for_a_missing_file(tmp_path):
    """Matches read_table, so callers need no special case."""
    assert read_exact_table(tmp_path / "nope.tsv") is None


def test_the_exact_reader_skips_comment_footers(tmp_path):
    """Motif output carries a `#` metadata footer (bf4404e)."""
    (tmp_path / "t.tsv").write_text("a\tb\n1\t2\n# written by krewlyzer\n")
    frame = read_exact_table(tmp_path / "t.tsv")
    assert len(frame) == 1 and frame["a"].iloc[0] == 1


@pytest.mark.parametrize(
    "body",
    [
        "region\tU\tX\tM\nchr1:1-2\t0\t0\t0\t# Error: no index\n",
        "a\tb\n1\t2\t3\n",
        "a\tb\n1\t2\n1\t2\t3\n",
    ],
    ids=["comment-after-a-tab", "extra-field", "extra-field-on-a-later-row"],
)
def test_the_exact_reader_refuses_a_row_wider_than_its_header(tmp_path, body):
    """pandas makes a too-wide row's first field the index and shifts the rest left.

    UXM's error rows came back with `region` as the index and `M` empty, every column keeping
    its name, and were written to Parquet that way.
    """
    (tmp_path / "t.tsv").write_text(body)
    with pytest.raises(ValueError, match=r"t\.tsv"):
        read_exact_table(tmp_path / "t.tsv")


# ---------------------------------------------------------------------------
# the structural rule
# ---------------------------------------------------------------------------

_WRITERS = {
    "write_table",
    "to_csv",
    "to_parquet",
    "apply_pon_logratio",
    "apply_pon_zscore",
    "run_region_mds",
}
_RESOLVING_READERS = {"read_table"}

#: Reads that follow a write but legitimately target a *different*, earlier
#: file rather than the one just written. Each needs a reason. Empty: the two it
#: held were `run_features`, whose reads did target what the Rust pass had just
#: written (see the module-wide rule below), and `process_region_entropy`,
#: through `load_entropy_tsv`, which now reads exactly the file it is given.
_ALLOWED: set[tuple[str, str]] = set()


def _read_after_write() -> list[tuple[str, str, list[str]]]:
    findings = []
    for path in sorted(_SRC.rglob("*.py")):
        tree = ast.parse(path.read_text())
        for fn in [
            n
            for n in ast.walk(tree)
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
        ]:
            calls = (
                (
                    c.lineno,
                    (
                        c.func.attr
                        if isinstance(c.func, ast.Attribute)
                        else getattr(c.func, "id", None)
                    ),
                )
                for c in ast.walk(fn)
                if isinstance(c, ast.Call)
            )
            # A call on a call's result, as in `raise type(exc)(...)`, has no name of its own, so it
            # is neither a read nor a write. Kept, its None could not be sorted beside the name of
            # another call on the same line, and the scan crashed with a TypeError.
            seq = sorted((ln, nm) for ln, nm in calls if nm is not None)
            first_write = next((ln for ln, nm in seq if nm in _WRITERS), None)
            if first_write is None:
                continue
            after = [
                f"{nm}@{ln}"
                for ln, nm in seq
                if nm in _RESOLVING_READERS and ln > first_write
            ]
            if after:
                findings.append((path.relative_to(_SRC).as_posix(), fn.name, after))
    return findings


def test_no_unreviewed_read_after_write():
    """A resolving read after a write is a defect until someone says otherwise.

    Adding a name to `_ALLOWED` requires writing down why the read targets a
    different file than the write. That is the whole guard: the pattern is easy
    to reintroduce and impossible to spot in review.
    """
    unreviewed = [
        (f, fn, after)
        for f, fn, after in _read_after_write()
        if (f, fn) not in _ALLOWED
    ]
    assert not unreviewed, (
        "resolving read after a write, not in the reviewed list:\n"
        + "\n".join(f"  {f}::{fn} -> {after}" for f, fn, after in unreviewed)
        + "\nUse read_exact_table, or add to _ALLOWED with a reason."
    )


def test_the_allowlist_has_no_dead_entries():
    """A stale allowlist entry hides the next real one."""
    live = {(f, fn) for f, fn, _ in _read_after_write()}
    dead = sorted(_ALLOWED - live)
    assert not dead, f"_ALLOWED names sites that no longer read after writing: {dead}"


def test_no_resolving_reader_where_a_sample_s_tables_are_written():
    """The scan above sees only Python writes, and most reads here follow Rust's.

    The Rust pass writes FSC counts, FSD, OCF and the TFBS/ATAC sync tables, and each module
    below reads them back to normalise them and write the run's formats. A same-format rerun into
    a used folder then found the earlier run's ``.parquet`` (`read_table`) or ``.tsv``
    (`resolve_table_path`) and shipped it: FSC and FSR from the first run's counts, OCF and the
    sync tables copied, FSD's log-ratios normalised twice. In these modules every read names the
    file this run wrote (`read_exact_table`, `table_paths`), so the resolving readers are not
    imported at all.
    """
    found = []
    for path in sorted((_SRC / "core").glob("*_processor.py")):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.alias):
                name = node.name
            elif isinstance(node, ast.Name):
                name = node.id
            elif isinstance(node, ast.Attribute):
                name = node.attr
            else:
                continue
            if name in ("read_table", "resolve_table_path"):
                found.append(f"core/{path.name}:{node.lineno} {name}")
    assert not found, "resolving reader in a table-writing module:\n  " + "\n  ".join(
        found
    )
