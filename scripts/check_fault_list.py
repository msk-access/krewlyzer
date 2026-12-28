#!/usr/bin/env python3
"""Fail unless a pull request's description starts with its fault list (AGENTS.md, "Testing rules").

The list is the bullets at the top of the description: one line for each kind of fault the pull
request guards against, with the one test function that guards it, in backticks:

    - a read that ends inside the run counts as ALT: `test_a_read_ending_inside_the_run_is_no_alt`

Where there are new test functions, it fails when one is on no line, when a line names no test of a
changed test file, and when a line names two. A test that moved is not new, a renamed one is, and a
line may name an old test that got a new row. It cannot tell when two lines are really one fault:
the reader does.

On trial for the 20 pull requests merged into develop after the one that added it; then the
operator keeps or drops it. The baseline: a median of 10 new test functions per code pull request
(one that changes src/, rust/src/, nextflow/ or scripts/), over the 26 merged from 2026-12-10 up to
#174.

usage: check_fault_list.py <description file> <base commit> <head commit>
"""

import ast
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

TEST_FILES = (":(top,glob)tests/**/test_*.py", ":(top,glob)rust/**/*.rs")
RUST_TEXT = re.compile(  # comments, strings and characters: no code is in them
    r"""//[^\n]*|/\*.*?\*/|r(#*)".*?"\1|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])'""", re.DOTALL
)
RUST_TEST = re.compile(r"#\[(?:test|rstest)\b.*?\bfn\s+(\w+)", re.DOTALL)
QUOTED = re.compile(r"`(?:[^`]*::)?(\w+)(?:\[[^`]*\])?`")


def git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], check=True, capture_output=True, text=True
    ).stdout


def collected(scope: ast.AST) -> bool:
    """Whether pytest looks for tests in it: a module, a Test* class, a unittest TestCase."""
    return isinstance(scope, ast.Module) or (
        isinstance(scope, ast.ClassDef)
        and (
            scope.name.startswith("Test")
            or any(ast.unparse(base).endswith("TestCase") for base in scope.bases)
        )
    )


def test_names(path: str, source: str) -> list[str]:
    if path.endswith(".rs"):
        return RUST_TEST.findall(RUST_TEXT.sub(" ", source))
    return [
        node.name
        for scope in ast.walk(ast.parse(source))
        if collected(scope)
        for node in scope.body
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        and node.name[:5] == "test_"
    ]


def changed_tests(base: str, head: str) -> tuple[Counter[str], Counter[str]]:
    """The tests in the files the branch changed: before it, and after it."""
    fork = git("merge-base", base, head).strip()
    before, after = Counter[str](), Counter[str]()
    diff = git(
        "diff", "--name-status", "--no-renames", "-z", fork, head, "--", *TEST_FILES
    )
    fields = diff.split("\0")[:-1]
    for status, path in zip(fields[::2], fields[1::2], strict=True):
        if status != "A":
            before.update(test_names(path, git("show", f"{fork}:{path}")))
        if status != "D":
            after.update(test_names(path, git("show", f"{head}:{path}")))
    return before, after


def fault_lines(description: str) -> list[str]:
    """The bullets at the top, each with the lines that continue it: indented, or right under it."""
    lines: list[str] = []
    after_blank = True
    for line in description.splitlines():
        if line.startswith(("- ", "* ")):
            lines.append(line)
        elif lines and (
            line.startswith("  ") or not (after_blank or line.startswith("#"))
        ):
            lines[-1] += f" {line.strip()}"
        elif line.strip():
            break
        after_blank = not line.strip()
    return lines


def problems(description: str, before: Counter[str], after: Counter[str]) -> list[str]:
    new = after - before
    if not new:
        return []
    bad, named = [], Counter[str]()
    for line in fault_lines(description):
        names = [name for name in QUOTED.findall(line) if name in after]
        named.update(names)
        if len(names) != 1:
            bad.append(
                f"names {len(names) or 'no'} test{'s' * (len(names) > 1)}: {line}"
            )
    return bad + [f"{name} is on no line" for name in sorted((new - named).elements())]


def main() -> int:
    description, base, head = sys.argv[1:]
    before, after = changed_tests(base, head)
    bad = problems(Path(description).read_text(encoding="utf-8"), before, after)
    print(f"{(after - before).total()} new test functions")
    for line in bad:
        print(f"FAULT LIST: {line}")
    if bad:
        print(
            "The description starts with one line for each kind of fault: - the fault: `its_test`"
        )
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
