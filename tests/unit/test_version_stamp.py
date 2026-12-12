"""The version krewlyzer stamps into output must be the version it is.

``FeatureSerializer`` defaulted to a hardcoded ``"0.8.3"`` in two signatures
and ``wrapper.py`` passed a third copy at the call site. The release guide did
have ``sed`` commands for all three, so this was not shipping wrong today --
it was four hand-written regexes over five files, driven by an ``OLD_VERSION``
variable the releaser types in, with nothing checking afterwards that they all
matched. A mistyped ``OLD_VERSION``, or a release cut by hand, silently leaves
some copies behind, and the result is a plausible version string that passes
every check there is.

Now there is one definition and the copies import it. These tests pin that:
the stamp equals the package version, no module restates a version literal,
and the files the release guide *does* edit agree with each other.
"""

from __future__ import annotations

import ast
import re
import shutil
import subprocess
from pathlib import Path
from typing import List, Tuple

import pytest

from typer.testing import CliRunner

import krewlyzer
from krewlyzer import identity
from krewlyzer.cli import app
from krewlyzer.core.feature_serializer import FeatureSerializer
from krewlyzer.identity import CodeIdentity, rust_sources_sha256

#: Anchored on this file, not on ``krewlyzer.__file__``.
#:
#: An editable install puts the package inside the checkout, so
#: ``Path(krewlyzer.__file__).parents[1]`` is the repo root locally -- and is
#: ``.venv/lib/python3.10`` in CI, where the package is installed properly.
#: The first version of this test used that and passed locally while failing
#: on the runner.
_REPO = Path(__file__).resolve().parents[2]
_SRC = _REPO / "src" / "krewlyzer"

#: Where a version literal is legitimate: the single source of truth itself.
_ALLOWED = {"__init__.py"}

_VERSION_LITERAL = re.compile(r"^\d+\.\d+\.\d+([-.a-z0-9]*)$")


def test_the_serializer_default_is_the_package_version():
    assert FeatureSerializer("S1").version == krewlyzer.__version__


def test_from_outputs_stamps_the_package_version(tmp_path):
    """The classmethod carries its own default, so it needs its own check."""
    serializer = FeatureSerializer.from_outputs("S1", tmp_path)
    assert serializer.version == krewlyzer.__version__


def test_the_stamp_reaches_the_serialized_payload():
    """A correct attribute that never gets written would still be a bug."""
    serializer = FeatureSerializer("S1")
    payload = serializer.to_dict()
    assert payload["krewlyzer_version"] == krewlyzer.__version__


def _hardcoded_version_literals() -> List[Tuple[str, int, str]]:
    """Every version-shaped string literal in the package, with its location.

    An AST walk rather than a grep: a version in a docstring or a comment about
    historical behaviour ("files written by krewlyzer <= 0.8.3") is fine and
    common in this codebase, while one in executable code is the defect.
    """
    found = []
    for path in sorted(_SRC.rglob("*.py")):
        if path.name in _ALLOWED:
            continue
        tree = ast.parse(path.read_text(), filename=str(path))
        # Drop docstrings; they are the documented-history case, not code.
        docstrings = {
            id(node.body[0].value)
            for node in ast.walk(tree)
            if isinstance(
                node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)
            )
            and node.body
            and isinstance(node.body[0], ast.Expr)
            and isinstance(node.body[0].value, ast.Constant)
            and isinstance(node.body[0].value.value, str)
        }
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.Constant)
                and isinstance(node.value, str)
                and id(node) not in docstrings
                and _VERSION_LITERAL.match(node.value)
            ):
                found.append(
                    (
                        str(path.relative_to(_SRC)),
                        node.lineno,
                        node.value,
                    )
                )
    return found


def test_no_module_restates_the_version():
    """One source of truth, enforced.

    A second copy is not wrong on the day it is written -- it is wrong one
    release later, silently, in output that has already shipped.
    """
    offenders = _hardcoded_version_literals()
    assert not offenders, (
        "version literal(s) outside krewlyzer/__init__.py:\n"
        + "\n".join(f"  {f}:{line} -> {value!r}" for f, line, value in offenders)
        + "\nImport __version__ instead; the release bump only edits "
        "__init__.py, so a copy here falls a release behind."
    )


@pytest.mark.parametrize(
    "path,pattern",
    [
        ("src/krewlyzer/__init__.py", r'__version__ = "([^"]+)"'),
        ("pyproject.toml", r'^version = "([^"]+)"'),
        ("rust/Cargo.toml", r'^version = "([^"]+)"'),
    ],
)
def test_the_declared_versions_agree(path, pattern):
    """The files the release guide's sed list actually touches.

    Catches a partial bump -- the guide runs four separate sed commands and
    nothing verifies they all landed.
    """
    text = (_REPO / path).read_text()
    match = re.search(pattern, text, re.MULTILINE)
    assert match, f"no version found in {path} with {pattern!r}"
    assert match.group(1) == krewlyzer.__version__, (
        f"{path} declares {match.group(1)!r} but the package reports "
        f"{krewlyzer.__version__!r}; a version bump was applied unevenly"
    )


# ---------------------------------------------------------------------------
# The extension knows which Rust sources it was built from (#99)
# ---------------------------------------------------------------------------
#
# `src/krewlyzer/_core*.so` is built by hand and imported by whatever was built last: after a
# change under `rust/src`, every run used the previous binary, and nothing said so.


def test_the_extension_was_built_from_this_checkouts_rust_sources():
    crate = _REPO / "rust"
    if not (crate / "Cargo.toml").exists():
        pytest.skip("not a checkout")
    from krewlyzer import _core

    assert _core.build_info()["rust_sources_sha256"] == rust_sources_sha256(crate)


def _copy_crate(tmp_path: Path) -> Path:
    """The files the hash covers, and only those: ``src/``, ``Cargo.toml`` and ``Cargo.lock``."""
    crate = tmp_path / "rust"
    shutil.copytree(_REPO / "rust" / "src", crate / "src")
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(_REPO / "rust" / name, crate / name)
    return crate


@pytest.mark.parametrize(
    "change, changes",
    [
        ("edit_byte", True),
        ("add_file", True),
        ("rename_file", True),
        ("edit_lock", True),
        # What a Mac or an editor leaves beside the sources: hashed, every command refused the
        # extension as stale until a rebuild, and again once the file was gone.
        ("finder_file", False),
        ("swap_file", False),
        ("hidden_folder", False),
    ],
)
def test_the_source_hash_changes_with_a_rust_source_and_nothing_else(
    tmp_path, change, changes
):
    crate = _copy_crate(tmp_path)
    before = rust_sources_sha256(crate)
    lib = crate / "src" / "lib.rs"
    if change == "edit_byte":
        lib.write_bytes(lib.read_bytes() + b" ")
    elif change == "add_file":
        (crate / "src" / "unused.rs").write_text("")
    elif change == "rename_file":
        lib.rename(crate / "src" / "lib2.rs")
    elif change == "edit_lock":
        lock = crate / "Cargo.lock"
        lock.write_bytes(lock.read_bytes() + b"\n")
    elif change == "finder_file":
        (crate / "src" / ".DS_Store").write_bytes(b"\0\0\0\1Bud1")
    elif change == "swap_file":
        (crate / "src" / ".lib.rs.swp").write_bytes(b"b0VIM 9.1")
    else:
        (crate / "src" / ".idea").mkdir()
        (crate / "src" / ".idea" / "workspace.xml").write_text("<project/>")
    assert (rust_sources_sha256(crate) != before) is changes


# ---------------------------------------------------------------------------
# A run names its code, and refuses an extension built from other sources (#99)
# ---------------------------------------------------------------------------
#
# `identity._CRATE` is where the checkout's Rust sources would be: this checkout's for one case,
# an empty folder for an installed package. CI installs the package, so without it the checkout
# case could only run locally.


def _where(monkeypatch, tmp_path, where):
    crate = _REPO / "rust" if where == "checkout" else tmp_path / "rust"
    monkeypatch.setattr(identity, "_CRATE", crate)


@pytest.fixture
def fresh_identity():
    """`code_identity` is read once per process; each case reads it again."""
    identity.code_identity.cache_clear()
    yield
    identity.code_identity.cache_clear()


@pytest.mark.parametrize("where, refused", [("checkout", True), ("installed", False)])
def test_a_stale_extension_refuses_to_start(monkeypatch, tmp_path, where, refused):
    """An extension built from other Rust sources than the checkout's beside it: every result
    would come from the previous build. An installed package has no sources to compare.
    """
    _where(monkeypatch, tmp_path, where)
    monkeypatch.setattr(
        identity,
        "_extension_build_info",
        lambda: {"rust_sources_sha256": "0" * 64, "commit": "", "dirty": ""},
    )
    result = CliRunner().invoke(app, ["build-pon", "--help"])
    assert result.exit_code == (1 if refused else 0), result.output
    assert ("maturin develop --release" in result.output) is refused


@pytest.mark.parametrize(
    "where", ["checkout", "installed", "inside-another-repository", "not-a-repository"]
)
def test_the_code_is_identified_by_git_in_a_checkout_and_by_its_build_otherwise(
    monkeypatch, tmp_path, caplog, fresh_identity, where
):
    """A checkout's code is its HEAD and the changes to it; an installed package's is what its
    build was given. A source tree git cannot name names none (#99): one in no repository, or a
    copy inside another repository, whose HEAD is that repository's code and where an edit here
    need not even be tracked.
    """
    monkeypatch.setattr(
        identity,
        "_extension_build_info",
        lambda: {"rust_sources_sha256": "", "commit": "c" * 40, "dirty": "true"},
    )
    if where in ("checkout", "installed"):
        _where(monkeypatch, tmp_path, where)
    else:
        outer = tmp_path / "outer"
        crate = outer / "vendor" / "krewlyzer" / "rust"
        crate.mkdir(parents=True)
        shutil.copy(_REPO / "rust" / "Cargo.toml", crate / "Cargo.toml")
        monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path))
        if where == "inside-another-repository":
            for variable in ("AUTHOR", "COMMITTER"):
                monkeypatch.setenv(f"GIT_{variable}_NAME", "test")
                monkeypatch.setenv(f"GIT_{variable}_EMAIL", "test@example.invalid")
            for args in (
                ["init", "-q"],
                ["add", "-A"],
                ["commit", "-q", "--no-verify", "--no-gpg-sign", "-m", "outer"],
            ):
                subprocess.run(
                    ["git", *args], cwd=outer, check=True, capture_output=True
                )
        monkeypatch.setattr(identity, "_CRATE", crate)
    if where == "checkout":

        def git(*args):
            return subprocess.run(
                ["git", *args], cwd=_REPO, capture_output=True, text=True, check=True
            ).stdout.strip()

        changed = git("status", "--porcelain", "--untracked-files=no")
        expected = CodeIdentity(git("rev-parse", "HEAD"), bool(changed), "checkout")
    elif where == "installed":
        expected = CodeIdentity("c" * 40, True, "build")
    else:
        expected = CodeIdentity("", False, "checkout")
    assert identity.code_identity() == expected
    if where == "inside-another-repository":
        assert "inside another git repository" in caplog.text, caplog.text
    elif where == "not-a-repository":
        assert "git could not name this checkout's commit" in caplog.text, caplog.text
