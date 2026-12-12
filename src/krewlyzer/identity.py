"""Which code a run is (#99): the commit it ran, and the Rust sources its extension was built from.

``src/krewlyzer/_core*.so`` is built by hand and imported by whatever was built last, so after a
change under ``rust/src`` every run used the previous binary, and nothing said so. And a record
named the release only, which a build between two releases, or one with uncommitted edits, shares
with code that computes something else.
"""

from __future__ import annotations

import functools
import hashlib
import logging
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Tuple

logger = logging.getLogger("identity")

#: Where a checkout keeps its Rust sources, two levels above this package. An installed package
#: has none there, and is identified by what its build recorded instead.
_CRATE = Path(__file__).resolve().parents[2] / "rust"

#: The columns a sample's record names its code in (`identity_fields`).
IDENTITY_COLUMNS: Tuple[str, ...] = ("krewlyzer_commit", "krewlyzer_dirty")


@dataclass(frozen=True)
class CodeIdentity:
    """Which code is running.

    ``commit`` is ``""`` when it cannot be named. ``dirty`` is True when a checkout's tracked files
    differ from that commit, or when a build was given ``KREWLYZER_BUILD_DIRTY``. ``source`` is
    ``"checkout"`` (read from git) or ``"build"`` (recorded by ``rust/build.rs``).
    """

    commit: str
    dirty: bool
    source: str


class StaleExtensionError(Exception):
    """The extension was built from other Rust sources than the checkout's beside it."""


def _in_checkout() -> bool:
    return (_CRATE / "Cargo.toml").is_file()


def _extension_build_info() -> Dict[str, str]:
    """`_core.build_info()`, or empty values for an extension built before it recorded them."""
    from krewlyzer import _core

    report = getattr(_core, "build_info", None)
    if report is None:
        return {"rust_sources_sha256": "", "commit": "", "dirty": ""}
    return report()


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", *args],
        cwd=_CRATE.parent,
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    ).stdout.strip()


@functools.lru_cache(maxsize=None)
def code_identity() -> CodeIdentity:
    """The code this process runs, read once.

    In a checkout, from git: ``HEAD``, and whether a tracked file differs from it (untracked files
    are not code the build reads). Only a checkout of its own: a copy of the sources inside
    another repository would name that repository's ``HEAD``, and an edit here may be a file it
    does not track, so such a tree names no commit. Otherwise from what the build recorded
    (``_core.build_info()``): the commit and dirty flag a release build is given, or empty.
    """
    if _in_checkout():
        try:
            # The repository's top folder, then its HEAD.
            top, commit = _git("rev-parse", "--show-toplevel", "HEAD").splitlines()
            dirty = bool(_git("status", "--porcelain", "--untracked-files=no"))
        except (OSError, subprocess.SubprocessError) as error:
            # The class only: git's message names the checkout's path.
            logger.warning(
                f"git could not name this checkout's commit ({type(error).__name__}); records "
                "will name no commit, and build-pon refuses donors that name none"
            )
            return CodeIdentity("", False, "checkout")
        if Path(top).resolve() != _CRATE.parent.resolve():
            logger.warning(
                "this source tree is inside another git repository, not a checkout of its own, "
                "so no commit names its code; records will name no commit, and build-pon "
                "refuses donors that name none"
            )
            return CodeIdentity("", False, "checkout")
        found = CodeIdentity(commit, dirty, "checkout")
    else:
        info = _extension_build_info()
        # Documented values are "true" and "" (rust/build.rs); any other value set at build time
        # is read as dirty rather than as a clean build nobody vouched for.
        found = CodeIdentity(
            info["commit"], info["dirty"] not in ("", "false"), "build"
        )
    logger.debug(
        f"Code: commit {found.commit or 'unknown'}"
        f"{' with uncommitted changes' if found.dirty else ''} (from the {found.source})"
    )
    return found


def identity_fields() -> Dict[str, object]:
    """What a sample's record says about the code that wrote it (`IDENTITY_COLUMNS`)."""
    me = code_identity()
    return {"krewlyzer_commit": me.commit, "krewlyzer_dirty": me.dirty}


def check_extension_is_current() -> None:
    """Refuse an extension built from other Rust sources than the checkout's beside it.

    Every command calls this first (`krewlyzer.cli.main`). An installed package has no sources
    beside it, so there is nothing to compare and nothing is refused.

    Raises:
        StaleExtensionError: naming the rebuild command.
    """
    if not _in_checkout():
        return
    built = _extension_build_info()["rust_sources_sha256"]
    current = rust_sources_sha256(_CRATE)
    if built != current:
        raise StaleExtensionError(
            "krewlyzer's Rust extension was built from other Rust sources than this checkout's "
            f"(built from {built[:12] or 'unrecorded sources'}, the checkout has "
            f"{current[:12]}), so every result would come from the previous build.\n"
            "Rebuild it: maturin develop --release"
        )


def rust_sources_sha256(crate_dir: Path) -> str:
    """The hash of the Rust sources under ``crate_dir``, as ``rust/build.rs`` computes it for the
    extension (`_core.build_info()`), so the two can be compared.

    Every regular file under ``src/``, then ``Cargo.toml`` and ``Cargo.lock`` where they exist,
    sorted by their path relative to ``crate_dir`` written with ``/``. Each feeds SHA-256 its
    path, a NUL, its length in decimal, a NUL and its bytes. Links are not followed, and a file or
    folder whose name starts with ``.`` (a Mac's ``.DS_Store``, an editor's swap file) is not a
    source.
    """
    files = []
    for folder, dirs, names in os.walk(crate_dir / "src"):
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        files += [Path(folder) / name for name in names if not name.startswith(".")]
    files += [crate_dir / name for name in ("Cargo.toml", "Cargo.lock")]
    named = sorted(
        (path.relative_to(crate_dir).as_posix(), path)
        for path in files
        if path.is_file() and not path.is_symlink()
    )
    digest = hashlib.sha256()
    for relative, path in named:
        data = path.read_bytes()
        digest.update(relative.encode())
        digest.update(b"\0")
        digest.update(str(len(data)).encode())
        digest.update(b"\0")
        digest.update(data)
    return digest.hexdigest()
