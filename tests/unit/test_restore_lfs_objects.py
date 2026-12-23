"""`scripts/restore_lfs_objects.py` puts the bundled data in place for CI.

CI takes the data from the pinned release image, which has the files of the last release. A file
changed since is not in it, and the check that follows stopped every run until the next release.
The script is run here as CI runs it: in a clone that holds only LFS pointers, with git-lfs not
set up, beside a folder standing in for the image's copy.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict

import pytest

_REPO = Path(__file__).resolve().parents[2]
_DATA = Path("src/krewlyzer/data")
_TRACKED = {"same.bed.gz": b"same", "changed.bed.gz": b"new", "added.parquet": b"added"}

pytestmark = pytest.mark.skipif(
    not shutil.which("git-lfs"), reason="needs git-lfs, as CI's runner has"
)


def _env() -> Dict[str, str]:
    """No git settings but the repository's own, so no git-lfs filter is set up."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1")
    return env


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
        cwd=cwd,
        env=_env(),
        check=True,
        capture_output=True,
    )


@pytest.fixture
def checkout(tmp_path: Path) -> Path:
    """A clone holding pointers; `origin` holds the objects, `image` the last release's files."""
    origin = tmp_path / "origin"
    (origin / _DATA).mkdir(parents=True)
    shutil.copy(_REPO / ".gitattributes", origin)
    _git(origin, "init", "-q")
    _git(origin, "lfs", "install", "--local")
    for name, content in _TRACKED.items():
        (origin / _DATA / name).write_bytes(content)
    (origin / _DATA / "README.md").write_text("this commit's")
    _git(origin, "add", ".")
    _git(origin, "commit", "-q", "-m", "data")

    _git(tmp_path, "clone", "-q", origin.as_uri(), "clone")

    image = tmp_path / "image"
    image.mkdir()
    (image / "same.bed.gz").write_bytes(b"same")
    (image / "changed.bed.gz").write_bytes(b"old")
    (image / "removed.bed.gz").write_bytes(b"removed since the release")
    (image / "README.md").write_text("the release's")
    return tmp_path / "clone"


def _run(checkout: Path, script: str, *args: str) -> "subprocess.CompletedProcess[str]":
    return subprocess.run(
        [sys.executable, str(_REPO / "scripts" / script), *args],
        cwd=checkout,
        env=_env(),
        capture_output=True,
        text=True,
    )


def test_the_data_is_this_commits_whatever_the_image_holds(checkout: Path) -> None:
    """A file the image lacks or has an earlier copy of comes from LFS, and the run says so.
    Nothing else of the image is taken: a file removed since would let code that still reads it
    pass."""
    result = _run(checkout, "restore_lfs_objects.py", "../image")

    assert result.returncode == 0, result.stderr
    data = {p.name: p.read_bytes() for p in (checkout / _DATA).iterdir()}
    assert data == {**_TRACKED, "README.md": b"this commit's"}
    assert "2 of 3" in result.stdout
    assert "changed.bed.gz" in result.stdout and "added.parquet" in result.stdout
    assert "same.bed.gz" not in result.stdout
    assert _run(checkout, "verify_lfs_objects.py").returncode == 0


def test_a_file_lfs_cannot_supply_stops_the_run_by_name(checkout: Path) -> None:
    shutil.rmtree(checkout.parent / "origin/.git/lfs/objects")

    result = _run(checkout, "restore_lfs_objects.py", "../image")

    assert result.returncode != 0
    assert "could not download src/krewlyzer/data/" in result.stderr
