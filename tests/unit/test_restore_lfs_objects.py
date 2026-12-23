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
#: Two builds' files share a name, as the genome-wide gene BEDs do.
_TRACKED = {
    "GRCh37/genes.bed.gz": b"same",
    "GRCh38/genes.bed.gz": b"new",
    "added.parquet": b"added",
}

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
        (origin / _DATA / name).parent.mkdir(exist_ok=True)
        (origin / _DATA / name).write_bytes(content)
    (origin / _DATA / "notes.txt").write_text("this commit's")
    _git(origin, "add", ".")
    _git(origin, "commit", "-q", "-m", "data")

    _git(tmp_path, "clone", "-q", origin.as_uri(), "clone")

    image = tmp_path / "image"
    for build, content in (("GRCh37", b"same"), ("GRCh38", b"old")):
        (image / build).mkdir(parents=True)
        (image / build / "genes.bed.gz").write_bytes(content)
    (image / "removed.bed.gz").write_bytes(b"removed since the release")
    (image / "notes.txt").write_text("the release's")
    return tmp_path / "clone"


def _run(
    checkout: Path, script: str, *args: str, **settings: str
) -> "subprocess.CompletedProcess[str]":
    return subprocess.run(
        [sys.executable, str(_REPO / "scripts" / script), *args],
        cwd=checkout,
        env={**_env(), **settings},
        capture_output=True,
        text=True,
    )


def test_the_data_is_this_commits_whatever_the_image_holds(checkout: Path) -> None:
    """A file the image lacks or has an earlier copy of comes from LFS, and the run says so.
    Nothing else of the image is taken: a file removed since would let code that still reads it
    pass."""
    result = _run(checkout, "restore_lfs_objects.py", "../image")

    assert result.returncode == 0, result.stderr
    data = {
        p.relative_to(checkout / _DATA).as_posix(): p.read_bytes()
        for p in (checkout / _DATA).rglob("*")
        if p.is_file()
    }
    assert data == {**_TRACKED, "notes.txt": b"this commit's"}
    assert "2 of 3" in result.stdout
    notice = next(line for line in result.stdout.splitlines() if "::notice::" in line)
    assert "GRCh38/genes.bed.gz" in notice and "added.parquet" in notice
    assert "GRCh37/genes.bed.gz" not in notice
    assert _run(checkout, "verify_lfs_objects.py").returncode == 0


@pytest.mark.parametrize("cause", ["not on the server", "downloads switched off"])
def test_a_file_lfs_does_not_supply_stops_the_run_by_name(
    checkout: Path, cause: str
) -> None:
    """With downloads switched off, git-lfs writes the pointer back and reports success."""
    settings = {}
    if cause == "not on the server":
        shutil.rmtree(checkout.parent / "origin/.git/lfs/objects")
    else:
        settings["GIT_LFS_SKIP_SMUDGE"] = "1"

    result = _run(checkout, "restore_lfs_objects.py", "../image", **settings)

    assert result.returncode != 0
    assert "could not download src/krewlyzer/data/" in result.stderr


@pytest.mark.parametrize("image", ["../nowhere", "../empty"])
def test_a_folder_with_none_of_the_data_stops_before_any_download(
    checkout: Path, image: str
) -> None:
    """Every file would come from LFS, on every run, and the job would pass."""
    (checkout.parent / "empty").mkdir()

    result = _run(checkout, "restore_lfs_objects.py", image)

    assert result.returncode != 0
    assert "none of the 3 data files" in result.stderr
    assert not (checkout / ".git/lfs/objects").exists()
