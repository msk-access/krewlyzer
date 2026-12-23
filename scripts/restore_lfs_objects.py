#!/usr/bin/env python3
"""Replace the LFS pointers of a checkout with the files, downloading as few as possible.

The release image pinned in ``.github/data-image.txt`` holds the bundled data of its release. A
file it has as this commit has it is copied from there. One changed or added since is downloaded
from LFS, which has a budget, so the run says which files those were. Nothing else in the image's
folder is taken. ``scripts/verify_lfs_objects.py`` then proves the result.

Usage, from the repository root: python3 scripts/restore_lfs_objects.py IMAGE_DATA_FOLDER
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from verify_lfs_objects import sha256_of, tracked_objects

DATA = Path("src/krewlyzer/data")


def download(oid: str, path: Path) -> None:
    """Write the object of the pointer committed at ``path``, over whatever is there."""
    pointer = subprocess.run(
        ["git", "show", f"HEAD:{path.as_posix()}"], stdout=subprocess.PIPE, check=True
    ).stdout
    # `smudge` and not `pull`: it needs no git-lfs setup, which a checkout without LFS lacks.
    with path.open("wb") as out:
        done = subprocess.run(
            ["git", "lfs", "smudge", str(path)], input=pointer, stdout=out
        )
    # With downloads switched off it writes the pointer back and exits 0.
    if done.returncode != 0 or sha256_of(path) != oid:
        sys.exit(f"could not download {path} from LFS")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("image", type=Path, help="the image's copy of the data folder")
    image = parser.parse_args().image

    objects = tracked_objects()
    others = []
    for oid, path in objects:
        copy = image / path.relative_to(DATA)
        if copy.is_file() and sha256_of(copy) == oid:
            shutil.copyfile(copy, path)
        else:
            others.append((oid, path))

    # Before any download: a wrong folder would cost all of the data, on every run.
    if len(others) == len(objects):
        sys.exit(
            f"none of the {len(objects)} data files is in {image} as this commit has it, "
            "so it is not the data folder of the image .github/data-image.txt should name"
        )
    for oid, path in others:
        download(oid, path)

    if others:
        size = sum(path.stat().st_size for _, path in others) / 1e3
        names = ", ".join(path.relative_to(DATA).as_posix() for _, path in others)
        print(
            f"::notice::{len(others)} of {len(objects)} data files are not in the pinned "
            f"release image as this commit has them, and came from LFS ({size:,.0f} KB, on "
            f"every run until .github/data-image.txt names an image that has them): {names}"
        )
    else:
        print(f"all {len(objects)} data files came from the pinned release image")


if __name__ == "__main__":
    main()
