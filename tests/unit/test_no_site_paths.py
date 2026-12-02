"""The cluster launch scripts and the cluster examples name no site path.

The repository is public. A path under a cluster's data, software, scratch or
home folders gives away the site's layout, often names a person, and works on
one machine. The scripts take such paths from the operator
(``KREWLYZER_PIPELINE``, ``KREWLYZER_REF``, ``REFERENCE``) and the examples use
``/path/to/``.

It reads markdown, so ``quick-checks.yml`` runs it: ``test.yml`` skips a change
to ``docs/`` alone, which is the change most likely to paste a path back in.
"""

from __future__ import annotations

from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[2]
_FILES = (
    _ROOT / "scripts" / "run_krewlyzer_iris.sh",
    _ROOT / "scripts" / "build_pon.sh",
    _ROOT / "docs" / "nextflow" / "examples.md",
)

# Assembled at runtime, so this file does not hold the strings it looks for, and
# a search of the repository for one finds the offending file, not this test.
_SITE_PREFIXES = tuple(
    "/" + name for name in ("data1", "usersoftware", "scratch", "home/")
)


@pytest.mark.parametrize("path", _FILES, ids=[p.name for p in _FILES])
def test_names_no_site_path(path: Path) -> None:
    lines = path.read_text().splitlines()
    found = [
        f"line {number}: under {prefix}"
        for number, line in enumerate(lines, start=1)
        for prefix in _SITE_PREFIXES
        if prefix in line
    ]
    assert not found, f"{path.name} names a site path: {found}"
