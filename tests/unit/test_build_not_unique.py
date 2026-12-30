"""``scripts/build_not_unique.py``: the bundled lists of places a 100-base read cannot be placed in."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parents[2]


def _load():
    """Import the script by path; ``scripts/`` is not a package."""
    spec = importlib.util.spec_from_file_location(
        "build_not_unique", _REPO / "scripts" / "build_not_unique.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    "track, rows, expected",
    [
        # hg19: at each base, 1 over the matches of the 100 bases that start there.
        ("crg", [(50, 51, 1.0)], [(0, 50), (150, 1000)]),
        ("crg", [(0, 60, 1.0), (60, 400, 0.5), (400, 901, 1.0)], [(159, 400)]),
        ("crg", [(0, 901, 0.5)], [(0, 1000)]),
        # hg38: the unique 100 bases themselves, each stretch written one base short at its end.
        ("umap", [(50, 149)], [(0, 50), (150, 1000)]),
        ("umap", [(300, 699), (0, 199), (150, 249), (200, 300)], [(700, 1000)]),
        ("umap", [], [(0, 1000)]),
    ],
    ids=[
        "crg-one-start",
        "crg-two-matches",
        "crg-none",
        "umap-one-stretch",
        "umap-unsorted-and-overlapping",
        "umap-none",
    ],
)
def test_a_base_is_listed_when_no_unique_100_bases_cover_it(track, rows, expected):
    script = _load()
    starts, ends = script.not_unique(script.UNIQUE[track](rows), 1000)
    assert list(zip(starts.tolist(), ends.tolist())) == expected


@pytest.mark.parametrize("end", [598, 600])
def test_a_umap_track_that_ends_its_stretches_elsewhere_is_refused(end):
    """The shortest stretch is one read. A copy of the track with the bug mended ends it after 100
    bases, and one base more would then be wrong."""
    with pytest.raises(ValueError, match=f"{end - 500} bases"):
        _load().UNIQUE["umap"]([(0, 200), (500, end)])
