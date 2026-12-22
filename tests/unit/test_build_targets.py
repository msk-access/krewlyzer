"""``scripts/build_targets.py``: the bundled targets, built from the committed probe lists."""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

import pytest

from conftest import requires_full_assets

_REPO = Path(__file__).resolve().parents[2]
_TARGETS = _REPO / "src" / "krewlyzer" / "data" / "targets" / "GRCh37"


def _load():
    """Import the script by path; ``scripts/`` is not a package."""
    spec = importlib.util.spec_from_file_location(
        "build_targets", _REPO / "scripts" / "build_targets.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _probes(path: Path, *rows: str) -> Path:
    path.write_text("".join(f"{row}\n" for row in rows))
    return path


@pytest.mark.parametrize(
    "probe, expected",
    [
        ("1\t101\t220\t+\t-", "1\t99\t221"),
        ("1\t101\t100\t+\t-", "1\t99\t101"),
        ("1\t1\t120\t+\t-", "1\t0\t121"),
    ],
    ids=["ordinary", "zero-length", "at-the-contig-start"],
)
def test_an_interval_list_entry_becomes_a_padded_bed_entry(tmp_path, probe, expected):
    out = tmp_path / "t.bed.gz"
    assert _load().build_targets([_probes(tmp_path / "p.tsv", probe)], out) == 1
    assert gzip.decompress(out.read_bytes()).decode() == f"{expected}\n"


def test_every_list_is_kept_in_genome_order(tmp_path):
    """Contigs 1-22, X, Y, not the text order (1, 10, 2); a repeated probe stays repeated."""
    a = _probes(tmp_path / "a.tsv", "X\t11\t20\t+\t-", "10\t11\t20\t+\t-")
    b = _probes(tmp_path / "b.tsv", "2\t11\t20\t+\t-", "10\t11\t20\t+\t-")
    out = tmp_path / "t.bed.gz"
    assert _load().build_targets([a, b], out, pad=0) == 4
    assert gzip.decompress(out.read_bytes()).decode().splitlines() == [
        "2\t10\t20",
        "10\t10\t20",
        "10\t10\t20",
        "X\t10\t20",
    ]


def test_a_reversed_probe_is_refused_by_file_and_line(tmp_path):
    """Padding would turn it into a valid-looking interval nobody designed."""
    probes = _probes(tmp_path / "p.tsv", "1\t11\t20\t+\t-", "1\t30\t28\t+\t-")
    with pytest.raises(ValueError, match=r"p\.tsv, line 2"):
        _load().build_targets([probes], tmp_path / "t.bed.gz")
    assert not (tmp_path / "t.bed.gz").exists()


@requires_full_assets
@pytest.mark.parametrize("assay", ["xs1", "xs2"])
def test_the_bundled_targets_are_rebuilt_exactly(tmp_path, assay):
    script, out = _load(), tmp_path / "t.bed.gz"
    script.build_targets(script.SOURCES[assay], out)
    bundled = _TARGETS / f"{assay}.targets.bed.gz"
    assert gzip.decompress(out.read_bytes()) == gzip.decompress(bundled.read_bytes())
