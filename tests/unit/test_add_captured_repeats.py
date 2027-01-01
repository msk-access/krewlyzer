"""``scripts/add_captured_repeats.py``: the bundled lists of repeats a panel's probes also capture."""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import requires_data
from krewlyzer.assets import AssetManager

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "add_captured_repeats.py"


def _run(tmp_path, families: str) -> subprocess.CompletedProcess:
    """The script on a list with a place of its own, and a table of five repeats."""
    repeats = [
        ("chr1", 1000, 1300, "AluY"),
        ("chr1", 1700, 1800, "(CA)n"),
        ("chr1", 5000, 5100, "MIR"),
        ("chrX", 100, 400, "AluY"),
        ("chr6_apd_hap1", 1000, 1300, "AluY"),
    ]
    with gzip.open(tmp_path / "rmsk.txt.gz", "wt") as out:
        for contig, start, end, name in repeats:
            row = [*"00000", contig, start, end, 0, "+", name, *"000000"]
            out.write("\t".join(map(str, row)) + "\n")
    (tmp_path / "families.txt").write_text(families)
    with gzip.open(tmp_path / "list.bed.gz", "wt") as out:
        out.write("1\t2000\t3000\n2\t0\t1000\n")
    files = (tmp_path / name for name in ("rmsk.txt.gz", "families.txt", "list.bed.gz"))
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, files)], capture_output=True, text=True
    )


def test_each_copy_of_a_family_joins_the_list_with_250_bases_on_either_side(tmp_path):
    """Places that touch become one, what the list holds stays, and other repeats and other contigs
    stay out. Once more changes nothing, not a byte."""
    written = []
    for _ in range(2):
        done = _run(tmp_path, "AluY\n(CA)n\n")
        assert done.returncode == 0, done.stderr
        written.append((tmp_path / "list.bed.gz").read_bytes())
    places = gzip.decompress(written[0]).decode()
    assert places == "1\t750\t3000\n2\t0\t1000\nX\t0\t650\n"
    assert written[0] == written[1]


def test_a_family_the_table_lacks_is_refused(tmp_path):
    """A name spelled otherwise would leave its repeats off the list without a word."""
    done = _run(tmp_path, "AluY\nAluZ\n")
    assert done.returncode != 0 and "AluZ" in done.stderr
    assert (
        "X\t" not in gzip.decompress((tmp_path / "list.bed.gz").read_bytes()).decode()
    )


@requires_data
@pytest.mark.parametrize("assay", ["xs1", "xs2"])
def test_a_bundled_list_covers_each_chromosome(assay):
    """X's fragments on a captured repeat would otherwise keep a GC weight where chromosome 1's count
    as 1, and X would move against the others."""
    with gzip.open(AssetManager("hg19").gc_mask(assay), "rt") as listed:
        contigs = {line.split("\t", 1)[0] for line in listed}
    assert contigs == {*map(str, range(1, 23)), "X", "Y"}
