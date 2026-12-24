#!/usr/bin/env python3
"""Build the bundled capture targets of an assay from its committed probe lists.

A fragment is on-target when it shares a base with a target, so the targets have to be what
was captured: the probes, not the regions the panel was designed to cover. The probe lists are
in ``src/krewlyzer/data/targets/GRCh37/sources/``: the rows of the assay's Picard interval
lists (contig, first base, last base, strand, name; 1-based, both ends included).

Every probe becomes one 3-column BED row, padded by ``PAD`` bases on each side. XS1 has 4
fingerprint probes that are zero-length in the source; the padding makes them 2 bases.

Usage: python scripts/build_targets.py --assay xs1
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import List, Sequence, Tuple

TARGETS = Path(__file__).resolve().parents[1] / "src/krewlyzer/data/targets/GRCh37"

#: The probe lists each assay's targets are built from.
SOURCES = {
    "xs1": [
        TARGETS / "sources/xs1.probe-A.intervals.tsv",
        TARGETS / "sources/xs1.probe-B.intervals.tsv",
    ],
    "xs2": [TARGETS / "sources/xs2.probes.intervals.tsv"],
}

#: Bases added to each side of a probe.
PAD = 1

_CONTIGS = [*map(str, range(1, 23)), "X", "Y"]


def build_targets(sources: Sequence[Path], out: Path, pad: int = PAD) -> int:
    """Write the probes of every list as padded BED rows, in genome order; return how many.

    A probe listed twice is written twice. The gzip header carries no time, so a rebuild
    from the same lists with the same Python gives the same bytes.
    """
    rows: List[Tuple[int, int, int]] = []
    for source in sources:
        for number, line in enumerate(source.read_text().splitlines(), start=1):
            contig, first, last, *_ = line.split("\t")
            start, end = int(first) - 1, int(last)
            if end < start:
                raise ValueError(
                    f"{source.name}, line {number}: the probe ends before it starts"
                )
            rows.append((_CONTIGS.index(contig), max(0, start - pad), end + pad))
    bed = "".join(f"{_CONTIGS[c]}\t{start}\t{end}\n" for c, start, end in sorted(rows))
    out.write_bytes(gzip.compress(bed.encode(), mtime=0))
    return len(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--assay", required=True, choices=sorted(SOURCES))
    assay = parser.parse_args().assay
    out = TARGETS / f"{assay}.targets.bed.gz"
    print(f"{out.name}: {build_targets(SOURCES[assay], out)} probes")


if __name__ == "__main__":
    main()
