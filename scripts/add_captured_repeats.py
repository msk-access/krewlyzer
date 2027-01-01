#!/usr/bin/env python3
"""Add each copy of the repeat families that a panel's probes also capture to its bundled lists.

Off target, a fragment on such a repeat counts as 1, and the GC model is fitted without it. Which
families they are (``captured_families.txt``) was read from the pooled depth of healthy donors. Their
copies come from UCSC's repeat table of the genome (``rmsk.txt.gz``), with 250 bases on either side:
probes pull in the DNA beside a repeat too. A list keeps what it holds, which is also the places of
no family that stand out in depth.

Usage: python scripts/add_captured_repeats.py RMSK src/krewlyzer/data/gc/GRCh37/captured_families.txt \
    src/krewlyzer/data/gc/GRCh37/xs1.gc_mask.bed.gz src/krewlyzer/data/gc/GRCh37/xs2.gc_mask.bed.gz
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

#: The bases beside a captured repeat that are on the list with it.
BESIDE = 250

_CONTIGS = [*map(str, range(1, 23)), "X", "Y"]

Places = Dict[str, List[Tuple[int, int]]]


def copies(rmsk: Path, families: set) -> Places:
    """The places of the table's repeats of these ``families``, with the bases beside them."""
    found: Places = {contig: [] for contig in _CONTIGS}
    seen = set()
    with gzip.open(rmsk, "rt") as rows:
        for row in rows:
            contig, start, end, _, _, name = row.split("\t", 11)[5:11]
            if name in families and contig.removeprefix("chr") in found:
                seen.add(name)
                place = (max(int(start) - BESIDE, 0), int(end) + BESIDE)
                found[contig.removeprefix("chr")].append(place)
    if missing := sorted(families - seen):
        raise SystemExit(f"{rmsk.name} has no repeat called {', '.join(missing)}")
    return found


def joined(places: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """The places in order, those that touch as one."""
    out: List[Tuple[int, int]] = []
    for start, end in sorted(places):
        if out and start <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], end))
        else:
            out.append((start, end))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("rmsk", type=Path)
    parser.add_argument("families", type=Path)
    parser.add_argument("lists", type=Path, nargs="+")
    args = parser.parse_args()

    found = copies(args.rmsk, set(args.families.read_text().split()))
    for path in args.lists:
        places = {contig: list(here) for contig, here in found.items()}
        with gzip.open(path, "rt") as rows:
            for row in rows:
                contig, start, end = row.split("\t")[:3]
                places[contig].append((int(start), int(end)))
        kept = [(c, s, e) for c in _CONTIGS for s, e in joined(places[c])]
        text = "".join(f"{c}\t{s}\t{e}\n" for c, s, e in kept)
        # No time in the gzip header: the same table gives the same bytes.
        path.write_bytes(gzip.compress(text.encode(), mtime=0))
        bases = sum(e - s for _, s, e in kept)
        print(f"{path.name}: {len(kept):,} places, {bases / 1e6:.1f} Mb")


if __name__ == "__main__":
    main()
