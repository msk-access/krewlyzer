#!/usr/bin/env python3
"""Build the bundled list of the places in a genome where a 100-base read cannot be placed.

A read that matches several places is dropped at extraction, so no fragment is expected there and
the GC model leaves those places out. A base is on the list when no 100 bases that cover it occur
only once in the genome. The tracks are UCSC's:

* hg19 (``crg``): ``wgEncodeCrgMapabilityAlign100mer.bigWig``, which gives at each base 1 over the
  matches of the 100 bases that start there, up to 2 mismatches allowed;
* hg38 (``umap``): ``k100.Unique.Mappability.bb``, the stretches covered by 100 bases that occur
  once, no mismatch allowed. UCSC's copy ends each stretch one base early.

Needs pyBigWig, which krewlyzer itself does not.

Usage: python scripts/build_not_unique.py crg TRACK src/krewlyzer/data/gc/GRCh37/hg19.not_unique.bed.gz
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Callable, Dict, Iterable, Tuple

import numpy as np

#: The read length of both tracks.
READ = 100

#: How much of a contig is read at a time from a track with a value at each base.
_BLOCK = 10_000_000

_CONTIGS = [f"chr{c}" for c in [*range(1, 23), "X", "Y"]]


def _stretches(rows: Iterable[Tuple[int, int]], longer: int) -> np.ndarray:
    """The rows as an array of (start, end), each end moved on by ``longer`` bases."""
    return np.array(list(rows), np.int64).reshape(-1, 2) + [0, longer]


def _crg(rows: Iterable[tuple]) -> np.ndarray:
    return _stretches(((s, e) for s, e, value in rows if value == 1.0), READ - 1)


def _umap(rows: Iterable[tuple]) -> np.ndarray:
    found = _stretches((row[:2] for row in rows), 1)
    # The shortest stretch of a contig is one read, so its length tells where the track ends them.
    if len(found) and (shortest := int(np.diff(found).min())) != READ:
        raise ValueError(
            f"the shortest stretch has {shortest - 1} bases: this track does not end its stretches "
            "one base early"
        )
    return found


#: For each kind of track: its rows on a contig -> the stretches that unique reads cover.
UNIQUE: Dict[str, Callable[[Iterable[tuple]], np.ndarray]] = {
    "crg": _crg,
    "umap": _umap,
}


def not_unique(unique: np.ndarray, length: int) -> Tuple[np.ndarray, np.ndarray]:
    """The starts and ends of what ``unique`` stretches, in any order, leave of a contig."""
    unique = unique[np.argsort(unique[:, 0], kind="stable")]
    starts = np.append(unique[:, 0], length)
    reach = np.append(0, np.maximum.accumulate(unique[:, 1]))
    kept = starts > reach
    return reach[kept], starts[kept]


def main() -> None:
    import pyBigWig

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("kind", choices=sorted(UNIQUE))
    parser.add_argument("track", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()

    track = pyBigWig.open(str(args.track))
    lines, bases = [], 0
    for contig in _CONTIGS:
        length = track.chroms(contig)
        step = _BLOCK if track.isBigWig() else length
        blocks = []
        for start in range(0, length, step):
            end = min(start + step, length)
            rows = (
                track.intervals(contig, start, end)
                if track.isBigWig()
                else track.entries(contig, start, end, withString=False)
            )
            blocks.append(UNIQUE[args.kind](rows or ()))
        starts, ends = not_unique(np.concatenate(blocks), length)
        bases += int((ends - starts).sum())
        lines += [f"{contig}\t{s}\t{e}\n" for s, e in zip(starts, ends)]
    # No time in the gzip header: the same track gives the same bytes.
    args.out.write_bytes(gzip.compress("".join(lines).encode(), mtime=0))
    print(f"{args.out.name}: {len(lines):,} places, {bases / 1e6:.1f} Mb")


if __name__ == "__main__":
    main()
