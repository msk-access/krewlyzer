"""Drive the real `build-pon` CLI over a synthetic sample, extracting from its BAM.

The synthetic genome has no GC reference, so a build stops at the first donor's missing GC
factor table -- after extraction has written the donor's BED into `--keep-sample-outputs`. Tests
here are about what extraction applied, so they read that BED and not the exit code, unless the
build is refused before extraction.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import List, Sequence, Tuple

from typer.testing import CliRunner

from krewlyzer.cli import app

from .synth import SynthSample


def synth_build_pon(
    sample: SynthSample, workdir: Path, *extra, donors: Sequence[Path] = ()
):
    """`build-pon` on the sample's BAM, and any further ``donors``, as WGS, with the synthetic
    bins and anchors."""
    workdir.mkdir(parents=True, exist_ok=True)
    sample_list = workdir / "samples.txt"
    sample_list.write_text("".join(f"{d}\n" for d in (sample.bam, *donors)))
    args = [
        "build-pon",
        sample_list,
        "--assay",
        "xs2",
        "--reference",
        sample.reference,
        "--output",
        workdir / "pon.parquet",
        "--skip-target-regions",
        "--bin-file",
        sample.assets.bins,
        "--wps-anchors",
        sample.assets.anchors,
        "--keep-sample-outputs",
        workdir / "kept",
        "--threads",
        1,
        *extra,
    ]
    return CliRunner().invoke(app, [str(a) for a in args])


def kept_bed(sample: SynthSample, workdir: Path) -> Path:
    return workdir / "kept" / sample.bam.stem / f"{sample.bam.stem}.bed.gz"


def fragments(bed: Path) -> List[Tuple[str, int, int]]:
    with gzip.open(bed, "rt") as fh:
        rows = [line.split("\t") for line in fh if line.strip()]
    return [(r[0], int(r[1]), int(r[2])) for r in rows]
