"""Drive the real `build-pon` CLI over a synthetic sample, or over the whole synthetic cohort.

`synth_build_pon` builds from one synthetic sample. No GC factor can be fitted for its genome, so a
build stops at the first donor's missing GC factor table -- after extraction has written the
donor's BED into `--keep-sample-outputs`. Extraction starts only once the bundled GC reference is
found, so a test that reads that BED is `requires_data`. Tests of it are about what extraction
applied, so they read that BED and not the exit code, unless the build is refused before
extraction.

`cohort_build_pon` builds from the whole cohort (`pon_donor.make_cohort`), with nothing stubbed: a
PON with every block, from the cohort's own data directory and no Git LFS asset.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from typer.testing import CliRunner

from krewlyzer._core import Blacklist
from krewlyzer.cli import app

from .pon_donor import Cohort
from .synth import SynthSample


def _build_pon(
    workdir: Path, inputs: Sequence[Path], settings: Sequence, extra, keep: bool
):
    """`build-pon` on ``inputs`` with ``settings`` and then ``extra``, writing ``workdir /
    "pon.parquet"`` and keeping the sample outputs in ``workdir / "kept"`` unless ``keep`` is
    False. Returns the CLI result."""
    workdir.mkdir(parents=True, exist_ok=True)
    sample_list = workdir / "samples.txt"
    sample_list.write_text("".join(f"{d}\n" for d in inputs))
    args = [
        "build-pon",
        sample_list,
        "--assay",
        "xs2",
        "--output",
        workdir / "pon.parquet",
        *settings,
        *(["--keep-sample-outputs", workdir / "kept"] if keep else []),
        "--threads",
        1,
        *extra,
    ]
    return CliRunner().invoke(app, [str(a) for a in args])


def synth_build_pon(
    sample: SynthSample,
    workdir: Path,
    *extra,
    donors: Sequence[Path] = (),
    bam: bool = True,
    targets: Optional[Path] = None,
    keep: bool = True,
):
    """`build-pon` on the sample's BAM unless ``bam`` is False, and any further ``donors``, on
    ``targets`` (None for WGS), with the synthetic bins and anchors, keeping the sample outputs in
    ``workdir / "kept"`` unless ``keep`` is False."""
    inputs = ((sample.bam,) if bam else ()) + tuple(donors)
    settings = [
        "--reference",
        sample.reference,
        *(
            ["--target-regions", targets]
            if targets is not None
            else ["--skip-target-regions"]
        ),
        "--bin-file",
        sample.assets.bins,
        "--wps-anchors",
        sample.assets.anchors,
    ]
    return _build_pon(workdir, inputs, settings, extra, keep)


def cohort_build_pon(
    cohort: Cohort,
    workdir: Path,
    *extra,
    inputs: Optional[Sequence[Path]] = None,
    keep: bool = True,
):
    """`build-pon` on ``inputs``, the cohort's four BAMs unless given, with the cohort's reference,
    targets (none in WGS), bins, anchors and blacklist, keeping the sample outputs in ``workdir /
    "kept"`` unless ``keep`` is False. Run it under `cohort_env`, which points the build at the
    cohort's data directory."""
    if inputs is None:
        inputs = [donor.bam for donor in cohort.bams]
    settings = [
        "--reference",
        cohort.reference,
        *(
            ["--target-regions", cohort.targets]
            if cohort.targets is not None
            else ["--skip-target-regions"]
        ),
        "--bin-file",
        cohort.bins,
        "--wps-anchors",
        cohort.anchors,
        "--exclude-regions",
        cohort.blacklist,
    ]
    return _build_pon(workdir, inputs, settings, extra, keep)


def kept_bed(sample: SynthSample, workdir: Path) -> Path:
    return workdir / "kept" / sample.bam.stem / f"{sample.bam.stem}.bed.gz"


def fragments(bed: Path) -> List[Tuple[str, int, int]]:
    with gzip.open(bed, "rt") as fh:
        rows = [line.split("\t") for line in fh if line.strip()]
    return [(r[0], int(r[1]), int(r[2])) for r in rows]


#: The read filters build-pon extracts its BAM donors with, where they differ from
#: `extract_sample`'s defaults: it requires proper pairs only with `--require-proper-pair`.
BUILD_PON_FILTERS = {"require_proper_pair": False}


def bed_donor(
    sample: SynthSample, folder: Path, blacklist, *, record: bool = True, **filters
) -> Path:
    """A donor BED as `extract` leaves it: `{name}.bed.gz` beside its record, extracted with
    the file ``blacklist`` (None for none) and the read filters build-pon extracts with, or ``filters``.

    Its record says extraction fitted an off-target GC factor table, as a fitted extraction's
    does. The synthetic genome fits none, so none is beside it: the build judges a BED donor's
    record before it reads any donor, and only the record is read then.
    """
    from krewlyzer.core.gc_assets import GcFactorsChoice, factor_table_path
    from krewlyzer.core.output_provenance import gc_fields
    from krewlyzer.core.sample_processor import extract_sample, write_extraction_outputs

    result = extract_sample(
        sample.bam,
        sample.reference,
        threads=1,
        blacklist=None if blacklist is None else Blacklist.read(blacklist),
        write_bed=True,
        output_dir=folder,
        sample_name="BEDDONOR",
        **{**BUILD_PON_FILTERS, **filters},
    )
    write_extraction_outputs(result, folder, compute_gc_factors=False)
    fitted = GcFactorsChoice(factor_table_path(folder, "BEDDONOR", "off_target"), "tsv")
    edit_record(
        folder / "BEDDONOR.bed.gz",
        gc_correction_computed=True,
        **gc_fields(
            {
                "off_target": fitted,
                "on_target": GcFactorsChoice(None, "none", "not panel mode"),
            }
        ),
    )
    if not record:
        for written in folder.glob("BEDDONOR.metadata.*"):
            written.unlink()
    return folder / "BEDDONOR.bed.gz"


def edit_record(bed: Path, drop: Sequence[str] = (), **columns) -> None:
    """Remove ``drop`` from the record `bed_donor` wrote beside ``bed``, and set ``columns``."""
    import pandas as pd

    path = bed.parent / "BEDDONOR.metadata.tsv"
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    frame = frame.drop(columns=list(drop))
    for column, value in columns.items():
        frame[column] = value
    frame.to_csv(path, sep="\t", index=False)


def build_with_a_bed_donor(
    sample: SynthSample, tmp_path: Path, bed: Path, caplog, *extra
):
    """`build-pon` in ``tmp_path / "build"`` on the sample's BAM and the donor ``bed``, with the
    sample's blacklist. Returns the CLI result and the build's log."""
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = synth_build_pon(
            sample,
            tmp_path / "build",
            "--exclude-regions",
            sample.assets.blacklist,
            *extra,
            donors=[bed],
        )
    return result, caplog.text
