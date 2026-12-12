"""Drive the real `build-pon` CLI over a synthetic sample, extracting from its BAM.

No GC factor can be fitted for the synthetic genome, so a build stops at the first donor's missing
GC factor table -- after extraction has written the donor's BED into `--keep-sample-outputs`.
Extraction starts only once the bundled GC reference is found, so a test that reads that BED is
`requires_data`. Tests here are about what extraction applied, so they read that BED and not the
exit code, unless the build is refused before extraction.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from typer.testing import CliRunner

from krewlyzer.cli import app

from .synth import SynthSample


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
    workdir.mkdir(parents=True, exist_ok=True)
    sample_list = workdir / "samples.txt"
    inputs = ((sample.bam,) if bam else ()) + tuple(donors)
    sample_list.write_text("".join(f"{d}\n" for d in inputs))
    args = [
        "build-pon",
        sample_list,
        "--assay",
        "xs2",
        "--reference",
        sample.reference,
        "--output",
        workdir / "pon.parquet",
        *(
            ["--target-regions", targets]
            if targets is not None
            else ["--skip-target-regions"]
        ),
        "--bin-file",
        sample.assets.bins,
        "--wps-anchors",
        sample.assets.anchors,
        *(["--keep-sample-outputs", workdir / "kept"] if keep else []),
        "--threads",
        1,
        *extra,
    ]
    return CliRunner().invoke(app, [str(a) for a in args])


def past_the_model(monkeypatch) -> List:
    """Let an in-process build of synthetic donors go past its model, and return the models it
    would have written.

    No PON of synthetic donors is whole: their fragments reach no gene of the assay, so a donor's
    Region-MDS table has no rows and that baseline cannot be built, and one donor backs no entry of
    a block that needs three (`IncompletePonError`). A test of what the build does with its donors
    gets past both: the Region-MDS baseline is not built, and the model is kept here instead of
    being checked and written. `monkeypatch.undo()` restores both.
    """
    from krewlyzer.pon import build

    models: List = []
    monkeypatch.setattr(build, "_compute_region_mds_baseline", lambda paths: None)
    monkeypatch.setattr(
        build,
        "_save_pon_model",
        lambda model, output, expected=(): models.append(model),
    )
    return models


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
    ``blacklist`` (None for none) and the read filters build-pon extracts with, or ``filters``.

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
        exclude_regions=blacklist,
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
