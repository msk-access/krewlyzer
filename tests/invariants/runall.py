"""Drive the real `run-all` over a synthetic sample.

`run_all` is a typer command, so calling it as a function leaves every option
it is not given as a typer `OptionInfo`. That is exactly how run-all's own UXM
call broke: it passed no `threads`, and `OptionInfo > 0` raised `TypeError` on
every run. So this fills in every option from the command's own declared
defaults, and a test overrides only what it is about.
"""

from __future__ import annotations

import dataclasses
import inspect
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, Iterator, Optional, Tuple

import pandas as pd
import pytest
from typer.models import OptionInfo

from krewlyzer.assets import AssetManager
from krewlyzer.core import gene_bed as gene_bed_module
from krewlyzer.wrapper import run_all

from .synth import PANEL_GENE_HEADER, SynthSample

SAMPLE = "S"


def _declared_defaults() -> Dict[str, object]:
    defaults = {}
    for name, param in inspect.signature(run_all).parameters.items():
        if isinstance(param.default, OptionInfo) and param.default.default is not ...:
            defaults[name] = param.default.default
    return defaults


def write_arms(path: Path, sample: SynthSample) -> Path:
    """Arms named the way the validator insists on (`1p`, not `chr1p`)."""
    with open(path, "w") as fh:
        for contig in sample.contigs:
            mid = contig.length // 2
            arm = contig.name.removeprefix("chr")
            fh.write(f"{contig.name}\t0\t{mid}\t{arm}p\n")
            fh.write(f"{contig.name}\t{mid}\t{contig.length}\t{arm}q\n")
    return path


def write_vcf(path: Path, n_variants: int = 1) -> Path:
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for i in range(n_variants):
        lines.append(f"chr1\t{1100 + 997 * i}\t.\tA\tT\t.\t.\t.")
    path.write_text("\n".join(lines) + "\n")
    return path


#: A panel whose targets are one 2 kb region of each contig: too few on-target fragments to fit
#: a table, so extraction fits the off-target one only and records why there is no other. The
#: regions are OCF's and TFBS/ATAC's, so every on-target table holds rows.
SPARSE = "sparse-panel"


@contextmanager
def panel_layout(s, layout: str) -> Iterator[Tuple[object, dict]]:
    """``(the sample, run-all's layout options)``, with a panel's assets on the synthetic contigs.

    The bundled xs1 gene BED is hg19 coordinates outside the synthetic contigs: gene FSC counted
    zeros, so a test compared empty tables. It is pointed at a synthetic file here, and so are the
    TFBS and ATAC sites, at the OCF regions:
    a panel's on-target tables hold the sites its targets overlap, and the targets overlap some
    of these and not others, so both tables of each hold rows. The panel's targets are the whole
    of chr1: the 8 x 2 kb ones hold too few fragments for an on-target factor table, the one gene
    FSC corrects with, so it ran uncorrected. `SPARSE` is a panel with too few for that, on
    purpose. One more anchor a contig, inside its first OCF region, which is `SPARSE`'s target:
    the sample's own are out of every such target's reach, so WPS.panel would hold no row there.
    """
    if layout not in ("panel", SPARSE):
        yield s, {}
        return
    folder = s.directory / "panel"
    folder.mkdir(exist_ok=True)
    targets = folder / f"{layout}.targets.bed"
    first = {}
    for line in s.assets.regions.read_text().splitlines():
        chrom, start, end = line.split("\t")[:3]
        first.setdefault(chrom, (int(start), int(end)))
    if layout == SPARSE:
        targets.write_text("".join(f"{c}\t{b}\t{e}\n" for c, (b, e) in first.items()))
    else:
        targets.write_text("chr1\t0\t300000\n")
    genes = folder / "genes.bed"
    rows = [PANEL_GENE_HEADER]
    for exon, line in enumerate(s.assets.targets.read_text().splitlines()):
        chrom, start, end = line.split("\t")[:3]
        e1 = int(exon % 4 == 0)  # four exons a contig, one gene a contig
        rows.append(
            f"{chrom}\t{start}\t{end}\tGENE_{chrom}\texon_{exon}\tENST_{chrom}"
            f"\t{exon % 4 + 1}\t+\t{e1}\t0\t{e1}"
        )
    genes.write_text("\n".join(rows) + "\n")
    anchors = folder / "anchors.bed"
    mid = {c: (b + e) // 2 for c, (b, e) in first.items()}
    anchors.write_text(
        s.assets.anchors.read_text()
        + "".join(f"{c}\t{m}\t{m + 1}\tCTCF\t0\t+\n" for c, m in mid.items())
    )
    regions = s.assets.regions
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(gene_bed_module, "get_bundled_gene_bed", lambda *a, **k: genes)
        mp.setattr(
            AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: genes
        )
        mp.setattr(AssetManager, "tfbs_regions", property(lambda self: regions))
        mp.setattr(AssetManager, "atac_regions", property(lambda self: regions))
        panel = dataclasses.replace(
            s, assets=dataclasses.replace(s.assets, targets=targets, anchors=anchors)
        )
        yield panel, dict(
            skip_target_regions=False,
            target_regions=targets,
            assay="xs1",
            wps_anchors=anchors,
        )


def synth_run_all(sample: SynthSample, output: Path, **overrides) -> Optional[int]:
    """Run run-all into ``output``. Returns the exit code if it exited, else None.

    Parquet, no PON, no on/off-target split and no TFBS/ATAC unless a test asks:
    the bundled panel assets are on hg19 coordinates and the synthetic contigs are
    300 kb, so those stages would only add time. The blacklist is the synthetic one
    (`AssetBundle.blacklist`): the bundled hg19 one covers the whole synthetic chr1.
    """
    import typer

    arms = write_arms(sample.directory / "arms.validated.bed", sample)
    options = _declared_defaults()
    options.update(
        bam_input=sample.bam,
        reference=sample.reference,
        output=output,
        sample_name=SAMPLE,
        bin_input=sample.assets.bins,
        arms_file=arms,
        ocr_file=sample.assets.regions,
        wps_anchors=sample.assets.anchors,
        wps_background=sample.assets.alu,
        exclude_regions=sample.assets.blacklist,
        output_format="parquet",
        skip_pon=True,
        skip_target_regions=True,
        no_tfbs=True,
        no_atac=True,
        threads=1,
    )
    options.update(overrides)
    try:
        run_all(**options)
    except (SystemExit, typer.Exit) as exc:
        return getattr(exc, "code", None) or getattr(exc, "exit_code", None)
    return None


def record(output: Path, sample: str = SAMPLE) -> Dict[str, object]:
    """The sample's metadata row."""
    return pd.read_parquet(output / f"{sample}.metadata.parquet").iloc[0].to_dict()


def outcomes(output: Path, sample: str = SAMPLE) -> Dict[str, tuple]:
    """``{stage: (status, error_class)}`` as the sample's record has them."""
    from krewlyzer.validate.contract import STAGES

    row = record(output, sample)
    found = {}
    for stage in STAGES:
        status = row.get(f"{stage}_status")
        if isinstance(status, str) and status:
            error = row.get(f"{stage}_error")
            found[stage] = (status, error if isinstance(error, str) else "")
    return found


def lfs_pointer(path: Path) -> Path:
    """What a bundled asset is in a clone that skipped `git lfs pull`: text, not gzip.

    The realistic way for an asset-reading stage to fail, and a real failing input rather than a
    patched exception.
    """
    path.write_text(
        "version https://git-lfs.github.com/spec/v1\n"
        "oid sha256:" + "0" * 64 + "\nsize 1024\n"
    )
    return path
