"""Synthetic PON donors: one dense panel donor, and a whole cohort.

The dense donor, extracted the way `extract` and the PON build extract it, is shared by the tests
of what each extraction path writes beside the BED: the GC factor tables
(`test_factor_table_writes.py`) and the record a kept `build-pon` cache carries
(`test_pon_cache_record.py`).

The whole cohort (`make_cohort`, the `whole_cohort` fixture) is four donors a PON with every block
is built from, with nothing stubbed, and the data directory such a build reads in place of the
bundled data: no Git LFS asset is needed.
"""

from __future__ import annotations

import gzip
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

import pytest

from conftest import pin_own_commit

from .runall import SAMPLE
from .synth import (
    DEFAULT_CONTIGS,
    AssetBundle,
    Contig,
    SynthProfile,
    SynthSample,
    make_sample,
)


def dense_panel(directory: Path) -> Tuple[SynthSample, Path]:
    """A panel whose targets hold all but a sliver of the fragments: extraction's off-target tally
    is too small to fit, while the whole BED (on-target fragments included) fits a table.
    """
    profile = SynthProfile(
        "dense", n_fragments=60_000, length_mixture=((167, 2, 1.0),), seed=7
    )
    contigs = (Contig("chr1", 300_000), Contig("chr2", 300_000))
    dense = make_sample(directory / "in", profile, contigs=contigs)
    targets = directory / "targets.bed"
    targets.write_text("chr1\t0\t300000\nchr2\t0\t298500\n")
    return dense, targets


def factor_tables(out: Path, *populations: str) -> List[str]:
    """The names of the factor tables in ``out`` for ``populations``, every format."""
    from krewlyzer.core.gc_assets import FACTOR_KINDS, factor_table_base

    names = {
        f"{factor_table_base(out, SAMPLE, population).name}{ext}"
        for population in populations
        for _, ext in FACTOR_KINDS
    }
    return sorted(p.name for p in out.iterdir() if p.name in names)


def extract(
    sample: SynthSample,
    out: Path,
    targets: Optional[Path],
    *extra: str,
    output_format: str = "parquet",
):
    """`krewlyzer extract` on the sample's BAM, on ``targets`` (None for WGS). Returns the CLI
    result; ``extra`` are more options."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    return CliRunner().invoke(
        app,
        [
            "extract",
            "-i",
            str(sample.bam),
            "-r",
            str(sample.reference),
            "-o",
            str(out),
            "-s",
            SAMPLE,
            "-x",
            str(sample.assets.blacklist),
            *(["-T", str(targets)] if targets is not None else []),
            "-F",
            output_format,
            *extra,
        ],
    )


def build_donor(
    sample: SynthSample,
    out: Path,
    targets: Path,
    *,
    input_path: Optional[Path] = None,
    arms: Optional[Path] = None,
) -> None:
    """`build-pon`'s per-donor path (`process_sample`): extraction (from the BAM unless
    `input_path` is a BED) and its factor tables, every feature off unless `arms` turns FSD on (and
    with it the PON's GC gate). With the sample's synthetic blacklist, as run-all and `extract` are
    given it. ``out`` may already exist and hold an earlier run's files.
    """
    from krewlyzer.core.sample_processor import SampleParams, process_sample
    from krewlyzer.pon.build import CACHE_FORMAT

    out.mkdir(parents=True, exist_ok=True)
    process_sample(
        input_path=input_path or sample.bam,
        output_dir=out,
        sample_name=SAMPLE,
        reference=sample.reference,
        params=SampleParams(
            threads=1, exclude_regions=sample.assets.blacklist, arms_file=arms
        ),
        target_regions=targets,
        enable_fsc=False,
        enable_fsr=False,
        enable_fsd=arms is not None,
        enable_wps=False,
        enable_ocf=False,
        enable_tfbs=False,
        enable_atac=False,
        pon_mode=True,
        output_format=CACHE_FORMAT,  # as build-pon writes them
        compress=False,
        write_motif_files=True,  # as build-pon writes them
    )


# =============================================================================
# A whole cohort
# =============================================================================

#: The cohort's donors: each one's fragment lengths have a dominant 167 +/- 2 bp component, and
#: each has enough fragments to fit a GC factor table, so any three of them back every block.
COHORT = (
    SynthProfile("donor1", 60_000, ((167, 2, 0.85), (140, 15, 0.15)), seed=21),
    SynthProfile("donor2", 55_000, ((167, 2, 0.80), (150, 20, 0.20)), seed=22),
    SynthProfile("donor3", 50_000, ((167, 2, 0.75), (190, 25, 0.25)), seed=23),
    SynthProfile("donor4", 45_000, ((167, 2, 0.70), (130, 20, 0.30)), seed=24),
)

#: A donor too sparse to fit any GC factor table.
SPARSE = SynthProfile("sparse", 2_000, ((167, 2, 1.0),), seed=25)

#: Ten 10 kb target blocks per contig, clear of the synthetic blacklist (chr1:145-155 kb).
TARGET_BLOCKS = tuple(
    (c.name, start, start + 10_000)
    for c in DEFAULT_CONTIGS
    for start in range(10_000, 290_000, 30_000)
)

#: The genome the cohort's data directory stands in for, and its folder there.
GENOME, GENOME_DIR = "hg19", "GRCh37"


@dataclass(frozen=True)
class Cohort:
    """A whole synthetic cohort, for a panel build, or a WGS one when ``targets`` is None.

    ``beds`` are the four BAM donors as `extract` leaves them, with the build's read filters and
    blacklist, on the cohort's targets in panel mode. ``data_dir`` is what `KREWLYZER_DATA_DIR`
    names for a build of the cohort: the bundled layout, with only the files such a build reads.
    """

    bams: Tuple[SynthSample, ...]
    sparse: SynthSample
    beds: Tuple[Path, ...]
    data_dir: Path
    reference: Path
    targets: Optional[Path]
    bins: Path
    anchors: Path
    blacklist: Path


def _write_gz(path: Path, lines: Iterable[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.writelines(lines)


def _anchor_lines(contig: Contig, starts: Iterable[int]) -> List[str]:
    """BED6 anchors at ``starts``, alternately TSS and CTCF, each with its own name."""
    lines = []
    for i, start in enumerate(starts):
        name = (
            f"TSS|GENE_{contig.name}_{i}|ENST_{contig.name}_{i}"
            if i % 2 == 0
            else f"CTCF|{contig.name}:{start}"
        )
        lines.append(f"{contig.name}\t{start}\t{start + 1}\t{name}\t.\t+\n")
    return lines


def _write_data_dir(data: Path, assets: AssetBundle, panel: bool) -> None:
    """The files a build of the cohort reads from the bundled data, but its GC reference."""

    def folder(category: str) -> Path:
        return data / category / GENOME_DIR

    # Region-MDS genes: one exon per target block, two blocks per gene.
    _write_gz(
        folder("genes") / "xs2.genes.bed.gz",
        [
            "#chrom\tstart\tend\tgene\tname\ttranscript_id\texon_number\tstrand\t"
            "is_e1\tis_alt_e1\tis_first_captured\n"
        ]
        + [
            f"{chrom}\t{start}\t{end}\tGENE{i // 2:02d}\tGENE{i // 2:02d}_target_{i % 2 + 1:02d}\t"
            f"ENST{i // 2:05d}.1\t{i % 2 + 1}\t+\t{int(i % 2 == 0)}\t0\t{int(i % 2 == 0)}\n"
            for i, (chrom, start, end) in enumerate(TARGET_BLOCKS)
        ],
    )
    _write_gz(
        folder("ChromosomeArms") / f"{GENOME}.arms.bed.gz",
        assets.arms.read_text().splitlines(keepends=True),
    )
    _write_gz(
        folder("WpsBackground") / f"{GENOME}.alu_consensus.bed.gz",
        assets.alu.read_text().splitlines(keepends=True),
    )
    tissues, factors, cancers = (
        ("Tcell", "Liver", "Lung"),
        ("TFA", "TFB", "TFC"),
        ("BRCA", "LUAD", "COAD"),
    )
    _write_gz(
        folder("OpenChromatinRegion") / "7specificTissue.all.OC.bed.gz",
        [
            f"{c.name}\t{start}\t{start + 2_000}\t{tissues[k % 3]}\n"
            for c in DEFAULT_CONTIGS
            for k, start in enumerate(range(2_000, c.length - 4_000, 5_000))
        ],
    )
    _write_gz(
        folder("TFBS")
        / f"Homo_sapiens_meta_clusters_{GENOME}_midpoint_top5k_sorted.bed.gz",
        [
            f"{c.name}\t{start}\t{start + 1}\t{factors[k % 3]}\n"
            for c in DEFAULT_CONTIGS
            for k, start in enumerate(range(2_000, c.length - 2_000, 1_000))
        ],
    )
    _write_gz(
        folder("ATAC") / f"TCGA_ATAC_peak.{GENOME}.bed.gz",
        [
            f"{c.name}\t{start}\t{start + 500}\t{cancers[k % 3]}\t{cancers[k % 3]}_{k}\n"
            for c in DEFAULT_CONTIGS
            for k, start in enumerate(range(2_000, c.length - 2_000, 3_000))
        ],
    )
    if not panel:
        return
    # The panel's own: inside the targets.
    _write_gz(
        folder("WpsAnchors") / "xs2.wps_anchors.bed.gz",
        [
            line
            for c in DEFAULT_CONTIGS
            for line in _anchor_lines(
                c,
                [
                    s + o
                    for chrom, s, _ in TARGET_BLOCKS
                    if chrom == c.name
                    for o in (2_500, 7_500)
                ],
            )
        ],
    )
    _write_gz(
        folder("TFBS") / f"xs2.meta_clusters_{GENOME}.bed.gz",
        [
            f"{chrom}\t{p}\t{p + 1}\t{factors[k % 3]}\n"
            for chrom, start, end in TARGET_BLOCKS
            for k, p in enumerate(range(start + 500, end, 1_000))
        ],
    )
    _write_gz(
        folder("ATAC") / f"xs2.TCGA_ATAC_peak.{GENOME}.bed.gz",
        [
            f"{chrom}\t{p}\t{p + 500}\t{cancers[k % 3]}\t{cancers[k % 3]}_p{k}\n"
            for chrom, start, end in TARGET_BLOCKS
            for k, p in enumerate(range(start + 500, end - 500, 1_500))
        ],
    )


def _invoke(*args) -> None:
    """The krewlyzer CLI on ``args``; fails the test's set-up unless it exits 0."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    result = CliRunner().invoke(app, [str(a) for a in args])
    assert result.exit_code == 0, (args[0], result.output[-3000:])


def make_cohort(directory: Path, mode: str) -> Cohort:
    """The whole cohort in ``directory``, for ``mode`` "panel" or "wgs".

    Its donors' BEDs are extracted as `OWN_COMMIT`, the commit every pinned build runs as, so
    those builds admit them; a build in worker processes (`own_code`) does not.
    """
    if mode not in ("panel", "wgs"):
        raise ValueError(f"mode is panel or wgs, not {mode!r}")
    panel = mode == "panel"
    bams = tuple(make_sample(directory / p.name, p) for p in COHORT)
    sparse = make_sample(directory / SPARSE.name, SPARSE)
    reference, assets = bams[0].reference, bams[0].assets

    targets = None
    if panel:
        targets = directory / "targets.bed"
        targets.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in TARGET_BLOCKS))
    anchors = directory / "anchors.bed"
    anchors.write_text(
        "".join(
            line
            for c in DEFAULT_CONTIGS
            for line in _anchor_lines(c, range(30_000, c.length - 5_000, 25_000))
        )
    )

    data = directory / "data"
    _write_data_dir(data, assets, panel)
    built = directory / "gc_reference"
    _invoke(
        "build-gc-reference",
        reference,
        "-o",
        built,
        "-e",
        assets.blacklist,
        "-n",
        GENOME,
    )
    gc = data / "gc" / GENOME_DIR / f"ref_genome_GC_{GENOME}.parquet"
    gc.parent.mkdir(parents=True)
    shutil.copy(built / gc.name, gc)

    beds = directory / "beds"
    with pytest.MonkeyPatch.context() as mp:
        pin_own_commit(mp)
        mp.setenv("KREWLYZER_DATA_DIR", str(data))
        for donor in bams:
            _invoke(
                "extract",
                "-i",
                donor.bam,
                "-r",
                reference,
                "-o",
                beds,
                "-s",
                donor.profile.name,
                "-x",
                assets.blacklist,
                "--no-require-proper-pair",  # build-pon's default
                *(["-T", targets] if targets is not None else []),
            )
    return Cohort(
        bams=bams,
        sparse=sparse,
        beds=tuple(beds / f"{d.profile.name}.bed.gz" for d in bams),
        data_dir=data,
        reference=reference,
        targets=targets,
        bins=assets.bins,
        anchors=anchors,
        blacklist=assets.blacklist,
    )
