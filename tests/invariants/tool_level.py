"""Run each tool on the synthetic sample the way tool-level Nextflow mode runs it.

`tool_level/main.nf` runs `extract`, then each tool in its own task. A BED-reading tool's task
holds the BED and extract's GC factor tables, staged as links; `mfsd`, which reads the BAM, is
given those tables by name. The tools get the sample's mode and the format options, and `extract`
and `motif`, which read the BAM, the synthetic blacklist that run-all is given. Shared by the tests that hold tool-level mode to its declarations
(`test_tool_level_outputs.py`) and to run-all (`test_tool_level_matches_runall.py`).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

from typer.testing import CliRunner

import nextflow_modules as nf
from krewlyzer.cli import app

from .runall import SAMPLE, write_arms
from .synth import SynthSample


def run(*args) -> None:
    result = CliRunner().invoke(app, [str(a) for a in args])
    assert (
        result.exit_code == 0
    ), f"krewlyzer {args[0]} failed:\n{result.output[-2000:]}"


def mode_options(s: SynthSample, panel: bool) -> List[str]:
    return ["-T", s.assets.targets, "-A", "xs1"] if panel else ["--skip-target-regions"]


def _stage(extracted: Path, folder: Path) -> None:
    folder.mkdir(parents=True)
    for f in extracted.iterdir():
        if f.name.startswith(f"{SAMPLE}.bed.gz") or "correction_factors" in f.name:
            (folder / f.name).symlink_to(f)


def mfsd_gc_options(extracted: Path) -> List[str]:
    """extract's tables, as the mfsd module passes them: the on-target one by its name, the other
    as the off-target one, the Parquet first."""
    tables = sorted(
        extracted.glob("*.correction_factors*"),
        key=lambda f: not f.name.endswith(".parquet"),
    )
    on = [f for f in tables if ".correction_factors.ontarget." in f.name]
    off = [f for f in tables if ".correction_factors.ontarget." not in f.name]
    return [
        *(["-F", off[0]] if off else []),
        *(["--correction-factors-ontarget", on[0]] if on else []),
    ]


def gc_options(module: str, gc_correct: bool) -> List[str]:
    """What the module passes under `--gc_correct`: read from the module, so a module that drops
    the flag is run here without it, as Nextflow would run it."""
    if gc_correct or "--no-gc-correct" not in nf.script(module):
        return []
    return ["--no-gc-correct"]


def run_extract(
    s: SynthSample,
    folder: Path,
    fmt: List[str],
    panel: bool,
    gc_correct: bool = True,
    fragment_export: bool = False,
) -> Path:
    """`extract` into ``folder``, as tool-level mode's first task runs it. Returns ``folder``."""
    run(
        "extract",
        "-i",
        s.bam,
        "-r",
        s.reference,
        "-o",
        folder,
        "-s",
        SAMPLE,
        "-x",
        s.assets.blacklist,
        *(["--fragment-export"] if fragment_export else []),
        *mode_options(s, panel),
        *fmt,
        *gc_options("extract", gc_correct),
    )
    return folder


def run_bed_tools(
    s: SynthSample,
    extracted: Path,
    root: Path,
    fmt: List[str],
    panel: bool,
    gc_correct: bool = True,
) -> Dict[str, Path]:
    """``{module: the folder its task wrote}`` for each tool that reads the BED in ``extracted``,
    each task holding the BED and its factor tables."""
    mode = mode_options(s, panel)
    arms = write_arms(s.directory / "arms.validated.bed", s)
    bed_tools = {
        "fsc": ["fsc", "-b", s.assets.bins],
        "fsr": ["fsr", "-b", s.assets.bins],
        "fsd": ["fsd", "-a", arms],
        "ocf": ["ocf", "-r", s.assets.regions],
        "wps": ["wps", "--wps-anchors", s.assets.anchors, "-B", s.assets.alu],
        "region_entropy": ["region-entropy"],
    }
    folders = {}
    for module, (command, *args) in bed_tools.items():
        folder = folders[module] = root / module
        _stage(extracted, folder)
        run(
            command,
            "-i",
            folder / f"{SAMPLE}.bed.gz",
            "-o",
            folder,
            "-s",
            SAMPLE,
            *args,
            "--skip-pon",
            *mode,
            *fmt,
            *gc_options(module, gc_correct),
        )
    return folders


def run_tools(
    s: SynthSample,
    root: Path,
    fmt: List[str],
    panel: bool,
    vcf: Path,
    gc_correct: bool = True,
    fragment_export: bool = False,
) -> Dict[str, Path]:
    """``{module: the folder its task wrote}``, extract's included."""
    mode = mode_options(s, panel)
    extracted = run_extract(
        s, root / "extract", fmt, panel, gc_correct, fragment_export
    )
    folders = {"extract": extracted}
    folders.update(run_bed_tools(s, extracted, root, fmt, panel, gc_correct))

    bam_tools = {
        "motif": [
            "motif",
            "-i",
            s.bam,
            "-r",
            s.reference,
            "-x",
            s.assets.blacklist,
            "--skip-pon",
            *mode,
        ],
        "mfsd": [
            "mfsd",
            "-i",
            s.bam,
            "-V",
            vcf,
            "-g",
            s.reference,
            *mfsd_gc_options(folders["extract"]),
            *mode,
        ],
        "uxm": ["uxm", "-i", s.bisulfite_bam],
    }
    for module, args in bam_tools.items():
        folders[module] = root / module
        run(*args, "-o", folders[module], "--sample-name", SAMPLE, *fmt)
    if panel:  # run-all and tool-level run region-MDS only with an assay
        folders["region_mds"] = root / "region_mds"
        # The run's targets, as the tool-level pipeline passes them: they select the fragments
        # it counts. (Its assay flag is `-a`, so not `mode_options`.)
        run(
            "region-mds",
            s.bam,
            s.reference,
            folders["region_mds"],
            "--sample-name",
            SAMPLE,
            "-T",
            s.assets.targets,
            "-a",
            "xs1",
            "--skip-pon",
            *fmt,
        )
    return folders
