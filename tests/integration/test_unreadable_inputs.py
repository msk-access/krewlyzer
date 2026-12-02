"""A BAM or reference that htslib cannot read is refused with an error, never a crash.

Every case runs in a child process with a deadline, because the defect was a segfault: a
zero-byte reference FASTA killed `extract_sample` (exit 139), and with it extract, motif and
run-all. rust-htslib's `faidx::Reader::from_path` returns `Ok` around the NULL that htslib's
`fai_load` gives for a file it cannot index, and the first call on that handle dereferences it.

The BAM side did not crash on an empty file -- rust-htslib refuses an empty one -- but it said
only "unable to open", after the output folder was made. A BAM cut short was worse: extract,
motif, run-all, mfsd and region-mds read it up to the cut and exited 0, featurising part of a
sample as if it were all of it (uxm failed only on a marker past the cut). Each command now
refuses such a BAM before it writes anything, through `_core.check_bam`, the same check every BAM
open in the Rust core makes (`rust/src/inputs.rs`).
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import krewlyzer
from krewlyzer import _core

from conftest import FIXTURES_DIR, requires_data

_SRC = str(Path(krewlyzer.__file__).resolve().parents[1])
_DEADLINE = 300  # seconds; a crash ends sooner, and a hang must not hold the suite

_EXTRACT_SAMPLE = """
import sys
from pathlib import Path
from krewlyzer.core.sample_processor import extract_sample
extract_sample(Path(sys.argv[1]), Path(sys.argv[2]), output_dir=Path(sys.argv[3]), threads=1)
"""


def _run(args: list[str]) -> tuple[int, str]:
    """Run ``python *args`` in a child; return its exit code and its output, unwrapped."""
    env = {**os.environ, "PYTHONPATH": _SRC, "COLUMNS": "1000", "NO_COLOR": "1"}
    done = subprocess.run(
        [sys.executable, *args],
        env=env,
        capture_output=True,
        text=True,
        timeout=_DEADLINE,
    )
    text = re.sub(r"\x1b\[[0-9;]*m", "", done.stdout + done.stderr)
    return done.returncode, " ".join(text.split())


@pytest.fixture
def inputs(tmp_path):
    """An intact indexed BAM and its reference, and broken copies of the BAM, each with the
    intact BAM's index beside it -- so only the BAM itself is wrong."""
    bam = tmp_path / "intact.bam"
    shutil.copy(FIXTURES_DIR / "test_sample.bam", bam)
    shutil.copy(FIXTURES_DIR / "test_sample.bam.bai", f"{bam}.bai")
    ref = tmp_path / "ref.fa"
    shutil.copy(FIXTURES_DIR / "test_genome.fa", ref)
    shutil.copy(FIXTURES_DIR / "test_genome.fa.fai", f"{ref}.fai")

    data = bam.read_bytes()
    broken = {
        # Zero bytes, as `touch` leaves it.
        "zero_byte": b"",
        # Cut inside a BGZF block in the middle of the reads, as an interrupted copy leaves it.
        "cut_short": data[: len(data) // 2],
    }
    paths = {"intact": bam}
    for name, payload in broken.items():
        path = tmp_path / f"{name}.bam"
        path.write_bytes(payload)
        shutil.copy(f"{bam}.bai", f"{path}.bai")
        paths[name] = path

    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1001\t.\tA\tT\t.\t.\t.\n"
    )
    markers = tmp_path / "markers.bed"
    markers.write_text("1\t1000\t1005\n")
    return {"bam": paths, "ref": ref, "vcf": vcf, "markers": markers}


def _command(tool: str, bam: Path, ref: Path, out: Path, inputs: dict) -> list[str]:
    cli = ["-m", "krewlyzer.cli"]
    if tool == "extract_sample":
        return ["-c", _EXTRACT_SAMPLE, str(bam), str(ref), str(out)]
    if tool in ("extract", "motif", "run-all"):
        return cli + [tool, "-i", str(bam), "-r", str(ref), "-o", str(out)]
    if tool == "mfsd":
        return cli + [tool, "-i", str(bam), "-V", str(inputs["vcf"]), "-o", str(out)]
    if tool == "uxm":
        return cli + [
            tool,
            "-i",
            str(bam),
            "-m",
            str(inputs["markers"]),
            "-o",
            str(out),
        ]
    if tool == "region-mds":
        return cli + [tool, str(bam), str(ref), str(out)]
    raise ValueError(tool)


TOOLS = ["extract_sample", "extract", "motif", "run-all", "mfsd", "uxm", "region-mds"]
REASONS = {"zero_byte": "is empty", "cut_short": "is truncated"}


@pytest.mark.parametrize("broken", sorted(REASONS))
@pytest.mark.parametrize("tool", TOOLS)
def test_an_unreadable_bam_is_refused_before_anything_is_written(
    tool, broken, inputs, tmp_path
):
    out = tmp_path / "out"
    bam = inputs["bam"][broken]
    code, text = _run(_command(tool, bam, inputs["ref"], out, inputs))

    assert (
        code > 0
    ), f"{tool} on a {broken} BAM: exit {code}, expected a refusal. {text}"
    assert (
        bam.name in text and REASONS[broken] in text
    ), f"{tool} did not name the BAM and why: {text[-600:]}"
    assert not out.exists(), f"{tool} wrote {sorted(out.rglob('*'))} before refusing"


def test_an_intact_bam_passes_the_check(inputs):
    """The control: the check refuses what is broken, not every BAM."""
    assert _core.check_bam(str(inputs["bam"]["intact"])) is None


def test_a_zero_byte_reference_is_an_error_not_a_crash(inputs, tmp_path):
    """The crash itself: a zero-byte reference segfaulted extract_sample (exit 139)."""
    empty = tmp_path / "empty.fa"
    empty.write_bytes(b"")
    command = _command(
        "extract_sample", inputs["bam"]["intact"], empty, tmp_path / "out", inputs
    )
    code, text = _run(command)

    assert code > 0, f"exit {code}, expected an error: {text[-600:]}"
    assert "empty.fa" in text and "is empty" in text, text[-600:]


# extract, motif and run-all reach the reference only after resolving the genome's assets.
@requires_data
@pytest.mark.parametrize("tool", ["extract", "motif", "run-all"])
def test_a_zero_byte_reference_does_not_crash_a_command(tool, inputs, tmp_path):
    empty = tmp_path / "empty.fa"
    empty.write_bytes(b"")
    out = tmp_path / "out"
    code, text = _run(_command(tool, inputs["bam"]["intact"], empty, out, inputs))

    assert code > 0, f"{tool}: exit {code}, expected an error: {text[-600:]}"
    assert "empty.fa" in text and "is empty" in text, text[-600:]
