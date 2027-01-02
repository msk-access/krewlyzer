"""A BAM, reference or fragment file that cannot be read is refused with an error, never a crash.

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

Two failures pass that check, because the file is whole. A BAM with a block among its reads that
cannot be decoded: extract, motif, run-all and region-mds skipped those reads and exited 0 with
part of the sample. And a reference cut short beside the index made when it was whole, which
crashed at the first fetch past the cut. The first is now an error when the read is reached; the
second is refused when the reference opens.

The feature commands read the fragment file extract writes, `{sample}.bed.gz`, through one Rust
engine that took any read error for the end of the file, and a BGZF file cut between two blocks
decompresses with no error at all. fsc, fsr, fsd, wps, ocf and region-entropy each counted the
fragments before the damage and wrote their tables for part of the sample, exit 0.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

import krewlyzer
from krewlyzer import _core
from tests.invariants.synth import write_gc_model

from conftest import FIXTURES_DIR, requires_data

_SRC = str(Path(krewlyzer.__file__).resolve().parents[1])
_DEADLINE = 300  # seconds; a crash ends sooner, and a hang must not hold the suite

_EXTRACT_SAMPLE = """
import sys
from pathlib import Path
from krewlyzer.core.sample_processor import extract_sample
extract_sample(Path(sys.argv[1]), Path(sys.argv[2]), output_dir=Path(sys.argv[3]), threads=1)
"""


def _bgzf_blocks(data: bytes) -> list[int]:
    """Where each BGZF block starts."""
    starts, at = [], 0
    while at < len(data):
        assert data[at : at + 4] == b"\x1f\x8b\x08\x04", f"no BGZF block at {at}"
        starts.append(at)
        at += int.from_bytes(data[at + 16 : at + 18], "little") + 1
    return starts


def _copies_of_each_read(src: Path, dst: Path, copies: int) -> None:
    """An indexed, sorted BAM holding `copies` of each read in `src`, each pair renamed."""
    with pysam.AlignmentFile(str(src)) as bam:
        header = bam.header
        reads = list(bam.fetch(until_eof=True))
    with pysam.AlignmentFile(str(dst), "wb", header=header) as out:
        for read in sorted(reads, key=lambda r: (r.reference_id, r.reference_start)):
            for n in range(copies):
                copy = pysam.AlignedSegment.from_dict(read.to_dict(), header)
                copy.query_name = f"{read.query_name}_{n}"
                out.write(copy)
    pysam.index(str(dst))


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
    # Damaged near the end of a BAM of more reads than the commands' compatibility check samples
    # first (10,000), as any real BAM is: only the extraction itself reaches the damage.
    larger = tmp_path / "larger.bam"
    _copies_of_each_read(bam, larger, 4)
    damaged = bytearray(larger.read_bytes())
    late = _bgzf_blocks(damaged)[-4]
    damaged[late : late + 4] = bytes(4)
    broken = {
        # Zero bytes, as `touch` leaves it.
        "zero_byte": b"",
        # Cut inside a BGZF block in the middle of the reads, as an interrupted copy leaves it.
        "cut_short": data[: len(data) // 2],
        # Whole, end-of-file marker and all, with one block of reads htslib cannot read.
        "damaged": bytes(damaged),
    }
    paths = {"intact": bam}
    for name, payload in broken.items():
        path = tmp_path / f"{name}.bam"
        path.write_bytes(payload)
        shutil.copy(f"{larger if name == 'damaged' else bam}.bai", f"{path}.bai")
        paths[name] = path

    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1001\t.\tA\tT\t.\t.\t.\n"
    )
    markers = tmp_path / "markers.bed"
    markers.write_text("1\t1000\t1005\n")

    # Broken references, the cut one beside the intact reference's index.
    empty_ref = tmp_path / "empty.fa"
    empty_ref.write_bytes(b"")
    cut_ref = tmp_path / "cut_ref.fa"
    whole = ref.read_bytes()
    cut_ref.write_bytes(whole[: len(whole) // 2])
    shutil.copy(f"{ref}.fai", f"{cut_ref}.fai")
    refs = {"empty": empty_ref, "cut_short": cut_ref}
    return {"bam": paths, "ref": ref, "refs": refs, "vcf": vcf, "markers": markers}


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


def _a_damaged_bam_fails(tool: str, inputs: dict, tmp_path: Path) -> None:
    bam = inputs["bam"]["damaged"]
    assert _core.check_bam(str(bam)) is None, "whole, so the check passes it"
    out = tmp_path / "out"
    code, text = _run(_command(tool, bam, inputs["ref"], out, inputs))

    assert code > 0, f"{tool} on a damaged BAM: exit {code}, expected an error. {text}"
    assert (
        bam.name in text and "cannot be decoded" in text
    ), f"{tool} did not name the BAM and why: {text[-600:]}"
    # Closed early, a BED of part of the sample still ends as a whole one does.
    left = [path.name for path in out.rglob("*.bed.gz")]
    assert not left, f"{tool} left {left}"


# Each reads the BAM through a Rust loop that skipped a read it could not decode.
@pytest.mark.parametrize("tool", ["extract_sample", "region-mds"])
def test_a_bam_damaged_among_its_reads_is_an_error_not_part_of_a_sample(
    tool, inputs, tmp_path
):
    _a_damaged_bam_fails(tool, inputs, tmp_path)


# These reach the reads only after resolving the genome's assets.
@requires_data
@pytest.mark.parametrize("tool", ["extract", "motif", "run-all"])
def test_a_bam_damaged_among_its_reads_fails_a_command(tool, inputs, tmp_path):
    _a_damaged_bam_fails(tool, inputs, tmp_path)


REF_REASONS = {"empty": "is empty", "cut_short": "is cut short"}


@pytest.mark.parametrize("broken", sorted(REF_REASONS))
def test_an_unreadable_reference_is_an_error_not_a_crash(broken, inputs, tmp_path):
    """The crash itself: a zero-byte reference segfaulted extract_sample (exit 139), and so
    did one cut short beside its index, at the first fetch past the cut."""
    ref = inputs["refs"][broken]
    command = _command(
        "extract_sample", inputs["bam"]["intact"], ref, tmp_path / "out", inputs
    )
    code, text = _run(command)

    assert code > 0, f"exit {code}, expected an error: {text[-600:]}"
    assert ref.name in text and REF_REASONS[broken] in text, text[-600:]


# extract, motif and run-all reach the reference only after resolving the genome's assets.
@requires_data
@pytest.mark.parametrize("broken", sorted(REF_REASONS))
@pytest.mark.parametrize("tool", ["extract", "motif", "run-all"])
def test_an_unreadable_reference_does_not_crash_a_command(
    tool, broken, inputs, tmp_path
):
    ref = inputs["refs"][broken]
    out = tmp_path / "out"
    code, text = _run(_command(tool, inputs["bam"]["intact"], ref, out, inputs))

    assert code > 0, f"{tool}: exit {code}, expected an error: {text[-600:]}"
    assert ref.name in text and REF_REASONS[broken] in text, text[-600:]


FRAGMENT_TOOLS = ["fsc", "fsr", "fsd", "wps", "ocf", "region-entropy"]
BGZF_REASONS = {
    # Cut between two blocks, as a write stopped there leaves it: every block it holds decodes.
    "cut_short": "is cut short",
    # Whole, end-of-file marker and all, with one block in the middle that cannot be decoded.
    "damaged": "cannot be read past",
}


def _named_with_why(output: str, path: Path, reason: str) -> bool:
    """Whether the output says why `path` could not be read, naming it by its name alone: its
    folders are named for the sample."""
    return (
        re.search(rf"(?<!/){re.escape(path.name)}:? {re.escape(reason)}", output)
        is not None
    )


def _errors(output: str) -> str:
    """The ERROR-level messages in a command's output, without its other log lines: logged
    (`ERROR message`), or printed by a command refusing an input before any work
    (`ERROR: message`)."""
    return " ".join(
        re.findall(r"\bERROR:? (.*?)(?= (?:DEBUG|INFO|WARNING|ERROR):? |$)", output)
    )


def _broken_bgzf(text: Path, suffix: str) -> dict:
    """`text` bgzipped, in the two broken copies `BGZF_REASONS` names, beside it."""
    whole = text.with_suffix(text.suffix + ".gz")
    pysam.tabix_compress(str(text), str(whole))
    data = whole.read_bytes()
    starts = _bgzf_blocks(data)
    assert len(starts) > 3, "too few blocks to damage one in the middle"
    middle = starts[len(starts) // 2]
    damaged = bytearray(data)
    damaged[middle : middle + 4] = bytes(4)
    paths = {}
    for name, payload in {
        "cut_short": data[:middle],
        "damaged": bytes(damaged),
    }.items():
        paths[name] = text.parent / f"{name}{suffix}"
        paths[name].write_bytes(payload)
    return paths


@pytest.fixture
def fragment_files(tmp_path):
    """Broken copies of a fragment file in extract's format, one that spans several BGZF blocks."""
    text = tmp_path / "fragments.bed"
    with text.open("w") as fh:
        for i in range(20_000):
            start = 1_000_000 + i * 100
            fh.write(f"chr1\t{start}\t{start + 167}\t0.4{i % 10}00\t{59 + i % 10}\t0\n")
    return _broken_bgzf(text, ".bed.gz")


@requires_data
@pytest.mark.parametrize("broken", sorted(BGZF_REASONS))
@pytest.mark.parametrize("tool", FRAGMENT_TOOLS)
def test_a_fragment_file_read_short_fails_a_command_and_writes_no_table(
    tool, broken, fragment_files, tmp_path
):
    bed = fragment_files[broken]
    out = tmp_path / "out"
    cli = ["-m", "krewlyzer.cli", tool, "-i", str(bed), "-o", str(out), "-s", "S"]
    code, text = _run(cli)

    assert code > 0, f"{tool} on a {broken} fragment file: exit {code}. {text[-600:]}"
    assert _named_with_why(
        text, bed, BGZF_REASONS[broken]
    ), f"{tool} did not name the fragment file and why: {text[-600:]}"
    written = sorted(p.name for p in out.rglob("*") if p.is_file())
    assert not written, f"{tool} wrote {written} from part of the sample"


@pytest.mark.parametrize("broken", sorted(BGZF_REASONS))
def test_a_variant_file_read_short_fails_mfsd(broken, inputs, tmp_path):
    """A `.vcf.gz` from bgzip, cut between two blocks or damaged in one: mfsd read the variants
    before the cut and scored part of the sample's mutations, exit 0, and reported damage further
    in without naming the file."""
    text = tmp_path / "variants.vcf"
    with text.open("w") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        )
        for i in range(20_000):
            fh.write(f"1\t{1_001 + i * 90}\t.\tA\tT\t.\t.\t.\n")
    vcf = _broken_bgzf(text, ".vcf.gz")[broken]
    out = tmp_path / "out"
    cli = [
        "-m",
        "krewlyzer.cli",
        "mfsd",
        "-i",
        str(inputs["bam"]["intact"]),
        "-V",
        str(vcf),
    ]
    code, output = _run(cli + ["-o", str(out)])

    assert code > 0, f"mfsd on a {broken} variant file: exit {code}. {output[-600:]}"
    assert _named_with_why(
        output, vcf, BGZF_REASONS[broken]
    ), f"mfsd did not name the variant file and why: {output[-600:]}"
    written = sorted(p.name for p in (tmp_path / "out").rglob("*") if p.is_file())
    assert not written, f"mfsd wrote {written} from part of the variants"


@requires_data
@pytest.mark.parametrize(
    "route",
    ["wps_targets", "gc_reference_exclude", "mfsd_model"],
)
def test_a_side_input_cut_short_is_named_with_why(
    route, inputs, fragment_files, tmp_path
):
    """A region file or GC model a command reads beside its main input, cut short. Each of
    these wrapped the reader's error in its own, which gave the file's full path, whose folders
    are named for the sample, and dropped why: `wps -T` said only that it failed to open it.
    """
    side = tmp_path / "side"
    side.mkdir()
    text = side / "regions.txt"
    with text.open(
        "w"
    ) as fh:  # Refused when opened, so the rows' shape does not matter.
        for i in range(20_000):
            fh.write(f"1\t{1_000 + i * 90}\t{1_080 + i * 90}\n")
    if route == "mfsd_model":
        cut = write_gc_model(side / "cut.gc_model.parquet")
        cut.write_bytes(cut.read_bytes()[:1000])
    else:
        cut = _broken_bgzf(text, ".regions.bed.gz")["cut_short"]
    out = tmp_path / "out"
    ref = str(inputs["ref"])
    cli = (
        ["-m", "krewlyzer.cli"]
        + {
            # The whole fragment file the fixture cut its broken copies from.
            "wps_targets": [
                "wps",
                "-i",
                str(tmp_path / "fragments.bed.gz"),
                "-T",
                str(cut),
            ],
            "gc_reference_exclude": ["build-gc-reference", ref, "-e", str(cut)],
            "mfsd_model": [
                "mfsd",
                "-i",
                str(inputs["bam"]["intact"]),
                "-V",
                str(inputs["vcf"]),
                "-g",
                ref,
                "--gc-model",
                str(cut),
            ],
        }[route]
        + ["-o", str(out)]
    )
    code, output = _run(cli)
    errors = _errors(output)

    assert code > 0, f"{route}: exit {code}. {output[-600:]}"
    why = "not a readable Parquet file" if route == "mfsd_model" else "is cut short"
    assert _named_with_why(errors, cut, why), errors or output[-800:]
    assert (
        str(cut) not in errors
    ), f"{route}: the error gives the file's folders: {errors}"
