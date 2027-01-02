"""
Shared pytest fixtures for krewlyzer test suite.

This file provides common fixtures used across unit, integration, and e2e tests.

DATA AVAILABILITY NOTE:
The entire src/krewlyzer/data/ folder is EXCLUDED from PyPI wheels to keep size <100MB.
Tests that require bundled data files use DATA_AVAILABLE to skip in PyPI installs.
For full test coverage, use: git clone + pip install -e .
"""

import os
import re

import pytest
from pathlib import Path
import pysam
import gzip

# =============================================================================
# Data Availability Detection
# =============================================================================


#: The first bytes of a Git LFS pointer file.
_LFS_POINTER_PREFIX = b"version https://git-lfs"


def is_hydrated(path) -> bool:
    """True when ``path`` is the real file and not an unfetched LFS pointer.

    ``Path.exists()`` is not enough for anything under ``src/krewlyzer/data``.
    A checkout that skipped LFS leaves a ~130-byte text stub at every one of
    those paths, so an existence guard passes and the failure arrives much
    later and much less legibly -- ``Parquet magic bytes not found in footer``
    from inside pyarrow, or ``Not a gzipped file`` from inside a reader.

    That is not hypothetical: CI never saw it while every job fetched LFS, and
    it appeared the moment tier 1 stopped. ``tests/invariants/synth.py`` builds
    its own assets specifically to avoid this, and its docstring states the
    rule -- "a test that silently needs them is a test that silently skips".

    Use this for any guard on a file under ``src/krewlyzer/data``. Guards on
    ``tests/data/fixtures`` do not need it: those are ordinary git blobs.
    """
    p = Path(path)
    if not p.is_file():
        return False
    with p.open("rb") as handle:
        return handle.read(len(_LFS_POINTER_PREFIX)) != _LFS_POINTER_PREFIX


#: A file every bundled-data layout has, used to prove the directory is real.
_SENTINEL_ASSET = Path("genes") / "GRCh37" / "xs1.genes.bed.gz"


def _resolve_data_dir():
    """Where the runtime will actually look for bundled data.

    Mirrors ``AssetManager`` (``src/krewlyzer/assets.py``): ``KREWLYZER_DATA_DIR``
    wins, and only failing that does it fall back to the installed package's
    ``data/``. Kept deliberately in step, because when the two disagree the
    tests skip while the code under test finds its files perfectly well -- which
    is exactly what happened: the wheel excludes ``data/`` to stay under PyPI's
    100 MB limit, so CI's installed package has none, and these tests had never
    run there even once the checkout carried the real assets.
    """
    env_data_dir = os.environ.get("KREWLYZER_DATA_DIR")
    if env_data_dir:
        return Path(env_data_dir).expanduser()
    try:
        import krewlyzer
    except ImportError:
        return None
    return Path(krewlyzer.__file__).parent / "data"


def _check_data_available():
    """True when the bundled data is present *and* actually fetched.

    The old check was ``data_dir.exists() and (data_dir / "genes").exists()``,
    both directories -- and a directory full of unfetched Git LFS pointers
    exists just as happily as a real one. Hence the sentinel file: it is the
    difference between "the layout is there" and "the bytes are there".
    """
    data_dir = _resolve_data_dir()
    if data_dir is None or not data_dir.is_dir():
        return False
    return is_hydrated(data_dir / _SENTINEL_ASSET)


DATA_AVAILABLE = _check_data_available()


# Marker for tests that require bundled data
requires_data = pytest.mark.skipif(
    not DATA_AVAILABLE,
    reason="Bundled data not available (PyPI install). Use git clone + pip install -e .",
)


# =============================================================================
# Asset-integrity tests: demanded, not merely available
# =============================================================================
#
# `requires_data` keys on *presence*, which is right for "can the runtime load
# an asset" but wrong for "is the shipped asset correct". A presence-keyed skip
# means a job where the data silently failed to arrive reports green with the
# checks that matter never having run -- the exact failure mode invariant #1
# describes, one level up: a gate that cannot fail is worse than no gate.
#
# So this marker keys on the caller *asking* for the real assets. A job that
# sets KREWLYZER_FULL_ASSETS=1 and then cannot supply them gets a red test, not
# a skip, because the tests themselves assert the files are present and are not
# LFS pointers (see test_gene_bed_assets.py). Unset, the tests skip, which is
# correct for a run that was never going to have the assets in the first place.
#
# CI sets it in two places: the tier-1 job once the bundled data is in place,
# from the pinned release image and LFS, and hash-verified against the LFS
# pointers, and the tier-2 `full-assets` job, which pulls real LFS and runs on
# any change to the assets, their build scripts, or these tests.
FULL_ASSETS = os.environ.get("KREWLYZER_FULL_ASSETS") == "1"

requires_full_assets = pytest.mark.skipif(
    not FULL_ASSETS,
    reason=(
        "asset-integrity tests run only against the real bundled assets; "
        "set KREWLYZER_FULL_ASSETS=1 (CI does this once the assets are verified)"
    ),
)


# =============================================================================
# The code that made a donor (#99)
# =============================================================================
#
# build-pon admits only donors made by its own commit, from a commit. The process's own code names
# no commit in an install built without one, and is dirty in a tree with uncommitted
# edits, so a test of what a build does with a donor runs as `OWN_COMMIT`, clean, and makes its
# donors as it. krewlyzer is imported inside the fixtures: the quick-checks job loads this file
# without the package installed.


def plain(output: str) -> str:
    """CLI output as one line of text: without the ANSI styling Typer turns on under CI
    (`GITHUB_ACTIONS`), the borders of its error box, or line wrapping."""
    return " ".join(re.sub(r"\x1b\[[0-9;]*m", "", output).replace("│", " ").split())


def own_data_dir(path: Path) -> Path:
    """``path`` as a data folder of a test's own, which `KREWLYZER_DATA_DIR` may name: it carries
    this code's digest of the bundled data, without which it is refused as another version's.
    """
    from krewlyzer.assets import DATA_DIGEST

    path.mkdir(parents=True, exist_ok=True)
    (path / "DIGEST").write_text(DATA_DIGEST + "\n")
    return path


#: The commit every donor of a pinned test is made by, and every build of one runs as.
OWN_COMMIT = "e" * 40


def pin_own_commit(monkeypatch):
    """Make ``monkeypatch`` run what follows as `OWN_COMMIT`, with no uncommitted changes, whatever
    this process's code is. Returns that identity. For a fixture wider than one test, which takes a
    ``pytest.MonkeyPatch.context()``."""
    from krewlyzer import identity

    own = identity.CodeIdentity(OWN_COMMIT, False, "checkout")
    monkeypatch.setattr(identity, "code_identity", lambda: own)
    return own


@pytest.fixture
def one_commit(monkeypatch):
    """Run the test as `OWN_COMMIT`, with no uncommitted changes, whatever this process's code is."""
    return pin_own_commit(monkeypatch)


#: For a test of what only a clean commit's code does: run-all reusing its own earlier work (when
#: that work and this run are one commit's, with no uncommitted changes: `cache_code_reason`), and
#: build-pon, which runs from no other code. The test's runs are `OWN_COMMIT`'s, whatever this
#: tree's code is.
clean_commit = pytest.mark.usefixtures("one_commit")


@pytest.fixture
def dataless_package(tmp_path, monkeypatch) -> Path:
    """A pip install without the data clone: the package has no `data/` folder at all."""
    import krewlyzer.assets as assets_module

    package = tmp_path / "site-packages" / "krewlyzer"
    package.mkdir(parents=True)
    monkeypatch.setattr(assets_module, "__file__", str(package / "assets.py"))
    monkeypatch.delenv("KREWLYZER_DATA_DIR", raising=False)
    return package


@pytest.fixture(scope="session", autouse=True)
def _process_code():
    """This process's `code_identity`, taken once, before the first test sets anything up, and so
    before any pin (`one_commit`, or a cohort's extractions). None without the package: the
    quick-checks job loads this file without it."""
    try:
        from krewlyzer import identity
    except ImportError:
        return None
    return identity.code_identity


@pytest.fixture
def own_code(monkeypatch, _process_code):
    """Run the test as this process's own code, as a build's worker processes do: they record it
    in the donors they make, and no pin reaches them. Skipped unless that code names a commit and
    has no uncommitted changes, since the build refuses donors made by any other."""
    if _process_code is None:
        pytest.skip("krewlyzer is not installed")
    from krewlyzer import identity

    monkeypatch.setattr(identity, "code_identity", _process_code)
    me = _process_code()
    if not me.commit:
        pytest.skip(
            "this package names no commit; install it editable, or build it with "
            "KREWLYZER_BUILD_COMMIT and KREWLYZER_BUILD_DIRTY set"
        )
    if me.dirty:
        pytest.skip(
            "the tree has uncommitted changes, which the donors this test's build makes in "
            "worker processes record, and build-pon refuses; run it from a commit"
        )
    return me


# =============================================================================
# Core File Fixtures
# =============================================================================


@pytest.fixture
def temp_dir(tmp_path):
    """Provide a temporary directory for test outputs."""
    yield tmp_path
    # Cleanup handled by pytest tmp_path


@pytest.fixture
def sample_name():
    """Standard sample name for tests."""
    return "test_sample"


@pytest.fixture
def temp_reference(tmp_path):
    """Create minimal FASTA reference with chr1."""
    ref = tmp_path / "genome.fa"
    seq = "ACGTACGTACGT" * 1000  # 12kb
    ref.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref))
    return ref


@pytest.fixture
def temp_bam(tmp_path):
    """Create minimal valid BAM with a single proper pair."""
    bam = tmp_path / "test.bam"
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 10000, "SN": "chr1"}]}

    with pysam.AlignmentFile(str(bam), "wb", header=header) as outf:
        # Read 1 (R1)
        a = pysam.AlignedSegment()
        a.query_name = "read1"
        a.query_sequence = "A" * 50
        a.flag = 99  # paired, mapped, proper, first
        a.reference_id = 0
        a.reference_start = 100
        a.mapping_quality = 60
        a.cigar = ((0, 50),)
        a.next_reference_id = 0
        a.next_reference_start = 200
        a.template_length = 150
        outf.write(a)

        # Read 2 (R2)
        b = pysam.AlignedSegment()
        b.query_name = "read1"
        b.query_sequence = "T" * 50
        b.flag = 147  # paired, mapped, proper, second
        b.reference_id = 0
        b.reference_start = 200
        b.mapping_quality = 60
        b.cigar = ((0, 50),)
        b.next_reference_id = 0
        b.next_reference_start = 100
        b.template_length = -150
        outf.write(b)

    pysam.index(str(bam))
    return bam


@pytest.fixture
def temp_bedgz(tmp_path):
    """Create minimal BED.gz with a few fragments."""
    bed = tmp_path / "test.bed.gz"

    fragments = [
        ("chr1", 100, 250, 0.45),  # 150bp
        ("chr1", 500, 660, 0.50),  # 160bp
        ("chr1", 1000, 1170, 0.48),  # 170bp
    ]

    with gzip.open(bed, "wt") as f:
        for chrom, start, end, gc in fragments:
            counted = round(gc * (end - start - 20))
            f.write(f"{chrom}\t{start}\t{end}\t{gc:.4f}\t{counted}\t0\n")

    pysam.tabix_index(str(bed), preset="bed", force=True)
    return bed


# =============================================================================
# Resource File Fixtures
# =============================================================================


@pytest.fixture
def temp_bins(tmp_path):
    """Create bins file for FSC testing."""
    bins = tmp_path / "bins.bed"
    bins.write_text("chr1\t0\t5000\tBin1\n")
    return bins


@pytest.fixture
def temp_arms(tmp_path):
    """Create arms file for FSD testing."""
    arms = tmp_path / "arms.bed"
    arms.write_text("chr1\t0\t10000\t1p\n")
    return arms


@pytest.fixture
def temp_transcripts(tmp_path):
    """Create transcript annotation for WPS testing."""
    tsv = tmp_path / "transcripts.tsv"
    tsv.write_text("Gene1\tchr1\t1000\t2000\t+\n")
    return tsv


@pytest.fixture
def temp_ocr(tmp_path):
    """Create OCR file for OCF testing."""
    ocr = tmp_path / "ocr.bed"
    ocr.write_text("chr1\t100\t200\tTissueA\n")
    return ocr


@pytest.fixture
def temp_markers(tmp_path):
    """Create markers file for UXM testing."""
    markers = tmp_path / "markers.bed"
    markers.write_text("chr1\t1000\t1005\n")
    return markers


@pytest.fixture
def temp_vcf(tmp_path):
    """Create VCF file for mFSD testing."""
    vcf = tmp_path / "variants.vcf"
    vcf.write_text("""##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t1001\t.\tA\tT\t.\tPASS\t.
""")
    return vcf


# =============================================================================
# Complex Fixtures (Multiple Files)
# =============================================================================


@pytest.fixture
def full_test_data(
    tmp_path, temp_bam, temp_reference, temp_bins, temp_arms, temp_transcripts, temp_ocr
):
    """Bundle of all resource files needed for run-all testing."""
    return {
        "bam": temp_bam,
        "reference": temp_reference,
        "bins": temp_bins,
        "arms": temp_arms,
        "transcripts": temp_transcripts,
        "ocr": temp_ocr,
        "output_dir": tmp_path / "output",
    }


# =============================================================================
# Mock BAM Creators (for specific test scenarios)
# =============================================================================


def create_mock_bam_with_reads(path, reads_config):
    """
    Create BAM with configurable reads.

    Args:
        path: Path to write BAM
        reads_config: list of dicts with:
            - query_name: str
            - query_sequence: str
            - reference_start: int (0-based)
            - template_length: int
            - mapping_quality: int (default 60)
            - flag: int (default 99 for R1)
    """
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 10000, "SN": "chr1"}]}

    with pysam.AlignmentFile(str(path), "wb", header=header) as outf:
        for read in reads_config:
            a = pysam.AlignedSegment()
            a.query_name = read.get("query_name", "read1")
            a.query_sequence = read.get("query_sequence", "A" * 50)
            a.flag = read.get("flag", 99)
            a.reference_id = 0
            a.reference_start = read.get("reference_start", 100)
            a.mapping_quality = read.get("mapping_quality", 60)
            a.cigar = ((0, len(a.query_sequence)),)
            a.next_reference_id = 0
            a.next_reference_start = read.get("mate_start", 200)
            a.template_length = read.get("template_length", 150)

            # Optional tags
            if "xm_tag" in read:
                a.set_tag("XM", read["xm_tag"])

            outf.write(a)

    pysam.index(str(path))
    return path


# =============================================================================
# Real Test Fixtures (from actual data)
# =============================================================================

FIXTURES_DIR = Path(__file__).parent / "data" / "fixtures"


@pytest.fixture
def real_bam():
    """Real BAM file subset (3142 reads on 1:1-2000000; its header names only that 2Mb contig, as the
    fixture reference does)."""
    bam = FIXTURES_DIR / "test_sample.bam"
    if bam.exists():
        return bam
    pytest.skip("Real BAM fixture not available")


@pytest.fixture
def real_reference():
    """Real FASTA reference (2Mb chr1)."""
    ref = FIXTURES_DIR / "test_genome.fa"
    if ref.exists():
        return ref
    pytest.skip("Real reference fixture not available")


@pytest.fixture
def real_bins():
    """Real bins file (20 x 100kb bins on chr1)."""
    bins = FIXTURES_DIR / "test_bins.bed"
    if bins.exists():
        return bins
    pytest.skip("Real bins fixture not available")


@pytest.fixture
def real_arms():
    """Real arms file (chr1p, chr1q)."""
    arms = FIXTURES_DIR / "test_arms.bed"
    if arms.exists():
        return arms
    pytest.skip("Real arms fixture not available")


@pytest.fixture
def real_transcripts():
    """Real transcripts file (3 test genes)."""
    tsv = FIXTURES_DIR / "test_transcripts.tsv"
    if tsv.exists():
        return tsv
    pytest.skip("Real transcripts fixture not available")


@pytest.fixture
def real_pon():
    """Real PON model (msk-access-v1)."""
    pon = FIXTURES_DIR / "test.pon.parquet"
    if pon.exists():
        return pon
    pytest.skip("Real PON fixture not available")


# =============================================================================
# Stale extension warning
# =============================================================================
#
# `src/krewlyzer/_core*.so` is gitignored and built by `maturin develop`. Python
# imports whatever was built last, so after any rust/src/ change this suite is
# testing the PREVIOUS binary -- it passes, and proves nothing about the code you
# just wrote. `cargo test` reads the source directly, which is why the two can
# disagree and why Python passing is the weaker signal.
#
# CLAUDE.md and AGENTS.md both state this, and prose cannot enforce it. This is
# in conftest rather than a per-tool hook deliberately: it fires for a human, for
# CI, and for any agent, which a Claude-only hook would not.
#
# A WARNING, never a failure. The comparison is mtime-based, and `git checkout`
# rewrites mtimes without changing content, so a branch switch produces a
# false positive. A gate that cries wolf gets ignored -- which is precisely the
# failure it exists to prevent.


def pytest_sessionstart(session):  # noqa: ARG001 -- pytest requires the arg
    import glob
    import os

    root = Path(__file__).resolve().parent.parent
    built = sorted(glob.glob(str(root / "src" / "krewlyzer" / "_core*.so")))
    rust_src = root / "rust" / "src"
    if not built or not rust_src.is_dir():
        return  # no extension built, or a source-only checkout: nothing to compare

    so_mtime = os.path.getmtime(built[0])
    sources = list(rust_src.rglob("*.rs"))
    if not sources:
        return
    newest = max(sources, key=lambda p: p.stat().st_mtime)
    if newest.stat().st_mtime <= so_mtime:
        return

    print(
        "\n"
        f"  WARNING: {newest.relative_to(root)} is newer than "
        f"{Path(built[0]).name}.\n"
        "  These tests import the previously built extension, so a Rust change\n"
        "  is NOT under test. Rebuild, then re-run:\n"
        "      maturin develop --release --manifest-path rust/Cargo.toml\n"
        "  (A git checkout rewrites mtimes, so this can fire without a real\n"
        "  source change -- rebuild anyway if you are about to trust a result.)\n"
    )
