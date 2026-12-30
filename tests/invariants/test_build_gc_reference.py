"""``krewlyzer build-gc-reference``: the counts the off-target GC model is fitted against.

The table must leave out what the model leaves out: the blacklist, and for a whole genome the places
a 100-base read cannot be placed in, or for a panel the repeats its probes also capture and 20,000
bases round each target. What is left in by mistake, the fit takes for GC bias.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pyarrow.parquet as pq
import pytest
from typer.testing import CliRunner

from conftest import own_data_dir, requires_full_assets
from krewlyzer.assets import AssetManager
from krewlyzer.cli import app

from .runall import lfs_pointer
from .synth import DEFAULT_CONTIGS, make_reference

pytestmark = pytest.mark.invariant

#: The bundled files of the made-up genome, by their path in the data folder.
BLACKLIST = "exclude-regions/GRCh37/hg19-blacklist.v2.bed.gz"
NOT_UNIQUE = "gc/GRCh37/hg19.not_unique.bed.gz"
MASK = "gc/GRCh37/xs1.gc_mask.bed.gz"
TARGETS = "targets/GRCh37/xs1.targets.bed.gz"
BUNDLED = {
    BLACKLIST: "chr1\t0\t1000\n",
    NOT_UNIQUE: "chr2\t250000\t260000\n",
    MASK: "1\t200000\t210000\n",
    TARGETS: "1\t100000\t100100\n",
}


@pytest.fixture(scope="module")
def reference(tmp_path_factory) -> Path:
    """Two autosomes of 300,000 bases, none of them N."""
    return make_reference(tmp_path_factory.mktemp("ref") / "ref.fa", DEFAULT_CONTIGS)


@pytest.fixture
def data_dir(tmp_path, monkeypatch) -> Path:
    data = own_data_dir(tmp_path / "data")
    for name, text in BUNDLED.items():
        (data / name).parent.mkdir(parents=True, exist_ok=True)
        (data / name).write_bytes(gzip.compress(text.encode()))
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(data))
    return data


def _build(reference, out, *args):
    argv = ["build-gc-reference", reference, "--output", out, *args]
    return CliRunner().invoke(app, [str(a) for a in argv])


@pytest.mark.parametrize(
    "args, name, between",
    [
        ([], "hg19.wgs", [299_000, 250_000, 40_000]),
        (["--assay", "xs1"], "hg19.xs1", [79_000, 79_900, 90_000, 300_000]),
        (
            ["--assay", "mine", "-T", "own.bed"],
            "hg19.mine",
            [79_000, 179_900, 300_000],
        ),
    ],
    ids=["whole-genome", "bundled-assay", "own-targets"],
)
def test_the_table_counts_the_windows_its_model_is_fitted_on(
    tmp_path, monkeypatch, caplog, reference, data_dir, args, name, between
):
    """``between``: the lengths of the stretches that what is left out leaves."""
    monkeypatch.chdir(tmp_path)
    Path("own.bed").write_text("chr1\t100000\t100100\n")
    result = _build(reference, tmp_path / "out", *args)
    assert result.exit_code == 0, result.output
    built = [p.name for p in (tmp_path / "out").iterdir()]
    assert built == [f"{name}.gc_expected.parquet"]
    table = pq.read_table(tmp_path / "out" / built[0]).to_pandas()
    for length in (40, 167, 1000):
        windows = sum(n - length + 1 for n in between)
        assert table.expected[table.length == length].sum() == windows, length
    # An assay without a list of captured repeats is counted, and the log says what that means.
    assert ("captured repeats" in caplog.text) == ("mine" in args)


@pytest.mark.parametrize(
    "damaged, how, args",
    [
        (BLACKLIST, "missing", []),
        (NOT_UNIQUE, "missing", []),
        (NOT_UNIQUE, "pointer", []),
        (MASK, "missing", ["--assay", "xs1"]),
        (MASK, "pointer", ["--assay", "xs1"]),
        (TARGETS, "missing", ["--assay", "xs1"]),
        (None, None, ["-T", "own.bed"]),
        (None, None, ["-T", "own.bed", "--assay", "WGS"]),
    ],
)
def test_a_table_is_not_built_without_a_list_it_needs(
    tmp_path, monkeypatch, caplog, reference, data_dir, damaged, how, args
):
    """The table would be right for its own windows and wrong for the assay it is named after."""
    monkeypatch.chdir(tmp_path)
    Path("own.bed").write_text("chr1\t100000\t100100\n")
    if how == "missing":
        (data_dir / damaged).unlink()
    elif how == "pointer":
        lfs_pointer(data_dir / damaged)
    result = _build(reference, tmp_path / "out", *args)
    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert (Path(damaged).name if damaged else "needs --assay") in caplog.text
    assert how != "pointer" or "git lfs pull" in caplog.text
    assert not (tmp_path / "out").exists()


#: The lengths of hg19's chromosomes 1 to 22.
HG19 = (
    *(249_250_621, 243_199_373, 198_022_430, 191_154_276, 180_915_260, 171_115_067),
    *(159_138_663, 146_364_022, 141_213_431, 135_534_747, 135_006_516, 133_851_895),
    *(115_169_878, 107_349_540, 102_531_392, 90_354_753, 81_195_210, 78_077_248),
    *(59_128_983, 63_025_520, 48_129_895, 51_304_566),
)


@requires_full_assets
@pytest.mark.parametrize("assay", ["wgs", "xs1", "xs2"])
def test_a_shipped_table_is_for_the_shipped_lists(assay):
    """A run uses a saved table only for the windows it was counted over. After a change to a list or
    to the targets every run would count its own, minutes on many cores, with one line in its log.
    """
    assets = AssetManager("hg19")
    left_out = [(assets.exclude_regions, 0)]
    if assay == "wgs":
        left_out.append((assets.not_unique, 0))
    else:
        left_out += [(assets.gc_mask(assay), 0), (assets.get_target_bed(assay), 20_000)]
    cuts = {}
    for path, flank in left_out:
        for line in gzip.open(path, "rt"):
            contig, start, end = line.split("\t")[:3]
            cuts.setdefault(contig.removeprefix("chr"), []).append(
                (max(int(start) - flank, 0), int(end) + flank)
            )
    # What `Territory::digest` hashes: each autosome's stretches between the cuts, then what a window
    # must touch, which off target is anything.
    text = ["off-target\n"]
    for contig, length in sorted(zip(map(str, range(1, 23)), HG19)):
        text.append(f"{contig}\n")
        at = 0
        for start, end in [*sorted(cuts[contig]), (length, length)]:
            if at < min(start, length):
                text.append(f"open\t{at}\t{min(start, length)}\n")
            at = max(at, end)
        text.append(f"wanted\t0\t{length}\n")
    metadata = pq.read_metadata(assets.gc_expected(assay)).metadata
    provenance = json.loads(metadata[b"krewlyzer.gc_expected.provenance"])
    digest = hashlib.sha256("".join(text).encode()).hexdigest()
    assert provenance["territory_sha256"] == digest
