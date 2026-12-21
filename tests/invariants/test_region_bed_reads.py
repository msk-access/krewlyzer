"""A region BED that cannot be read to the end is an error naming it, not a shorter region set.

Extract's target and blacklist loader, and region entropy's target loader, skipped a BED they could
not open and stopped at the first line they could not read, keeping the regions before it. A
truncated target BED therefore put on-target fragments off-target (and an unopenable one switched
panel mode off); a truncated blacklist left in fragments it should remove. Neither said so.

The Rust tests (`cargo test --lib -- load_regions targets::`) cover each kind of damage; these
check that the error reaches Python with the file's name in it. Region entropy's GC factor tables
too, named without their folders, which are named for the sample.

Every route that splits fragments on- and off-target, and the on-target GC regions, reads the
targets through one reader with one rule: half-open, a zero-length entry covers no base, every
contig kept. Each route once had its own reader, and they disagreed at exactly those inputs.
"""

import dataclasses
import gzip
import re

import pandas as pd
import pytest

from krewlyzer import _core

from .synth import Contig, FragmentSpec, make_reference, make_sample, write_bam

pytestmark = [pytest.mark.invariant, pytest.mark.rust]


def _truncated_copy(bed, path):
    """`bed` repeated, gzip-compressed, then cut to half its bytes: the lines before the cut
    decompress, the rest are gone."""
    blob = gzip.compress(bed.read_bytes() * 200)  # long enough to cut mid-stream
    path.write_bytes(blob[: len(blob) // 2])
    return path


def _extract(sample, targets=None, exclude=None):
    return _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        20,
        65,
        1000,
        4,
        1,
        None,
        None,
        str(exclude) if exclude else None,
        str(targets) if targets else None,
        True,
        True,
        True,
    )


@pytest.mark.parametrize("role", ["targets", "exclude"])
def test_extract_refuses_a_truncated_region_bed(tmp_path, role):
    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / f"{role}.bed.gz")
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, **{role: bed})


@pytest.mark.parametrize("role", ["target_regions", "exclude_regions"])
def test_extract_sample_refuses_a_truncated_region_bed(tmp_path, role):
    """Through `extract_sample`, which extract, motif, run-all and build-pon call: it re-raises
    the engine's error as a RuntimeError, and the file's name must survive that."""
    from krewlyzer.core.sample_processor import extract_sample

    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / f"{role}.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(bed.name)):
        extract_sample(
            sample.bam, sample.reference, threads=1, write_bed=False, **{role: bed}
        )


@pytest.mark.parametrize("role", ["targets", "exclude"])
def test_extract_refuses_a_region_bed_it_cannot_open(tmp_path, role):
    sample = make_sample(tmp_path / "s")
    bed = tmp_path / f"missing-{role}.bed.gz"
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, **{role: bed})


def _region_entropy(
    tmp_path, sample, regions, targets, off_target=None, on_target=None
):
    fragments = tmp_path / "fragments.bed.gz"
    _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        20,
        65,
        1000,
        4,
        1,
        str(fragments),
        None,
        None,
        None,
        True,
        True,
        True,
    )
    return _core.region_entropy.run_region_entropy(
        str(fragments),
        str(regions),
        str(tmp_path / "out.TFBS.tsv"),
        str(off_target) if off_target else None,
        str(on_target) if on_target else None,
        str(targets) if targets else None,
        True,
    )


def test_region_entropy_refuses_a_truncated_target_bed(tmp_path):
    sample = make_sample(tmp_path / "s")
    targets = _truncated_copy(sample.assets.targets, tmp_path / "targets.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(targets.name)):
        _region_entropy(tmp_path, sample, sample.assets.regions, targets)


def test_region_entropy_refuses_a_target_bed_it_cannot_open(tmp_path):
    sample = make_sample(tmp_path / "s")
    targets = tmp_path / "missing-targets.bed.gz"
    with pytest.raises(RuntimeError, match=re.escape(targets.name)):
        _region_entropy(tmp_path, sample, sample.assets.regions, targets)


def test_region_entropy_names_a_truncated_region_bed(tmp_path):
    """The TFBS/ATAC region BED already raised on a read error, but without its name."""
    sample = make_sample(tmp_path / "s")
    regions = _truncated_copy(sample.assets.regions, tmp_path / "regions.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(regions.name)):
        _region_entropy(tmp_path, sample, regions, None)


@pytest.mark.parametrize("role", ["off_target", "on_target"])
def test_region_entropy_names_a_factor_table_it_cannot_load_by_its_name_alone(
    tmp_path, role
):
    """Its error gave the table's full path."""
    sample = make_sample(tmp_path / "s")
    table = tmp_path / "tables" / "s.correction_factors.tsv.gz"
    table.parent.mkdir()
    table.write_bytes(b"")
    with pytest.raises(ValueError) as raised:
        _region_entropy(tmp_path, sample, sample.assets.regions, None, **{role: table})
    message = str(raised.value)
    assert re.search(rf"(?<!/){re.escape(table.name)} is empty", message), message
    assert str(table.parent) not in message, message


# ---------------------------------------------------------------------------------------------
# One rule for on-target, on every route
# ---------------------------------------------------------------------------------------------

#: A primary contig and one outside 1-22, X and Y, named as an MSK-ACCESS BAM names them;
#: `_classified` also builds the BAM with `chr`, and with `chrchr`, before each.
_CONTIGS = (Contig("1", 12_000), Contig("GL000220.1", 6_000))
_LENGTH = 167

#: Half-open, as in the BED: an ordinary target, a zero-length entry (it covers no base; the
#: bundled XS1 targets hold four), and a target on the non-primary contig.
_TARGETS = (("1", 1_000, 2_000), ("1", 3_000, 3_000), ("GL000220.1", 1_000, 2_000))

#: Inside the target; ending at its start; starting at its end; sharing only its last base;
#: spanning the zero-length entry; starting at it; inside the non-primary contig's target.
_FRAGMENTS = tuple(
    FragmentSpec(chrom, start, _LENGTH)
    for chrom, start in (
        ("1", 1_500),
        ("1", 1_000 - _LENGTH),
        ("1", 2_000),
        ("1", 1_999),
        ("1", 2_950),
        ("1", 3_000),
        ("GL000220.1", 1_500),
    )
)


def _covered(chrom, start, end):
    """The rule: [start, end) shares a base with a target of nonzero length on the contig."""
    return any(c == chrom and s < e and start < e and end > s for c, s, e in _TARGETS)


ON_TARGET_FRAGMENTS = sum(_covered(f.chrom, f.start, f.end) for f in _FRAGMENTS)


@pytest.fixture(
    scope="module",
    params=["", "chr", "chrchr"],
    ids=["bam-plain", "bam-chr", "bam-chrchr"],
)
def _classified(request, tmp_path_factory):
    """The BAM, with its contigs named plain, with `chr` or with `chrchr`, its fragment BED, the
    targets in each spelling, and the BAM's name for each contig."""

    def named(contig):
        return request.param + contig

    contigs = tuple(dataclasses.replace(c, name=named(c.name)) for c in _CONTIGS)
    fragments = tuple(dataclasses.replace(f, chrom=named(f.chrom)) for f in _FRAGMENTS)
    d = tmp_path_factory.mktemp("classified")
    reference = make_reference(d / "ref.fa", contigs)
    bam = write_bam(d / "s.bam", fragments, contigs, reference)
    bed = d / "s.bed.gz"
    _core.extract_motif.process_bam_parallel(
        str(bam),
        str(reference),
        20,
        65,
        1000,
        4,
        1,
        str(bed),
        None,
        None,
        None,
        True,
        True,
        True,
    )
    targets = {}
    for spelling, prefix in (("plain", ""), ("chr", "chr"), ("chrchr", "chrchr")):
        path = d / f"targets.{spelling}.bed"
        path.write_text("".join(f"{prefix}{c}\t{s}\t{e}\n" for c, s, e in _TARGETS))
        targets[spelling] = path
    return reference, bam, bed, targets, named


def _write(path, rows):
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def _pipeline(bed, targets, out, **features):
    """run_unified_pipeline with only the given features, uncorrected, written as TSV."""
    args = dict(
        fsc_bins=None,
        fsc_output=None,
        wps_regions=None,
        wps_output=None,
        fsd_arms=None,
        fsd_output=None,
        ocf_regions=None,
        ocf_output=None,
    )
    args.update({k: str(v) for k, v in features.items()})
    _core.run_unified_pipeline(
        str(bed),
        None,
        None,
        args["fsc_bins"],
        args["fsc_output"],
        args["wps_regions"],
        args["wps_output"],
        None,
        None,
        True,
        args["fsd_arms"],
        args["fsd_output"],
        args["ocf_regions"],
        args["ocf_output"],
        str(targets),
        0,
        "tsv",
        False,
        True,
    )


def _extraction(reference, bam, bed, targets, out, named):
    result = _core.extract_motif.process_bam_parallel(
        str(bam),
        str(reference),
        20,
        65,
        1000,
        4,
        1,
        str(out / "s.bed.gz"),
        None,
        None,
        str(targets),
        True,
        True,
        True,
    )
    return sum(
        result[6].values()
    )  # on-target GC observations: one per R1, so per fragment


def _fsd(reference, bam, bed, targets, out, named):
    arms = _write(
        out / "arms.bed",
        [(named(c.name), 0, c.length, f"{c.name}p") for c in _CONTIGS],
    )
    _pipeline(bed, targets, out, fsd_arms=arms, fsd_output=out / "s.FSD.tsv")
    return pd.read_csv(out / "s.FSD.ontarget.tsv", sep="\t")["total"].sum()


def _fsc(reference, bam, bed, targets, out, named):
    bins = _write(out / "bins.bed", [(named(c.name), 0, c.length) for c in _CONTIGS])
    _pipeline(bed, targets, out, fsc_bins=bins, fsc_output=out / "s.fsc_counts.tsv")
    return pd.read_csv(out / "s.fsc_counts.ontarget.tsv", sep="\t")["total"].sum()


def _ocf(reference, bam, bed, targets, out, named):
    # Shorter than OCF's 2000 bp position window, so every fragment start inside one is counted
    regions = _write(
        out / "ocf.bed",
        [
            (named("1"), 500, 2_400, "T"),
            (named("1"), 2_500, 4_400, "T"),
            (named("GL000220.1"), 500, 2_400, "T"),
        ],
    )
    _pipeline(bed, targets, out, ocf_regions=regions, ocf_output=out)
    return pd.read_csv(out / "all.sync.ontarget.tsv", sep="\t")["left_count"].sum()


def _region_entropy_route(reference, bam, bed, targets, out, named):
    regions = _write(
        out / "tfbs.bed", [(named(c.name), 0, c.length, "TF_A") for c in _CONTIGS]
    )
    _core.region_entropy.run_region_entropy(
        str(bed), str(regions), str(out / "s.TFBS.tsv"), None, None, str(targets), True
    )
    return pd.read_csv(out / "s.TFBS.ontarget.tsv", sep="\t")["count"].sum()


def _gc_regions(reference, bam, bed, targets, out, named):
    """Valid GC windows kept as on-target, against the windows a target shares a base with."""
    windows = [
        ("1", 0, 1_000),
        ("1", 1_000, 1_100),
        ("1", 1_999, 2_100),
        ("1", 2_000, 2_100),
        ("1", 2_900, 3_100),
        ("GL000220.1", 1_500, 1_600),
        ("GL000220.1", 4_000, 4_100),
    ]
    valid = _write(out / "valid.bed", [(named(c), s, e, 0.5) for c, s, e in windows])
    kept_path = out / "valid.ontarget.bed.gz"
    _core.gc.generate_valid_regions_ontarget(str(valid), str(targets), str(kept_path))
    kept = pd.read_csv(kept_path, sep="\t", header=None)
    # The table names its contigs without `chr`, as its parser always has: the windows are compared
    return {(c.removeprefix("chr"), s, e) for c, s, e in kept[[0, 1, 2]].values}, {
        w for w in windows if _covered(*w)
    }


_FRAGMENT_ROUTES = {
    "extraction": _extraction,
    "fsd": _fsd,
    "fsc": _fsc,
    "ocf": _ocf,
    "region_entropy": _region_entropy_route,
}
_POSITION_ROUTES = {"gc_ontarget_regions": _gc_regions}


@pytest.mark.parametrize(
    "spelling",
    ["plain", "chr", "chrchr"],
    ids=["targets-plain", "targets-chr", "targets-chrchr"],
)
@pytest.mark.parametrize("route", [*_FRAGMENT_ROUTES, *_POSITION_ROUTES])
def test_every_route_classifies_a_fragment_alike(
    _classified, tmp_path, route, spelling
):
    """Each route read the targets with its own parser: FSD, FSC and OCF made a zero-length entry
    cover one base, extraction and region entropy counted a fragment spanning one, and the
    on-target GC windows took a window spanning one. A fragment was on-target in one table and
    off-target in the next. (The WPS capture mask reads them through the same reader; WPS writes it
    in 10 bp bins, which no single base changes, so its test is `wps::bait_mask_tests`.) Any
    spelling of the targets classifies a BAM of any spelling alike: `chrchr1`, `chr1` and `1` are
    one contig. The on-target GC windows once dropped one `chr` from a window's contig when they
    read it and another when they matched it, so they kept no `chrchr1` window.
    """
    reference, bam, bed, targets, named = _classified
    if route in _FRAGMENT_ROUTES:
        got = _FRAGMENT_ROUTES[route](
            reference, bam, bed, targets[spelling], tmp_path, named
        )
        assert got == ON_TARGET_FRAGMENTS == 3, route
    else:
        got, expected = _POSITION_ROUTES[route](
            reference, bam, bed, targets[spelling], tmp_path, named
        )
        assert got == expected and expected, route
