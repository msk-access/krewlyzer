"""A run reads its targets once, at its start, and every step uses what was read.

Each step once opened the file again: one replaced or deleted during a run split the later steps by
other targets, or by none, under a record that named only one of them. And every route that splits
fragments on- and off-target, and the on-target GC regions, once had its own reader, and they
disagreed on a contig outside 1-22, X and Y and on a fragment that only touches a target. There is
one reader and one rule: half-open, every contig kept.

A region BED that cannot be read to the end is an error naming it, not a shorter region set: a
truncated blacklist once left in the fragments it should remove, and said nothing. The Rust tests
(`cargo test --lib -- load_regions targets::`) cover each kind of damage; these check that the
error reaches Python with the file's name in it (for the targets, `test_asset_resolution.py` does).
Region entropy's GC factor tables too, named without their folders, which are named for the sample.
"""

import dataclasses
import gzip
import re

import pandas as pd
import pytest

from conftest import pin_own_commit, requires_data
from krewlyzer import _core, wrapper
from krewlyzer.pon import build

from .buildpon import cohort_build_pon
from .runall import outcomes, panel_layout, record, synth_run_all, write_vcf
from .synth import (
    GC_FIT,
    Contig,
    FragmentSpec,
    make_reference,
    make_sample,
    write_bam,
)

pytestmark = [pytest.mark.invariant, pytest.mark.rust]


def _truncated_copy(bed, path):
    """`bed` repeated, gzip-compressed, then cut to half its bytes: the lines before the cut
    decompress, the rest are gone."""
    blob = gzip.compress(bed.read_bytes() * 200)  # long enough to cut mid-stream
    path.write_bytes(blob[: len(blob) // 2])
    return path


def _extract(sample, exclude):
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
        str(exclude),
        None,
        True,
        True,
        True,
    )


def test_extract_refuses_a_truncated_blacklist(tmp_path):
    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / "exclude.bed.gz")
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, bed)


def test_extract_sample_refuses_a_truncated_blacklist(tmp_path):
    """Through `extract_sample`, which extract, motif, run-all and build-pon call: it re-raises
    the engine's error as a RuntimeError, and the file's name must survive that."""
    from krewlyzer.core.sample_processor import extract_sample

    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / "exclude.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(bed.name)):
        extract_sample(
            sample.bam,
            sample.reference,
            threads=1,
            write_bed=False,
            exclude_regions=bed,
        )


def test_extract_refuses_a_blacklist_it_cannot_open(tmp_path):
    sample = make_sample(tmp_path / "s")
    bed = tmp_path / "missing-exclude.bed.gz"
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, bed)


def _region_entropy(tmp_path, sample, regions, off_target=None, on_target=None):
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
        None,
        True,
    )


def test_region_entropy_names_a_truncated_region_bed(tmp_path):
    """The TFBS/ATAC region BED already raised on a read error, but without its name."""
    sample = make_sample(tmp_path / "s")
    regions = _truncated_copy(sample.assets.regions, tmp_path / "regions.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(regions.name)):
        _region_entropy(tmp_path, sample, regions)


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
        _region_entropy(tmp_path, sample, sample.assets.regions, **{role: table})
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

#: Half-open, as in the BED: an ordinary target, and one on the non-primary contig.
_TARGETS = (("1", 1_000, 2_000), ("GL000220.1", 1_000, 2_000))

#: Inside the target; ending at its start; starting at its end; sharing only its last base;
#: far from every target; inside the non-primary contig's target.
_FRAGMENTS = tuple(
    FragmentSpec(chrom, start, _LENGTH)
    for chrom, start in (
        ("1", 1_500),
        ("1", 1_000 - _LENGTH),
        ("1", 2_000),
        ("1", 1_999),
        ("1", 3_000),
        ("GL000220.1", 1_500),
    )
)


def _covered(chrom, start, end):
    """The rule: [start, end) shares a base with a target on the contig."""
    return any(c == chrom and start < e and end > s for c, s, e in _TARGETS)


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
        targets[spelling] = _core.Targets.read(path)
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
        None,
        True,
        args["fsd_arms"],
        args["fsd_output"],
        args["ocf_regions"],
        args["ocf_output"],
        targets,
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
        targets,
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
        str(bed), str(regions), str(out / "s.TFBS.tsv"), None, None, targets, True
    )
    return pd.read_csv(out / "s.TFBS.ontarget.tsv", sep="\t")["count"].sum()


_FRAGMENT_ROUTES = {
    "extraction": _extraction,
    "fsd": _fsd,
    "fsc": _fsc,
    "ocf": _ocf,
    "region_entropy": _region_entropy_route,
}


@pytest.mark.parametrize(
    "spelling",
    ["plain", "chr", "chrchr"],
    ids=["targets-plain", "targets-chr", "targets-chrchr"],
)
@pytest.mark.parametrize("route", _FRAGMENT_ROUTES)
def test_every_route_classifies_a_fragment_alike(
    _classified, tmp_path, route, spelling
):
    """Each route read the targets with its own parser, and a fragment could be on-target in one
    table and off-target in the next. (WPS splits its fragments by the same reader; its test is
    `wps.rs`, `population_tests`.) Any spelling of the targets classifies a BAM of any spelling
    alike: `chrchr1`, `chr1` and `1` are one contig.
    """
    reference, bam, bed, targets, named = _classified
    got = _FRAGMENT_ROUTES[route](
        reference, bam, bed, targets[spelling], tmp_path, named
    )
    assert got == ON_TARGET_FRAGMENTS == 3, route


# ── A run uses the files it started with ──────────────────────────────────────────────────────


def _once_resolved(mp, command, path, how):
    """Do to ``path`` what may become of a file somebody else owns, as soon as the module
    ``command`` has resolved the run's region files: it resolves the blacklist last."""
    resolve = command.resolve_exclude_regions

    def resolve_then_change(*args, **kwargs):
        resolved = resolve(*args, **kwargs)
        if how == "deleted":
            path.unlink()
        elif how == "replaced":
            path.write_text("chr2\t0\t300000\n")
        return resolved

    mp.setattr(command, "resolve_exclude_regions", resolve_then_change)


def _tables(folder):
    """Every table of a sample but its record, by name."""
    return {
        p.name: pd.read_parquet(p)
        for p in folder.glob("*.parquet")
        if "metadata" not in p.name
    }


def _assert_same_tables(found, expected):
    assert found.keys() == expected.keys()
    differing = [n for n in expected if not found[n].equals(expected[n])]
    assert not differing, f"{len(differing)} of {len(expected)} differ: {differing}"


@pytest.fixture(scope="module")
def panel_sample(tmp_path_factory):
    profile = dataclasses.replace(GC_FIT, n_fragments=12_000)
    return make_sample(tmp_path_factory.mktemp("panel"), profile)


def _run_all_whose_targets_are(how, sample, folder):
    """run-all with every stage that takes targets, whose targets file is ``how`` once the run has
    resolved it. Returns the output folder."""
    folder.mkdir()
    with (
        panel_layout(sample, "panel") as (panel, options),
        pytest.MonkeyPatch.context() as mp,
    ):
        targets = folder / "targets.bed"
        targets.write_bytes(panel.assets.targets.read_bytes())
        _once_resolved(mp, wrapper, targets, how)
        options.update(
            target_regions=targets,
            variants=write_vcf(folder / "variants.vcf", n_variants=5),
            no_tfbs=False,
            no_atac=False,
        )
        assert synth_run_all(panel, folder / "out", **options) is None
    return folder / "out"


@pytest.fixture(scope="module")
def untouched_run(panel_sample, tmp_path_factory):
    out = _run_all_whose_targets_are(
        "untouched", panel_sample, tmp_path_factory.mktemp("untouched") / "run"
    )
    ran = {stage for stage, (status, _) in outcomes(out).items() if status == "ran"}
    assert {"gene_fsc", "tfbs", "atac", "region_mds", "mfsd"} <= ran
    return out


@requires_data
@pytest.mark.parametrize("how", ["replaced", "deleted"])
def test_run_all_uses_the_targets_it_started_with(
    panel_sample, untouched_run, tmp_path, how
):
    """Each step read the file again: replaced after extraction, 9 of 29 tables followed the first
    file and 20 the second, under a record that named the second; deleted, the features ran as if
    there were no panel."""
    out = _run_all_whose_targets_are(how, panel_sample, tmp_path / "run")
    _assert_same_tables(_tables(out), _tables(untouched_run))
    for field in ("target_regions_sha256", "panel_mode"):
        assert record(out)[field] == record(untouched_run)[field]


def _build_whose_targets_are(how, cohort, folder, *extra):
    """build-pon on the cohort, whose targets file is ``how`` once the build has resolved it.
    Returns the PON's rows, and what each donor's record and the PON say the targets are.
    """
    folder.mkdir()
    targets = folder / "targets.bed"
    targets.write_bytes(cohort.targets.read_bytes())
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("KREWLYZER_DATA_DIR", str(cohort.data_dir))
        _once_resolved(mp, build, targets, how)
        result = cohort_build_pon(
            dataclasses.replace(cohort, targets=targets),
            folder / "build",
            *extra,
        )
    assert result.exit_code == 0, result.output
    pon = pd.read_parquet(folder / "build" / "pon.parquet")
    named = [
        pd.read_parquet(p)["target_regions_sha256"].iloc[0]
        for p in sorted((folder / "build" / "kept").glob("*/*.metadata.parquet"))
    ]
    about = pon["table"] == "metadata"
    named.append(pon.loc[about, "target_regions_sha256"].iloc[0])
    return pon[~about].reset_index(drop=True), named


@pytest.fixture(scope="module")
def untouched_build(whole_cohort, tmp_path_factory):
    folder = tmp_path_factory.mktemp("untouched_build") / "run"
    with pytest.MonkeyPatch.context() as mp:
        pin_own_commit(mp)
        return _build_whose_targets_are("untouched", whole_cohort, folder)


@pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)
@pytest.mark.parametrize("how, workers", [("replaced", 1), ("deleted", 2)])
def test_a_pon_build_uses_the_targets_it_started_with(
    request, whole_cohort, untouched_build, tmp_path, how, workers
):
    """In the build's own process, and in the workers it starts, which get what was read. Every
    donor read the file again: replaced, all 22 baselines were the second file's, in a PON that
    named the first."""
    # No pin reaches a worker.
    request.getfixturevalue("own_code" if workers > 1 else "one_commit")
    baselines, named = _build_whose_targets_are(
        how, whole_cohort, tmp_path / "run", "--parallel-samples", workers
    )
    expected, expected_named = untouched_build
    assert len(expected_named) == len(whole_cohort.bams) + 1
    assert named == expected_named and len(set(named)) == 1
    pd.testing.assert_frame_equal(baselines, expected)
