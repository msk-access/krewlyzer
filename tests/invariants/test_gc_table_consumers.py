"""Every feature weighs a fragment by the GC model of its own population, at its length and GC count.

run-all's feature pass, region-entropy and run-all's mFSD take the models from one lookup
(`gc_assets.resolve_gc_models`) and report them in one place (`report_gc_models`). Each once looked
its file up itself: region-entropy corrected a panel's on-target fragments with the off-target one
and handed Rust a file nobody had read, and mFSD repeated the feature pass's warnings.

The panel tables chosen by their regions, gene FSC and region MDS, count their own population
only: the on-target fragments, the population their GC model is fitted on.
"""

from __future__ import annotations

import gzip
import logging

import pandas as pd
import pysam
import pytest
from typer.testing import CliRunner

from conftest import clean_commit, requires_data
from krewlyzer.assets import AssetManager
from krewlyzer.cli import app
from krewlyzer.core import gene_bed as gene_bed_module
from krewlyzer.core.gc_assets import gc_model_path

from .pon_donor import chr1_targets, dense_panel, extract
from .runall import SAMPLE, outcomes, synth_run_all, write_arms, write_vcf
from .synth import (
    PANEL_GENE_HEADER,
    Contig,
    FragmentSpec,
    SynthProfile,
    make_reference,
    make_sample,
    write_bam,
    write_gc_model,
)

pytestmark = [pytest.mark.invariant, requires_data]


@pytest.fixture(scope="module")
def dense(tmp_path_factory):
    """(sample, targets): a panel whose targets hold all but a sliver of the fragments, so
    extraction fits an on-target model and no off-target one."""
    return dense_panel(tmp_path_factory.mktemp("consumers_in"))


@pytest.fixture(scope="module")
def chr1(dense):
    """Targets on chr1 only: chr2's fragments are off-target, so extraction fits both models."""
    return chr1_targets(dense[0])


#: The tables that weigh fragments by GC, by feature: the main one, the on-target one, and the
#: columns that hold sums of weights. The gene tables count a panel's on-target fragments only.
WEIGHED = {
    "fsc": ("FSC", "FSC.ontarget", "total"),
    "fsd": ("FSD", "FSD.ontarget", r"\d+-\d+"),
    "ocf": ("OCF.sync", "OCF.ontarget.sync", "left_count|right_count"),
    "wps": ("WPS", "WPS.panel", "local_depth"),
    "tfbs": ("TFBS", "TFBS.ontarget", "count"),
    "atac": ("ATAC", "ATAC.ontarget", "count"),
    "gene": (None, "FSC.gene", "total"),
    "region": (None, "FSC.regions", "total"),
}


@pytest.fixture(scope="module")
def weighed(tmp_path_factory):
    """``run(folder name, off, on, keep)``: the folder of tables every BED-reading tool writes for one
    small panel, beside models that weigh each population's fragments ``off`` and ``on`` everywhere
    (None: no model). ``keep`` rewrites the BED's lines."""
    root = tmp_path_factory.mktemp("weighed")
    contigs = (Contig("chr1", 300_000), Contig("chr2", 300_000))
    sample = make_sample(
        root / "in", SynthProfile("few", 20_000, ((167, 40, 1.0),), 3), contigs=contigs
    )
    targets = root / "chr1.bed"
    targets.write_text("chr1\t0\t300000\n")
    genes = root / "genes.bed"
    row = "{0}\t0\t300000\tON_{0}\tON_{0}_1\tENST_{0}\t1\t+\t1\t0\t1"
    genes.write_text(
        "\n".join([PANEL_GENE_HEADER, *map(row.format, ("chr1", "chr2"))]) + "\n"
    )
    result = extract(sample, root / "bed", targets, "--no-gc-correct")
    assert result.exit_code == 0, result.output
    with gzip.open(root / "bed" / f"{SAMPLE}.bed.gz", "rt") as bed:
        lines = bed.read().splitlines()
    assets, arms = sample.assets, write_arms(root / "arms.bed", sample)
    tools = {
        "fsc": ["-b", assets.bins, "-A", "xs1"],
        "fsd": ["-a", arms],
        "ocf": ["-r", assets.regions],
        "wps": ["--wps-anchors", assets.anchors, "-B", assets.alu],
        "region-entropy": [
            *("--tfbs-regions", assets.regions, "--atac-regions", assets.regions)
        ],
    }

    def run(name, off=None, on=None, keep=lambda lines: lines, panel=True):
        folder, out = root / name / "bed", root / name / "out"
        if out.exists():
            return out
        folder.mkdir(parents=True)
        plain = folder / f"{SAMPLE}.bed"
        plain.write_text("\n".join(keep(lines)) + "\n")
        pysam.tabix_index(str(plain), preset="bed", force=True)
        for weight, suffix in ((off, ""), (on, ".ontarget")):
            if weight is not None:
                write_gc_model(folder / f"{SAMPLE}.gc_model{suffix}.parquet", weight)
        mode = ["-T", targets] if panel else ["--skip-target-regions"]
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(
                gene_bed_module, "get_bundled_gene_bed", lambda *a, **k: genes
            )
            patch.setattr(
                AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: genes
            )
            for tool, options in tools.items():
                command = [
                    *(tool, "-i", folder / f"{SAMPLE}.bed.gz", "-o", out, "-s", SAMPLE),
                    *(*options, *mode, "--skip-pon", "--output-format", "parquet"),
                ]
                result = CliRunner().invoke(app, [str(a) for a in command])
                assert result.exit_code == 0, result.output
        return out

    return run


def _sums(out, table, columns):
    """The table's columns of summed weights, as one array."""
    frame = pd.read_parquet(out / f"{SAMPLE}.{table}.parquet").filter(
        regex=f"^({columns})$"
    )
    assert frame.to_numpy().sum() > 0, f"{table} counted no fragment: void"
    return frame.to_numpy()


@pytest.mark.parametrize("feature", WEIGHED)
def test_each_feature_weighs_by_its_populations_model(weighed, feature):
    """The off-target model weighs every fragment 2 and the on-target one 3: the main table doubles
    and the on-target one triples. A lookup of its own, or the other population's model, shows as
    another ratio."""
    main, ontarget, columns = WEIGHED[feature]
    plain, corrected = weighed("plain"), weighed("models", 2.0, 3.0)
    for table, weight in ((main, 2), (ontarget, 3)):
        if table is not None:
            expected = weight * _sums(plain, table, columns)
            assert _sums(corrected, table, columns) == pytest.approx(expected), table


@pytest.mark.parametrize("feature", ("gene", "region"))
def test_without_targets_the_gene_tables_are_weighed_by_the_genomes_model(
    weighed, feature
):
    """Without targets every fragment is of the one population, the gene tables' too. They looked for
    an on-target model alone, and ran uncorrected beside corrected bins."""
    _, table, columns = WEIGHED[feature]
    plain = weighed("wgs-plain", panel=False)
    corrected = weighed("wgs-model", 2.0, panel=False)
    expected = 2 * _sums(plain, table, columns)
    assert _sums(corrected, table, columns) == pytest.approx(expected)


@pytest.mark.parametrize("feature", WEIGHED)
def test_a_fragment_without_a_weight_is_left_out(weighed, feature):
    """A fragment whose GC count is unknown has no weight where there is a model: each table is the
    one of a BED without it, the normalised depths and mean sizes included."""

    def unknown(lines):
        return [
            line if i % 3 else "\t".join([*line.split("\t")[:3], "NA", ".", "0"])
            for i, line in enumerate(lines)
        ]

    def without(lines):
        return [line for i, line in enumerate(lines) if i % 3]

    some = weighed("some-unknown", 2.0, 3.0, unknown)
    none = weighed("none-unknown", 2.0, 3.0, without)
    main, ontarget, columns = WEIGHED[feature]
    for table in filter(None, (main, ontarget)):
        assert (_sums(some, table, columns) > 0).any()
        left, right = (
            pd.read_parquet(out / f"{SAMPLE}.{table}.parquet") for out in (some, none)
        )
        pd.testing.assert_frame_equal(left, right)


@pytest.mark.parametrize("feature", WEIGHED)
def test_a_fragment_on_a_captured_repeat_counts_as_one_off_target(weighed, feature):
    """The off-target model is fitted on other DNA, and does not describe what the probes pull in
    with their targets: there a fragment counts as 1, whether its GC count is known or not. On
    target it is the targets' own, and its model weighs it as any other."""

    def captured(lines):
        rows = [line.split("\t") for line in lines]
        for i, row in enumerate(rows[::3]):
            row[4:] = ["." if i % 2 and row[0] == "chr2" else row[4], "1"]
        return ["\t".join(row) for row in rows]

    def without(lines):
        return [line for i, line in enumerate(lines) if i % 3]

    main, ontarget, columns = WEIGHED[feature]
    some = weighed("some-captured", 2.0, 3.0, captured)
    if main is not None:
        plain, others = weighed("plain"), weighed("none-captured", keep=without)
        expected = _sums(plain, main, columns) + _sums(others, main, columns)
        assert _sums(some, main, columns) == pytest.approx(expected)
    if ontarget is not None:
        corrected = weighed("models", 2.0, 3.0)
        expected = _sums(corrected, ontarget, columns)
        assert _sums(some, ontarget, columns) == pytest.approx(expected)


def _extracted(sample, out, targets):
    result = extract(sample, out, targets)
    assert result.exit_code == 0, result.output
    return out / f"{SAMPLE}.bed.gz"


def _region_entropy(sample, bed, out, targets, *extra):
    """TFBS over the synthetic regions (the bundled ones are on hg19 coordinates), into the
    extraction's folder, whose record it stamps."""
    return CliRunner().invoke(
        app,
        [
            "region-entropy",
            "-i",
            str(bed),
            "-o",
            str(out),
            "-s",
            SAMPLE,
            "--tfbs-regions",
            str(sample.assets.regions),
            "--no-atac",
            "--skip-pon",
            "-T",
            str(targets),
            "--output-format",
            "parquet",
            *extra,
        ],
    )


def _warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]


def _record(out):
    return pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]


def _tfbs_tables(out):
    return sorted(p.name for p in out.glob(f"{SAMPLE}.TFBS*"))


def _gc_warnings(caplog):
    return [m for m in _warnings(caplog) if "GC model" in m]


def test_region_entropy_says_which_fragments_run_uncorrected(
    dense, chr1, tmp_path, caplog
):
    """One warning for a population without a model, whose fragments run uncorrected, never with the
    other's, and none for a panel that has both. It named the off-target one alone, and corrected
    on-target fragments with that. The record stays as extraction wrote it. The on-target model is
    removed in a folder of its own: in extraction's, the record names it and the tool stops.
    """
    sample, dense_targets = dense
    said = {}
    for case, targets in (("fitted", chr1), ("unfittable", dense_targets)):
        out = tmp_path / case
        bed = _extracted(sample, out, targets)
        before = _record(out)
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            result = _region_entropy(sample, bed, out, targets)
        assert result.exit_code == 0, result.output
        said[case] = _gc_warnings(caplog)
        pd.testing.assert_series_equal(
            _record(out).filter(like="gc_"), before.filter(like="gc_")
        )
    gc_model_path(tmp_path / "fitted", SAMPLE, "on_target").unlink()
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        bed = tmp_path / "fitted" / f"{SAMPLE}.bed.gz"
        result = _region_entropy(sample, bed, tmp_path / "elsewhere", chr1)
    assert result.exit_code == 0, result.output
    said["removed"] = _gc_warnings(caplog)

    assert said["fitted"] == []
    for case, population, why in (
        ("unfittable", "off-target", "fragments to fit it on"),
        ("removed", "on-target", "though its record names one"),
    ):
        (warning,) = said[case]
        assert warning.startswith(f"No {population} GC model: "), warning
        assert why in warning
        assert f"The {population} fragments run without GC correction" in warning


def test_an_unreadable_model_is_refused_before_any_table_is_written(
    dense, chr1, tmp_path, caplog
):
    """A model beside the BED that cannot be read stops the run with a message, before any work,
    as run-all's feature pass does, rather than in a traceback from Rust's loader."""
    sample, _ = dense
    out = tmp_path / "out"
    bed = _extracted(sample, out, chr1)
    gc_model_path(out, SAMPLE, "off_target").write_bytes(b"not a model")
    with caplog.at_level(logging.ERROR):
        result = _region_entropy(sample, bed, out, chr1)
    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert "refusing to run" in caplog.text, caplog.text
    assert _tfbs_tables(out) == []


@clean_commit
def test_run_all_mfsd_takes_both_models_and_repeats_no_gc_warning(
    dense, chr1, tmp_path, caplog, monkeypatch
):
    """run-all gives mFSD both models, the targets and the list of captured repeats, so each fragment
    is weighted as in every other table: one on such a repeat counts as 1. On a rerun over a folder whose on-target model is gone (the BED is reused, so
    nothing fits it again), the feature pass warns once, and mFSD runs its on-target fragments
    uncorrected and adds no warning of its own."""
    sample, _ = dense
    out = tmp_path / "out"
    repeats = tmp_path / "repeats.bed"
    repeats.write_text("chr2\t100000\t110000\n")
    monkeypatch.setattr(AssetManager, "gc_mask", lambda self, assay: repeats)
    vcf = write_vcf(tmp_path / "variants.vcf")
    with open(vcf, "a") as rows, pysam.FastaFile(str(sample.reference)) as fasta:
        for at in (105_000, 200_000):  # on the repeat, and off it
            base = fasta.fetch("chr2", at - 1, at)
            rows.write(f"chr2\t{at}\t.\t{base}\t{'AC'[base == 'A']}\t.\t.\t.\n")
    options = dict(
        skip_target_regions=False,
        target_regions=chr1,
        variants=vcf,
    )
    with caplog.at_level(logging.INFO):
        assert synth_run_all(sample, out, **options) is None
    table = pd.read_parquet(out / f"{SAMPLE}.mFSD.parquet").set_index(["Chrom", "Pos"])
    on_it, off_it = (table.loc["chr2"].loc[at] for at in (105_000, 200_000))
    assert on_it["REF_Count"] > 20 and on_it["REF_Weighted"] == on_it["REF_Count"]
    assert off_it["REF_Count"] > 20 and off_it["REF_Weighted"] != off_it["REF_Count"]
    off, on = (gc_model_path(out, SAMPLE, p) for p in ("off_target", "on_target"))
    assert _mfsd_models(caplog) == [f"off-target {off.name}, on-target {on.name}"]
    on.unlink()
    caplog.clear()
    with caplog.at_level(logging.INFO):
        assert synth_run_all(sample, out, **options) is None
    (warning,) = _gc_warnings(caplog)
    assert warning.startswith("No on-target GC model: "), warning
    assert _mfsd_models(caplog) == [
        f"off-target {off.name}, on-target none (uncorrected)"
    ]
    assert outcomes(out)["mfsd"] == ("ran", "")


@clean_commit
def test_gene_fsc_counts_only_on_target_fragments(dense, chr1, tmp_path, monkeypatch):
    """A panel's gene tables hold its on-target fragments only. Gene FSC counted every fragment
    whose midpoint fell in a gene, so a gene no target covers held off-target fragments, and
    every gene's depth was normalized by all of the run's fragments.

    One gene is the targets (all of chr1), the other is chr2, which no target covers. GC
    correction is off, so a total is a fragment count: the on-target gene holds every fragment
    the table counts, and its depth (per base, per billion counted fragments) is 1e9 / bp.
    """
    sample, _ = dense
    genes = tmp_path / "genes.bed"
    rows = [
        f"{chrom}\t0\t300000\t{gene}\t{gene}_1\tENST_{gene}\t1\t+\t1\t0\t1"
        for chrom, gene in (("chr1", "ON_TARGET"), ("chr2", "OFF_TARGET"))
    ]
    genes.write_text("\n".join([PANEL_GENE_HEADER, *rows]) + "\n")
    monkeypatch.setattr(gene_bed_module, "get_bundled_gene_bed", lambda *a, **k: genes)
    monkeypatch.setattr(
        AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: genes
    )
    out = tmp_path / "out"
    options = dict(skip_target_regions=False, target_regions=chr1, assay="xs1")
    assert synth_run_all(sample, out, gc_correct=False, **options) is None

    table = pd.read_parquet(out / f"{SAMPLE}.FSC.gene.parquet").set_index("gene")
    assert table.loc["ON_TARGET", "total"] > 0, "no on-target fragment counted: void"
    assert (
        table.loc["OFF_TARGET", "total"] == 0
    ), "off-target fragments counted in a gene"
    assert table.loc["ON_TARGET", "normalized_depth"] == pytest.approx(1e9 / 300_000)


@pytest.mark.parametrize("r1_reverse", [False, True], ids=["r1-left", "r1-right"])
@pytest.mark.parametrize("targets", [None, "chr1\t1150\t1160\n"], ids=["wgs", "panel"])
def test_region_mds_counts_only_on_target_fragments(tmp_path, targets, r1_reverse):
    """A panel's region MDS counts its on-target fragments only; it counted every fragment in
    an exon. On target means the fragment, not the read, shares a base with a target.

    One exon holds two fragments: [1000, 1167), whose right-hand mate alone covers the target
    [1150, 1160), and [5000, 5167), off target. R1 is the left mate or the right one."""
    contig = Contig("chr1", 10_000)
    fasta = make_reference(tmp_path / "ref.fa", [contig])
    fragments = [
        FragmentSpec("chr1", 1000, 167, r1_reverse=r1_reverse),
        FragmentSpec("chr1", 5000, 167, r1_reverse=r1_reverse),
    ]
    bam = write_bam(tmp_path / "s.bam", fragments, [contig], fasta)
    genes = tmp_path / "genes.bed"
    genes.write_text("chr1\t0\t10000\tENST1\tNM_1_1\tG\t1\t+\n")
    options = ["-g", str(genes), "-s", "s", "--skip-pon"]
    if targets:
        (tmp_path / "targets.bed").write_text(targets)
        options += ["-T", str(tmp_path / "targets.bed")]
    out = tmp_path / "out"
    result = CliRunner().invoke(
        app, ["region-mds", str(bam), str(fasta), str(out), *options]
    )
    assert result.exit_code == 0, result.output
    exon = pd.read_csv(out / "s.MDS.exon.tsv", sep="\t").iloc[0]
    assert int(exon["n_fragments"]) == (1 if targets else 2)


def _mfsd_models(caplog):
    """What mFSD said weights which fragments."""
    prefix = "GC models: "
    return [
        r.getMessage().removeprefix(prefix)
        for r in caplog.records
        if r.name == "mfsd" and r.getMessage().startswith(prefix)
    ]


@pytest.mark.parametrize(
    "targets, unknown, captured, weight",
    [
        (None, False, False, 1 + 140 / 100),
        ("chr1\t1100\t1110\n", False, False, 3 + 140 / 100),
        ("chr1\t5000\t5100\n", False, False, 1 + 140 / 100),
        (None, True, False, 0),
        ("chr1\t5000\t5100\n", False, True, 1),
        ("chr1\t5000\t5100\n", True, True, 1),
        ("chr1\t1100\t1110\n", False, True, 3 + 140 / 100),
    ],
    ids=[
        "wgs",
        "panel-on-target",
        "panel-off-target",
        "a-base-unknown",
        "on-a-captured-repeat",
        "on-a-captured-repeat-a-base-unknown",
        "on-target-and-on-a-captured-repeat",
    ],
)
def test_mfsd_weights_each_fragment_by_its_populations_model_at_its_gc(
    tmp_path, monkeypatch, caplog, targets, unknown, captured, weight
):
    """A fragment's GC weight is its own population's at the fragment's length and GC count, which
    mFSD takes from the reference as extraction does, its outer 10 bases left out. On target means
    the fragment, not the read, shares a base with a target. mFSD took one model for the whole run,
    and looked it up at the read's GC when the right-hand mate carried the evidence.

    The fragment [1000, 1200) is 150 G then 50 A, so 140 of its inner 180 bases are G; its right-hand
    read [1150, 1200), the only one over the variant, has none and misses the on-target interval.
    Weights are 1 + GC / 100 off target and 3 + GC / 100 on target. With one base of the reference
    unknown the fragment has no GC count: it is counted, and weighs nothing. Off target on a repeat
    the assay's probes also capture, it counts as 1; a panel run that has no such list says so.
    """
    contig = Contig("chr1", 10000)
    fasta = tmp_path / "ref.fa"
    inside = "G" * 149 + "N" if unknown else "G" * 150
    fasta.write_text(">chr1\n" + "A" * 1000 + inside + "A" * 8850 + "\n")
    pysam.faidx(str(fasta))
    bam = write_bam(
        tmp_path / "s.bam", [FragmentSpec("chr1", 1000, 200)], [contig], fasta, 50
    )
    vcf = tmp_path / "s.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t1171\t.\tA\tT\n"
    )
    off = write_gc_model(tmp_path / "off.parquet", 1, 0.01)
    options = ["-g", str(fasta), "--gc-model", str(off)]
    if targets:
        (tmp_path / "targets.bed").write_text(targets)
        options += ["-T", str(tmp_path / "targets.bed")]
        on = write_gc_model(tmp_path / "on.parquet", 3, 0.01)
        options += ["--gc-model-ontarget", str(on)]
    if captured:
        repeats = tmp_path / "repeats.bed"
        repeats.write_text("chr1\t1000\t1010\n")
        monkeypatch.setattr(AssetManager, "gc_mask", lambda self, assay: repeats)
        options += ["--assay", "xs2"]
    out = tmp_path / "out"
    result = CliRunner().invoke(
        app,
        ["mfsd", "-i", str(bam), "-V", str(vcf), "-o", str(out), "-s", "s", *options],
    )
    assert result.exit_code == 0, result.output
    row = pd.read_csv(out / "s.mFSD.tsv", sep="\t").iloc[0]
    assert int(row["REF_Count"]) == 1, "the fragment was not counted: void"
    assert row["REF_Weighted"] == pytest.approx(weight)
    assert ("no list of captured repeats" in caplog.text) == bool(
        targets and not captured
    )
