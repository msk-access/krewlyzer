"""region-entropy and run-all's mFSD find, check and report a sample's GC factor tables the way
run-all's feature pass does (`resolve_feature_gc_tables`, `report_gc_tables`).

region-entropy and run-all's mFSD looked the tables up themselves, with `resolve_gc_factors`, and
each missed part of what the feature pass does:

- region-entropy warned of a missing off-target table without saying whether re-extracting helps
  (for a dense panel it does not). It said nothing when a panel had no on-target table and its
  on-target fragments fell back to the off-target one. And it recorded neither table, so the
  sample's GC columns never appeared; extraction records them now (`test_gc_choice_record.py`).
- It handed Rust a table it had never read, so an unreadable one ended in a traceback.
- Its `--gc-factors` corrected with a table other than the sample's, which the sample's record,
  holding one choice, cannot describe; it is removed.
- run-all's mFSD looked the tables up a second time, unchecked, and repeated the feature pass's
  warnings without their remedy.

The panel tables chosen by their regions, gene FSC and region MDS, count their own population
only: the on-target fragments, the population their GC table is fitted on.
"""

from __future__ import annotations

import logging

import pandas as pd
import pysam
import pytest
from typer.testing import CliRunner

from conftest import clean_commit, requires_data
from krewlyzer.assets import AssetManager
from krewlyzer.cli import app
from krewlyzer.core import gene_bed as gene_bed_module

from .pon_donor import dense_panel, extract, factor_tables
from .runall import SAMPLE, outcomes, synth_run_all, write_vcf
from .synth import (
    PANEL_GENE_HEADER,
    Contig,
    FragmentSpec,
    make_reference,
    write_bam,
    write_factor_table,
)

pytestmark = [pytest.mark.invariant, requires_data]


@pytest.fixture(scope="module")
def dense(tmp_path_factory):
    """(sample, targets): a panel whose targets hold all but a sliver of the fragments, so
    extraction fits an on-target table and no off-target one."""
    return dense_panel(tmp_path_factory.mktemp("consumers_in"))


@pytest.fixture(scope="module")
def chr1(dense):
    """Targets on chr1 only: chr2's fragments are off-target, so extraction fits both tables."""
    sample, _ = dense
    targets = sample.directory.parent / "chr1.bed"
    targets.write_text("chr1\t0\t300000\n")
    return targets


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


def test_without_an_off_target_table_region_entropy_warns_with_the_remedy(
    dense, tmp_path, caplog
):
    """The dense panel: extraction fitted no off-target table, and nothing could. The warning
    says so, and how to get one when something can, as run-all's does."""
    sample, targets = dense
    out = tmp_path / "out"
    bed = _extracted(sample, out, targets)
    with caplog.at_level(logging.WARNING):
        result = _region_entropy(sample, bed, out, targets)
    assert result.exit_code == 0, result.output
    assert any(
        "GC factors (off-target)" in m
        and "nothing to fit" in m
        and "re-extract with GC correction" in m
        for m in _warnings(caplog)
    ), _warnings(caplog)


def test_a_panel_without_an_on_target_table_warns_that_its_fragments_run_uncorrected(
    dense, chr1, tmp_path, caplog
):
    """No on-target table beside the BED: the on-target fragments run uncorrected, never with
    the off-target table, and the warning says so. They were corrected with the off-target
    table, which Rust logged at debug only. Into a folder with no record: in extraction's own,
    the record names the table removed, and region-entropy stops instead.
    """
    sample, _ = dense
    out = tmp_path / "out"
    bed = _extracted(sample, out, chr1)
    fitted = factor_tables(out, "on_target")
    assert fitted, "extraction fitted no on-target table to remove"
    for name in fitted:
        (out / name).unlink()
    with caplog.at_level(logging.WARNING):
        result = _region_entropy(sample, bed, tmp_path / "elsewhere", chr1)
    assert result.exit_code == 0, result.output
    assert any(
        "GC factors (on-target)" in m
        and "without GC correction" in m
        and "fall back" not in m
        for m in _warnings(caplog)
    ), _warnings(caplog)


@pytest.mark.parametrize("panel", ["fitted", "unfittable"])
def test_region_entropy_keeps_the_tables_extraction_recorded(
    dense, chr1, tmp_path, caplog, panel
):
    """Extraction records the tables region-entropy corrects with, and region-entropy keeps them:
    the kind when there is one, and why not when there is none. Invariant 1: the two panels give
    two records. With every table there, nothing warns.
    """
    sample, dense_targets = dense
    targets = chr1 if panel == "fitted" else dense_targets
    out = tmp_path / "out"
    bed = _extracted(sample, out, targets)
    with caplog.at_level(logging.WARNING):
        result = _region_entropy(sample, bed, out, targets)
    assert result.exit_code == 0, result.output
    row = _record(out)
    assert row["gc_factors_ontarget"] == "parquet"  # both panels fit one
    assert bool(row["gc_correction_applied_ontarget"])
    if panel == "fitted":
        assert row["gc_factors_offtarget"] == "parquet"
        assert bool(row["gc_correction_applied_offtarget"])
        assert not [m for m in _warnings(caplog) if "GC factors" in m]
    else:
        assert str(row["gc_factors_offtarget"]).startswith("none:")
        assert not bool(row["gc_correction_applied_offtarget"])


def test_an_unreadable_table_is_refused_before_any_table_is_written(
    dense, chr1, tmp_path, caplog
):
    """A table beside the BED that cannot be read stops the run with a message, before any work,
    as run-all's feature pass does, rather than in a traceback from Rust's loader."""
    sample, _ = dense
    out = tmp_path / "out"
    bed = _extracted(sample, out, chr1)
    (name,) = factor_tables(out, "off_target")
    (out / name).write_bytes(b"not a factor table")
    with caplog.at_level(logging.ERROR):
        result = _region_entropy(sample, bed, out, chr1)
    assert result.exit_code == 1, result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert "cannot be read" in caplog.text, caplog.text
    assert _tfbs_tables(out) == []


def test_gc_factors_is_not_an_option(dense, chr1, tmp_path):
    """`--gc-factors` let region-entropy correct with a table other than the sample's, and the
    record, which holds one choice per sample, then said a later tool's uncorrected features were
    corrected. Every tool corrects only with extraction's table beside the BED."""
    sample, _ = dense
    out = tmp_path / "out"
    bed = _extracted(sample, out, chr1)
    (name,) = factor_tables(out, "off_target")
    result = _region_entropy(sample, bed, out, chr1, "--gc-factors", str(out / name))
    assert result.exit_code == 2, result.output
    assert _tfbs_tables(out) == []


@clean_commit
def test_run_all_mfsd_takes_both_models_and_repeats_no_gc_warning(
    dense, chr1, tmp_path, caplog
):
    """run-all gives mFSD both tables and the targets, so each fragment is weighted by its own
    population's model; it took the on-target table for every fragment. On a rerun over a folder
    whose on-target table is gone (the BED is reused, so nothing fits it again), the feature pass
    warns once, with the remedy, and mFSD runs its on-target fragments uncorrected and adds no
    warning of its own."""
    sample, _ = dense
    out = tmp_path / "out"
    options = dict(
        skip_target_regions=False,
        target_regions=chr1,
        variants=write_vcf(tmp_path / "variants.vcf"),
    )
    with caplog.at_level(logging.INFO):
        assert synth_run_all(sample, out, **options) is None
    (off,) = factor_tables(out, "off_target")
    (on,) = factor_tables(out, "on_target")
    assert _mfsd_models(caplog) == [f"off-target {off}, on-target {on}"]
    fitted = factor_tables(out, "on_target")
    assert fitted, "extraction fitted no on-target table to remove"
    for name in fitted:
        (out / name).unlink()
    caplog.clear()
    with caplog.at_level(logging.INFO):
        assert synth_run_all(sample, out, **options) is None
    about_on_target = [
        m for m in _warnings(caplog) if "on-target" in m and "GC factors" in m
    ]
    assert len(about_on_target) == 1, about_on_target
    assert _mfsd_models(caplog) == [f"off-target {off}, on-target none (uncorrected)"]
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
    "targets, weight",
    [(None, 1.75), ("chr1\t1100\t1110\n", 3.75), ("chr1\t5000\t5100\n", 1.75)],
    ids=["wgs", "panel-on-target", "panel-off-target"],
)
def test_mfsd_weights_each_fragment_by_its_populations_model_at_its_gc(
    tmp_path, targets, weight
):
    """A fragment's GC weight is its own population's factor at the fragment's GC, computed as
    extraction computes the GC the models are fitted on. On target means the fragment, not the
    read, shares a base with a target. mFSD took one table for the whole run, and looked it up at
    the read's GC when the right-hand mate carried the evidence.

    The fragment [1000, 1200) is 150 G then 50 A, 75% GC; its right-hand read [1150, 1200), the
    only one over the variant, is 0% GC and misses the on-target interval. Factors are 1 + GC off
    target and 3 + GC on target."""
    contig = Contig("chr1", 10000)
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + "A" * 1000 + "G" * 150 + "A" * 8850 + "\n")
    pysam.faidx(str(fasta))
    bam = write_bam(
        tmp_path / "s.bam", [FragmentSpec("chr1", 1000, 200)], [contig], fasta, 50
    )
    vcf = tmp_path / "s.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t1171\t.\tA\tT\n"
    )
    options = ["-g", str(fasta), "-F", str(write_factor_table(tmp_path / "off.tsv", 1))]
    if targets:
        (tmp_path / "targets.bed").write_text(targets)
        options += ["-T", str(tmp_path / "targets.bed")]
        on = write_factor_table(tmp_path / "on.tsv", 3)
        options += ["--correction-factors-ontarget", str(on)]
    out = tmp_path / "out"
    result = CliRunner().invoke(
        app,
        ["mfsd", "-i", str(bam), "-V", str(vcf), "-o", str(out), "-s", "s", *options],
    )
    assert result.exit_code == 0, result.output
    row = pd.read_csv(out / "s.mFSD.tsv", sep="\t").iloc[0]
    assert int(row["REF_Count"]) == 1, "the fragment was not counted: void"
    assert row["REF_Weighted"] == pytest.approx(weight)
