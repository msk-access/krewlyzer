"""Every optional stage records what it did, in the real run-all.

run-all carries on past a failed optional stage on purpose. Until now the only trace of a
failure was a log line, and some paths left none: a `--variants` file that does not exist was
skipped silently, a missing `--mfsd-bam` silently ran mFSD on the main BAM with duplex off, and
panel WPS logged its failures at debug.

Each stage is run four ways on the same synthetic sample -- ran, failed on a real broken input,
unavailable, not requested -- and the record must tell them apart (invariant #1: two inputs, two
outputs). The broken input is what a clone that skipped `git lfs pull` has: a pointer file where
a gzipped asset should be.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

import pandas as pd
import pysam
import pytest

import krewlyzer.core.gene_bed as gene_bed_module
from conftest import clean_commit, requires_data
from krewlyzer.assets import AssetManager
from krewlyzer.pon.provenance import MIN_PON_VERSION, format_version

from .runall import SAMPLE, lfs_pointer, outcomes, record, synth_run_all, write_vcf
from .synth import BASELINE, GC_FIT, gc_models_cell, make_sample
from .tool_level import run_extract

pytestmark = [pytest.mark.invariant, requires_data]

ASSET_STAGES = ("region_mds", "gene_fsc", "tfbs", "atac")


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("stage_in"), BASELINE)


@pytest.fixture(scope="module")
def fitted_sample(tmp_path_factory):
    """A sample extraction fits a GC model for. A run is scored against a PON only with every
    population's model (`refuse_uncorrected_scoring`); BASELINE fits none, so its PON runs stop.
    """
    return make_sample(tmp_path_factory.mktemp("stage_fit"), GC_FIT)


@pytest.fixture(scope="module")
def gc_models(fitted_sample, tmp_path_factory):
    """``gc_models`` of a PON whose donors were corrected as `fitted_sample` is in a run: one that
    names others, or none, scores nothing (`refuse_uncorrected_scoring`)."""
    folder = tmp_path_factory.mktemp("stage_donor")
    fmt = ["--output-format", "parquet"]
    return gc_models_cell(run_extract(fitted_sample, folder, fmt, panel=False), SAMPLE)


def _run(sample, out, patches=(), **overrides):
    with pytest.MonkeyPatch.context() as mp:
        for target, name, value in patches:
            mp.setattr(target, name, value)
        code = synth_run_all(sample, out, **overrides)
    assert (
        code is None
    ), f"run-all exited {code}: an optional stage must not stop the run"
    return outcomes(out)


def _everything(sample, out, **overrides):
    """Every optional stage asked for: an assay, a bisulfite BAM, variants, TFBS and ATAC."""
    options = dict(
        assay="xs1",
        bisulfite_bam=sample.bisulfite_bam,
        variants=write_vcf(out.parent / f"{out.name}.vcf"),
        no_tfbs=False,
        no_atac=False,
    )
    options.update(overrides)
    return options


@pytest.fixture(scope="module")
def ran(sample, tmp_path_factory):
    out = tmp_path_factory.mktemp("ran") / "out"
    return _run(sample, out, **_everything(sample, out))


@pytest.fixture(scope="module")
def failed(sample, tmp_path_factory):
    root = tmp_path_factory.mktemp("failed")
    out = root / "out"
    pointer = lfs_pointer(root / "asset.bed.gz")
    # UXM reads a .bam only; a file of junk named .bam fails in the reader
    # (`test_uxm_on_a_bisulfite_bam_it_cannot_read_records_failed`).
    corrupt = root / "bisulfite.cram"
    corrupt.write_bytes(b"not a BAM file")
    patches = (
        # Region-MDS reads the gene BED the asset manager names; gene FSC its own lookup.
        (AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: pointer),
        (gene_bed_module, "get_bundled_gene_bed", lambda *a, **k: pointer),
        (AssetManager, "tfbs_regions", property(lambda self: pointer)),
        (AssetManager, "atac_regions", property(lambda self: pointer)),
    )
    result = _run(
        sample,
        out,
        patches,
        **_everything(
            sample,
            out,
            bisulfite_bam=corrupt,
            mfsd_bam=root / "absent.duplex.bam",
        ),
    )
    return result, out


@pytest.fixture(scope="module")
def unavailable(sample, tmp_path_factory):
    root = tmp_path_factory.mktemp("unavailable")
    out = root / "out"
    absent = root / "absent.bed.gz"
    patches = (
        (AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: None),
        (AssetManager, "tfbs_regions", property(lambda self: absent)),
        (AssetManager, "atac_regions", property(lambda self: absent)),
        (AssetManager, "ocf_regions", property(lambda self: absent)),
    )
    return _run(
        sample,
        out,
        patches,
        **_everything(
            sample,
            out,
            bisulfite_bam=root / "absent.bisulfite.bam",
            variants=root / "absent.vcf",
            ocr_file=None,
        ),
    )


@pytest.fixture(scope="module")
def not_requested_run(sample, tmp_path_factory):
    out = tmp_path_factory.mktemp("not_requested") / "out"
    return _run(sample, out), out


@pytest.fixture(scope="module")
def not_requested(not_requested_run):
    return not_requested_run[0]


@pytest.mark.parametrize("stage", ("uxm", "mfsd", *ASSET_STAGES))
def test_a_stage_that_runs_records_ran_and_one_that_breaks_records_failed(
    stage, ran, failed
):
    failed_outcomes, _ = failed
    assert ran[stage] == ("ran", ""), stage
    status, error = failed_outcomes[stage]
    assert status == "failed", (stage, failed_outcomes[stage])
    assert error and error.isidentifier(), (stage, error)


def test_the_recorded_classes_are_the_real_ones(failed):
    """The classes, not `Exit`: the stage bodies raise, only the commands convert."""
    failed_outcomes, _ = failed
    assert failed_outcomes["mfsd"] == ("failed", "FileNotFoundError")
    assert failed_outcomes["uxm"] == ("failed", "ValueError")
    assert failed_outcomes["gene_fsc"] == ("failed", "BadGzipFile")
    assert all(failed_outcomes[s][1] != "Exit" for s in failed_outcomes)


def test_a_missing_mfsd_bam_fails_mfsd_instead_of_using_the_main_bam(failed):
    """It used to run on the primary BAM with duplex weighting off, and say nothing."""
    _, out = failed
    assert not (out / "S.mFSD.parquet").exists()


def test_a_stage_whose_input_is_missing_records_unavailable(unavailable):
    for stage in ("uxm", "mfsd", "region_mds", "tfbs", "atac", "ocf"):
        assert unavailable[stage] == ("unavailable", ""), stage
    assert unavailable["gene_fsc"] == ("ran", ""), "its gene BED was not withheld"
    # Without targets no on-target OCF was asked for, OCF regions or not: the record says so,
    # since the PON build refuses a donor whose record leaves out a stage it reads.
    assert unavailable["ocf_ontarget"] == ("not_requested", "")


def test_a_stage_nobody_asked_for_records_not_requested(not_requested):
    for stage in ("uxm", "mfsd", *ASSET_STAGES, "region_mds_z"):
        assert not_requested[stage] == ("not_requested", ""), stage


def test_a_run_without_targets_asks_for_no_panel_wps(sample, tmp_path):
    """The panel table is the targets', whatever the assay: without them no fragment is on target
    and every anchor is in the main table. `--assay xs1` alone once measured every fragment over
    the assay's own anchors there."""
    out = tmp_path / "out"
    assert _run(sample, out, assay="xs1")["panel_wps"] == ("not_requested", "")
    assert not (out / "S.WPS.panel.parquet").exists()


def test_without_a_pon_neither_mds_z_score_was_requested(ran, not_requested):
    for result in (ran, not_requested):
        assert result["mds_z"] == ("not_requested", "")
        assert result["mds_z_ontarget"] == ("not_requested", "")
        assert result["region_mds_z"] == ("not_requested", "")


def _maf_of_unusable_rows(path: Path) -> Path:
    """A MAF whose one row has an allele that is not a nucleotide, which mFSD skips."""
    path.write_text(
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "G\tchr1\t1100\tA\tZ\n"
    )
    return path


#: The pipeline's stand-in when a sample has no MAF (FILTER_MAF, SPLIT_MAF): a header with no
#: allele columns, and no rows.
PIPELINE_PLACEHOLDER_MAF = (
    "Hugo_Symbol\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
)


@pytest.mark.parametrize(
    "rows",
    ["none", "none_usable", "pipeline_placeholder", "placeholder_then_blank_line"],
)
def test_a_variants_file_with_no_variants_records_no_variants(
    rows, sample, tmp_path, caplog
):
    """No variant mFSD would score. A MAF of unusable rows was counted by its lines: mFSD ran on
    it and wrote a table of no rows, recorded `ran`. The pipeline's placeholder, refused by mFSD's
    parser for the allele columns it lacks, would have recorded `failed` for every sample the
    pipeline ran without variants, with a warning about columns no row needs; and a blank line
    after it was read as a row that needed them."""
    out = tmp_path / "out"
    if rows == "none":
        variants = write_vcf(tmp_path / "empty.vcf", n_variants=0)
    elif rows == "none_usable":
        variants = _maf_of_unusable_rows(tmp_path / "unusable.maf")
    else:
        variants = tmp_path / "s.filtered.maf"
        blank_line = "\n" if rows == "placeholder_then_blank_line" else ""
        variants.write_text(PIPELINE_PLACEHOLDER_MAF + blank_line)
    with caplog.at_level(logging.WARNING):
        outcome = _run(sample, out, variants=variants)["mfsd"]
    assert "missing required column" not in caplog.text
    assert outcome == ("no_variants", "")
    assert not list(out.glob("*.mFSD*"))


@pytest.mark.parametrize(
    "broken, reason",
    [("empty", "is empty (0 bytes)"), ("cut_after_header", "is cut short")],
)
def test_a_variants_file_cut_short_records_mfsd_failed(
    broken, reason, sample, tmp_path, caplog
):
    """run-all counted the variants with Python's gzip reader, which reads a 0-byte `.vcf.gz`, or
    a bgzip one cut after its header, as holding none: it recorded `no_variants`, which the gate
    accepts, wrote no mFSD table and said nothing of the file."""
    vcf = tmp_path / f"{broken}.vcf.gz"
    if broken == "empty":
        vcf.write_bytes(b"")
    else:
        header = write_vcf(tmp_path / "header.vcf", n_variants=0)
        pysam.tabix_compress(str(header), str(vcf))
        vcf.write_bytes(vcf.read_bytes()[:-28])  # without its end-of-file block
    out = tmp_path / "out"
    with caplog.at_level(logging.WARNING):
        assert _run(sample, out, variants=vcf)["mfsd"] == ("failed", "OSError")
    assert f"{vcf.name} {reason}" in caplog.text, caplog.text[-600:]
    assert not list(out.glob("*.mFSD*"))


def _gzip(path: Path) -> Path:
    gz = path.with_name(path.name + ".gz")
    gz.write_bytes(gzip.compress(path.read_bytes()))
    return gz


def _mfsd_table(out: Path) -> pd.DataFrame:
    (table,) = out.glob("*.mFSD.parquet")
    return pd.read_parquet(table)


def test_a_gzipped_vcf_gives_the_same_mfsd_as_the_plain_one(sample, tmp_path):
    """A `.vcf.gz` stopped run-all before any stage ran.

    run-all counted the variant lines with a plain-text read, which fails on
    gzip's first byte, and the Rust reader had the same flaw. Same calls,
    compressed or not, must give the same table.
    """
    plain = write_vcf(tmp_path / "s.vcf", n_variants=3)
    tables = {}
    for name, variants in (("plain", plain), ("gz", _gzip(plain))):
        out = tmp_path / name
        assert _run(sample, out, variants=variants)["mfsd"] == ("ran", ""), name
        tables[name] = _mfsd_table(out)
    assert len(tables["plain"]) == 3
    pd.testing.assert_frame_equal(tables["gz"], tables["plain"])


def test_a_gzipped_vcf_with_no_variants_records_no_variants(sample, tmp_path):
    empty = _gzip(write_vcf(tmp_path / "empty.vcf", n_variants=0))
    assert _run(sample, tmp_path / "out", variants=empty)["mfsd"] == (
        "no_variants",
        "",
    )


def test_a_recorded_error_never_contains_a_path(failed):
    """Sample directories are named for the patient (invariant #4)."""
    failed_outcomes, out = failed
    row = record(out)
    for stage in failed_outcomes:
        value = str(row[f"{stage}_error"])
        assert "/" not in value and str(out.parent) not in value, (stage, value)


def test_a_rerun_after_a_failure_records_ran(sample, tmp_path):
    out = tmp_path / "out"
    corrupt = tmp_path / "bisulfite.cram"
    corrupt.write_bytes(b"not a BAM file")
    assert _run(sample, out, bisulfite_bam=corrupt)["uxm"][0] == "failed"
    assert _run(sample, out, bisulfite_bam=sample.bisulfite_bam)["uxm"] == ("ran", "")


def test_uxm_on_a_bisulfite_bam_it_cannot_read_records_failed(sample, tmp_path):
    """UXM wrote a table that counted nothing and recorded `ran`: for a BAM with no index (every
    row carried the error as a fifth field) and for a file of junk named `.bam`."""
    unindexed = tmp_path / "unindexed.bam"
    unindexed.write_bytes(sample.bisulfite_bam.read_bytes())
    junk = tmp_path / "junk.bam"
    junk.write_bytes(b"not a BAM file")
    for bam in (unindexed, junk):
        out = tmp_path / bam.stem
        assert _run(sample, out, bisulfite_bam=bam)["uxm"] == ("failed", "OSError"), bam
        assert not list(out.glob("S.UXM.*")), bam


def test_uxm_on_the_sample_s_own_bam_records_failed(sample, tmp_path):
    """No read of the sample's own BAM is over a marker: UXM classified nothing, wrote `0 0 0`."""
    out = tmp_path / "out"
    assert _run(sample, out, bisulfite_bam=sample.bam)["uxm"] == (
        "failed",
        "ValueError",
    )
    assert not list(out.glob("S.UXM.*"))


def test_a_single_tool_never_writes_not_requested_over_run_all(sample, tmp_path):
    """`krewlyzer fsc`, rerun with run-all's settings, did not attempt TFBS: it must leave
    run-all's `ran` alone rather than record `not_requested`. (Rerun without the assay, it is
    refused before any work: `test_configuration_guard_runs.py`.)"""
    from krewlyzer.core.unified_processor import run_features

    out = tmp_path / "out"
    before = _run(sample, out, assay="xs1", no_tfbs=False)
    assert before["gene_fsc"] == ("ran", "") and before["tfbs"] == ("ran", "")
    run_features(
        bed_path=out / "S.bed.gz",
        output_dir=out,
        sample_name="S",
        assay="xs1",
        enable_fsc=True,
        fsc_bins=sample.assets.bins,
        gc_correct=False,
        output_format="parquet",
        threads=1,
        compress=False,
    )
    assert outcomes(out) == before


def test_a_single_region_mds_after_a_failed_run_all_records_ran(sample, tmp_path):
    """The single tool records its own outcome: rerunning it is how a failure gets fixed."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "out"
    pointer = lfs_pointer(tmp_path / "genes.bed.gz")
    patch = ((AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: pointer),)
    assert _run(sample, out, patch, assay="xs1")["region_mds"][0] == "failed"

    result = CliRunner().invoke(
        app,
        [
            "region-mds",
            str(sample.bam),
            str(sample.reference),
            str(out),
            "--assay",
            "xs1",
            "--sample-name",
            "S",
            "--skip-pon",
            "--skip-target-regions",  # run-all's: synth_run_all skips the targets
            "--output-format",
            "parquet",
        ],
    )
    assert result.exit_code == 0, result.output
    assert outcomes(out)["region_mds"] == ("ran", "")


def _pon_without_mds_baseline(path: Path, gc_models: str) -> Path:
    """A PON the loader accepts, with no MDS baseline, as a BED-built PON has none."""
    import pandas as pd

    pd.DataFrame(
        [
            {
                "table": "metadata",
                "schema_version": "1.0",
                "assay": "xs1",
                "n_samples": 21.0,
                "krewlyzer_version": format_version(MIN_PON_VERSION),
                "gc_models": gc_models,
            }
        ]
    ).to_parquet(path)
    return path


def test_a_pon_without_an_mds_baseline_gives_mds_z_unavailable(
    fitted_sample, tmp_path, gc_models
):
    """No MDS baseline is not a failed z-score."""
    pon = _pon_without_mds_baseline(tmp_path / "no_mds.pon.parquet", gc_models)
    result = _run(fitted_sample, tmp_path / "out", pon_model=pon, skip_pon=False)
    assert result["mds_z"] == ("unavailable", "")
    assert result["region_mds_z"] == ("not_requested", ""), "no assay, so no Region-MDS"


@clean_commit
def test_a_cached_motif_step_leaves_the_motif_records_alone(
    fitted_sample, tmp_path, gc_models
):
    """A rerun that reuses the motif tables (same PON) neither wrote nor z-scored them; their
    record stands, failures included: `motif` says the run that wrote them counted motifs.

    TSV, because the motif cache check looks for `.tsv` names only (noted in the plan, not
    fixed here). The earlier failure is written into the record by hand: it is what a rewrite
    from the reusing run would lose.
    """
    import pandas as pd

    out = tmp_path / "out"
    pon = _pon_without_mds_baseline(tmp_path / "no_mds.pon.parquet", gc_models)
    _run_tsv(fitted_sample, out, pon_model=pon, skip_pon=False)
    path = out / "S.metadata.tsv"
    row = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    row["mds_z_status"], row["mds_z_error"] = "failed", "OSError"
    row.to_csv(path, sep="\t", index=False)
    _run_tsv(fitted_sample, out, pon_model=pon, skip_pon=False)
    assert _outcomes_tsv(out)["mds_z"] == ("failed", "OSError")
    assert _outcomes_tsv(out)["motif"] == ("ran", "")
    assert _outcomes_tsv(out)["uxm"] == ("not_requested", ""), "the rest is rewritten"


def _run_tsv(sample, out, **overrides):
    assert synth_run_all(sample, out, output_format="tsv", **overrides) is None


def _outcomes_tsv(out: Path) -> dict:
    import pandas as pd

    row = pd.read_csv(
        out / "S.metadata.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    return {
        c[: -len("_status")]: (
            row[c].iloc[0],
            row[c.replace("_status", "_error")].iloc[0],
        )
        for c in row.columns
        if c.endswith("_status")
    }


# ---------------------------------------------------------------------------
# What run-all's own validation.json makes of the record
# ---------------------------------------------------------------------------


def _validation(out: Path) -> dict:
    import json

    return json.loads((out / "S.validation.json").read_text())


def _stage_findings(out: Path, finding_id: str) -> list:
    return [f for f in _validation(out)["findings"] if f["id"] == finding_id]


def test_run_all_reports_each_failed_stage_with_its_reason(failed):
    """At ERROR when the stage's tables are consumed, else WARN: under `--strict-validation`
    this is exactly today's outcome, with the reason instead of "absent"."""
    failed_outcomes, out = failed
    reported = {
        stage: f["severity"]
        for f in _stage_findings(out, "STAGE.FAILED")
        for stage in failed_outcomes
        if f["message"].startswith(f"{stage} ")
    }
    assert reported == {
        "uxm": "warn",
        "mfsd": "warn",
        "region_mds": "error",
        "gene_fsc": "error",
        "tfbs": "error",
        "atac": "error",
    }
    absent = {
        f["id"] for f in _validation(out)["findings"] if f["id"].endswith(".ABSENT")
    }
    assert not absent & {
        "MDS.gene.ABSENT",
        "FSC.gene.ABSENT",
        "TFBS.ABSENT",
        "mFSD.ABSENT",
    }


def test_a_recorded_error_never_reaches_validation_json_as_a_path(failed):
    """Checked where it is published, not only where it is written (invariant #4)."""
    _, out = failed
    text = (out / "S.validation.json").read_text()
    assert str(out.parent) not in text
    for finding in _stage_findings(out, "STAGE.FAILED"):
        assert "/" not in finding["message"], finding["message"]


def _stage_tables(out: Path, stage: str) -> list:
    """The stage's tables the folder holds, in any format."""
    from krewlyzer.core.output_utils import TABLE_EXTENSIONS
    from krewlyzer.validate.contract import STAGE_TABLES

    return [
        name
        for suffix in STAGE_TABLES[stage]
        for ext in TABLE_EXTENSIONS
        if (out / (name := f"S{suffix.removesuffix('.parquet')}{ext}")).exists()
    ]


def _signatures(out: Path) -> dict:
    """Each stage table the folder holds, by name, with what tells one copy from another."""
    from krewlyzer.validate.contract import STAGE_TABLES

    return {
        name: ((out / name).stat().st_ino, (out / name).stat().st_mtime_ns)
        for stage in STAGE_TABLES
        for name in _stage_tables(out, stage)
    }


def _e1_step_fails(*args, **kwargs):
    raise RuntimeError("the E1 step failed")


@clean_commit
@pytest.mark.parametrize(
    "rerun, expected",
    [
        ("broken_genes_no_variants", {"region_mds": "failed", "mfsd": "no_variants"}),
        (
            "no_genes_or_tfbs_regions",
            {"region_mds": "unavailable", "tfbs": "unavailable"},
        ),
        ("gene_fsc_fails_after_writing", {"gene_fsc": "failed"}),
        (
            "tfbs_and_variants_turned_off",
            {"tfbs": "not_requested", "mfsd": "not_requested"},
        ),
    ],
)
def test_a_rerun_keeps_no_earlier_table_of_a_stage_it_did_not_run(
    rerun, expected, sample, tmp_path
):
    """A rerun that failed region-MDS, found its gene BED or TFBS regions missing, found no
    variant mFSD could score, or was not asked for TFBS or mFSD left the first run's tables in the
    folder -- `MDS.gene`, `mFSD`, `TFBS` and its `.sync` -- which downstream and `features.json`
    read as this run's. What a failed stage wrote in this run before it failed is this run's, and
    stays for the gate to report."""
    from krewlyzer.core import fsc_processor
    from krewlyzer.validate.contract import STAGE_TABLES

    out = tmp_path / "out"
    first = _run(
        sample,
        out,
        assay="xs1",
        variants=write_vcf(tmp_path / "one.vcf"),
        no_tfbs=False,
    )
    assert {stage: first[stage][0] for stage in expected} == dict.fromkeys(
        expected, "ran"
    )
    assert all(_stage_tables(out, stage) for stage in expected)
    before = _signatures(out)

    patches: tuple = ()
    variants = write_vcf(tmp_path / "again.vcf")
    no_tfbs = False
    if rerun == "broken_genes_no_variants":
        genes = lfs_pointer(tmp_path / "genes.bed.gz")
        patches = (
            (AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: genes),
        )
        variants = write_vcf(tmp_path / "none.vcf", n_variants=0)
    elif rerun == "no_genes_or_tfbs_regions":
        absent = tmp_path / "absent.bed.gz"
        patches = (
            (AssetManager, "get_gene_bed_for_mode", lambda self, assay=None: None),
            (AssetManager, "tfbs_regions", property(lambda self: absent)),
        )
    elif rerun == "gene_fsc_fails_after_writing":
        patches = ((fsc_processor, "filter_fsc_to_e1", _e1_step_fails),)
    else:
        variants, no_tfbs = None, True
    second = _run(sample, out, patches, assay="xs1", variants=variants, no_tfbs=no_tfbs)

    assert {stage: second[stage][0] for stage in expected} == expected
    after = _signatures(out)
    for stage, (status, _) in second.items():
        if stage in STAGE_TABLES and status != "ran":
            earlier = [
                n for n in _stage_tables(out, stage) if after[n] == before.get(n)
            ]
            assert not earlier, (stage, status, earlier)
    if "tfbs" in expected:
        assert not list(out.glob("S.TFBS.*")), "the .sync tables too"
    stale = {f["table"] for f in _stage_findings(out, "STAGE.STALE_TABLE")}
    if rerun == "gene_fsc_fails_after_writing":
        assert {".FSC.gene.parquet", ".FSC.regions.parquet"} <= stale
        assert "S.FSC.regions.e1only.parquet" not in after, "the first run's, unchanged"
    else:
        assert not stale
    assert not _stage_findings(out, "STAGE.UNEXPECTED_TABLE")


@clean_commit
def test_a_table_run_all_cannot_remove_stops_it_with_the_whole_record_written(
    sample, tmp_path, monkeypatch, caplog
):
    """An earlier table that could not be removed stopped run-all before the record said why:
    removed beside the feature pass's record, an unremovable `TFBS` table ended the run with
    mFSD, which run-all records after, still `ran` from the first run beside its old table.
    """
    import pathlib

    out = tmp_path / "out"
    _run(sample, out, variants=write_vcf(tmp_path / "one.vcf"), no_tfbs=False)
    absent = tmp_path / "absent.bed.gz"
    monkeypatch.setattr(AssetManager, "tfbs_regions", property(lambda self: absent))
    unlink = pathlib.Path.unlink

    def refuse(path, *args, **kwargs):
        if path.name == "S.TFBS.parquet":
            raise PermissionError(13, "Permission denied")
        return unlink(path, *args, **kwargs)

    monkeypatch.setattr(pathlib.Path, "unlink", refuse)
    with caplog.at_level(logging.ERROR):
        code = synth_run_all(
            sample,
            out,
            variants=write_vcf(tmp_path / "none.vcf", n_variants=0),
            no_tfbs=False,
        )
    assert code == 1
    assert "cannot remove S.TFBS.parquet" in caplog.text, caplog.text[-600:]
    held = outcomes(out)
    assert (held["tfbs"], held["mfsd"]) == (("unavailable", ""), ("no_variants", ""))


def test_no_mds_baseline_is_not_a_missing_z_score(fitted_sample, tmp_path, gc_models):
    out = tmp_path / "out"
    pon = _pon_without_mds_baseline(tmp_path / "no_mds.pon.parquet", gc_models)
    _run(fitted_sample, out, pon_model=pon, skip_pon=False)
    about_mds_z = [
        f
        for f in _validation(out)["findings"]
        if f["column"] == "mds_z" or "mds_z" in f["message"]
    ]
    assert not about_mds_z, about_mds_z


def test_uxm_and_mfsd_not_requested_give_no_finding(not_requested_run):
    _, out = not_requested_run
    tables = {".UXM.parquet", ".mFSD.parquet"}
    assert not [f for f in _validation(out)["findings"] if f["table"] in tables]


def test_a_single_region_entropy_after_a_failed_run_all_records_ran(sample, tmp_path):
    """`region-entropy` writes the TFBS and ATAC tables without `run_features`; rerunning it
    must clear run-all's `failed`, or the fixed tables read as stale."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "out"
    pointer = lfs_pointer(tmp_path / "regions.bed.gz")
    patch = ((AssetManager, "tfbs_regions", property(lambda self: pointer)),)
    assert _run(sample, out, patch, no_tfbs=False)["tfbs"][0] == "failed"

    result = CliRunner().invoke(
        app,
        [
            "region-entropy",
            "-i",
            str(out / "S.bed.gz"),
            "-o",
            str(out),
            "-s",
            "S",
            "--no-atac",
            "--skip-pon",
            "--no-gc-correct",
            "--output-format",
            "parquet",
        ],
    )
    assert result.exit_code == 0, result.output
    assert outcomes(out)["tfbs"] == ("ran", "")
    assert outcomes(out)["atac"] == ("not_requested", ""), "not touched: it was not run"


@pytest.mark.parametrize(
    "tool, stage, asset, options",
    [
        ("region-entropy", "tfbs", "tfbs", ["--no-atac"]),
        ("region-entropy", "atac", "atac", ["--no-tfbs"]),
        ("fsc", "gene_fsc", "genes", ["-b", "{bins}"]),
    ],
)
def test_a_single_tool_whose_stage_failed_exits_1_naming_it(
    sample, tmp_path, caplog, tool, stage, asset, options
):
    """A single tool asked for its stages alone, so one that failed is the tool's failure: it
    exits 1 naming the stage, with the failure recorded. Each exited 0 with its table missing
    and a WARNING the only trace; region-entropy exited 1 when it called Rust itself. run-all
    carries on past a failed stage (`failed`)."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "out"
    _run(sample, out, assay="xs1")
    pointer = lfs_pointer(tmp_path / "asset.bed.gz")
    target, name, value = {
        "tfbs": (AssetManager, "tfbs_regions", property(lambda self: pointer)),
        "atac": (AssetManager, "atac_regions", property(lambda self: pointer)),
        "genes": (gene_bed_module, "get_bundled_gene_bed", lambda *a, **k: pointer),
    }[asset]
    own = [o.format(bins=sample.assets.bins) for o in options]
    with pytest.MonkeyPatch.context() as mp, caplog.at_level(logging.ERROR):
        mp.setattr(target, name, value)
        result = CliRunner().invoke(
            app,
            [
                tool,
                *("-i", str(out / "S.bed.gz"), "-o", str(out), "-s", "S"),
                *("--assay", "xs1", "--skip-target-regions", "--skip-pon"),
                *("--no-gc-correct", "--output-format", "parquet"),
                *own,
            ],
        )
    assert result.exit_code == 1, caplog.text
    assert f"{stage} failed (" in caplog.text, caplog.text
    assert outcomes(out)[stage][0] == "failed"


def test_a_raw_entropy_file_that_cannot_be_removed_does_not_stop_the_run(
    sample, tmp_path, caplog
):
    """TFBS's raw file is removed whatever its stage did, and an error removing it escaped the
    stage: run-all stopped before ATAC ran, with no stage recorded. A folder in the raw file's
    place fails both the stage and the removal."""
    out = tmp_path / "out"
    (out / "S.TFBS.raw.tsv").mkdir(parents=True)
    with caplog.at_level(logging.WARNING):
        recorded = _run(sample, out, no_tfbs=False, no_atac=False)
    assert recorded["tfbs"][0] == "failed"
    assert recorded["atac"][0] == "ran"
    assert "Could not remove S.TFBS.raw.tsv" in caplog.text


@clean_commit
def test_a_single_tool_in_another_format_after_a_failed_run_all_leaves_no_stale_table(
    sample, tmp_path
):
    """region-entropy at its default `-F tsv` rewrote `.TFBS.tsv`, and the `.TFBS.parquet`
    downstream reads stayed the first run's. It is now refused before writing (the folder's
    `table_formats`), and the failed run-all before it removed the first run's TFBS tables, so
    none is left to be read as this run's."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.validate.gate import check_sample

    out = tmp_path / "out"
    _run(sample, out, no_tfbs=False)  # TFBS.parquet written
    pointer = lfs_pointer(tmp_path / "regions.bed.gz")
    patch = ((AssetManager, "tfbs_regions", property(lambda self: pointer)),)
    assert _run(sample, out, patch, no_tfbs=False)["tfbs"][0] == "failed"

    result = CliRunner().invoke(
        app,
        [
            "region-entropy",
            "-i",
            str(out / "S.bed.gz"),
            "-o",
            str(out),
            "-s",
            "S",
            "--no-atac",
            "--skip-pon",
            "--no-gc-correct",
        ],
    )
    assert result.exit_code == 1, result.output
    assert "table_formats" in result.output
    assert not (out / "S.TFBS.tsv").exists()
    assert outcomes(out)["tfbs"][0] == "failed"
    assert not _stage_tables(out, "tfbs")
    assert not [f for f in check_sample("S", out)[0] if f.id == "STAGE.STALE_TABLE"]


def _mds_pon(path: Path, gc_models: str) -> Path:
    """A PON the loader accepts that can score the whole-sample MDS."""
    import pandas as pd

    pd.DataFrame(
        [
            {
                "table": "metadata",
                "schema_version": "1.0",
                "assay": "xs1",
                "n_samples": 21.0,
                "krewlyzer_version": format_version(MIN_PON_VERSION),
                "gc_models": gc_models,
            },
            {"table": "mds_baseline", "mds_mean": 0.9, "mds_std": 0.05},
        ]
    ).to_parquet(path)
    return path


def test_cached_motif_tables_made_without_the_pon_now_in_use_are_redone(
    fitted_sample, tmp_path, gc_models
):
    """The motif cache skipped the step whatever the PON: a run without one, then with one,
    shipped `pon_applied=True` with an unscored MDS."""
    import pandas as pd

    out = tmp_path / "out"
    _run_tsv(fitted_sample, out)
    assert _outcomes_tsv(out)["mds_z"] == ("not_requested", "")
    _run_tsv(
        fitted_sample,
        out,
        pon_model=_mds_pon(tmp_path / "mds.pon.parquet", gc_models),
        skip_pon=False,
    )
    assert _outcomes_tsv(out)["mds_z"] == ("ran", "")
    assert "mds_z" in pd.read_csv(out / "S.MDS.tsv", sep="\t", comment="#").columns


def test_cached_motif_tables_are_redone_when_the_record_names_the_pon_but_mds_was_not_scored(
    fitted_sample, tmp_path, gc_models
):
    """A single tool can raise `pon_applied` and name the PON (it scored its own tables), while
    the motif tables from the earlier run were never scored. A later run-all with that PON must
    not reuse them (review of #88 PR B)."""
    import pandas as pd

    from krewlyzer.core.output_provenance import record_pon_used
    from krewlyzer.core.pon_integration import load_requested_pon

    out = tmp_path / "out"
    _run_tsv(fitted_sample, out)
    pon_path = _mds_pon(tmp_path / "mds.pon.parquet", gc_models)
    record_pon_used(
        out,
        "S",
        load_requested_pon(
            pon_path, targets=None, assay=None, output_format="tsv", compress=False
        ),
        pon_path,
        output_format="tsv",
        compress=False,
    )
    assert _outcomes_tsv(out)["mds_z"] == ("not_requested", "")

    _run_tsv(fitted_sample, out, pon_model=pon_path, skip_pon=False)
    assert _outcomes_tsv(out)["mds_z"] == ("ran", "")
    assert "mds_z" in pd.read_csv(out / "S.MDS.tsv", sep="\t", comment="#").columns


# -- the motif cache, by format (Greptile on #98 review, F5) ---------------------------------
#
# The cache looked for `.tsv` names only, so a Parquet run-all into a folder a TSV run used
# skipped the motif step and wrote no Parquet motif tables. That sequence is now refused before
# anything is written (`test_a_tsv_run_all_then_a_parquet_run_all_is_refused`), so the cache only
# ever sees its own format.

_MOTIF_TABLES = ("EndMotif", "EndMotif1mer", "BreakPointMotif", "MDS")


@clean_commit
def test_a_parquet_run_reuses_its_own_motif_tables(sample, tmp_path):
    """The other half: under Parquet the cache never fired at all."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out, output_format="parquet") is None
    before = {t: (out / f"S.{t}.parquet").stat().st_mtime_ns for t in _MOTIF_TABLES}
    assert synth_run_all(sample, out, output_format="parquet") is None
    after = {t: (out / f"S.{t}.parquet").stat().st_mtime_ns for t in _MOTIF_TABLES}
    assert after == before, "the motif step ran again with nothing changed"


def test_a_parquet_run_with_a_pon_does_not_reuse_unscored_motif_tables(
    fitted_sample, tmp_path, gc_models
):
    """Guard: a format-aware cache must still check the PON."""
    import pandas as pd

    out = tmp_path / "out"
    assert synth_run_all(fitted_sample, out, output_format="parquet") is None
    pon_path = _mds_pon(tmp_path / "mds.pon.parquet", gc_models)
    assert (
        synth_run_all(
            fitted_sample,
            out,
            output_format="parquet",
            pon_model=pon_path,
            skip_pon=False,
        )
        is None
    )
    assert "mds_z" in pd.read_parquet(out / "S.MDS.parquet").columns


# -- a rewritten table owns its z-score stage (Greptile on #98, F1) ---------------------------


def _mds_z_findings(out: Path) -> list:
    """The gate run now, on the folder as it is: `S.validation.json` is what run-all wrote, before
    any single tool ran after it."""
    from krewlyzer.validate.gate import check_sample

    return [
        f.to_dict()
        for f in check_sample("S", out)[0]
        if f.column in ("mds_z", "mds_e1_z") or "mds_z" in f.message
    ]


def test_motif_without_a_pon_after_a_scored_run_records_its_mds_z_as_not_requested(
    fitted_sample, tmp_path, gc_models
):
    """`motif --skip-pon` rewrites `MDS` with no `mds_z`. Its `not_requested` was dropped as
    "not attempted", so run-all's `mds_z=ran` stayed and the gate required the missing column.
    """
    out = tmp_path / "out"
    pon = _mds_pon(tmp_path / "mds.pon.parquet", gc_models)
    assert synth_run_all(fitted_sample, out, pon_model=pon, skip_pon=False) is None
    assert outcomes(out)["mds_z"] == ("ran", "")

    from typer.testing import CliRunner

    from krewlyzer.cli import app

    result = CliRunner().invoke(
        app,
        [
            "motif",
            "-i",
            str(fitted_sample.bam),
            "--reference",
            str(fitted_sample.reference),
            "-o",
            str(out),
            "--sample-name",
            "S",
            "--skip-pon",
            "--skip-target-regions",
            # run-all's blacklist: with the bundled one, motif would count other fragments than
            # the folder's BED holds, and is refused.
            "-x",
            str(fitted_sample.assets.blacklist),
            "--output-format",
            "parquet",
        ],
    )
    assert result.exit_code == 0, result.output
    assert outcomes(out)["mds_z"] == ("not_requested", "")
    # The record is now true, and the gate still flags the table: the sample stays recorded as
    # PON-scored, and downstream would read its MDS so (review of the branch).
    flagged = [f for f in _mds_z_findings(out) if f["table"] == ".MDS.parquet"]
    assert flagged and all("not_requested" in f["message"] for f in flagged), flagged


def test_region_mds_without_a_pon_records_its_z_scores_as_not_requested(
    sample, tmp_path
):
    """The same for `region-mds --skip-pon` and `MDS.gene`."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.core.output_provenance import Outcome, record_stage_outcomes

    out = tmp_path / "out"
    _run(sample, out, assay="xs1")
    # As a run-all scored against a PON with a Region-MDS baseline leaves it.
    record_stage_outcomes(
        out,
        "S",
        {"region_mds_z": Outcome("ran")},
        output_format="parquet",
        compress=False,
    )
    result = CliRunner().invoke(
        app,
        [
            "region-mds",
            str(sample.bam),
            str(sample.reference),
            str(out),
            "--assay",
            "xs1",
            "--sample-name",
            "S",
            "--skip-pon",
            "--skip-target-regions",  # run-all's: synth_run_all skips the targets
            "--output-format",
            "parquet",
        ],
    )
    assert result.exit_code == 0, result.output
    assert outcomes(out)["region_mds_z"] == ("not_requested", "")


def test_a_single_tool_still_leaves_a_table_stage_it_did_not_run_alone(
    sample, tmp_path
):
    """Guard: only a stage whose outputs a tool rewrote is recorded. `fsc` without an assay did
    not run gene FSC, whatever the record says about it."""
    from krewlyzer.core.output_provenance import Outcome, record_stage_outcomes
    from krewlyzer.core.unified_processor import run_features

    out = tmp_path / "out"
    _run(sample, out)
    record_stage_outcomes(
        out,
        "S",
        {"gene_fsc": Outcome.failed(RuntimeError("x"))},
        output_format="parquet",
        compress=False,
    )
    run_features(
        bed_path=out / "S.bed.gz",
        output_dir=out,
        sample_name="S",
        enable_fsc=True,
        fsc_bins=sample.assets.bins,
        gc_correct=False,
        threads=1,
        output_format="parquet",
        compress=False,
    )
    assert outcomes(out)["gene_fsc"] == ("failed", "RuntimeError")
