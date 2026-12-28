"""A GC factor table exists exactly when a run says it wrote one, and only extraction writes one.

The tools reading a sample's folder take the factor table beside the BED unless extraction's record
says it wrote none (`resolve_gc_factors`), so a table left behind can be used, and a log line naming
a table that was not written sends whoever reads the log after one that does not exist. The ways
that went wrong:

- With `-F both`, Rust wrote the TSV table and then failed on the Parquet one. The record said
  `gc_correction_computed=False` while a `.tsv` table sat in the folder for every tool to use.
- run-all's on-target factor write logged "Wrote 0 ... factors", and the PON build's two writes
  "Computed 0", when nothing was fitted and nothing written.
- A population with no observations at all (a panel whose targets no fragment reaches) was
  skipped at every call site without a word.
- A feature step that found no off-target table beside its BED refitted one from the whole BED,
  on-target fragments included, and corrected with it: after run-all's or the PON build's own
  extraction had fitted none, in every single tool, and in the next run-all over a folder a single
  tool had refitted into, which took that table for extraction's.
"""

from __future__ import annotations

import logging
import re

import pandas as pd
import pysam
import pytest

from conftest import clean_commit, requires_data

from .pon_donor import build_donor, dense_panel, extract, factor_tables
from .runall import SAMPLE, synth_run_all
from .synth import BASELINE, make_sample

pytestmark = [pytest.mark.invariant, requires_data]

#: Every (length bin, GC%) well populated: every bin the reference covers can be fitted.
DENSE = {(b, gc): 10_000 for b in range(188) for gc in range(101)}

#: A log line claiming a count of zero factors, written or computed.
ZERO_CLAIM = re.compile(r"\b(Wrote|Computed) 0\b")


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("factor_writes_in"), BASELINE)


def _extraction(directory, gc_observations):
    from krewlyzer.core.sample_processor import ExtractionResult

    raw = directory / f"{SAMPLE}.bed"
    raw.write_text("chr1\t1000\t1167\t0.5\t1.0\n")
    bed_gz = directory / f"{SAMPLE}.bed.gz"
    pysam.tabix_compress(str(raw), str(bed_gz), force=True)
    raw.unlink()
    return ExtractionResult(
        sample_id=SAMPLE,
        input_path=directory / "in.bam",
        fragment_count=1,
        bed_path=bed_gz,
        gc_observations=gc_observations,
        mapq=20,
        minlen=65,
        maxlen=1000,
        skip_duplicates=True,
        require_proper_pair=True,
        blacklist_sha256="",  # none applied (`blacklist_digest`)
    )


def test_a_format_that_fails_leaves_no_table_in_the_other(tmp_path):
    """`-F both`: the Parquet write fails (its path is a directory, so it cannot be created) after
    the TSV one succeeded. The write fails the extraction, before any record, and no table may be
    found: Rust removes the TSV it wrote.
    """
    from krewlyzer.core.gc_assets import factor_table_base, resolve_gc_factors
    from krewlyzer.core.sample_processor import write_extraction_outputs

    base = factor_table_base(tmp_path, SAMPLE, "off_target")
    (tmp_path / f"{base.name}.parquet").mkdir()

    with pytest.raises(RuntimeError, match="Parquet"):
        write_extraction_outputs(
            _extraction(tmp_path, DENSE), tmp_path, genome="hg19", output_format="both"
        )

    assert list(tmp_path.glob(f"{SAMPLE}.metadata.*")) == []
    assert not (tmp_path / f"{base.name}.tsv").exists(), "half a table was left"
    (tmp_path / f"{base.name}.parquet").rmdir()  # the test's own obstacle, not a table
    bed = tmp_path / f"{SAMPLE}.bed.gz"
    assert not resolve_gc_factors(bed, "off_target").found


def test_both_formats_are_written_when_both_succeed(tmp_path):
    """The rollback is for a failure: a `-F both` run that succeeds keeps both tables."""
    from krewlyzer.core.gc_assets import factor_table_base
    from krewlyzer.core.sample_processor import write_extraction_outputs

    write_extraction_outputs(
        _extraction(tmp_path, DENSE), tmp_path, genome="hg19", output_format="both"
    )

    base = factor_table_base(tmp_path, SAMPLE, "off_target")
    assert (tmp_path / f"{base.name}.tsv").exists()
    assert (tmp_path / f"{base.name}.parquet").is_file()


def _claims(caplog):
    return [r.getMessage() for r in caplog.records if ZERO_CLAIM.search(r.getMessage())]


def _warned_none(caplog, population):
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelno >= logging.WARNING
        and population in r.getMessage()
        and "no factor table written" in r.getMessage()
    ]


def _assert_warned_no_fragments(caplog, population):
    """The missing table was warned about, and for this reason rather than an unfittable one."""
    warned = _warned_none(caplog, population)
    assert warned, f"a {population} population with no fragments went unsaid"
    assert all(f"no {population} fragments" in m.lower() for m in warned), warned


def _unreached_targets(directory):
    """One target no fragment of the synthetic sample reaches: no on-target observations."""
    targets = directory / "unreached.bed"
    targets.write_text("chr2\t299990\t299999\n")
    return targets


def _whole_genome_targets(sample, directory):
    """Targets covering every contig: no off-target observations."""
    targets = directory / "everything.bed"
    targets.write_text("".join(f"{c.name}\t0\t{c.length}\n" for c in sample.contigs))
    return targets


def test_run_all_names_no_on_target_table_it_did_not_write(sample, tmp_path, caplog):
    """A panel run-all on the synthetic sample: too few fragments to fit any factor."""
    out = tmp_path / "out"
    with caplog.at_level(logging.DEBUG):
        code = synth_run_all(
            sample,
            out,
            skip_target_regions=False,
            target_regions=sample.assets.targets,
        )
    assert code is None
    assert not any("correction_factors.ontarget" in p.name for p in out.iterdir())
    assert _claims(caplog) == []
    assert _warned_none(caplog, "on-target"), "an unfitted on-target table went unsaid"


def test_process_sample_names_no_table_it_did_not_write(sample, tmp_path, caplog):
    """`build-pon`'s path, both populations."""
    out = tmp_path / "out"
    with caplog.at_level(logging.DEBUG):
        build_donor(sample, out, sample.assets.targets)
    assert not any("correction_factors" in p.name for p in out.iterdir())
    assert _claims(caplog) == []
    assert _warned_none(caplog, "off-target")
    assert _warned_none(caplog, "on-target")


def test_extract_names_no_on_target_table_it_did_not_write(sample, tmp_path, caplog):
    out = tmp_path / "out"
    with caplog.at_level(logging.DEBUG):
        result = extract(sample, out, sample.assets.targets)
    assert result.exit_code == 0, result.output
    assert not any("correction_factors" in p.name for p in out.iterdir())
    assert _claims(caplog) == []
    assert _warned_none(caplog, "on-target")


# A population with no observations at all is still expected, so its missing table is warned
# about, with that reason. Each write site is pinned: a site that skipped the write when there
# was nothing to fit said nothing, and that is the defect these tests catch.


def test_extract_warns_when_no_fragment_reaches_a_target(sample, tmp_path, caplog):
    out = tmp_path / "out"
    with caplog.at_level(logging.DEBUG):
        result = extract(sample, out, _unreached_targets(tmp_path))
    assert result.exit_code == 0, result.output
    assert not any("correction_factors.ontarget" in p.name for p in out.iterdir())
    _assert_warned_no_fragments(caplog, "on-target")


def test_run_all_warns_when_no_fragment_reaches_a_target(sample, tmp_path, caplog):
    out = tmp_path / "out"
    with caplog.at_level(logging.DEBUG):
        code = synth_run_all(
            sample,
            out,
            skip_target_regions=False,
            target_regions=_unreached_targets(tmp_path),
        )
    assert code is None
    assert not any("correction_factors.ontarget" in p.name for p in out.iterdir())
    _assert_warned_no_fragments(caplog, "on-target")


@pytest.mark.parametrize("population", ["off-target", "on-target"])
def test_process_sample_warns_when_a_population_has_no_fragments(
    sample, tmp_path, caplog, population
):
    targets = (
        _whole_genome_targets(sample, tmp_path)
        if population == "off-target"
        else _unreached_targets(tmp_path)
    )
    with caplog.at_level(logging.DEBUG):
        build_donor(sample, tmp_path / "out", targets)
    _assert_warned_no_fragments(caplog, population)


def test_extraction_outputs_warn_when_nothing_is_off_target(tmp_path, caplog):
    """`write_extraction_outputs`, the off-target write of extract and run-all."""
    from krewlyzer.core.sample_processor import write_extraction_outputs

    with caplog.at_level(logging.DEBUG):
        write_extraction_outputs(
            _extraction(tmp_path, {}), tmp_path, genome="hg19", output_format="parquet"
        )
    assert not any("correction_factors" in p.name for p in tmp_path.iterdir())
    _assert_warned_no_fragments(caplog, "off-target")


# No feature step fits a factor table: with none beside the BED, every path -- run-all, the PON
# build, a single tool -- runs without off-target correction, and only extraction's table is used.


def test_run_all_writes_no_table_its_extraction_could_not_fit(tmp_path, caplog):
    """Extraction fits no off-target table (the on-target one it fits is right), so every feature
    runs without off-target correction, a warning says how to get one, and the record says so; a
    rerun into the folder finds no table beside the BED and does the same.
    """
    dense, targets = dense_panel(tmp_path)
    out = tmp_path / "out"
    for run in ("first", "rerun"):
        caplog.clear()
        with caplog.at_level(
            logging.WARNING, logger="krewlyzer.core.unified_processor"
        ):
            code = synth_run_all(
                dense, out, skip_target_regions=False, target_regions=targets
            )
        assert code is None, f"{run} run-all exited {code}"
        warned = [
            r.getMessage() for r in caplog.records if r.levelno == logging.WARNING
        ]
        assert any(
            "GC factors (off-target)" in m and "re-extract with GC correction" in m
            # the commonest cause, which re-extracting does not cure
            and "nothing to fit" in m
            for m in warned
        ), f"{run}: no warning with the remedy for each cause"
        record = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
        assert not record["gc_correction_computed"], f"{run}: extraction fitted one"
        assert factor_tables(out, "off_target") == [], run
        assert str(record["gc_factors_offtarget"]).startswith("none:"), run
        assert not record["gc_correction_applied_offtarget"], run


def test_run_all_corrects_with_the_table_its_extraction_fitted(tmp_path):
    """The contrast: targets on one contig leave the other off-target, extraction fits its table,
    and run-all records correcting with it. Without this, the test above passes on a run-all that
    never finds a table; that the table it finds changes the features is the next test's.
    """
    dense, _ = dense_panel(tmp_path)
    targets = tmp_path / "chr1.bed"
    targets.write_text("chr1\t0\t300000\n")
    out = tmp_path / "out"
    code = synth_run_all(dense, out, skip_target_regions=False, target_regions=targets)
    assert code is None
    record = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
    assert record["gc_correction_computed"]
    assert factor_tables(out, "off_target") != []
    assert record["gc_factors_offtarget"] in ("parquet", "tsv.gz", "tsv")
    assert record["gc_correction_applied_offtarget"]


def test_process_sample_writes_no_table_its_extraction_could_not_fit(tmp_path):
    """The PON build's own extraction, as run-all's: no off-target table is fitted from the BED."""
    dense, targets = dense_panel(tmp_path)
    out = tmp_path / "out"
    build_donor(dense, out, targets)
    assert factor_tables(out, "off_target") == []


#: Two target sets on chr1 with different GC: the whole contig, its CpG block included; and pieces
#: around that block, two closer than a fragment, one over the blacklist window, one ending at the
#: contig's end.
TARGET_LAYOUTS = {
    "whole-contig": "chr1\t0\t300000\n",
    "split": "chr1\t0\t95000\nchr1\t95100\t96000\nchr1\t125000\t200000\nchr1\t200150\t300000\n",
}


def _bed_intervals(path, contig):
    return [
        (int(fields[1]), int(fields[2]))
        for fields in (line.split("\t") for line in path.read_text().splitlines())
        if fields[0] == contig
    ]


def _target_expected(reference, contig, targets, blacklist, bins):
    """``{(length_bin_min, gc_percent): count}``, by brute force over the reference: at each bin's
    midpoint length, every fragment on ``contig`` that overlaps a target and misses the blacklist,
    at extraction's GC percent (GC over ACGT, rounded half away from zero)."""
    import numpy as np

    seq = np.frombuffer(
        pysam.FastaFile(str(reference)).fetch(contig).upper().encode(), dtype=np.uint8
    )
    gc = np.concatenate([[0], np.cumsum(np.isin(seq, list(b"GC")))])
    acgt = np.concatenate([[0], np.cumsum(np.isin(seq, list(b"ACGT")))])
    counts = {}
    for low, high in bins:
        length = (low + high) // 2
        starts = np.arange(len(seq) - length + 1)
        ends = starts + length
        keep = np.zeros(len(starts), dtype=bool)
        for a, b in _bed_intervals(targets, contig):
            keep |= (starts < b) & (ends > a)
        for a, b in _bed_intervals(blacklist, contig):
            keep &= ~((starts < b) & (ends > a))
        s = starts[keep]
        g, v = gc[s + length] - gc[s], acgt[s + length] - acgt[s]
        x = np.where(v > 0, g / np.maximum(v, 1), 0.0) * 100.0
        pct = (np.floor(x) + (x - np.floor(x) >= 0.5)).astype(int)
        for p, n in zip(*np.unique(pct, return_counts=True)):
            counts[(low, int(p))] = int(n)
    return counts


def _table(out, population):
    from krewlyzer.core.gc_assets import factor_table_base

    return pd.read_parquet(f"{factor_table_base(out, SAMPLE, population)}.parquet")


@pytest.mark.parametrize("layout", sorted(TARGET_LAYOUTS))
def test_each_population_model_is_fitted_against_its_own_expected(tmp_path, layout):
    """The on-target model's expected counts are the fragments extraction could have counted
    on-target, and the off-target model's the genome's. Fitted against the genome, the on-target
    model removed the targets' own GC composition and inverted the bias: on the PON donors' panels
    the median on-target GC dependence went from 1.85 raw to 0.46. Two target sets of different GC
    give two different expected columns, each the brute-force count for its own targets.
    """
    from krewlyzer.core.gc_assets import require_gc_reference

    dense, _ = dense_panel(tmp_path)
    targets = tmp_path / "targets.bed"
    targets.write_text(TARGET_LAYOUTS[layout])
    out = tmp_path / "out"
    result = extract(dense, out, targets)
    assert result.exit_code == 0, result.output

    on = _table(out, "on_target")
    bins = set(zip(on.length_bin_min, on.length_bin_max))
    want = _target_expected(
        dense.reference, "chr1", targets, dense.assets.blacklist, bins
    )
    got = {
        (int(r.length_bin_min), int(r.gc_percent)): int(r.expected)
        for r in on.itertuples()
    }
    assert got == {k: want.get(k) for k in got}

    genome = pd.read_parquet(require_gc_reference("GRCh37"))
    genome = dict(
        zip(zip(genome.length_bin_min, genome.gc_percent), genome.expected_count)
    )
    off = _table(out, "off_target")
    assert len(off) > 0
    assert all(
        int(r.expected) == genome[(int(r.length_bin_min), int(r.gc_percent))]
        for r in off.itertuples()
    )


@pytest.mark.parametrize("gc_correct", [True, False], ids=["gc-on", "gc-off"])
def test_a_panel_extraction_logs_only_the_gc_fits_it_makes(
    tmp_path, caplog, gc_correct
):
    """A panel extraction fits a GC model for each population, so no line says the model uses
    off-target fragments only. The on-target model's expected counts are made, and logged, only
    when that model is fitted: under `--no-gc-correct` they were counted and reported for nothing.
    With correction on the line is there, which shows this test can see the engine's log at all.
    """
    dense, _ = dense_panel(tmp_path)
    targets = tmp_path / "targets.bed"
    targets.write_text(TARGET_LAYOUTS["split"])
    with caplog.at_level(logging.INFO):
        result = extract(
            dense,
            tmp_path / "out",
            targets,
            *([] if gc_correct else ["--no-gc-correct"]),
        )
    assert result.exit_code == 0, result.output
    log = [r.getMessage() for r in caplog.records]
    assert not [
        m for m in log if "off-target reads only" in m or "off-target GC from" in m
    ]
    expected = [m for m in log if "fragments its targets could yield" in m]
    assert bool(expected) == gc_correct, expected


def _arms(sample):
    return sample.directory / "arms.validated.bed"  # written by synth_run_all


def _single_tool(bed, out, targets, arms, gc_correct=True):
    """`krewlyzer fsd`'s path: run_features as a single tool calls it."""
    from krewlyzer._core import Targets
    from krewlyzer.core.unified_processor import run_features

    return run_features(
        bed,
        out,
        SAMPLE,
        enable_fsd=True,
        fsd_arms=arms,
        targets=Targets.read(targets),
        gc_correct=gc_correct,
        output_format="parquet",
        compress=False,
    )


def test_the_table_extraction_fitted_changes_the_features(tmp_path):
    """Invariant 1 for the table's way into the Rust pass: a record saying a table was applied
    proves nothing unless the features change with it. On the panel whose extraction fits an
    off-target table, FSD from that BED differs with and without GC correction, and run-all's
    is the corrected one.
    """
    from krewlyzer.core.output_utils import resolve_table_path

    dense, _ = dense_panel(tmp_path)
    chr1 = tmp_path / "chr1.bed"
    chr1.write_text("chr1\t0\t300000\n")
    out = tmp_path / "out"
    code = synth_run_all(dense, out, skip_target_regions=False, target_regions=chr1)
    assert code is None
    fsd = {}
    for gc_correct in (True, False):
        tool = tmp_path / f"gc_{gc_correct}"
        tool.mkdir()
        outputs = _single_tool(
            out / f"{SAMPLE}.bed.gz", tool, chr1, _arms(dense), gc_correct=gc_correct
        )
        assert outputs.gc_factors_choice["off_target"].found is gc_correct
        fsd[gc_correct] = pd.read_parquet(resolve_table_path(outputs.fsd))
    assert not fsd[True].equals(fsd[False]), "the table changed nothing"
    pd.testing.assert_frame_equal(
        fsd[True], pd.read_parquet(resolve_table_path(out / outputs.fsd.name))
    )


def test_a_single_tool_corrects_as_run_all_does(tmp_path):
    """Invariant 6 on the panel whose extraction fits no off-target table: a single tool reading
    that extraction's BED fits none either, so its table equals run-all's."""
    dense, targets = dense_panel(tmp_path)
    out = tmp_path / "out"
    code = synth_run_all(dense, out, skip_target_regions=False, target_regions=targets)
    assert code is None
    tool = tmp_path / "tool"
    tool.mkdir()
    from krewlyzer.core.output_utils import resolve_table_path

    outputs = _single_tool(out / f"{SAMPLE}.bed.gz", tool, targets, _arms(dense))
    assert factor_tables(tool, "off_target") == []
    assert not outputs.gc_factors_choice["off_target"].found
    # `outputs.fsd` names the .tsv; each run wrote the Parquet table it resolves to.
    pd.testing.assert_frame_equal(
        pd.read_parquet(resolve_table_path(outputs.fsd)),
        pd.read_parquet(resolve_table_path(out / outputs.fsd.name)),
    )


def test_a_single_tool_leaves_no_table_a_run_all_rerun_takes_for_extractions(tmp_path):
    """A single tool run into run-all's folder writes no table beside the BED, so the next run-all
    over that folder still finds none and records it."""
    dense, targets = dense_panel(tmp_path)
    out = tmp_path / "out"
    code = synth_run_all(dense, out, skip_target_regions=False, target_regions=targets)
    assert code is None
    _single_tool(out / f"{SAMPLE}.bed.gz", out, targets, _arms(dense))
    assert factor_tables(out, "off_target") == []
    code = synth_run_all(dense, out, skip_target_regions=False, target_regions=targets)
    assert code is None
    record = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
    assert str(record["gc_factors_offtarget"]).startswith("none:")
    assert not record["gc_correction_applied_offtarget"]


@clean_commit
def test_a_run_all_rerun_does_not_take_an_earlier_builds_refit_for_extractions(
    tmp_path, caplog
):
    """Leftover state from builds before the refit's removal: after extraction fitted no table,
    run-all's feature step refitted one into its own folder, which is the BED's, under
    extraction's name. A rerun reuses the BED its record vouches for, so it found that table
    and corrected with it, beside a record saying extraction computed none. Extraction's record
    is what says whether the table is its own: the rerun runs uncorrected, warns, and records it.
    """
    from krewlyzer.core.output_utils import resolve_table_path

    dense, targets = dense_panel(tmp_path)
    chr1 = tmp_path / "chr1.bed"
    chr1.write_text("chr1\t0\t300000\n")
    fitted = (
        tmp_path / "fitted"
    )  # a real table, standing in for the earlier build's refit
    assert (
        synth_run_all(dense, fitted, skip_target_regions=False, target_regions=chr1)
        is None
    )
    out = tmp_path / "out"
    assert (
        synth_run_all(dense, out, skip_target_regions=False, target_regions=targets)
        is None
    )
    fsd = resolve_table_path(out / f"{SAMPLE}.FSD.tsv")
    uncorrected = pd.read_parquet(fsd)
    for name in factor_tables(fitted, "off_target"):
        (out / name).write_bytes((fitted / name).read_bytes())
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="krewlyzer.core.unified_processor"):
        code = synth_run_all(
            dense, out, skip_target_regions=False, target_regions=targets
        )
    assert code is None
    record = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
    assert not record["gc_correction_computed"]
    assert str(record["gc_factors_offtarget"]).startswith("none:")
    assert not record["gc_correction_applied_offtarget"]
    assert any(
        "not extraction's" in r.getMessage() and "re-extract" in r.getMessage()
        for r in caplog.records
        if r.levelno == logging.WARNING
    ), "the disowned table went unsaid"
    pd.testing.assert_frame_equal(pd.read_parquet(fsd), uncorrected)


def test_run_all_says_how_to_get_the_on_target_table_it_lacks(sample, tmp_path, caplog):
    """The on-target warning names the remedy, as the off-target one does, and what runs without
    the table: its fragments, uncorrected. It said panel TFBS and ATAC fell back to the
    off-target table, which no table does now."""
    out = tmp_path / "out"
    with caplog.at_level(logging.WARNING, logger="krewlyzer.core.unified_processor"):
        code = synth_run_all(
            sample,
            out,
            skip_target_regions=False,
            target_regions=sample.assets.targets,
        )
    assert code is None
    warned = [
        r.getMessage()
        for r in caplog.records
        if r.levelno == logging.WARNING and "GC factors (on-target)" in r.getMessage()
    ]
    assert warned, "a missing on-target table went unsaid"
    assert all(
        "re-extract with GC correction" in m
        and "nothing to fit" in m
        and "without GC correction" in m
        and "fall back" not in m
        for m in warned
    ), warned


def test_a_table_in_the_output_folder_but_not_beside_the_bed_is_not_used(tmp_path):
    """A BED's table is the one beside it. Another extraction's table in the folder a tool writes
    to describes other fragments, so the BED runs uncorrected rather than corrected with it.
    """
    dense, targets = dense_panel(tmp_path)
    chr1 = tmp_path / "chr1.bed"
    chr1.write_text("chr1\t0\t300000\n")
    fitted = tmp_path / "fitted"
    code = synth_run_all(dense, fitted, skip_target_regions=False, target_regions=chr1)
    assert code is None
    assert factor_tables(fitted, "off_target") != []
    extracted = tmp_path / "extracted"
    result = extract(dense, extracted, targets)
    assert result.exit_code == 0, result.output
    tool = tmp_path / "tool"
    tool.mkdir()
    for name in factor_tables(fitted, "off_target"):
        (tool / name).write_bytes((fitted / name).read_bytes())
    outputs = _single_tool(extracted / f"{SAMPLE}.bed.gz", tool, targets, _arms(dense))
    assert not outputs.gc_factors_choice["off_target"].found


def test_process_sample_fits_no_table_from_a_pre_extracted_bed(tmp_path):
    """The PON build given extraction's BED instead of the BAM: as from the BAM, no table."""
    dense, targets = dense_panel(tmp_path)
    extracted = tmp_path / "extracted"
    result = extract(dense, extracted, targets)
    assert result.exit_code == 0, result.output
    out = tmp_path / "out"
    build_donor(dense, out, targets, input_path=extracted / f"{SAMPLE}.bed.gz")
    assert factor_tables(out, "off_target") == []


@pytest.mark.parametrize("given", ["bam", "bed"])
def test_the_pon_build_refuses_a_donor_with_no_off_target_table(tmp_path, given):
    """A donor whose extraction fitted no off-target table is refused for that reason by the GC
    check both routes hold its folder to (`gc_reason`), whichever input the build was given, and
    not as a build from before the GC-lookup fix (`build-pon` then stops, or skips it with
    `--allow-failures`)."""
    from krewlyzer.pon import from_outputs

    dense, targets = dense_panel(tmp_path)
    input_path = None
    if given == "bed":
        extracted = tmp_path / "extracted"
        result = extract(dense, extracted, targets)
        assert result.exit_code == 0, result.output
        input_path = extracted / f"{SAMPLE}.bed.gz"
    out = tmp_path / "out"
    build_donor(dense, out, targets, input_path=input_path)

    reason = from_outputs.gc_reason(out, SAMPLE)
    assert reason is not None and reason.startswith(
        "not GC-corrected, off-target"
    ), reason
