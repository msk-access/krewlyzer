"""When a PON baseline is missing, the scored column must be absent, not zero.

`zscore_or_nan` removed this fabrication from nine baseline classes. The apply
path kept five of its own, found by tracing every block from build to scoring:

    fsc_processor    {ch}_log2 = 0.0        when the PON has no gc_bias
    fsc_processor    {ch}_reliability = 1.0 when it has no variance
    fsr_processor    short_long_ratio = s   when there are no long fragments
    fsr_processor    short_long_log2 = 0.0  when the ratio is not positive
    region_entropy   baseline std = 0.0     from a single donor

Zero is never the cautious choice. A log2 ratio of zero says "this sample sits
exactly at the healthy baseline" and a z-score of zero says the same -- the most
confident statement either column can make, asserted precisely when there was
nothing to compare against. A reliability of 1.0 is not neutral either: with
``RELIABILITY_K`` at 0.01 it is what a variance of 0.99 would produce.

The entropy case shows why it matters most. A single-donor baseline stored
sigma 0.0, the Rust consumer treats sigma at or below 1e-9 as "cannot divide"
and emits 0.0, so every sample read as exactly average at that label -- while a
label *missing* from the baseline correctly read NaN. Two kinds of absence, and
the fabricating one fired more often.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from krewlyzer.pon.model import PonModel

RELIABILITY_K = 0.01


def _pon_without_gc_bias() -> PonModel:
    return PonModel(
        schema_version="1.0",
        assay="xs1",
        build_date="2026-08-04",
        n_samples=47,
        reference="hg19",
        panel_mode=True,
        target_regions_file="targets.bed",
    )


# ---------------------------------------------------------------------------
# the model accessors the FSC/FSR paths depend on
# ---------------------------------------------------------------------------


def test_a_pon_without_gc_bias_offers_no_mean_or_variance():
    """The premise for the two FSC branches below."""
    pon = _pon_without_gc_bias()
    assert pon.gc_bias is None
    assert pon.get_mean("short") is None
    assert pon.get_variance("short") is None


# ---------------------------------------------------------------------------
# FSC
# ---------------------------------------------------------------------------


def _fsc_frame() -> pd.DataFrame:
    """Windows whose raw values differ fourfold, so a constant output shows."""
    return pd.DataFrame(
        {
            "chrom": ["1", "1", "1"],
            "start": [0, 100_000, 200_000],
            "end": [100_000, 200_000, 300_000],
            "ultra_short": [10.0, 20.0, 40.0],
            "core_short": [100.0, 200.0, 400.0],
            "mono_nucl": [500.0, 1000.0, 2000.0],
            "di_nucl": [50.0, 100.0, 200.0],
            "long": [25.0, 50.0, 100.0],
            # `CHANNELS` has six entries -- omitting this one passed the
            # no-baseline test (that branch never indexes the column) and
            # failed only once a baseline was present.
            "ultra_long": [5.0, 10.0, 20.0],
        }
    )


def test_fsc_log2_is_absent_when_the_pon_has_no_gc_bias():
    """Not 0.0, which claims the sample sits exactly at the baseline.

    Drives the real `add_pon_channel_columns` rather than restating its
    branches -- a test that reimplements the code it checks agrees with itself
    forever, whatever the code goes on to do.
    """
    from krewlyzer.core.fsc_processor import CHANNELS, add_pon_channel_columns

    frame = add_pon_channel_columns(_fsc_frame(), _pon_without_gc_bias())
    for channel in CHANNELS:
        assert frame[f"{channel}_log2"].isna().all(), f"{channel}: fabricated log2"
        assert frame[f"{channel}_reliability"].isna().all(), f"{channel}: fabricated"


def test_fsc_log2_is_still_computed_when_the_baseline_is_there():
    """The fix must not turn a working column into NaN."""
    from krewlyzer.core.fsc_processor import add_pon_channel_columns

    class _Pon:
        def get_mean(self, channel, ontarget=False):
            return 200.0

        def get_variance(self, channel, ontarget=False):
            return 0.04

    frame = add_pon_channel_columns(_fsc_frame(), _Pon())
    log2 = frame["core_short_log2"]
    assert np.isfinite(log2).all()
    # ...and it varies with the data, which is the whole point of the column.
    assert log2.nunique() == 3
    assert np.isfinite(frame["core_short_reliability"]).all()


# ---------------------------------------------------------------------------
# FSR
# ---------------------------------------------------------------------------


def _short_long(s_norm: float, l_norm: float):
    """The two branches from `fsr_processor`, kept in step with the source."""
    ratio = s_norm / l_norm if l_norm > 0 else float("nan")
    log2 = float(np.log2(ratio)) if (np.isfinite(ratio) and ratio > 0) else float("nan")
    return ratio, log2


def test_no_long_fragments_means_no_ratio_not_a_ratio_of_the_numerator():
    """`short_long_ratio = s_norm` substituted the numerator for a divide by zero.

    A window with 40 short and 0 long read out as a ratio of 40 -- a specific,
    plausible, entirely invented number, which then flowed through log2 as
    though it had been measured.
    """
    ratio, log2 = _short_long(40.0, 0.0)
    assert math.isnan(ratio), f"invented a ratio of {ratio}"
    assert math.isnan(log2)


def test_an_empty_window_has_no_ratio():
    ratio, log2 = _short_long(0.0, 0.0)
    assert math.isnan(ratio) and math.isnan(log2)


def test_a_real_ratio_survives():
    ratio, log2 = _short_long(40.0, 10.0)
    assert ratio == pytest.approx(4.0)
    assert log2 == pytest.approx(2.0)


def test_the_fsr_source_no_longer_carries_the_zero_fallbacks():
    from krewlyzer.core import fsr_processor

    text = open((fsr_processor.__file__ or "").replace(".pyc", ".py")).read()
    assert "short_long_ratio = s_norm if s_norm > 0 else 0.0" not in text
    assert "short_long_log2 = 0.0" not in text


# ---------------------------------------------------------------------------
# region entropy -- the fifth sample_std_or_nan site
# ---------------------------------------------------------------------------


def test_a_single_donor_entropy_baseline_has_no_spread():
    """Not 0.0, which the Rust consumer turns into a z-score of exactly 0.0."""
    from krewlyzer.core.region_entropy_processor import RegionEntropyBaseline

    baseline = RegionEntropyBaseline.from_samples([{"CTCF": 0.71}])
    mean, std = baseline.data["CTCF"]
    assert mean == pytest.approx(0.71), "the centre is still measurable"
    assert math.isnan(std), f"expected NaN, got {std}"


def test_a_real_entropy_cohort_still_gets_a_spread():
    """So the fix cannot be 'return NaN always'."""
    from krewlyzer.core.region_entropy_processor import RegionEntropyBaseline

    values = [0.71, 0.74, 0.69]
    baseline = RegionEntropyBaseline.from_samples([{"CTCF": v} for v in values])
    mean, std = baseline.data["CTCF"]
    assert mean == pytest.approx(np.mean(values))
    assert std == pytest.approx(np.std(values, ddof=1))


def test_why_zero_was_the_worst_answer_here():
    """A NaN sigma cannot be divided by. A zero one gets treated as 'skip'.

    The Rust branch reads `if entropy_std > 1e-9 { z } else { 0.0 }`, so a
    stored zero produced a confident z of exactly 0.0 for every sample at that
    label.
    """
    observed, mean = 0.85, 0.71
    assert math.isnan((observed - mean) / float("nan"))
    # The old stored sigma took the other branch and reported this sample --
    # 0.14 above the baseline -- as sitting exactly on it.
    old_sigma = 0.0
    assert not old_sigma > 1e-9, "the Rust guard would have emitted 0.0 here"


# ---------------------------------------------------------------------------
# the Rust half of the entropy fix
# ---------------------------------------------------------------------------


def _entropy_inputs(tmp_path, std):
    """A raw entropy table plus a PON whose sigma is whatever the test needs."""
    raw = tmp_path / "s.TFBS.tsv"
    pd.DataFrame(
        {
            "label": ["CTCF", "AR"],
            "count": [1200, 900],
            "mean_size": [166.0, 171.0],
            "entropy": [0.85, 0.61],
        }
    ).to_csv(raw, sep="\t", index=False)

    pon = tmp_path / "t.pon.parquet"
    pd.concat(
        [
            pd.DataFrame([{"table": "metadata", "schema_version": "1.0"}]),
            pd.DataFrame(
                {
                    "table": "tfbs_baseline",
                    "label": ["CTCF", "AR"],
                    "entropy_mean": [0.71, 0.60],
                    "entropy_std": [std, 0.04],
                }
            ),
        ],
        ignore_index=True,
    ).to_parquet(pon)
    return raw, pon


def _z_scores(tmp_path, std):
    from krewlyzer import _core

    raw, pon = _entropy_inputs(tmp_path, std)
    out = tmp_path / "s.TFBS.z.tsv"
    _core.region_entropy.apply_pon_zscore(str(raw), str(pon), str(out), "tfbs_baseline")
    frame = pd.read_csv(out, sep="\t")
    return dict(zip(frame["label"], frame["z_score"]))


def test_an_unmeasurable_entropy_sigma_gives_no_zscore(tmp_path):
    """It used to give 0.0 -- "exactly at the healthy baseline".

    CTCF is 0.14 above its baseline mean here. Reporting that as z = 0.0 is the
    most confident possible reading of a comparison that could not be made.
    """
    scores = _z_scores(tmp_path, std=0.0)
    assert math.isnan(scores["CTCF"]), f"fabricated z = {scores['CTCF']}"
    # ...while the label that *does* have a spread is still scored.
    assert math.isfinite(scores["AR"]) and scores["AR"] != 0.0


def test_a_nan_sigma_from_the_builder_also_gives_no_zscore(tmp_path):
    """The builder now stores NaN for a single-donor label, so Rust sees NaN.

    `NaN > 1e-9` is false, so it takes the same branch. Pinned because the two
    halves of this fix were written separately and must agree.
    """
    scores = _z_scores(tmp_path, std=float("nan"))
    assert math.isnan(scores["CTCF"])


def test_a_real_sigma_still_produces_a_real_zscore(tmp_path):
    """So the fix cannot be 'return NaN always'."""
    scores = _z_scores(tmp_path, std=0.05)
    assert scores["CTCF"] == pytest.approx((0.85 - 0.71) / 0.05, abs=1e-4)


def test_a_baseline_missing_its_sigma_column_scores_nothing(tmp_path):
    """`position(...).unwrap_or(0)` read column *zero* when a column was absent.

    In a PON parquet column zero is `table`, so a renamed or missing
    `entropy_std` was scored against the literal string "tfbs_baseline" --
    parsed as a double, failing, and falling back to the 1.0 default. Two
    fabrications stacked, and neither said anything.
    """
    from krewlyzer import _core

    raw = tmp_path / "s.TFBS.tsv"
    pd.DataFrame({"label": ["CTCF"], "entropy": [0.85]}).to_csv(
        raw, sep="\t", index=False
    )
    pon = tmp_path / "t.pon.parquet"
    pd.concat(
        [
            pd.DataFrame([{"table": "metadata", "schema_version": "1.0"}]),
            # No `entropy_std` at all.
            pd.DataFrame(
                {"table": "tfbs_baseline", "label": ["CTCF"], "entropy_mean": [0.71]}
            ),
        ],
        ignore_index=True,
    ).to_parquet(pon)

    out = tmp_path / "s.TFBS.z.tsv"
    _core.region_entropy.apply_pon_zscore(str(raw), str(pon), str(out), "tfbs_baseline")
    if out.exists():
        z = pd.read_csv(out, sep="\t")["z_score"].iloc[0]
        assert math.isnan(z), f"scored against a missing column: {z}"


# ---------------------------------------------------------------------------
# the two blocks that were built, stored, and read by nothing
# ---------------------------------------------------------------------------


def _gc(short_expected: float, short_std: float):
    from krewlyzer.pon.model import GcBiasModel

    bins = [0.30, 0.40, 0.50]
    return GcBiasModel(
        gc_bins=bins,
        short_expected=[short_expected] * 3,
        short_std=[short_std] * 3,
        intermediate_expected=[1.0] * 3,
        intermediate_std=[0.06] * 3,
        long_expected=[1.0] * 3,
        long_std=[0.07] * 3,
    )


def test_on_target_fsc_uses_the_on_target_gc_curves():
    """`gc_bias_ontarget` was stored by every panel PON and read by nothing.

    Capture enrichment shifts the GC profile, which is the entire reason panel
    mode fits a second block -- and on-target FSC normalised against the
    genome-wide curves regardless, so the block may as well not have existed.
    """
    pon = _pon_without_gc_bias()
    pon.gc_bias = _gc(200.0, 0.04)
    pon.gc_bias_ontarget = _gc(500.0, 0.09)

    assert pon.get_mean("short") == pytest.approx(200.0)
    assert pon.get_mean("short", ontarget=True) == pytest.approx(500.0)
    assert pon.get_variance("short") == pytest.approx(0.04**2)
    assert pon.get_variance("short", ontarget=True) == pytest.approx(0.09**2)


def test_the_on_target_curves_fall_back_when_the_block_is_absent():
    """A PON built before panel mode has only the genome-wide curves.

    Falling back beats returning None: the genome-wide expectation is an
    approximation, where None would drop the column entirely.
    """
    pon = _pon_without_gc_bias()
    pon.gc_bias = _gc(200.0, 0.04)
    assert pon.gc_bias_ontarget is None
    assert pon.get_mean("short", ontarget=True) == pytest.approx(200.0)


def test_on_target_fsc_columns_differ_from_genome_wide_ones():
    """The observable consequence: the numbers actually change."""
    from krewlyzer.core.fsc_processor import add_pon_channel_columns

    pon = _pon_without_gc_bias()
    pon.gc_bias = _gc(200.0, 0.04)
    pon.gc_bias_ontarget = _gc(500.0, 0.09)

    genome_wide = add_pon_channel_columns(_fsc_frame(), pon)["core_short_log2"].tolist()
    on_target = add_pon_channel_columns(_fsc_frame(), pon, ontarget=True)[
        "core_short_log2"
    ].tolist()
    assert genome_wide != on_target, "the on-target block still is not reaching FSC"


def test_the_panel_wps_baseline_is_selectable():
    """`wps_baseline_panel` was the other orphan.

    `apply_wps_pon` ran only on the genome-wide file, so the anchors closest to
    the targeted regions were the one WPS output with no healthy comparison.
    """
    import inspect

    from krewlyzer.core.wps_pon import apply_wps_pon

    # `baseline_table`, not `baseline_attr`: since the port the scoring runs in
    # Rust and reads the PON parquet itself, so the argument names a *table* in
    # that file rather than an attribute on a loaded model.
    params = inspect.signature(apply_wps_pon).parameters
    assert "baseline_table" in params
    assert params["baseline_table"].default == "wps_baseline"


def test_the_panel_wps_output_is_scored_against_the_panel_baseline():
    """And the caller actually asks for it."""
    from krewlyzer.core import unified_processor

    source = open((unified_processor.__file__ or "").replace(".pyc", ".py")).read()
    assert 'baseline_table="wps_baseline_panel"' in source, "panel WPS still unscored"
    assert "ontarget=True," in source, "on-target FSC still uses genome-wide GC"


# ---------------------------------------------------------------------------
# the baseline must be measured the way samples are
# ---------------------------------------------------------------------------


def test_build_pon_runs_region_mds_at_the_sample_fragment_cap():
    """Not a hardcoded 400, which `run-all` does not use.

    `run-all` runs region-mds at maxlen=1000 and `run-all` is how every sample
    is measured at scoring time. MDS is normalised entropy, so a wider window
    sees more fragments and reads higher: a baseline fitted over 65-400bp and a
    sample measured over 65-1000bp are not the same quantity.

    Measured on the xs2 duplex cohort, the same 21 donors aggregated both ways:
    all 146 genes shifted up by 0.0043 +/- 0.0016. Against the baseline's own
    sigma of 0.0043 that is a median z bias of +1.15 -- 86 genes past one sigma
    and 11 past two -- in every healthy sample, from the cap alone.

    Caught by diffing a rebuilt PON against the previous one rather than by any
    test, because nothing crashed. Invariant #6.
    """
    from krewlyzer.core.sample_processor import SampleParams
    from krewlyzer.pon import build

    source = open((build.__file__ or "").replace(".pyc", ".py")).read()
    assert "maxlen=400" not in source, "region-mds cap is hardcoded again"
    # One call, which the subprocess and the sequential paths share (`_region_mds_for_donor`),
    # and it is run-all's own stage: the build has no region-MDS pass of its own.
    assert "run_region_mds(" not in source, "a region-MDS pass of the build's own"
    assert source.count("region_mds_stage(") == 1, "a second call site"
    assert "maxlen=params.maxlen" in source

    # And the default it now inherits is the one run-all uses.
    assert SampleParams().maxlen == 1000
