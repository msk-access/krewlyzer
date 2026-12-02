"""The sum checks judge a table at the precision its writer wrote it, plus float error.

`validate-output` once took each table's precision from the values it was judging, which failed
both ways: a value under 1e-4 reads back as `4e-05` and tightened the check to 8 decimals, and
round values gave 0 decimals, so an all-zero table passed. It also compared the worst-case rounding
with `>`, so a row exactly at the bound failed by float noise: 9 of 18,199 real FSC.regions tables.
And whole-genome FSC rows add 50 bins that Rust used to round to 2 decimals, so every
GC-corrected whole-genome sample failed.

Each check here is shown both passing a correct table and reporting a broken one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from krewlyzer.core.fsc_processor import (
    CHANNELS,
    _write_empty_fsc,
    process_fsc,
    read_fsc_counts,
)
from krewlyzer.validate.checks import (
    FSC_GENE_RATIOS,
    fraction_sums_to_one,
    frequency_sums_to_one,
    fsc_channels_sum_to_total,
    fsc_gene_ratios_sum_to_one,
)

# --- the FSC ratios, written at 4 decimals --------------------------------------------------


def _ratios(counts, total):
    """One region's six ratios as Rust's `{:.4}` writes them.

    Python's `:.4f` rounds the exact binary value the same way, which is not half-even on the
    decimal: 17/800 is written 0.0213.
    """
    return {c: float(f"{n / total:.4f}") for c, n in zip(FSC_GENE_RATIOS, counts)}


#: A real failing row's shape: 800 fragments, each ratio exactly half-way at the 4th decimal and
#: rounded up, so the six sum to 1.0003 -- the worst case the writer's rounding allows.
AT_BOUND = _ratios([17, 151, 491, 11, 111, 19], 800)


def test_a_row_at_the_rounding_bound_passes():
    assert (
        abs(sum(AT_BOUND.values()) - 1) > 6 * 0.5e-4
    )  # over the bound by float noise only
    assert fsc_gene_ratios_sum_to_one(pd.DataFrame([AT_BOUND])) == []


def test_a_row_past_the_rounding_bound_is_reported():
    past = dict(AT_BOUND, ultra_short_ratio=AT_BOUND["ultra_short_ratio"] + 0.0001)
    assert fsc_gene_ratios_sum_to_one(pd.DataFrame([past]))


def _regions_with_no_ultra_short(broken: bool) -> pd.DataFrame:
    """Every `ultra_short_ratio` is 0, the column the precision was once read from."""
    rows = [_ratios([0, 100, 600, 150, 100, 50], 1000) for _ in range(20)]
    if broken:
        rows[7] = dict(rows[7], mono_nucl_ratio=rows[7]["mono_nucl_ratio"] - 0.1)
    return pd.DataFrame(rows)


def test_ratio_precision_comes_from_the_writer():
    """Read off an all-zero column, the precision was 0 decimals and the tolerance 3."""
    assert fsc_gene_ratios_sum_to_one(_regions_with_no_ultra_short(broken=True))
    assert fsc_gene_ratios_sum_to_one(_regions_with_no_ultra_short(broken=False)) == []


# --- the motif and 1-mer sums, written at 6 decimals ----------------------------------------


def _motifs(rare: bool, off: float = 0.0) -> pd.DataFrame:
    """256 frequencies as `motif_processor` writes them: count / total, rounded to 6."""
    rng = np.random.default_rng(12)
    counts = rng.integers(200, 600, size=256)
    if rare:
        counts[0] = 4  # 4 / ~105,000 is written 3.8e-05
    total = int(counts.sum())
    freq = np.round(counts / total, 6)
    freq[1] += off
    return pd.DataFrame({"Motif": [f"M{i}" for i in range(256)], "Frequency": freq})


def test_a_motif_frequency_under_1e4_does_not_tighten_the_check():
    table = _motifs(rare=True)
    assert repr(float(table["Frequency"].iloc[0])) == "3.8e-05"
    deviation = abs(table["Frequency"].sum() - 1)
    assert (
        1.28e-6 < deviation < 256 * 0.5e-6
    )  # beyond 8 decimals, within the writer's 6
    assert frequency_sums_to_one(table) == []
    assert frequency_sums_to_one(_motifs(rare=True, off=0.0002))


def test_an_all_zero_table_is_reported():
    """Read off zeros, the precision was 0 decimals: a tolerance of 128 for 256 motifs."""
    zeros = _motifs(rare=False).assign(Frequency=0.0)
    assert frequency_sums_to_one(zeros)
    assert frequency_sums_to_one(_motifs(rare=False)) == []

    bases = pd.DataFrame({"base": list("ACGT"), "fraction": [0.0] * 4})
    assert fraction_sums_to_one(bases)
    assert fraction_sums_to_one(bases.assign(fraction=[0.3, 0.2, 0.2, 0.3])) == []


# --- the FSC channels against their total ---------------------------------------------------


def test_an_unweighted_row_missing_a_fragment_is_reported():
    """Whole-number counts once read as 0 decimals: a tolerance of 3.5, blind to one fragment."""
    channels = dict(zip(CHANNELS, [10.0, 50.0, 300.0, 80.0, 40.0, 5.0]))
    complete = pd.DataFrame([dict(channels, total=485.0)])
    missing = pd.DataFrame([dict(channels, total=486.0)])
    assert fsc_channels_sum_to_total(complete) == []
    assert fsc_channels_sum_to_total(missing)


def test_an_old_writers_table_is_reported_with_its_remedy():
    """krewlyzer 0.9.2 wrote each count rounded to 2 decimals, so its GC-weighted rows miss the
    exact bound. The finding must say why and what to do, or a correct table reads as broken.
    """
    exact = dict(zip(CHANNELS, [3.217, 40.264, 120.553, 20.333, 10.118, 1.004]))
    exact["total"] = sum(exact.values())
    old = {k: float(f"{v:.2f}") for k, v in exact.items()}
    assert (
        abs(sum(old[c] for c in CHANNELS) - old["total"]) > 0.005
    )  # the rounding shows
    assert fsc_channels_sum_to_total(pd.DataFrame([exact])) == []
    (problem,) = fsc_channels_sum_to_total(pd.DataFrame([old]))
    assert "krewlyzer 0.9.2 or earlier" in problem and "rerun FSC" in problem


HEADER = ["chrom", "start", "end", *CHANNELS, "total", "mean_gc"]


def _rust_debug(value: float) -> str:
    """How Rust's `{:?}` writes an f64: shortest round-trip, always with a `.` or an exponent.

    Python's `repr` is the same shortest form, spelled `1e-07` where Rust writes `1e-7`.
    """
    text = repr(float(value))
    if "e" in text:
        mantissa, exponent = text.split("e")
        return f"{mantissa}e{int(exponent)}"
    return text


def _counts_file(path, bins, *, depth, weights, drop=None, seed=5):
    """Bin counts as `fsc.rs` accumulates and writes them.

    Each fragment's weight is added, in order, to its channel and to `total` (one float64 add
    per fragment, as Rust does); `depth` is fragments per bin. `drop` = (bin, weight) leaves one
    fragment of that weight out of its channel but in `total`.
    """
    rng = np.random.default_rng(seed)
    lo, hi = weights
    lines = ["\t".join(HEADER)]
    for b in range(bins):
        n = rng.poisson(depth)
        channel = rng.choice(6, size=n, p=[0.03, 0.12, 0.55, 0.15, 0.12, 0.03])
        w = rng.uniform(lo, hi, size=n) if hi > lo else np.full(n, lo)
        in_channel = np.ones(n, dtype=bool)
        if drop is not None and b == drop[0] and n:
            w[0] = drop[1]
            in_channel[0] = False
        sums = [
            (
                float(np.cumsum(w[(channel == c) & in_channel])[-1])
                if ((channel == c) & in_channel).any()
                else 0.0
            )
            for c in range(6)
        ]
        total = float(np.cumsum(w)[-1]) if n else 0.0
        cells = [_rust_debug(v) for v in (*sums, total)]
        lines.append(
            "\t".join(
                ["chr1", str(b * 100000), str((b + 1) * 100000), *cells, "0.4100"]
            )
        )
    path.write_text("\n".join(lines) + "\n")
    return path


def _fsc_rows(tmp_path, name, **kwargs) -> pd.DataFrame:
    """Whole-genome FSC rows (50 bins each) through the reader and `process_fsc`, as Parquet."""
    counts = read_fsc_counts(
        _counts_file(tmp_path / f"{name}.fsc_counts.tsv", 100, **kwargs)
    )
    process_fsc(
        counts, tmp_path / f"{name}.FSC", continue_n=50, output_format="parquet"
    )
    return pd.read_parquet(tmp_path / f"{name}.FSC.parquet")


def test_fsc_counts_are_read_exactly(tmp_path):
    """pandas' default parser misreads about a third of shortest-form floats, by up to ~7,000
    ulps for values under 1e-3; the counts reach `process_fsc` exactly as Rust wrote them.
    """
    rng = np.random.default_rng(2)
    values = np.concatenate(
        [rng.uniform(0, 3e4, 400), rng.uniform(0, 1e-3, 100), [1e-7]]
    )
    path = tmp_path / "x.fsc_counts.tsv"
    rows = [["chr1", "0", "1", *[_rust_debug(v)] * 7, "0.4100"] for v in values]
    path.write_text(
        "\n".join(["\t".join(HEADER)] + ["\t".join(r) for r in rows]) + "\n"
    )
    got = read_fsc_counts(path)
    assert (got["total"].to_numpy() == values).all()


@pytest.mark.parametrize(
    "depth, weights",
    [(5900, (0.7, 1.4)), (59000, (0.7, 1.4)), (0.3, (0.01, 0.2))],
    ids=["10x", "100x", "sparse"],
)
def test_weighted_whole_genome_rows_partition_their_total(tmp_path, depth, weights):
    rows = _fsc_rows(tmp_path, "S", depth=depth, weights=weights)
    assert len(rows) == 2
    assert fsc_channels_sum_to_total(rows) == []


@pytest.mark.parametrize("weight", [0.2, 1.0])
def test_one_missing_fragment_is_reported_at_whole_genome_depth(tmp_path, weight):
    rows = _fsc_rows(tmp_path, "S", depth=59000, weights=(0.7, 1.4), drop=(3, weight))
    assert fsc_channels_sum_to_total(rows)


def test_unweighted_counts_stay_float(tmp_path):
    """Rust's `{}` writes 1234.0 as `1234`, which pandas reads as int64."""
    rows = _fsc_rows(tmp_path, "S", depth=200, weights=(1.0, 1.0))
    assert all(rows[c].dtype == np.float64 for c in [*CHANNELS, "total"])
    assert fsc_channels_sum_to_total(rows) == []


def test_an_empty_fsc_table_reports_nothing(tmp_path):
    _write_empty_fsc(tmp_path / "S.FSC", False, output_format="parquet")
    assert fsc_channels_sum_to_total(pd.read_parquet(tmp_path / "S.FSC.parquet")) == []
