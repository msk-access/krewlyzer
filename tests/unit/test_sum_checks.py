"""FSC rows partition their `total` to float precision, because their counts are written exactly.

Whole-genome FSC rows add 50 bins that Rust used to round to 2 decimals, so the channels of every
GC-corrected whole-genome row missed its `total` by far more than float error, and
`validate-output` reported the sample. Rust now writes each count exactly and Python reads it so.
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
from krewlyzer.validate.checks import fsc_channels_sum_to_total

# --- the FSC channels against their total ---------------------------------------------------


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
