"""Run-all's FSC tables stay float64, and each row's channels partition its `total`.

`fsc.rs` wrote each count with `{:.2}`, which for GC-weighted counts rounds every bin by up to
0.005; a whole-genome FSC row adds 50 bins, so its channels missed its `total` by far more than
float error. It now writes `{:?}`, the shortest form that parses back to the same float, and
`read_fsc_counts` parses it exactly. Rust's plain `{}` is also exact but writes 1234.0 as `1234`,
which pandas reads as int64, so an unweighted run's tables would change type.

The synthetic run applies no GC correction, so its counts are whole numbers, which `{:.2}` and
pandas' default parser keep exact too: `tests/unit/test_sum_checks.py` pins exactness with
weighted counts. This pins what a run writes, which `{}` breaks.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from conftest import requires_data
from krewlyzer.core.fsc_processor import CHANNELS
from krewlyzer.validate.checks import fsc_channels_sum_to_total

from .runall import SAMPLE, synth_run_all
from .synth import BASELINE, DEFAULT_CONTIGS, make_sample

pytestmark = pytest.mark.invariant

#: 6 kb bins, so a 300 kb contig fills one 50-bin whole-genome FSC row.
BIN = 6_000


@requires_data
def test_run_all_fsc_rows_are_float64_and_partition_their_total(tmp_path):
    sample = make_sample(tmp_path / "in", BASELINE)
    bins = tmp_path / "in" / "bins6k.bed"
    bins.write_text(
        "".join(
            f"{c.name}\t{start}\t{start + BIN}\n"
            for c in DEFAULT_CONTIGS
            for start in range(0, c.length - BIN + 1, BIN)
        )
    )
    out = tmp_path / "out"

    code = synth_run_all(sample, out, bin_input=bins)

    assert code is None, f"run-all exited {code}"
    counts = pd.read_parquet(out / f"{SAMPLE}.fsc_counts.parquet")
    fsc = pd.read_parquet(out / f"{SAMPLE}.FSC.parquet")
    assert len(fsc) == len(DEFAULT_CONTIGS), "one 50-bin row per contig"
    assert fsc["total"].gt(0).all(), "a row with no fragments checks nothing"
    for table in (counts, fsc):
        assert all(table[c].dtype == np.float64 for c in [*CHANNELS, "total"])
    assert fsc_channels_sum_to_total(fsc) == []
    missing = fsc.copy()
    missing.loc[0, "total"] += 1  # one fragment in `total` and in no channel
    assert fsc_channels_sum_to_total(missing)
