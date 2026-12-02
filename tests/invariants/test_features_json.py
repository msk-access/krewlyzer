"""`features.json` is JSON: a value that was not measured is written ``null``.

Python's `json` writes a float NaN or infinity as the bare token ``NaN`` or ``Infinity``. Neither is
JSON, and a strict parser (JavaScript's, Go's, jq) rejects the whole file, not just the value. UXM
writes NaN for every marker no read covers, so a run with a bisulfite BAM put thousands of them in
`features.json`; any feature with a NaN does the same.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd
import pytest

from conftest import requires_data
from krewlyzer.core.feature_serializer import FeatureSerializer

from .runall import SAMPLE, synth_run_all
from .synth import BASELINE, UXM_MARKER, make_sample

pytestmark = pytest.mark.invariant


def _strict(text: str):
    """Parse as JSON, refusing the ``NaN`` and ``Infinity`` tokens JSON does not define."""

    def refuse(token):
        raise ValueError(f"{token} is not JSON")

    return json.loads(text, parse_constant=refuse)


def test_a_value_that_is_not_a_number_is_written_null(tmp_path):
    serializer = FeatureSerializer("S1")
    serializer.features["probe"] = {
        "nan": float("nan"),
        "numpy_nan": np.float64("nan"),
        "infinity": float("-inf"),
        "array": np.array([1.5, np.nan]),
        "missing": pd.NA,
        "value": 0.25,
        "count": np.int64(3),
        "flag": np.bool_(True),
    }

    probe = _strict(serializer.save(tmp_path / "S1").read_text())["features"]["probe"]

    assert probe == {
        "nan": None,
        "numpy_nan": None,
        "infinity": None,
        "array": [1.5, None],
        "missing": None,
        "value": 0.25,
        "count": 3,
        "flag": True,
    }


@requires_data
def test_run_all_writes_uxm_markers_with_no_reads_as_null(tmp_path):
    """The route that produced the bare tokens: run-all, a bisulfite BAM, `--generate-json`."""
    sample = make_sample(tmp_path / "in", BASELINE)
    out = tmp_path / "out"

    code = synth_run_all(
        sample, out, bisulfite_bam=sample.bisulfite_bam, generate_json=True
    )

    assert code is None, f"run-all exited {code}"
    uxm = _strict((out / f"{SAMPLE}.features.json").read_text())["features"]["uxm"]
    rows = {row["region"]: row for row in uxm["data"]}
    chrom, start, end = UXM_MARKER
    measured = rows.pop(f"{chrom}:{start}-{end}")
    assert measured["total"] > 0
    assert all(math.isfinite(measured[c]) for c in ("U", "X", "M"))
    assert rows, "the bundled marker file has markers no synthetic read covers"
    assert all(
        row["total"] == 0 and (row["U"], row["X"], row["M"]) == (None, None, None)
        for row in rows.values()
    )
