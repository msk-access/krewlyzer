"""A PON an older krewlyzer wrote with names stored as numbers is refused by every reader.

A sample's names are read as text, so a PON keyed on numbers matches none of them: its FSC and
Region-MDS gene z-scores came out missing, with only a DEBUG line to say so. `validate-pon`
passed such a PON and the run's loader used it; only `stamp-pon` refused it, with a sample's
remedy. Each reader now refuses it with the PON's remedy, and a PON whose names are text is
loaded, checked and scored as before.
"""

from __future__ import annotations

import json

import pandas as pd
import pytest

from krewlyzer.core.output_utils import NamesStoredAsNumbersError
from krewlyzer.core.pon_integration import UnusablePonError, load_pon_model
from krewlyzer.validate.findings import Category
from krewlyzer.validate.pon_gate import check_pon, exit_code

from . import pon_fixtures

pytestmark = pytest.mark.unit

_GENES = ["7157", "1017", "672", "675", "5728"]


def _pon(tmp_path, genes):
    """A PON that passes the gate, with an FSC gene baseline keyed on *genes*."""
    block = pd.DataFrame(
        {
            "table": "fsc_gene_baseline",
            "gene": genes,
            "depth_mean": [1.0, 1.1, 0.9, 1.05, 0.95],
            "depth_std": [0.10, 0.12, 0.09, 0.11, 0.08],
            "n_samples": [21] * 5,
        }
    )
    background = pon_fixtures.background([4.0, 5.1, 6.2, 4.8, 5.5])
    return pon_fixtures.complete(tmp_path, background, block)


def _old(tmp_path):
    """The PON an older krewlyzer wrote: digit-only gene names stored as numbers."""
    path = _pon(tmp_path, [float(g) for g in _GENES])
    assert pd.read_parquet(path)["gene"].dtype == "float64"  # precondition
    return path


def test_the_run_loader_refuses_it_with_the_pon_remedy(tmp_path):
    with pytest.raises(UnusablePonError) as refused:
        load_pon_model(_old(tmp_path), assay=None, targets=None)
    message = str(refused.value)
    assert isinstance(refused.value.__cause__, NamesStoredAsNumbersError)
    assert message.count("t.pon.parquet") == 1, message
    assert "name column 'gene' is stored as numbers" in message
    assert "build-pon" in message and "--skip-pon" in message
    assert "run-all for this sample" not in message


def test_a_pon_whose_names_are_text_is_loaded_and_scores_a_sample_gene(tmp_path):
    """Control: the same PON with its names as text loads, and the sample's gene, read as text,
    finds its baseline."""
    pon = load_pon_model(_pon(tmp_path, _GENES), assay=None, targets=None)
    assert pon.fsc_gene_baseline.compute_zscore("7157", 1.5) is not None


def test_validate_pon_fails_it(tmp_path):
    findings = check_pon(_old(tmp_path))
    names = [f for f in findings if f.id == "PON.NAMES_AS_NUMBERS"]
    assert len(names) == 1, [f.id for f in findings]
    assert names[0].category == Category.SCHEMA
    assert "'gene'" in names[0].message and "build-pon" in names[0].message
    assert exit_code(findings) == 1


def test_validate_pon_passes_a_pon_whose_names_are_text(tmp_path):
    """Control: the finding comes from how the names are stored, not from the gene block."""
    findings = check_pon(_pon(tmp_path, _GENES))
    assert "PON.NAMES_AS_NUMBERS" not in [f.id for f in findings]
    assert exit_code(findings) == 0, [(f.id, f.message) for f in findings]


def test_validate_pon_reports_it_through_the_cli(tmp_path):
    """The console table has no finding-ID column, so the ID is checked in the JSON report."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "findings.json"
    result = CliRunner().invoke(
        app, ["validate-pon", str(_old(tmp_path)), "--json-report", str(out)]
    )
    assert result.exit_code == 1, result.output
    assert "PON.NAMES_AS_NUMBERS" in json.dumps(json.loads(out.read_text()))
