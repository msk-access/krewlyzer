"""Fixtures for the invariant suite's PON builds: a whole synthetic cohort (`pon_donor.make_cohort`).

`whole_cohort` is made once per module and mode. Give the mode by indirect parametrization:

    @pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)

and take `cohort_env` in a test that builds from it: the build reads the cohort's data directory.
"""

from __future__ import annotations

import pytest


@pytest.fixture(scope="module")
def whole_cohort(request, tmp_path_factory):
    """The whole cohort for the mode the test is parametrized with: "panel" or "wgs"."""
    from .pon_donor import make_cohort

    return make_cohort(
        tmp_path_factory.mktemp(f"cohort_{request.param}"), request.param
    )


@pytest.fixture
def cohort_env(whole_cohort, monkeypatch):
    """The whole cohort, with `KREWLYZER_DATA_DIR` naming its data directory for this test."""
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(whole_cohort.data_dir))
    return whole_cohort
