"""Fixtures for the invariant suite: a genome without repeats for the GC models, and a whole
synthetic cohort for the PON builds (`pon_donor.make_cohort`).

`whole_cohort` is made once per module and mode. Give the mode by indirect parametrization:

    @pytest.mark.parametrize("whole_cohort", ["panel"], indirect=True)

and take `cohort_env` in a test that builds from it: the build reads the cohort's data directory.
"""

from __future__ import annotations

import pytest


@pytest.fixture(scope="module")
def no_repeats(tmp_path_factory):
    """The lists the GC models leave out are empty: the synthetic genome holds no repeat, and hg19's
    lists cover most of its short contigs, which leaves too few fragments to fit a model on.
    """
    from krewlyzer.assets import AssetManager

    empty = tmp_path_factory.mktemp("no_repeats") / "none.bed"
    empty.write_text("")
    masked = AssetManager.gc_mask
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(AssetManager, "not_unique", empty)
        patch.setattr(
            AssetManager,
            "gc_mask",
            lambda self, assay: empty if masked(self, assay) else None,
        )
        yield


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
