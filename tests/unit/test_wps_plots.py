"""The WPS panels must plot base pairs, and say what they rest on.

Two defects, both found by reading a real report rather than the code:

* every WPS profile is 200 bins of 10 bp over a 2000 bp window, and the plots
  used the *bin index* as the x value while labelling the axis "bp" — so a TSS
  dip at bin +15 read as +15 bp when it is +150, and a ±1000 bp window read as
  ±100. A reader has no way to catch that from the figure;
* the panel profile rests on the bins its on-target fragments can reach, a
  different set of anchors at each position, and nothing said so.

Neither made a number wrong. Both made a correct number easy to misread, which
is the failure mode this repository treats as the expensive one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from krewlyzer.validate.plots import (
    WPS_BIN_BP,
    nucleosome_profile,
    wps_anchor_profile,
    wps_panel_profile,
)

pytest.importorskip("plotly")

N_BINS = 200


def _lines(chart):
    """The mean curves, excluding the ±SEM band polygons.

    The bands are closed shapes of 2*N_BINS points, so anything walking
    `figure.data` for the profile has to skip them.
    """
    return [t for t in chart.figure.data if t.fill != "toself"]


def _profile(depth: float = 1.0) -> list:
    """A dip at the centre, so the degeneracy guard lets the chart draw."""
    x = np.arange(N_BINS) - N_BINS // 2
    return list(depth * (-10.0 * np.exp(-(x**2) / 200.0) - 1.0))


def _wps_frame(n: int = 4) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "region_type": ["TSS"] * n + ["CTCF"] * n,
            "wps_nuc": [_profile(1.0)] * n + [_profile(0.4)] * n,
        }
    )


def _panel_frame(reach: list) -> pd.DataFrame:
    """TSS anchors at growing depths, the i-th with a value in its first ``reach[i]`` bins."""
    masks = [np.arange(N_BINS) < r for r in reach]
    return pd.DataFrame(
        {
            "region_type": ["TSS"] * len(reach),
            "wps_nuc": [
                np.where(m, _profile(i + 1.0), np.nan) for i, m in enumerate(masks)
            ],
            "reachable_nuc": [m.astype(np.int8) for m in masks],
        }
    )


@pytest.mark.parametrize(
    "builder, frame",
    [
        (wps_anchor_profile, _wps_frame()),
        (wps_panel_profile, _wps_frame()),
        (
            nucleosome_profile,
            pd.DataFrame({"group_id": ["Alu"], "stacked_wps_nuc": [_profile()]}),
        ),
    ],
    ids=["genome-wide", "panel", "alu-background"],
)
def test_the_x_axis_is_base_pairs_not_bin_index(builder, frame):
    """±1000 bp across 200 bins, so the step is WPS_BIN_BP and the span is ±1000."""
    chart = builder(frame)
    assert chart.drawn, chart.reason
    for trace in _lines(chart):
        x = list(trace.x)
        assert len(x) == N_BINS
        assert x[1] - x[0] == WPS_BIN_BP, "x is bin index, not bp"
        assert x[0] == -(N_BINS // 2) * WPS_BIN_BP == -1000
        assert x[-1] == 990
    assert "(bp)" in chart.figure.layout.xaxis.title.text


def test_bin_width_matches_the_window_the_rust_side_writes():
    """WPS_BIN_BP is WINDOW_SIZE / NUM_BINS; claims.py pins both against wps.rs.

    Restated here so a reader of this file sees where 10 comes from, and so the
    arithmetic itself is checked rather than only the two endpoints.
    """
    assert WPS_BIN_BP * N_BINS == 2000


def test_the_panel_caption_says_how_much_of_the_profile_it_reaches():
    """In counts: a share of a large table rounds to nothing under a fixed-decimal format."""
    caption = wps_panel_profile(_panel_frame([200, 120, 40, 1])).caption
    assert "361 of 800 bins" in caption
    assert "45.1%" in caption and "median 40%" in caption


def test_a_profile_with_no_reach_mask_claims_nothing_about_reach():
    """The genome-wide table has none: every bin there is one its fragments can reach."""
    assert "can reach" not in wps_anchor_profile(_wps_frame()).caption


def test_each_position_averages_the_anchors_that_reach_it():
    """Two anchors have the first 100 bins and one of them the rest, so the curve goes on where
    the band stops; divided by all the anchors, the band was too narrow where few reach.
    """
    frame = _panel_frame([N_BINS, 100])
    chart = wps_panel_profile(frame)
    (line,), (band,) = _lines(chart), _bands(chart)
    first, second = (np.asarray(v, dtype=float) for v in frame["wps_nuc"])
    np.testing.assert_allclose(line.y[:100], (first[:100] + second[:100]) / 2)
    np.testing.assert_allclose(line.y[100:], first[100:])
    assert max(band.x) == line.x[99]
    half = abs(first[:100] - second[:100]) / 2  # the SEM of two values
    np.testing.assert_allclose(
        np.asarray(band.y)[:100], np.asarray(line.y)[:100] + half
    )


def test_the_band_stops_where_no_two_anchors_have_a_value():
    """Anchors with targets on both sides have values at both ends and none between: one band
    joined the ends across bins nothing was measured in."""
    frame = _panel_frame([N_BINS, N_BINS])
    gap = slice(60, 140)
    for profile in frame["wps_nuc"]:
        profile[gap] = np.nan
    chart = wps_panel_profile(frame)
    spans = [(min(b.x), max(b.x)) for b in _bands(chart)]
    x = _lines(chart)[0].x
    assert spans == [(x[0], x[59]), (x[140], x[-1])]


def test_the_legend_says_how_many_anchors_each_curve_averages():
    """n is the difference between a mean over 105 anchors and over 34,851."""
    chart = wps_anchor_profile(_wps_frame(n=7))
    assert all("n=7" in (t.name or "") for t in _lines(chart))


def test_the_two_anchor_sets_are_separate_charts():
    """They are different measurements; only one used to be plotted."""
    a = wps_anchor_profile(_wps_frame())
    b = wps_panel_profile(_wps_frame())
    assert a.suffix == ".WPS.parquet"
    assert b.suffix == ".WPS.panel.parquet"
    assert a.title != b.title


# ---------------------------------------------------------------------------
# Show the uncertainty; do not rule on usability
# ---------------------------------------------------------------------------


def _bands(chart):
    return [t for t in chart.figure.data if t.fill == "toself"]


def test_each_curve_carries_a_sem_band():
    """The mean alone hides whether it is worth anything.

    A profile over 34,851 anchors and one over 105 are drawn identically
    otherwise, and the difference decides how much either supports.
    """
    chart = wps_anchor_profile(_wps_frame(n=4))
    bands = _bands(chart)
    assert len(bands) == 2, "one band per anchor group"
    for band in bands:
        # A closed polygon: the profile out, then the lower edge back.
        assert len(band.y) == 2 * N_BINS
        assert band.showlegend is False, "the band is context, not a series"


def test_the_band_narrows_as_anchors_accumulate():
    """SEM goes as 1/sqrt(n), so more anchors must give a tighter band.

    Pinned because a band that ignored n would be worse than none: it would
    look like a confidence statement while carrying no information.
    """
    import numpy as np

    def width(n):
        frame = _wps_frame(n=n)
        # Vary the profiles so the SEM is non-zero.
        rng = np.random.default_rng(0)
        frame["wps_nuc"] = [
            list(np.asarray(v) + rng.normal(0, 1.0, N_BINS)) for v in frame["wps_nuc"]
        ]
        band = _bands(wps_anchor_profile(frame))[0]
        y = np.asarray(band.y, dtype=float)
        return float(np.nanmedian(y[:N_BINS] - y[N_BINS:][::-1]))

    assert width(64) < width(4), "a band that ignores n is not a confidence band"


def test_a_single_anchor_gets_no_band():
    """SEM is undefined at n=1; drawing a zero-width band would assert certainty."""
    chart = wps_anchor_profile(_wps_frame(n=1))
    assert chart.drawn
    assert _bands(chart) == []


def test_the_caption_reports_and_does_not_rule():
    """Measuring is this toolkit's job; deciding what a measurement supports is not.

    An earlier caption ended "read this as a fragmentomic profile, not a
    targeted measurement" — a verdict on usability. The consumer downstream,
    and the reader, make that call from the numbers and the band.
    """
    caption = wps_panel_profile(_panel_frame([200, 40])).caption
    for verdict in ("read this as", "not a targeted measurement", "intended capture"):
        assert verdict not in caption, f"caption editorialises: {verdict!r}"
    assert "can reach" in caption, "but it must still report what it rests on"
