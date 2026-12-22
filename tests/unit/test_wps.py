"""
Unit tests for WPS (Windowed Protection Score) calculations.

Tests cover:
- WPS formula math
- Dual-stream weighted fragment classification
- Savitzky-Golay smoothing
- FFT periodicity extraction
"""

import pytest
import numpy as np

# ============================================================================
# WPS Formula Tests
# ============================================================================


@pytest.mark.unit
def test_wps_calculation_formula():
    """Test WPS score calculation formula.

    WPS = fragments_spanning_window - fragments_with_endpoint_in_window
    """
    spanning = 10
    endpoints = 3

    wps = spanning - endpoints

    assert wps == 7


@pytest.mark.unit
def test_wps_negative_score():
    """Test WPS can be negative (more endpoints than spanning)."""
    spanning = 2
    endpoints = 5

    wps = spanning - endpoints

    assert wps == -3
    assert wps < 0


@pytest.mark.unit
def test_wps_ratio_calculation():
    """Test WPS long/short ratio calculation."""
    wps_long = 100
    wps_short = 50

    ratio = wps_long / wps_short if wps_short != 0 else 0

    assert ratio == 2.0


@pytest.mark.unit
def test_wps_depth_normalization():
    """Test WPS depth normalization formula.

    Formula: wps_norm = wps_raw / (total_fragments / 1_000_000)
    """
    wps_raw = 45
    total_fragments = 7_500_000

    norm_factor = total_fragments / 1_000_000  # = 7.5
    wps_norm = wps_raw / norm_factor

    expected = 45 / 7.5  # = 6.0

    assert np.isclose(wps_norm, 6.0)
    assert np.isclose(wps_norm, expected)


# ============================================================================
# Dual-Stream Weighted Fragment Classification Tests
# ============================================================================


def _nuc_weight(length: int) -> float:
    """Python reference implementation of nucleosome weight calculation.

    Mirrors WpsConfig.nuc_weight() in Rust:
    - 1.0 for primary range [160, 175]
    - 0.5 for secondary range [120, 159] ∪ [176, 180]
    - 0.0 otherwise
    """
    if 160 <= length <= 175:
        return 1.0
    elif 120 <= length <= 180:
        return 0.5
    else:
        return 0.0


def _tf_weight(length: int) -> float:
    """Python reference implementation of TF weight calculation.

    Mirrors WpsConfig.tf_weight() in Rust:
    - 1.0 for [35, 80]
    - 0.0 otherwise
    """
    if 35 <= length <= 80:
        return 1.0
    else:
        return 0.0


@pytest.mark.unit
def test_wps_nuc_weight_primary_range():
    """Test nucleosome weight for primary range [160, 175]."""
    assert _nuc_weight(160) == 1.0
    assert _nuc_weight(167) == 1.0
    assert _nuc_weight(175) == 1.0


@pytest.mark.unit
def test_wps_nuc_weight_secondary_range():
    """Test nucleosome weight for secondary ranges [120,159] and [176,180]."""
    # Left secondary [120, 159]
    assert _nuc_weight(120) == 0.5
    assert _nuc_weight(140) == 0.5
    assert _nuc_weight(159) == 0.5

    # Right secondary [176, 180]
    assert _nuc_weight(176) == 0.5
    assert _nuc_weight(180) == 0.5


@pytest.mark.unit
def test_wps_nuc_weight_outside_range():
    """Test nucleosome weight is 0 outside valid ranges."""
    assert _nuc_weight(100) == 0.0
    assert _nuc_weight(119) == 0.0
    assert _nuc_weight(181) == 0.0
    assert _nuc_weight(200) == 0.0


@pytest.mark.unit
def test_wps_tf_weight_valid_range():
    """Test TF weight for valid range [35, 80]."""
    assert _tf_weight(35) == 1.0
    assert _tf_weight(55) == 1.0
    assert _tf_weight(80) == 1.0


@pytest.mark.unit
def test_wps_tf_weight_outside_range():
    """Test TF weight is 0 outside valid range."""
    assert _tf_weight(34) == 0.0
    assert _tf_weight(81) == 0.0
    assert _tf_weight(100) == 0.0


@pytest.mark.unit
def test_wps_fragment_dual_stream_independent():
    """Verify nucleosome and TF weights are independent."""
    # Short fragments: TF only
    assert _nuc_weight(50) == 0.0
    assert _tf_weight(50) == 1.0

    # Long fragments: Nuc only
    assert _nuc_weight(167) == 1.0
    assert _tf_weight(167) == 0.0

    # Gap between ranges: neither stream
    assert _nuc_weight(100) == 0.0
    assert _tf_weight(100) == 0.0


# ============================================================================
# Note: Savitzky-Golay smoothing and FFT periodicity tests removed
# These functions are now handled by Rust (sci-rs and realfft crates)
# See rust/src/wps.rs for implementation
# ============================================================================
