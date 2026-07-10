"""Tests for pixels_to_area_km2.

area_km2 = n_pixels * pixel_size_m**2 / 1_000_000, returned as float.
Validation runs before compute: n_pixels < 0 -> ValueError; pixel_size_m <= 0 -> ValueError.
"""

import pytest

from area import pixels_to_area_km2


def test_landsat_hectare_block():
    # 10000 px * 30^2 m^2 / 1e6 = 10000*900/1e6 = 9.0 km^2
    assert pixels_to_area_km2(10000, 30) == 9.0


def test_single_20m_pixel():
    # 1 * 400 / 1e6 = 0.0004 km^2 (exact in float)
    assert pixels_to_area_km2(1, 20) == 0.0004


def test_zero_pixels_is_zero_area():
    assert pixels_to_area_km2(0, 10) == 0.0


def test_large_count_10m():
    # 2_500_000 * 100 / 1e6 = 250.0 km^2
    assert pixels_to_area_km2(2_500_000, 10) == 250.0


def test_hundred_30m_pixels():
    # 100 * 900 / 1e6 = 0.09 km^2 (exact in float)
    assert pixels_to_area_km2(100, 30) == 0.09


def test_pixel_size_one_is_valid():
    # pixel_size_m == 1 is valid (guard is <= 0, not <= 1) and must not raise.
    # 1_000_000 * 1^2 / 1e6 = 1.0 km^2
    assert pixels_to_area_km2(1_000_000, 1) == 1.0


def test_returns_float_type():
    result = pixels_to_area_km2(0, 10)
    assert isinstance(result, float)


def test_negative_pixels_raises():
    with pytest.raises(ValueError, match="n_pixels must be non-negative"):
        pixels_to_area_km2(-1, 10)


def test_zero_pixel_size_raises():
    with pytest.raises(ValueError, match="pixel_size_m must be positive"):
        pixels_to_area_km2(10, 0)


def test_negative_pixel_size_raises():
    with pytest.raises(ValueError, match="pixel_size_m must be positive"):
        pixels_to_area_km2(10, -5)


def test_validation_before_compute_both_invalid():
    # n_pixels checked first: negative count raises the non-negative error
    # even when pixel_size is also invalid.
    with pytest.raises(ValueError, match="n_pixels must be non-negative"):
        pixels_to_area_km2(-1, -5)
