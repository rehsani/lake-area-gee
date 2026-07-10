"""Tests for waterarea.quality: clear-fraction computation and drop decision.

Expected values derived from the spec:
  S2 SCL: NODATA=0 excluded; CLEAR={4,5,6,7,11}; NOT-CLEAR={1,2,3,8,9,10}.
  Landsat QA_PIXEL: bit0=fill (excluded); NOT-CLEAR if any of bits{1,2,3,4};
                    bit5 (snow) ignored; else clear.
  clear_fraction = clear_count / non-excluded_count, 0.0 if denom==0.
  passes_clear   = clear_frac >= min_clear_fraction.
"""

import numpy as np
import pytest

from quality import clear_fraction, passes_clear


# ---------------------------------------------------------------------------
# clear_fraction -- Sentinel-2 SCL rules
# ---------------------------------------------------------------------------

def test_s2_half_clear():
    # 4,6 clear; 8,9 not-clear; none nodata -> 2/4
    assert clear_fraction([4, 6, 8, 9], "s2") == 0.5


def test_s2_nodata_excluded_all_clear():
    # two 0s excluded; two 6s clear -> 2/2
    assert clear_fraction([0, 0, 6, 6], "s2") == 1.0


def test_s2_all_nodata_zero_denominator():
    assert clear_fraction([0, 0, 0], "s2") == 0.0


def test_s2_all_clear_classes():
    assert clear_fraction([11, 4, 5, 7], "s2") == 1.0


def test_s2_all_not_clear_none_nodata():
    # 1,2,3 all not-clear, none nodata -> 0 clear of 3
    assert clear_fraction([1, 2, 3], "s2") == 0.0


def test_s2_case_insensitive_uppercase():
    assert clear_fraction([4, 6, 8, 9], "S2") == 0.5


def test_s2_returns_float():
    result = clear_fraction([4, 6, 8, 9], "s2")
    assert isinstance(result, float)


def test_s2_accepts_numpy_array():
    assert clear_fraction(np.array([4, 6, 8, 9]), "s2") == 0.5


# ---------------------------------------------------------------------------
# clear_fraction -- Landsat QA_PIXEL bit rules
# ---------------------------------------------------------------------------

def test_landsat_fill_bit_excluded():
    # 0b1 = fill -> excluded; three 0s clear -> 3/3
    assert clear_fraction([0b1, 0, 0, 0], "landsat8") == 1.0


def test_landsat_bit3_cloud_shadow_not_clear():
    # 0b1000 = bit3 set -> not clear; 0 -> clear -> 1/2
    assert clear_fraction([0b1000, 0], "landsat8") == 0.5


def test_landsat_snow_bit_ignored():
    # 0b100000 = bit5 (snow) -> ignored, still clear -> 2/2
    assert clear_fraction([0b100000, 0], "landsat8") == 1.0


def test_landsat_bit4_shadow_not_clear():
    # 0b10000 = bit4 set -> not clear -> 1/2
    assert clear_fraction([0b10000, 0], "landsat8") == 0.5


def test_landsat_bit1_dilated_cloud_not_clear():
    # 0b10 = bit1 set -> not clear -> 1/2
    assert clear_fraction([0b10, 0], "landsat8") == 0.5


def test_landsat_bit2_cirrus_not_clear():
    # 0b100 = bit2 set -> not clear -> 1/2
    assert clear_fraction([0b100, 0], "landsat8") == 0.5


def test_landsat_case_insensitive():
    assert clear_fraction([0b1000, 0], "LANDSAT8") == 0.5


@pytest.mark.parametrize("sensor", ["landsat5", "landsat7", "landsat9"])
def test_landsat_other_generations_same_rules(sensor):
    assert clear_fraction([0b1000, 0], sensor) == 0.5


def test_landsat_returns_float():
    result = clear_fraction([0b1000, 0], "landsat8")
    assert isinstance(result, float)


# ---------------------------------------------------------------------------
# clear_fraction -- errors
# ---------------------------------------------------------------------------

def test_unknown_sensor_raises():
    with pytest.raises(ValueError, match="unknown sensor"):
        clear_fraction([4, 5, 6], "modis")


# ---------------------------------------------------------------------------
# passes_clear
# ---------------------------------------------------------------------------

def test_passes_clear_above_threshold():
    assert passes_clear(0.8, 0.7) is True


def test_passes_clear_equal_threshold():
    assert passes_clear(0.7, 0.7) is True


def test_passes_clear_below_threshold():
    assert passes_clear(0.6, 0.7) is False


def test_passes_clear_min_out_of_range_raises():
    with pytest.raises(ValueError, match="min_clear_fraction"):
        passes_clear(0.5, 1.5)


def test_passes_clear_frac_out_of_range_raises():
    with pytest.raises(ValueError, match="clear_frac"):
        passes_clear(1.5, 0.5)
