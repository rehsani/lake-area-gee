"""Tests for waterarea.indices.mndwi.

MNDWI = (green - swir) / (green + swir), elementwise.

NOTE ON A SPEC INCONSISTENCY (read before touching mndwi([0.4],[0.4])):
The task spec listed `mndwi([0.4],[0.4]) -> nan` as a pinned case, but that
contradicts the formula it also gave. The denominator is green + swir = 0.8
(nonzero), and the numerator is 0.4 - 0.4 = 0.0, so the value is 0.0 / 0.8 = 0.0,
NOT nan. nan only arises when the DENOMINATOR is zero (e.g. green == swir == 0,
giving 0/0). Per the instruction to derive every expected value independently,
this test pins the mathematically correct result (0.0). If the implementation
returns nan here it is treating equal bands as undefined, which is wrong.
"""

import numpy as np
import pytest

from indices import mndwi


def test_positive_scalar_case():
    # (0.3 - 0.1) / (0.3 + 0.1) = 0.2 / 0.4 = 0.5 (real-number truth).
    # IEEE-754 makes this 0.49999999999999994, so compare with tight tolerance
    # rather than exact ==; the pinned target stays 0.5.
    result = mndwi([0.3], [0.1])
    assert result[0] == pytest.approx(0.5, rel=1e-12)


def test_negative_scalar_case():
    # (0.1 - 0.3) / (0.1 + 0.3) = -0.2 / 0.4 = -0.5 (real-number truth).
    result = mndwi([0.1], [0.3])
    assert result[0] == pytest.approx(-0.5, rel=1e-12)


def test_equal_bands_nonzero_is_zero_not_nan():
    # green == swir == 0.4 -> numerator 0, denominator 0.8 -> 0.0 (finite, not nan)
    result = mndwi([0.4], [0.4])
    assert not np.isnan(result[0])
    assert result[0] == 0.0


def test_zero_denominator_is_nan():
    # green == swir == 0.0 -> 0/0 -> nan
    result = mndwi([0.0], [0.0])
    assert np.isnan(result[0])


def test_two_dimensional_case():
    # [[ (0.3-0.1)/(0.3+0.1), (0.1-0.3)/(0.1+0.3) ]] = [[0.5, -0.5]].
    # Division results, so compare with tight tolerance (IEEE-754); targets stay exact.
    result = mndwi([[0.3, 0.1]], [[0.1, 0.3]])
    np.testing.assert_allclose(result, np.array([[0.5, -0.5]]), rtol=1e-12, atol=0.0)


def test_returns_float64_dtype():
    result = mndwi([0.3], [0.1])
    assert result.dtype == np.float64


def test_returns_ndarray_same_shape():
    result = mndwi([[0.3, 0.1]], [[0.1, 0.3]])
    assert isinstance(result, np.ndarray)
    assert result.shape == (1, 2)


def test_multi_element_mixed_values():
    # [ (0.3-0.1)/0.4, (0.1-0.3)/0.4, (0.4-0.4)/0.8, (0.0-0.0)/0.0 ]
    #   = [ 0.5, -0.5, 0.0, nan ]
    green = [0.3, 0.1, 0.4, 0.0]
    swir = [0.1, 0.3, 0.4, 0.0]
    result = mndwi(green, swir)
    # result[0], result[1] are divisions -> tight tolerance (IEEE-754).
    assert result[0] == pytest.approx(0.5, rel=1e-12)
    assert result[1] == pytest.approx(-0.5, rel=1e-12)
    # result[2] = (0.4-0.4)/0.8 = 0.0/0.8 is structurally exact -> ==.
    assert result[2] == 0.0
    assert np.isnan(result[3])


def test_denominator_exactly_one_is_finite():
    # green + swir = 0.5 + 0.5 = 1.0 exactly (0.5 is exact in float64).
    # numerator 0.5 - 0.5 = 0.0 -> 0.0 / 1.0 = 0.0 (finite; denominator is 1, not 0).
    # Pins the divide-by-zero guard to `denominator != 0`, catching a mutant that
    # uses `denominator != 1` (which would wrongly return nan here).
    result = mndwi([0.5], [0.5])
    assert not np.isnan(result[0])
    assert result[0] == 0.0


def test_shape_mismatch_raises():
    with pytest.raises(ValueError, match="same shape"):
        mndwi([0.1, 0.2], [0.1])


def test_shape_mismatch_2d_vs_1d_raises():
    with pytest.raises(ValueError, match="same shape"):
        mndwi([[0.1, 0.2]], [0.1, 0.2])
