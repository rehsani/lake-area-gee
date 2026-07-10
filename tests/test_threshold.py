import numpy as np
import pytest

from threshold import apply_threshold, otsu_threshold


# ---------------------------------------------------------------------------
# apply_threshold
# ---------------------------------------------------------------------------

def test_apply_threshold_strict_greater():
    result = apply_threshold([-0.2, 0.0, 0.1, 0.5], 0.0)
    np.testing.assert_array_equal(result, np.array([False, False, True, True]))


def test_apply_threshold_nan_is_false():
    result = apply_threshold([np.nan, 0.3], 0.0)
    np.testing.assert_array_equal(result, np.array([False, True]))


def test_apply_threshold_equal_is_not_water():
    result = apply_threshold([0.0], 0.0)
    np.testing.assert_array_equal(result, np.array([False]))


def test_apply_threshold_returns_bool_dtype():
    result = apply_threshold([0.1, 0.2], 0.0)
    assert result.dtype == np.bool_


def test_apply_threshold_negative_cutoff():
    # cutoff below zero: strict > keeps values above -0.1, drops -0.1 itself.
    result = apply_threshold([-0.5, -0.1, 0.0, 0.2], -0.1)
    np.testing.assert_array_equal(result, np.array([False, False, True, True]))


def test_apply_threshold_all_nan_all_false():
    result = apply_threshold([np.nan, np.nan, np.nan], 0.0)
    np.testing.assert_array_equal(result, np.array([False, False, False]))


def test_apply_threshold_2d_input_preserves_shape():
    idx = np.array([[np.nan, 0.4], [0.0, -0.3]])
    result = apply_threshold(idx, 0.0)
    np.testing.assert_array_equal(result, np.array([[False, True], [False, False]]))
    assert result.dtype == np.bool_


# ---------------------------------------------------------------------------
# otsu_threshold — pinned valid cases
# ---------------------------------------------------------------------------

def test_otsu_unique_max():
    # sigma_b: k=0 -> 1.607, k=1 -> 1.778, k=2 -> 1.607; max at k=1 -> center 1.0
    assert otsu_threshold([5, 1, 1, 5], [0, 1, 2, 3]) == 1.0


def test_otsu_all_splits_tie_smallest_k():
    # every split gives sigma_b == 2.25; smallest k* == 0 -> center 0.0
    assert otsu_threshold([10, 0, 0, 10], [0, 1, 2, 3]) == 0.0


def test_otsu_empty_class_rule():
    # k=0 empty class -> sigma_b 0.0; k=1 -> sigma_b 0.25; max at k=1 -> center 1.0
    assert otsu_threshold([0, 4, 4], [0, 1, 2]) == 1.0


def test_otsu_single_split():
    # only split k=0 available; sigma_b == 4.0 -> center 0.0
    assert otsu_threshold([5, 5], [0, 4]) == 0.0


def test_otsu_asymmetric_weight_product():
    # Asymmetric masses so w0*w1 differs from any floor-div variant. total=10.
    # k=0: w0=0.1,mu0=0; w1=0.9,mu1=17/9 -> 0.1*0.9*(17/9)^2 ~= 0.3211
    # k=1: w0=0.2,mu0=0.5; w1=0.8,mu1=2.0 -> 0.2*0.8*(1.5)^2 = 0.36
    # max at k=1 -> center 1.0
    assert otsu_threshold([1, 1, 8], [0, 1, 2]) == 1.0


def test_otsu_returns_float():
    result = otsu_threshold([5, 1, 1, 5], [0, 1, 2, 3])
    assert isinstance(result, float)


def test_otsu_nonzero_bin_centers():
    # bin_centers need not start at 0. counts=[3,3], centers=[0.15,0.85]
    # only split k=0 -> returns centers[0] == 0.15
    assert otsu_threshold([3, 3], [0.15, 0.85]) == 0.15


def test_otsu_max_at_last_split():
    # counts=[5,5,0,0], centers=[0,1,2,3], total=10
    # k=0: w0=.5,w1=.5,mu0=0,mu1=1 -> 0.25
    # k=1: w0=1,w1=0 -> empty class -> 0.0
    # k=2: w0=1,w1=0 -> empty class -> 0.0
    # max at k=0 -> center 0.0
    assert otsu_threshold([5, 5, 0, 0], [0, 1, 2, 3]) == 0.0


# ---------------------------------------------------------------------------
# otsu_threshold — validation
# ---------------------------------------------------------------------------

def test_otsu_length_mismatch_raises():
    with pytest.raises(ValueError, match="same length"):
        otsu_threshold([1, 2, 3], [0, 1])


def test_otsu_single_bin_raises():
    with pytest.raises(ValueError, match="at least 2 bins"):
        otsu_threshold([5], [0])


def test_otsu_zero_total_counts_raises():
    with pytest.raises(ValueError, match="positive value"):
        otsu_threshold([0, 0], [0, 1])
