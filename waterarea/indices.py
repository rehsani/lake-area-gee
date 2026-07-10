"""Spectral water indices for surface-water detection.

This module provides elementwise spectral index computations used to
distinguish open water from land in optical satellite imagery.
"""

import numpy as np


def mndwi(
    green: np.ndarray,
    swir: np.ndarray,
) -> np.ndarray:
    """Compute the Modified Normalized Difference Water Index (MNDWI).

    MNDWI is defined elementwise as ``(green - swir) / (green + swir)``.
    Elevated MNDWI values indicate the presence of open water.

    Args:
        green: Green-band reflectance values. Accepts any array-like
            (e.g. a list); it is cast to a float64 ndarray.
        swir: Shortwave-infrared-band reflectance values, with the same
            shape as ``green``. Accepts any array-like.

    Returns:
        A float64 ndarray of the same shape as the inputs holding the
        MNDWI values. Elements where the denominator ``green + swir`` is
        zero are set to ``np.nan``.

    Raises:
        ValueError: If ``green`` and ``swir`` do not have the same shape.
    """
    green_arr = np.asarray(green, dtype=float)
    swir_arr = np.asarray(swir, dtype=float)

    if green_arr.shape != swir_arr.shape:
        raise ValueError("green and swir must have the same shape")

    numerator = green_arr - swir_arr
    denominator = green_arr + swir_arr

    # Guard against 0/0 and x/0: compute the ratio only where the
    # denominator is nonzero, and place np.nan everywhere else. Using
    # np.errstate suppresses the divide/invalid warnings that would
    # otherwise fire on the masked-out elements.
    result = np.full(green_arr.shape, np.nan, dtype=np.float64)
    nonzero = denominator != 0
    with np.errstate(divide="ignore", invalid="ignore"):
        np.divide(numerator, denominator, out=result, where=nonzero)

    return result
