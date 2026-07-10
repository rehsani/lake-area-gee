"""Water-index thresholding utilities.

Provides a simple strict-greater-than thresholding helper and an Otsu
threshold selector operating on a precomputed histogram.
"""

import numpy as np


def apply_threshold(
    index: np.ndarray,
    cutoff: float,
) -> np.ndarray:
    """Classify index values as water where they strictly exceed a cutoff.

    Args:
        index: Array-like of index values (e.g. NDWI/MNDWI). May contain NaN.
        cutoff: Threshold value; elements strictly greater than this are True.

    Returns:
        Boolean ndarray, same shape as ``index``, True where ``index > cutoff``.
        NaN elements yield False (since ``nan > x`` is False in numpy).
    """
    values = np.asarray(index, dtype=float)
    return values > cutoff


def otsu_threshold(
    counts: np.ndarray,
    bin_centers: np.ndarray,
) -> float:
    """Select an Otsu threshold from a precomputed histogram.

    Otsu's method maximizes between-class variance ``sigma_b(k)`` over split
    indices ``k`` in ``0..N-2``. For split ``k`` the low class spans bins
    ``0..k`` and the high class spans bins ``k+1..N-1``; ``sigma_b(k)`` equals
    ``w0 * w1 * (mu0 - mu1) ** 2`` where ``w0``/``w1`` are class weight
    fractions and ``mu0``/``mu1`` are count-weighted means of ``bin_centers``.

    Args:
        counts: 1-D array of per-bin counts (length N >= 2).
        bin_centers: 1-D array of per-bin representative values (length N).

    Returns:
        The ``bin_centers`` value at the split index that maximizes
        ``sigma_b``; on ties the smallest such index is returned.

    Raises:
        ValueError: If ``counts`` and ``bin_centers`` differ in length, if
            there are fewer than 2 bins, or if the counts sum to zero.
    """
    counts = np.asarray(counts, dtype=float)
    bin_centers = np.asarray(bin_centers, dtype=float)

    if len(counts) != len(bin_centers):
        raise ValueError("counts and bin_centers must have the same length")
    if len(counts) < 2:
        raise ValueError("need at least 2 bins")

    total = counts.sum()
    if total == 0:
        raise ValueError("counts must sum to a positive value")

    best_k = 0
    best_sigma = -1.0
    n_bins = len(counts)

    for k in range(n_bins - 1):
        low_counts = counts[: k + 1]
        high_counts = counts[k + 1 :]

        sum0 = low_counts.sum()
        sum1 = high_counts.sum()

        w0 = sum0 / total
        w1 = sum1 / total

        if w0 == 0 or w1 == 0:
            sigma_b = 0.0
        else:
            mu0 = (low_counts * bin_centers[: k + 1]).sum() / sum0
            mu1 = (high_counts * bin_centers[k + 1 :]).sum() / sum1
            sigma_b = w0 * w1 * (mu0 - mu1) ** 2

        if sigma_b > best_sigma:
            best_sigma = sigma_b
            best_k = k

    return float(bin_centers[best_k])
