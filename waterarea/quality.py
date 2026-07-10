"""Cloud/shadow clear-fraction estimation from sensor QA bands.

Provides :func:`clear_fraction` to compute the fraction of usable (clear) pixels
from a Sentinel-2 SCL band or a Landsat QA_PIXEL band, and :func:`passes_clear`
to decide whether an observation is clear enough to keep.
"""

import numpy as np

# Sentinel-2 Scene Classification Layer (SCL) integer classes.
_S2_NODATA = 0
_S2_CLEAR_CLASSES = frozenset({4, 5, 6, 7, 11})

# Landsat QA_PIXEL bit flags. bit0=fill; a pixel is not-clear if any of bits
# {1,2,3,4} is set. bit5 (snow) is ignored (treated as clear).
_LANDSAT_FILL_BIT = 0
_LANDSAT_NOT_CLEAR_BITS = (1, 2, 3, 4)

_LANDSAT_SENSORS = frozenset({"landsat5", "landsat7", "landsat8", "landsat9"})


def clear_fraction(
    qa,
    sensor: str,
) -> float:
    """Compute the fraction of clear pixels from a QA band.

    Args:
        qa: Array-like of integer QA values. For Sentinel-2 these are SCL class
            codes; for Landsat these are QA_PIXEL bitmasks.
        sensor: Sensor identifier, matched case-insensitively. ``"s2"`` selects
            the Sentinel-2 SCL rules; any of ``{"landsat5", "landsat7",
            "landsat8", "landsat9"}`` selects the Landsat QA_PIXEL bit rules.

    Returns:
        The fraction of clear pixels in ``[0, 1]``, computed over the valid
        (non-nodata / non-fill) pixels. Returns ``0.0`` if there are no valid
        pixels.

    Raises:
        ValueError: If ``sensor`` is not a recognized sensor identifier.
    """
    key = sensor.lower()
    qa_arr = np.asarray(qa)

    if key == "s2":
        valid = qa_arr != _S2_NODATA
        clear = np.isin(qa_arr, list(_S2_CLEAR_CLASSES))
    elif key in _LANDSAT_SENSORS:
        fill = (qa_arr >> _LANDSAT_FILL_BIT) & 1
        valid = fill == 0
        not_clear = np.zeros(qa_arr.shape, dtype=bool)
        for bit in _LANDSAT_NOT_CLEAR_BITS:
            not_clear |= ((qa_arr >> bit) & 1).astype(bool)
        clear = valid & ~not_clear
    else:
        raise ValueError(f"unknown sensor: {sensor!r}")

    denominator = int(np.count_nonzero(valid))
    if denominator == 0:
        return 0.0

    numerator = int(np.count_nonzero(clear & valid))
    return numerator / denominator


def passes_clear(
    clear_frac: float,
    min_clear_fraction: float,
) -> bool:
    """Decide whether an observation is clear enough to keep.

    Args:
        clear_frac: Clear fraction of the observation, in ``[0, 1]``.
        min_clear_fraction: Minimum acceptable clear fraction, in ``[0, 1]``.

    Returns:
        ``True`` if ``clear_frac >= min_clear_fraction``, else ``False``.

    Raises:
        ValueError: If either argument is outside ``[0, 1]``.
    """
    if not (0.0 <= min_clear_fraction <= 1.0):
        raise ValueError("min_clear_fraction must be in [0, 1]")
    if not (0.0 <= clear_frac <= 1.0):
        raise ValueError("clear_frac must be in [0, 1]")
    return clear_frac >= min_clear_fraction
