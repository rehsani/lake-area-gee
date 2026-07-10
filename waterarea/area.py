"""Utilities for converting pixel counts to water surface area."""


def pixels_to_area_km2(
    n_pixels: float,
    pixel_size_m: float,
) -> float:
    """Convert a pixel count to an area in square kilometers.

    Args:
        n_pixels: Number of pixels. Must be non-negative.
        pixel_size_m: Length of one (square) pixel side in meters. Must be positive.

    Returns:
        The area covered by the pixels, in square kilometers.

    Raises:
        ValueError: If ``n_pixels`` is negative or ``pixel_size_m`` is not positive.
    """
    if n_pixels < 0:
        raise ValueError("n_pixels must be non-negative")
    if pixel_size_m <= 0:
        raise ValueError("pixel_size_m must be positive")
    return n_pixels * pixel_size_m ** 2 / 1_000_000
