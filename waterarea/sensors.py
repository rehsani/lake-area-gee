"""Sensor band-name mapping and native pixel size.

This module is the single source of truth for how each supported optical
sensor names its green/SWIR reflectance bands, its quality-assessment band,
and its native pixel size in meters. No Earth Engine imports live here so the
mapping stays a plain, easily testable data structure.
"""

# Source-of-truth table keyed by lowercase sensor name. Each entry uses the
# exact output-dict keys expected by callers.
_SENSOR_CONFIGS: dict[str, dict[str, str | int]] = {
    "s2": {
        "green": "B3",
        "swir": "B11",
        "pixel_size_m": 20,
        "qa_band": "SCL",
    },
    "landsat8": {
        "green": "SR_B3",
        "swir": "SR_B6",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    },
    "landsat9": {
        "green": "SR_B3",
        "swir": "SR_B6",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    },
    "landsat7": {
        "green": "SR_B2",
        "swir": "SR_B5",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    },
    "landsat5": {
        "green": "SR_B2",
        "swir": "SR_B5",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    },
}


def get_sensor_config(
    sensor: str,
) -> dict[str, str | int]:
    """Return the band-name mapping and native pixel size for a sensor.

    Args:
        sensor: Sensor name (e.g. "s2", "landsat8"). Matched
            case-insensitively, so "S2" and "s2" are equivalent.

    Returns:
        A dict with keys exactly "green", "swir", "pixel_size_m", and
        "qa_band". The "pixel_size_m" value is an int (20 or 30); the
        remaining values are band-name strings.

    Raises:
        ValueError: If ``sensor`` is not a supported sensor. The message
            contains the substring "unknown sensor".
    """
    key = sensor.lower()
    if key not in _SENSOR_CONFIGS:
        raise ValueError(f"unknown sensor: {sensor!r}")
    # Return a fresh copy so callers cannot mutate the source-of-truth table.
    return dict(_SENSOR_CONFIGS[key])
