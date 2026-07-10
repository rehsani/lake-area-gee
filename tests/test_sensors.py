"""Tests for waterarea.sensors.get_sensor_config."""
from __future__ import annotations

import pytest

from sensors import get_sensor_config


def test_s2_full_dict() -> None:
    assert get_sensor_config("s2") == {
        "green": "B3",
        "swir": "B11",
        "pixel_size_m": 20,
        "qa_band": "SCL",
    }


def test_landsat5_full_dict() -> None:
    assert get_sensor_config("landsat5") == {
        "green": "SR_B2",
        "swir": "SR_B5",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    }


def test_landsat8_full_dict() -> None:
    assert get_sensor_config("landsat8") == {
        "green": "SR_B3",
        "swir": "SR_B6",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    }


def test_landsat9_full_dict() -> None:
    assert get_sensor_config("landsat9") == {
        "green": "SR_B3",
        "swir": "SR_B6",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    }


def test_landsat7_full_dict() -> None:
    assert get_sensor_config("landsat7") == {
        "green": "SR_B2",
        "swir": "SR_B5",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    }


def test_case_insensitive_s2_upper() -> None:
    assert get_sensor_config("S2") == get_sensor_config("s2")


def test_case_insensitive_landsat8_upper() -> None:
    assert get_sensor_config("LANDSAT8") == {
        "green": "SR_B3",
        "swir": "SR_B6",
        "pixel_size_m": 30,
        "qa_band": "QA_PIXEL",
    }


def test_case_insensitive_mixed() -> None:
    assert get_sensor_config("LaNdSaT7") == get_sensor_config("landsat7")


def test_exact_key_set() -> None:
    assert set(get_sensor_config("s2").keys()) == {"green", "swir", "pixel_size_m", "qa_band"}


def test_specific_band_lookup() -> None:
    assert get_sensor_config("landsat8")["swir"] == "SR_B6"


def test_pixel_size_is_int() -> None:
    cfg = get_sensor_config("s2")
    assert cfg["pixel_size_m"] == 20
    assert type(cfg["pixel_size_m"]) is int


def test_unknown_sensor_raises() -> None:
    with pytest.raises(ValueError, match="unknown sensor"):
        get_sensor_config("modis")


def test_empty_string_raises() -> None:
    with pytest.raises(ValueError, match="unknown sensor"):
        get_sensor_config("")
