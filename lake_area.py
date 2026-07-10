"""Surface-area time series of a water body from GEE (MNDWI + threshold pipeline).

One reusable, parameterized script. Point it at any water body by swapping ``--aoi``;
Lake Urmia is only the default. Heavy pixel math runs server-side on Google Earth
Engine; this script issues queries, pulls back numbers, and reuses the gated,
unit-tested ``waterarea`` library (``otsu_threshold``, ``pixels_to_area_km2``) on those
numbers so the area/threshold arithmetic is the same code the tests pin.

Method (see NOTE.md for the full write-up and uncertainty sources):
  1. Build a per-sensor collection (Sentinel-2 SR Harmonized and/or Landsat C2 L2),
     rename green/SWIR1/QA bands to a common schema.
  2. Landsat SR is DN*0.0000275 - 0.2; the offset does NOT cancel in MNDWI's
     denominator, so scale+offset are applied server-side BEFORE the index. S2
     Harmonized reflectance cancels in the ratio, so only clamping is applied.
  3. Per image: mask cloud/shadow pixels from the QA band and compute the clear
     fraction over the AOI; drop images below --min-clear-fraction.
  4. Composite the surviving reflectance bands to a per-period median, THEN compute
     MNDWI (median-of-bands, not median-of-index).
  5. Threshold (fixed cutoff or Otsu on a fixed-bucket histogram) to a water mask.
  6. Count water pixels at scale == the sensor's native pixel size and convert to km^2.
  7. Report an uncertainty ENVELOPE by re-thresholding at cutoff +/- --threshold-margin.

Scaling ladder is exposed as flags, not code edits: --limit / --sample / --start /
--end / --dry-run, and --cross-check for the N=1 lib-vs-server verification.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from dataclasses import dataclass, asdict
from pathlib import Path

import ee
import numpy as np
import pandas as pd

from waterarea.indices import mndwi
from waterarea.threshold import otsu_threshold
from waterarea.area import pixels_to_area_km2
from waterarea.quality import clear_fraction

# %% constants ---------------------------------------------------------------

# Default AOI: Lake Urmia, NW Iran, BUFFERED to include surrounding land so the
# MNDWI histogram is bimodal (Otsu needs land+water). minlon,minlat,maxlon,maxlat.
DEFAULT_URMIA_BBOX = "44.9,37.0,46.1,38.35"

# Landsat Collection-2 Level-2 surface-reflectance scaling.
_LANDSAT_SR_SCALE = 0.0000275
_LANDSAT_SR_OFFSET = -0.2

# S2 Harmonized reflectance scale (cancels in the MNDWI ratio; used only to clamp).
_S2_REFLECTANCE_SCALE = 10_000.0

# MNDWI histogram for Otsu: fixed range/buckets so threshold granularity is controlled.
_MNDWI_HIST_MIN = -1.0
_MNDWI_HIST_MAX = 1.0
_MNDWI_HIST_STEPS = 200

# Per-sensor GEE collection ids (Collection-2 Level-2 for Landsat).
_LANDSAT_COLLECTIONS = {
    "landsat5": "LANDSAT/LT05/C02/T1_L2",
    "landsat7": "LANDSAT/LE07/C02/T1_L2",
    "landsat8": "LANDSAT/LC08/C02/T1_L2",
    "landsat9": "LANDSAT/LC09/C02/T1_L2",
}
_S2_COLLECTION = "COPERNICUS/S2_SR_HARMONIZED"


# %% AOI + period helpers ----------------------------------------------------

def parse_aoi(
    aoi_arg: str,
) -> ee.Geometry:
    """Parse an AOI given as a GeoJSON path or a ``minlon,minlat,maxlon,maxlat`` bbox.

    Args:
        aoi_arg: Path to a .geojson/.json file, or a comma-separated bbox string.

    Returns:
        An ``ee.Geometry`` for the AOI.

    Raises:
        ValueError: If a bbox string does not have exactly four numeric components.
    """
    candidate = Path(aoi_arg)
    if candidate.exists() and candidate.suffix.lower() in {".geojson", ".json"}:
        geojson = json.loads(candidate.read_text())
        if geojson.get("type") == "FeatureCollection":
            geojson = geojson["features"][0]["geometry"]
        elif geojson.get("type") == "Feature":
            geojson = geojson["geometry"]
        return ee.Geometry(geojson)

    parts = [p.strip() for p in aoi_arg.split(",")]
    if len(parts) != 4:
        raise ValueError(
            f"--aoi bbox must be 'minlon,minlat,maxlon,maxlat' (4 numbers), got {aoi_arg!r}"
        )
    min_lon, min_lat, max_lon, max_lat = (float(p) for p in parts)
    return ee.Geometry.Rectangle([min_lon, min_lat, max_lon, max_lat])


def month_starts(
    start: str,
    end: str,
) -> list[str]:
    """Enumerate the first day of each month in ``[start, end)`` as ISO date strings.

    Args:
        start: Inclusive start date ``YYYY-MM-DD``.
        end: Exclusive end date ``YYYY-MM-DD``.

    Returns:
        A list of ``YYYY-MM-01`` strings, one per month in the range.
    """
    # --end is EXCLUSIVE: keep a month only if its first day falls before end. This
    # drops the month that merely contains an end-of-month boundary (e.g. end
    # 2020-09-01 yields Jul+Aug, not Sep). Caught by the N=2 ladder run.
    end_exclusive = pd.Timestamp(end)
    periods = pd.period_range(pd.Period(start, freq="M"), pd.Period(end, freq="M"), freq="M")
    return [f"{p.year:04d}-{p.month:02d}-01" for p in periods if p.start_time < end_exclusive]


def season_starts(
    start: str,
    end: str,
) -> list[str]:
    """Enumerate the first day of each 3-month season (quarter) in ``[start, end)``.

    Args:
        start: Inclusive start date ``YYYY-MM-DD``.
        end: Exclusive end date ``YYYY-MM-DD``.

    Returns:
        A list of ``YYYY-MM-01`` strings at quarter boundaries.
    """
    end_exclusive = pd.Timestamp(end)
    periods = pd.period_range(pd.Period(start, freq="Q"), pd.Period(end, freq="Q"), freq="Q")
    return [
        f"{p.start_time.year:04d}-{p.start_time.month:02d}-01"
        for p in periods
        if p.start_time < end_exclusive
    ]


def add_months(
    date_str: str,
    n_months: int,
) -> str:
    """Return the ISO date ``n_months`` after the first-of-month ``date_str``.

    Args:
        date_str: A ``YYYY-MM-01`` date string.
        n_months: Number of months to advance.

    Returns:
        The advanced ``YYYY-MM-01`` date string.
    """
    period = pd.Period(date_str, freq="M") + n_months
    return f"{period.year:04d}-{period.month:02d}-01"


# %% collection building (per-sensor band mapping + cloud masking) -----------

def _prep_s2(
    image: ee.Image,
) -> ee.Image:
    """Rename S2 bands to the common schema and attach a per-pixel clear mask.

    Args:
        image: A raw ``S2_SR_HARMONIZED`` image.

    Returns:
        An image with bands ``green``, ``swir`` (reflectance 0-1), ``qa`` (SCL), and a
        ``clear`` band (1 where the pixel is cloud/shadow-free, else 0).
    """
    green = image.select("B3").divide(_S2_REFLECTANCE_SCALE)
    swir = image.select("B11").divide(_S2_REFLECTANCE_SCALE)
    red = image.select("B4").divide(_S2_REFLECTANCE_SCALE)
    blue = image.select("B2").divide(_S2_REFLECTANCE_SCALE)
    scl = image.select("SCL")
    # Clear SCL classes: 4 veg, 5 bare, 6 water, 7 unclassified, 11 snow/ice.
    clear = (
        scl.eq(4).Or(scl.eq(5)).Or(scl.eq(6)).Or(scl.eq(7)).Or(scl.eq(11))
    )
    valid = scl.neq(0)
    # Snow/ice (SCL class 11): high MNDWI like water, so it must be excluded from the
    # water mask or it inflates winter area. Masked to valid so the median ignores gaps.
    snow = scl.eq(11)
    return (
        green.rename("green")
        .addBands(swir.rename("swir"))
        .addBands(red.rename("red"))
        .addBands(blue.rename("blue"))
        .addBands(scl.rename("qa"))
        .addBands(clear.rename("clear").updateMask(valid))
        .addBands(snow.rename("snow").updateMask(valid))
        .copyProperties(image, ["system:time_start"])
        .set("mission", "s2")
    )


def _prep_landsat(
    image: ee.Image,
    green_band: str,
    swir_band: str,
    red_band: str,
    blue_band: str,
) -> ee.Image:
    """Scale Landsat SR, rename bands, and attach a per-pixel clear mask.

    Args:
        image: A raw Landsat C2 L2 image.
        green_band: The green SR band name for this Landsat generation.
        swir_band: The SWIR1 SR band name for this Landsat generation.
        red_band: The red SR band name (for true-color).
        blue_band: The blue SR band name (for true-color).

    Returns:
        An image with bands ``green``, ``swir``, ``red``, ``blue`` (scaled
        reflectance), ``qa`` (QA_PIXEL), and a ``clear`` band. Non-positive
        green/SWIR reflectance is masked.
    """
    def _scale(band: str) -> ee.Image:
        return image.select(band).multiply(_LANDSAT_SR_SCALE).add(_LANDSAT_SR_OFFSET)

    green = _scale(green_band)
    swir = _scale(swir_band)
    qa = image.select("QA_PIXEL")
    # bit0 fill; not-clear if any of bit1 dilated, bit2 cirrus, bit3 cloud, bit4 shadow.
    fill = qa.bitwiseAnd(1 << 0)
    not_clear = qa.bitwiseAnd((1 << 1) | (1 << 2) | (1 << 3) | (1 << 4)).neq(0)
    valid = fill.eq(0)
    clear = valid.And(not_clear.Not())
    positive = green.gt(0).And(swir.gt(0))
    # Snow/ice = QA_PIXEL bit 5; excluded from the water mask (high MNDWI like water).
    snow = qa.bitwiseAnd(1 << 5).neq(0)
    return (
        green.updateMask(positive).rename("green")
        .addBands(swir.updateMask(positive).rename("swir"))
        .addBands(_scale(red_band).rename("red"))
        .addBands(_scale(blue_band).rename("blue"))
        .addBands(qa.rename("qa"))
        .addBands(clear.rename("clear").updateMask(valid))
        .addBands(snow.rename("snow").updateMask(valid))
        .copyProperties(image, ["system:time_start"])
    )


def build_collection(
    sensor: str,
    aoi: ee.Geometry,
    start: str,
    end: str,
) -> tuple[ee.ImageCollection, int]:
    """Build a band-normalized, cloud-masked collection for a sensor over an AOI.

    Args:
        sensor: One of ``"s2"``, ``"landsat"``, ``"both"``.
        aoi: The area of interest.
        start: Inclusive start date ``YYYY-MM-DD``.
        end: Exclusive end date ``YYYY-MM-DD``.

    Returns:
        A tuple ``(collection, native_pixel_size_m)``. For mixed ``landsat``/``both``
        the coarsest native pixel size (30 m) is returned so area accounting is
        conservative and reduce-scale stays locked to it.

    Raises:
        ValueError: If ``sensor`` is not recognized.
    """
    key = sensor.lower()
    collections: list[ee.ImageCollection] = []
    pixel_sizes: list[int] = []

    if key in {"s2", "both"}:
        s2 = (
            ee.ImageCollection(_S2_COLLECTION)
            .filterBounds(aoi)
            .filterDate(start, end)
            .map(_prep_s2)
        )
        collections.append(s2)
        pixel_sizes.append(20)

    if key in {"landsat", "both"}:
        # (green, swir1, red, blue) SR band names per Landsat generation.
        band_map = {
            "landsat5": ("SR_B2", "SR_B5", "SR_B3", "SR_B1"),
            "landsat7": ("SR_B2", "SR_B5", "SR_B3", "SR_B1"),
            "landsat8": ("SR_B3", "SR_B6", "SR_B4", "SR_B2"),
            "landsat9": ("SR_B3", "SR_B6", "SR_B4", "SR_B2"),
        }
        for name, collection_id in _LANDSAT_COLLECTIONS.items():
            green_band, swir_band, red_band, blue_band = band_map[name]
            landsat = (
                ee.ImageCollection(collection_id)
                .filterBounds(aoi)
                .filterDate(start, end)
                .map(
                    lambda img, gb=green_band, sb=swir_band, rb=red_band, bb=blue_band, mn=name: _prep_landsat(
                        img, gb, sb, rb, bb
                    ).set("mission", mn)
                )
            )
            collections.append(landsat)
        pixel_sizes.append(30)

    if not collections:
        raise ValueError(f"unknown sensor: {sensor!r} (expected s2, landsat, or both)")

    merged = collections[0]
    for extra in collections[1:]:
        merged = merged.merge(extra)
    return merged, max(pixel_sizes)


# %% server-side per-period reductions ---------------------------------------

def otsu_threshold_server(
    mndwi_image: ee.Image,
    aoi: ee.Geometry,
    scale: int,
) -> float:
    """Pull a fixed-bucket MNDWI histogram and select an Otsu threshold with the lib.

    The histogram is pulled with a fixed range/step so the returned counts map to
    deterministic bin centers; the gated :func:`waterarea.threshold.otsu_threshold`
    then picks the split. Reuses tested code rather than re-implementing Otsu on GEE.

    Args:
        mndwi_image: A single-band MNDWI composite.
        aoi: The area of interest.
        scale: Reduction scale in meters.

    Returns:
        The Otsu MNDWI cutoff.
    """
    histogram = mndwi_image.reduceRegion(
        reducer=ee.Reducer.fixedHistogram(_MNDWI_HIST_MIN, _MNDWI_HIST_MAX, _MNDWI_HIST_STEPS),
        geometry=aoi,
        scale=scale,
        maxPixels=int(1e13),
        bestEffort=False,
    ).getInfo()
    rows = next(iter(histogram.values()))
    counts = np.array([row[1] for row in rows], dtype=float)
    # fixedHistogram must return exactly _MNDWI_HIST_STEPS buckets or the center
    # reconstruction below misaligns and silently corrupts the threshold.
    if len(counts) != _MNDWI_HIST_STEPS:
        raise ValueError(
            f"expected {_MNDWI_HIST_STEPS} histogram buckets, got {len(counts)} "
            f"(fixedHistogram layout changed or the region is empty)"
        )
    width = (_MNDWI_HIST_MAX - _MNDWI_HIST_MIN) / _MNDWI_HIST_STEPS
    bin_centers = _MNDWI_HIST_MIN + (np.arange(len(counts)) + 0.5) * width
    return otsu_threshold(counts, bin_centers)


def water_pixel_count(
    mndwi_image: ee.Image,
    cutoff: float,
    aoi: ee.Geometry,
    scale: int,
) -> float:
    """Count water pixels (MNDWI strictly above ``cutoff``) over the AOI.

    Args:
        mndwi_image: A single-band MNDWI composite.
        cutoff: The threshold; pixels strictly greater are water.
        aoi: The area of interest.
        scale: Reduction scale in meters (locked to native pixel size).

    Returns:
        The number of water pixels (float; a sum of a 0/1 mask).
    """
    water = mndwi_image.gt(cutoff)
    result = water.reduceRegion(
        reducer=ee.Reducer.sum(),
        geometry=aoi,
        scale=scale,
        maxPixels=int(1e13),
        bestEffort=False,
    )
    value = next(iter(result.getInfo().values()))
    return float(value) if value is not None else 0.0


def jrc_water_area_km2(
    year: int,
    aoi: ee.Geometry,
) -> float | None:
    """Independent water area from JRC Global Surface Water Yearly History.

    A different sensor/algorithm than this pipeline (expert-system classification of
    the full Landsat archive), so agreement is meaningful cross-validation, not a
    tautology. Water = seasonal (class 2) + permanent (class 3); area at JRC's 30 m.

    Args:
        year: Calendar year to validate (JRC GSW1_4 covers 1984-2021).
        aoi: The area of interest.

    Returns:
        The JRC water area in km^2, or ``None`` if the year is out of coverage.
    """
    image = ee.ImageCollection("JRC/GSW1_4/YearlyHistory").filter(ee.Filter.eq("year", year)).first()
    water = ee.Image(image).select("waterClass").gte(2)
    result = water.reduceRegion(
        reducer=ee.Reducer.sum(), geometry=aoi, scale=30, maxPixels=int(1e13), bestEffort=False,
    )
    count = result.get("waterClass").getInfo()
    return pixels_to_area_km2(float(count), 30) if count is not None else None


# %% one-period pipeline -----------------------------------------------------

def _format_missions(
    mission_list: list[str],
) -> str:
    """Format a list of per-image mission labels into a sorted ``m:count`` string.

    Args:
        mission_list: Mission label of each image (e.g. repeated ``"landsat7"``).

    Returns:
        A ``";"``-joined, name-sorted summary like ``"landsat5:3;landsat7:1"``; empty
        string if the list is empty.
    """
    counts = Counter(mission_list)
    return ";".join(f"{mission}:{counts[mission]}" for mission in sorted(counts))


def _snow_mask(
    composite: ee.Image,
) -> ee.Image:
    """Pixels that are snow/ice in the majority of the period's clear observations.

    The composited ``snow`` band is the per-pixel median of the 0/1 snow flag over the
    kept images; ``>= 0.5`` means snow was present in at least half of them.

    Args:
        composite: A median composite carrying a ``snow`` band.

    Returns:
        A 0/1 mask image, 1 where the pixel is persistently snow/ice.
    """
    return composite.select("snow").gte(0.5)


@dataclass
class PeriodResult:
    """Area estimate and provenance for one composite period.

    Attributes:
        period_start: ``YYYY-MM-01`` start of the period.
        sensor: Sensor label used.
        n_images: Images intersecting the AOI in the period.
        n_clear_images: Images passing the clear-fraction gate.
        clear_fraction_mean: Mean clear fraction — of the KEPT images when ``status`` is
            ``ok``, of ALL images when the period was dropped (so the drop reason shows).
        snow_fraction: Fraction of the valid AOI that is persistently snow/ice in the
            composite (``nan`` if not computed, e.g. no images / no clear images).
        threshold: The MNDWI cutoff used (``nan`` for a dropped period).
        area_km2: Snow-excluded water area at ``threshold`` (``nan`` for a dropped period).
        area_min_km2: Area at ``threshold + margin`` (stricter -> less water; ``nan`` if dropped).
        area_max_km2: Area at ``threshold - margin`` (looser -> more water; ``nan`` if dropped).
        status: ``"ok"``, ``"dropped_low_clear"`` (images existed but none passed the
            clear-fraction gate), ``"snow_contaminated"`` (AOI snow fraction above the
            threshold — unreliable), or ``"no_images"`` (no imagery in the period).
        missions: Mission mix of images intersecting the period, e.g.
            ``"landsat5:3;landsat7:1"`` (empty string if none). Documents the splice.
        low_n: ``True`` if fewer than the flag threshold of clear images contributed —
            the composite is sparse and lower-quality (not silently equal to a dense one).
    """

    period_start: str
    sensor: str
    n_images: int
    n_clear_images: int
    clear_fraction_mean: float
    snow_fraction: float
    threshold: float
    area_km2: float
    area_min_km2: float
    area_max_km2: float
    status: str
    missions: str
    low_n: bool


def process_period(
    collection: ee.ImageCollection,
    period_start: str,
    period_months: int,
    aoi: ee.Geometry,
    scale: int,
    sensor_label: str,
    threshold_method: str,
    threshold_value: float,
    threshold_margin: float,
    min_clear_fraction: float,
    max_snow_fraction: float,
    snow_mask_threshold: float,
    min_images_flag: int,
) -> PeriodResult:
    """Run the full pipeline for one composite period.

    Always returns a row so gaps are explicit and never fabricated/interpolated. A period
    with no imagery, no image passing the clear-fraction gate, or an AOI snow fraction
    above ``max_snow_fraction`` returns ``area_km2 == nan`` and a ``status`` marking why
    (``no_images`` / ``dropped_low_clear`` / ``snow_contaminated``).

    Snow/ice (SCL 11 / QA_PIXEL bit 5) has a high MNDWI like water, so persistently-snowy
    pixels are excluded from BOTH the Otsu histogram and the water count. Months where snow
    dominates the AOI (likely a frozen/obscured lake) are dropped rather than trusted.

    Args:
        collection: The band-normalized, masked collection.
        period_start: ``YYYY-MM-01`` start of the period.
        period_months: Length of the period in months (1 monthly, 3 seasonal).
        aoi: The area of interest.
        scale: Native pixel size in meters (reduce scale + area pixel size).
        sensor_label: Sensor label for the output row.
        threshold_method: ``"fixed"`` or ``"otsu"``.
        threshold_value: Cutoff for the fixed method (ignored for Otsu).
        threshold_margin: Half-width of the uncertainty envelope in MNDWI units.
        min_clear_fraction: Minimum per-image clear fraction to keep an image.
        max_snow_fraction: Drop the period if the valid AOI snow fraction exceeds this.
        snow_mask_threshold: Only apply snow exclusion when the AOI snow fraction exceeds
            this; below it, SCL-11/QA-snow pixels are treated as brine (kept as water).
        min_images_flag: Set ``low_n=True`` when fewer than this many clear images
            contribute (sparse composite; e.g. early Landsat record).

    Returns:
        A :class:`PeriodResult`; dropped periods carry ``nan`` areas and a drop ``status``.
    """
    nan = float("nan")
    period_end = add_months(period_start, period_months)
    window = collection.filterDate(period_start, period_end)
    n_images = int(window.size().getInfo())
    if n_images == 0:
        return PeriodResult(
            period_start, sensor_label, 0, 0, nan, nan, nan, nan, nan, nan, "no_images", "", True,
        )
    mission_str = _format_missions(window.aggregate_array("mission").getInfo())

    # Per-image clear-fraction gate: keep only images clear enough over the AOI.
    def _tag_clear(image: ee.Image) -> ee.Image:
        fraction = image.select("clear").reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=aoi,
            scale=scale,
            maxPixels=int(1e13),
            bestEffort=False,
        ).get("clear")
        return image.set("clear_fraction", fraction)

    tagged = window.map(_tag_clear)
    kept = tagged.filter(ee.Filter.gte("clear_fraction", min_clear_fraction))
    n_clear = int(kept.size().getInfo())
    if n_clear == 0:
        # Report the mean clear fraction over ALL images so the drop reason is visible.
        all_clear_mean = float(tagged.aggregate_mean("clear_fraction").getInfo() or 0.0)
        return PeriodResult(
            period_start, sensor_label, n_images, 0, round(all_clear_mean, 4),
            nan, nan, nan, nan, nan, "dropped_low_clear", mission_str, True,
        )

    clear_mean = float(
        kept.aggregate_mean("clear_fraction").getInfo() or 0.0
    )

    # Composite reflectance + snow bands (median), masking cloudy pixels, THEN MNDWI.
    masked = kept.map(lambda img: img.updateMask(img.select("clear")))
    composite = masked.select(["green", "swir", "snow"]).median()
    snow_mask = _snow_mask(composite)
    snow_fraction = float(
        snow_mask.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=aoi, scale=scale, maxPixels=int(1e13), bestEffort=False,
        ).get("snow").getInfo() or 0.0
    )
    if snow_fraction > max_snow_fraction:
        return PeriodResult(
            period_start, sensor_label, n_images, n_clear, round(clear_mean, 4),
            round(snow_fraction, 4), nan, nan, nan, nan, "snow_contaminated",
            mission_str, n_clear < min_images_flag,
        )

    mndwi_image = composite.normalizedDifference(["green", "swir"]).rename("mndwi")
    # Only exclude snow when the scene is actually snowy. Below the threshold, SCL-11 /
    # QA-snow pixels over this hypersaline lake are almost all bright SHALLOW BRINE at the
    # shoreline (real water), not ice — masking them would under-count warm-month area and
    # worsen the low-stand bias. Above the threshold, snow is real and must be excluded from
    # BOTH the Otsu histogram and the water count.
    if snow_fraction > snow_mask_threshold:
        mndwi_image = mndwi_image.updateMask(snow_mask.Not())

    if threshold_method == "otsu":
        cutoff = otsu_threshold_server(mndwi_image, aoi, scale)
    else:
        cutoff = threshold_value

    # Area at the cutoff and across the +/- margin envelope. Lower cutoff -> more
    # water -> larger area, so area_max uses (cutoff - margin).
    count_center = water_pixel_count(mndwi_image, cutoff, aoi, scale)
    count_max = water_pixel_count(mndwi_image, cutoff - threshold_margin, aoi, scale)
    count_min = water_pixel_count(mndwi_image, cutoff + threshold_margin, aoi, scale)

    return PeriodResult(
        period_start=period_start,
        sensor=sensor_label,
        n_images=n_images,
        n_clear_images=n_clear,
        clear_fraction_mean=round(clear_mean, 4),
        snow_fraction=round(snow_fraction, 4),
        threshold=round(float(cutoff), 4),
        area_km2=round(pixels_to_area_km2(count_center, scale), 3),
        area_min_km2=round(pixels_to_area_km2(count_min, scale), 3),
        area_max_km2=round(pixels_to_area_km2(count_max, scale), 3),
        status="ok",
        missions=mission_str,
        low_n=n_clear < min_images_flag,
    )


# %% N=1 lib-vs-server cross-check -------------------------------------------

def cross_check(
    collection: ee.ImageCollection,
    period_start: str,
    period_months: int,
    aoi: ee.Geometry,
    scale: int,
    sensor: str,
) -> None:
    """Verify BOTH the server-side band math and QA logic against the gated lib.

    Two independent implementations of the same spec are compared on one small patch:
      1. MNDWI: the server ``normalizedDifference`` vs the numpy ``waterarea.indices.mndwi``
         on the pulled green/SWIR arrays.
      2. Clear fraction: the server QA re-encoding (SCL classes / QA_PIXEL bit tests in
         ``_prep_*``, reduced to a clear-band mean) vs ``waterarea.quality.clear_fraction``
         run on the pulled raw QA array.
    This is the only check on the otherwise-unverified server re-encoding of the tested
    lib (reviewer requirement B#3 + follow-up on the QA path).

    Args:
        collection: The band-normalized, masked collection.
        period_start: ``YYYY-MM-01`` start of the period to sample.
        period_months: Period length in months.
        aoi: The area of interest (a small centered patch is sampled from it).
        scale: Native pixel size in meters.
        sensor: The --sensor value (used to pick SCL vs QA_PIXEL rules for the lib).
    """
    period_end = add_months(period_start, period_months)
    window = collection.filterDate(period_start, period_end)
    composite = window.map(lambda img: img.updateMask(img.select("clear"))).select(
        ["green", "swir"]
    ).median()

    # Reproject to a metric grid so sampleRectangle samples a real pixel patch
    # (a computed median otherwise carries a 1-degree default projection -> 1 pixel).
    # EPSG:3857 (Web Mercator, meters) keeps this AOI-agnostic for any lake.
    grid = composite.reproject(crs="EPSG:3857", scale=scale)
    centroid = aoi.centroid(maxError=1).coordinates().getInfo()
    patch = ee.Geometry.Point(centroid).buffer(300).bounds()

    server_mndwi = grid.normalizedDifference(["green", "swir"]).rename("mndwi")
    sample = server_mndwi.addBands(grid).sampleRectangle(region=patch, defaultValue=0)
    info = sample.getInfo()["properties"]

    green_arr = np.array(info["green"], dtype=float)
    swir_arr = np.array(info["swir"], dtype=float)
    server_arr = np.array(info["mndwi"], dtype=float)

    lib_arr = mndwi(green_arr, swir_arr)
    # defaultValue=0 fills masked pixels; those are 0/0 -> nan in the lib and excluded.
    finite = np.isfinite(server_arr) & np.isfinite(lib_arr) & ((green_arr + swir_arr) != 0)
    max_abs_diff = float(np.max(np.abs(server_arr[finite] - lib_arr[finite]))) if finite.any() else float("nan")

    print("=== N=1 lib-vs-server cross-check ===")
    print(f"  MNDWI: patch {green_arr.shape}, compared {int(finite.sum())} px, "
          f"max |server-lib| = {max_abs_diff:.3e} -> "
          f"{'OK (< 1e-6)' if max_abs_diff < 1e-6 else 'MISMATCH'}")

    # QA cross-check on a single raw scene covering the patch (skip for mixed 'both').
    # Pull the raw QA band AND the server 'clear' band over identical pixels: the lib
    # gives the trusted clear fraction from QA; the server 'clear' band gives the test
    # value. A match validates the server's SCL/bit re-encoding in _prep_*.
    if sensor.lower() != "both":
        lib_sensor = "s2" if sensor.lower() == "s2" else "landsat8"
        scene = ee.Image(window.filterBounds(patch).first())
        # lib value from the raw QA array (SCL nodata is 0, so defaultValue=0 is safe);
        # server value from the 'clear' band's mean over the same patch (= clear/valid).
        qa_arr = np.array(
            scene.select("qa").sampleRectangle(region=patch, defaultValue=0).getInfo()["properties"]["qa"]
        )
        server_frac = scene.select("clear").reduceRegion(
            reducer=ee.Reducer.mean(), geometry=patch, scale=scale, maxPixels=int(1e13), bestEffort=False,
        ).get("clear").getInfo()
        lib_frac = clear_fraction(qa_arr, lib_sensor)
        if server_frac is None:
            print("  clear-fraction: patch fully masked in the sampled scene; skipped")
        else:
            frac_diff = abs(float(server_frac) - lib_frac)
            print(f"  clear-fraction: server {float(server_frac):.4f} vs lib {lib_frac:.4f} "
                  f"(diff {frac_diff:.4f}) -> {'OK (< 0.02)' if frac_diff < 0.02 else 'MISMATCH'}")


def save_thumbnail(
    collection: ee.ImageCollection,
    period_start: str,
    period_months: int,
    cutoff: float,
    aoi: ee.Geometry,
    scale: int,
    min_clear_fraction: float,
    snow_mask_threshold: float,
    out_png: Path,
) -> None:
    """Save a true-color + water-mask thumbnail for one period (visual QA).

    This is the mandatory N=1 visual spot-check: the water mask (MNDWI > cutoff)
    beside the true-color composite, so a human can see whether the threshold traces
    the shoreline or bleeds onto exposed salt crust (the known Urmia failure mode).
    Uses the SAME clear-fraction-gated composite that produced the area, so the QA
    image is exactly the mask behind the number.

    Args:
        collection: The band-normalized, masked collection (carries red/green/blue).
        period_start: ``YYYY-MM-01`` start of the period.
        period_months: Period length in months.
        cutoff: The MNDWI water cutoff to visualize.
        aoi: The area of interest.
        scale: Native pixel size in meters (for the clear-fraction reduction).
        min_clear_fraction: Drop images below this clear fraction (matches analysis).
        out_png: Output path for the side-by-side PNG.
    """
    import urllib.request

    period_end = add_months(period_start, period_months)
    window = collection.filterDate(period_start, period_end)

    def _tag_clear(image: ee.Image) -> ee.Image:
        fraction = image.select("clear").reduceRegion(
            reducer=ee.Reducer.mean(), geometry=aoi, scale=scale, maxPixels=int(1e13), bestEffort=False,
        ).get("clear")
        return image.set("clear_fraction", fraction)

    kept = window.map(_tag_clear).filter(ee.Filter.gte("clear_fraction", min_clear_fraction))
    masked = kept.map(lambda img: img.updateMask(img.select("clear")))
    composite = masked.median()
    truecolor = composite.select(["red", "green", "blue"])
    # Reproduce the area computation's snow handling: exclude snow only when the scene is
    # snowy enough (below the threshold, SCL-snow pixels are brine and kept).
    snow_mask = _snow_mask(composite)
    snow_fraction = float(
        snow_mask.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=aoi, scale=scale, maxPixels=int(1e13), bestEffort=False,
        ).get("snow").getInfo() or 0.0
    )
    mndwi_image = composite.normalizedDifference(["green", "swir"])
    if snow_fraction > snow_mask_threshold:
        mndwi_image = mndwi_image.updateMask(snow_mask.Not())
    water = mndwi_image.gt(cutoff)

    tc_url = truecolor.getThumbURL(
        {"region": aoi, "dimensions": 768, "min": 0.0, "max": 0.3, "bands": ["red", "green", "blue"]}
    )
    mask_url = water.getThumbURL(
        {"region": aoi, "dimensions": 768, "min": 0, "max": 1, "palette": ["000000", "00ffff"]}
    )
    out_png.parent.mkdir(parents=True, exist_ok=True)
    tc_path = out_png.with_name(out_png.stem + "_truecolor.png")
    mask_path = out_png.with_name(out_png.stem + "_watermask.png")
    urllib.request.urlretrieve(tc_url, tc_path)
    urllib.request.urlretrieve(mask_url, mask_path)
    print(f"  visual QA: wrote {tc_path} and {mask_path} (inspect mask vs true-color, thr={cutoff:.3f})")


# %% plotting + IO -----------------------------------------------------------

def write_outputs(
    results: list[PeriodResult],
    out_path: Path,
) -> None:
    """Write the area time series to CSV and a plot with the uncertainty band.

    Args:
        results: The per-period results, in chronological order.
        out_path: CSV output path; the plot is written alongside with a .png suffix.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    frame = pd.DataFrame([asdict(r) for r in results])
    frame = frame.sort_values("period_start").reset_index(drop=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out_path, index=False)

    figure, axis = plt.subplots(figsize=(11, 5))
    for sensor_label, group in frame.groupby("sensor"):
        group_dates = pd.to_datetime(group["period_start"])
        # NaN areas (dropped months) break the line/band into honest gaps.
        axis.fill_between(
            group_dates,
            group["area_min_km2"],
            group["area_max_km2"],
            alpha=0.25,
            label=f"{sensor_label} envelope (Otsu +/- margin)",
        )
        axis.plot(group_dates, group["area_km2"], marker="o", ms=3, lw=1, label=f"{sensor_label} area")

    # Mark dropped months explicitly with a rug tick at the axis bottom (never interpolated).
    dropped = frame[frame["status"] != "ok"]
    n_dropped = int(len(dropped))
    if n_dropped:
        y_bottom = float(frame["area_min_km2"].min(skipna=True))
        axis.plot(
            pd.to_datetime(dropped["period_start"]),
            [y_bottom] * n_dropped,
            marker="|", ms=12, lw=0, color="crimson",
            label=f"dropped month ({n_dropped})",
        )
    # Ring low-n (sparse-composite) ok-months so early-record points aren't read as equal quality.
    low_n = frame[(frame["status"] == "ok") & (frame["low_n"])]
    if len(low_n):
        axis.plot(
            pd.to_datetime(low_n["period_start"]),
            low_n["area_km2"],
            marker="o", ms=8, lw=0, mfc="none", mec="darkorange", mew=1.2,
            label=f"low-n composite ({len(low_n)})",
        )
    axis.set_xlabel("date")
    axis.set_ylabel("surface area (km$^2$)")
    axis.set_title("Water-body surface area with threshold-uncertainty envelope")
    axis.tick_params(direction="in")
    axis.legend(frameon=False, fontsize=8)
    figure.tight_layout()
    plot_path = out_path.with_suffix(".png")
    figure.savefig(plot_path, dpi=150)
    plt.close(figure)
    print(f"wrote {out_path} ({len(frame)} rows) and {plot_path}")


# %% CLI ---------------------------------------------------------------------

def parse_args(
    argv: list[str] | None = None,
) -> argparse.Namespace:
    """Parse command-line arguments.

    Args:
        argv: Optional argument list (defaults to ``sys.argv``).

    Returns:
        The parsed argument namespace.
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--ee-project",
        default=os.environ.get("EE_PROJECT"),
        help="GEE Cloud project id for ee.Initialize (or set the EE_PROJECT env var).",
    )
    parser.add_argument("--aoi", default=DEFAULT_URMIA_BBOX, help="GeoJSON path or 'minlon,minlat,maxlon,maxlat' bbox.")
    parser.add_argument("--start", default="2020-07-01", help="Inclusive start date YYYY-MM-DD.")
    parser.add_argument("--end", default="2020-09-01", help="Exclusive end date YYYY-MM-DD.")
    parser.add_argument("--sensor", choices=["s2", "landsat", "both"], default="s2", help="Sensor(s) to use.")
    parser.add_argument("--threshold-method", choices=["fixed", "otsu"], default="otsu", help="Thresholding method.")
    parser.add_argument("--threshold-value", type=float, default=0.0, help="Cutoff for --threshold-method fixed.")
    parser.add_argument("--threshold-margin", type=float, default=0.05, help="Envelope half-width in MNDWI units.")
    parser.add_argument("--min-clear-fraction", type=float, default=0.6, help="Drop images below this clear fraction.")
    parser.add_argument("--max-snow-fraction", type=float, default=0.6, help="Drop a period if the AOI snow/ice fraction exceeds this (snow-masking handles the rest).")
    parser.add_argument("--snow-mask-threshold", type=float, default=0.05, help="Only exclude snow when AOI snow fraction exceeds this; below it, SCL-snow pixels are kept as brine.")
    parser.add_argument("--min-images-flag", type=int, default=4, help="Flag a period low_n=True when fewer than this many clear images contribute.")
    parser.add_argument("--composite", choices=["monthly", "seasonal"], default="monthly", help="Composite period.")
    parser.add_argument("--out", default="outputs/area_timeseries.csv", help="Output CSV path (plot alongside).")
    parser.add_argument("--limit", type=int, default=None, help="Process only the first N periods (ladder N=1/N=2).")
    parser.add_argument("--sample", type=int, default=1, help="Process every Nth period (>=1).")
    parser.add_argument("--dry-run", action="store_true", help="List periods and image counts; no heavy compute.")
    parser.add_argument("--cross-check", action="store_true", help="Run the N=1 lib-vs-server MNDWI cross-check first.")
    parser.add_argument("--thumbnail", action="store_true", help="Save true-color + water-mask PNGs for the first period (visual QA).")
    parser.add_argument("--jrc-validate", action="store_true", help="Cross-check each year's area against JRC Global Surface Water (1984-2021).")
    return parser.parse_args(argv)


def main(
    argv: list[str] | None = None,
) -> int:
    """Entry point: build the collection, walk periods, write the time series.

    Args:
        argv: Optional argument list (defaults to ``sys.argv``).

    Returns:
        Process exit code (0 on success).
    """
    args = parse_args(argv)
    if not args.ee_project:
        sys.exit("error: no GEE project id — pass --ee-project or set the EE_PROJECT env var.")
    ee.Initialize(project=args.ee_project)

    aoi = parse_aoi(args.aoi)
    collection, scale = build_collection(args.sensor, aoi, args.start, args.end)
    period_months = 1 if args.composite == "monthly" else 3
    starts = month_starts(args.start, args.end) if args.composite == "monthly" else season_starts(args.start, args.end)
    starts = starts[:: max(args.sample, 1)]
    if args.limit is not None:
        starts = starts[: args.limit]

    print(f"AOI={args.aoi if len(args.aoi) < 40 else 'geojson'} sensor={args.sensor} scale={scale}m "
          f"periods={len(starts)} method={args.threshold_method} margin={args.threshold_margin}")

    if args.dry_run:
        for period_start in starts:
            window = collection.filterDate(period_start, add_months(period_start, period_months))
            print(f"  {period_start}: {int(window.size().getInfo())} images")
        return 0

    if args.cross_check:
        cross_check(collection, starts[0], period_months, aoi, scale, args.sensor)

    results: list[PeriodResult] = []
    thumbnail_done = False
    for period_start in starts:
        result = process_period(
            collection=collection,
            period_start=period_start,
            period_months=period_months,
            aoi=aoi,
            scale=scale,
            sensor_label=args.sensor,
            threshold_method=args.threshold_method,
            threshold_value=args.threshold_value,
            threshold_margin=args.threshold_margin,
            min_clear_fraction=args.min_clear_fraction,
            max_snow_fraction=args.max_snow_fraction,
            snow_mask_threshold=args.snow_mask_threshold,
            min_images_flag=args.min_images_flag,
        )
        results.append(result)
        if result.status != "ok":
            print(f"  {period_start}: DROPPED ({result.status}) "
                  f"clear={result.clear_fraction_mean} snow={result.snow_fraction} "
                  f"n={result.n_clear_images}/{result.n_images}")
            continue
        print(f"  {period_start}: area={result.area_km2} km^2 "
              f"[{result.area_min_km2}, {result.area_max_km2}] "
              f"thr={result.threshold} clear={result.clear_fraction_mean} snow={result.snow_fraction} "
              f"n={result.n_clear_images}/{result.n_images} [{result.missions}]"
              f"{' LOW_N' if result.low_n else ''}")
        if args.thumbnail and not thumbnail_done:
            save_thumbnail(
                collection, period_start, period_months, result.threshold, aoi, scale,
                args.min_clear_fraction, args.snow_mask_threshold, Path(args.out),
            )
            thumbnail_done = True

    n_ok = sum(1 for r in results if r.status == "ok")
    n_dropped = len(results) - n_ok
    print(f"periods: {n_ok} ok, {n_dropped} dropped")
    if n_ok == 0:
        print("no periods produced an estimate; nothing written.")
        return 1

    if args.jrc_validate:
        print("=== JRC Global Surface Water cross-validation (independent source) ===")
        for result in (r for r in results if r.status == "ok"):
            year = int(result.period_start[:4])
            jrc_area = jrc_water_area_km2(year, aoi)
            if jrc_area is None:
                print(f"  {result.period_start}: JRC out of coverage (>2021); ours={result.area_km2} km^2")
            else:
                delta_pct = 100.0 * (result.area_km2 - jrc_area) / jrc_area if jrc_area else float("nan")
                print(f"  {result.period_start}: ours={result.area_km2} km^2  JRC={jrc_area:.1f} km^2  ({delta_pct:+.1f}%)")

    write_outputs(results, Path(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
