# lake-area-gee

Surface-area time series of a water body from satellite imagery (MNDWI + threshold on Google
Earth Engine). Runs on **any** lake or reservoir by swapping `--aoi`.

**The story behind it:** [An open-source tool for watching lakes from space](https://rehsani.github.io/blog-urmia.html)
— what this pipeline reveals about Lake Urmia's 42-year decline, and how the uncertainty is handled.

## What / why / how

- **What:** open-water surface area over time (km²), with a threshold-uncertainty envelope.
- **Why:** free Sentinel-2 (2015→) + Landsat (1984→) imagery + a water index gives a multi-decade,
  reproducible area record without commercial data.
- **How:** heavy pixel math runs server-side on GEE; the local script issues queries, pulls back
  numbers, and reuses a unit-tested pure-Python library for the deterministic math.

See `NOTE.md` for method, thresholds, and uncertainty sources.

## Layout

```
lake_area.py             # parameterized GEE orchestration script (entry point)
plot_seasonal_compare.py # S2-vs-Landsat seasonal comparison figure
waterarea/               # pure, GEE-independent, unit-tested math library
  indices.py             #   mndwi
  threshold.py           #   apply_threshold, otsu_threshold
  area.py                #   pixels_to_area_km2
  quality.py             #   clear_fraction, passes_clear
  sensors.py             #   per-sensor band + pixel-size table
tests/                   # 78 pinned-value unit tests
outputs/                 # CSVs, plots, QA thumbnails
NOTE.md                  # method + uncertainty note
LICENSE                  # MIT
```

## Setup

```bash
uv sync                       # installs ee, numpy, pandas, matplotlib (+ pytest/ruff)
earthengine authenticate      # once, if not already authenticated
```
Requires a GEE Cloud project id (passed via `--ee-project`, or set the `EE_PROJECT` env var).

## Usage

Ladder-first: validate small before going wide (`--limit`, `--cross-check`, `--thumbnail`, `--dry-run`).

```bash
# N=1: one month, verify server math vs the tested lib AND eyeball the mask
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor s2 --start 2020-07-01 --end 2020-08-01 \
  --limit 1 --cross-check --thumbnail

# Annual July, Sentinel-2, Otsu, 2017–2024
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor s2 --start 2017-07-01 --end 2024-08-01 --sample 12 \
  --out outputs/urmia_july_s2_2017_2024.csv

# Monthly series with snow handling, Jan-2017 … Jun-2026 (dropped/NaN months marked)
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor s2 --start 2017-01-01 --end 2026-07-01 --composite monthly \
  --max-snow-fraction 0.6 --snow-mask-threshold 0.05 \
  --out outputs/urmia_monthly_s2_2017_2026.csv

# Independent cross-validation against JRC Global Surface Water (1984–2021)
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor s2 --start 2020-07-01 --end 2020-08-01 --limit 1 --jrc-validate

# Multi-decade Landsat annual-July record, 1984–2025 (30 m; the long drying story).
# --end excludes the current incomplete July (partial-period rule; see NOTE.md).
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor landsat --start 1984-07-01 --end 2026-07-01 --composite monthly --sample 12 \
  --min-images-flag 4 --out outputs/urmia_july_landsat_1984_2025.csv

# Seasonal (calendar-quarter) series, then the S2-vs-Landsat comparison figure
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor landsat --start 1984-01-01 --end 2026-07-01 --composite seasonal \
  --out outputs/urmia_seasonal_landsat_1984_2026.csv
uv run python plot_seasonal_compare.py   # writes outputs/seasonal_s2_vs_landsat.png

# S2 vs Landsat cross-check over their overlap (report the splice offset)
uv run python lake_area.py --ee-project <PROJECT> \
  --sensor both --start 2019-01-01 --end 2020-01-01 --composite monthly

# A different water body — just change --aoi (bbox or GeoJSON), nothing else
uv run python lake_area.py --ee-project <PROJECT> \
  --aoi 51.2,32.6,52.0,33.1 --start 2022-01-01 --end 2023-01-01 --sample 3
```

### Key flags

| flag | meaning |
|---|---|
| `--aoi` | `minlon,minlat,maxlon,maxlat` bbox or a GeoJSON path. Buffer to include land (Otsu needs it). |
| `--sensor` | `s2` \| `landsat` \| `both` |
| `--start` / `--end` | inclusive / **exclusive** dates `YYYY-MM-DD` |
| `--composite` | `monthly` \| `seasonal` |
| `--threshold-method` | `otsu` (default) \| `fixed` (with `--threshold-value`) |
| `--threshold-margin` | half-width of the uncertainty envelope in MNDWI units (default 0.05) |
| `--min-clear-fraction` | drop images below this clear fraction (default 0.6) |
| `--max-snow-fraction` | drop a period if AOI snow/ice fraction exceeds this (default 0.6) |
| `--snow-mask-threshold` | only exclude snow above this AOI snow fraction; below it, SCL-snow pixels are kept as brine (default 0.05) |
| `--min-images-flag` | flag `low_n=True` when fewer than this many clear images contribute (default 4; sparse-composite marker) |
| `--limit` / `--sample` | first N periods / every Nth period (ladder) |
| `--dry-run` | list periods + image counts, no heavy compute |
| `--cross-check` / `--thumbnail` / `--jrc-validate` | N=1 verification: lib-vs-server / mask PNGs / JRC |

## Tests

```bash
uv run python -m pytest -q tests/        # 78 pinned-value tests
uv run ruff check lake_area.py plot_seasonal_compare.py waterarea/ tests/
```

## Caveats

Absolute area depends on the threshold and is most fragile at the salt-crust shoreline (see
`NOTE.md`). The reported envelope is threshold sensitivity only, not a total error bar. Always
visually spot-check masks (`--thumbnail`) before trusting absolute values, and prefer the *shape*
of the trajectory over exact km² when comparing across the Landsat→S2 splice.
