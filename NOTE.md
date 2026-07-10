# Method note — surface-area time series of Lake Urmia (and any water body)

## What this measures

The open-water surface area of a lake/reservoir over time, from free optical satellite
imagery, using a water-index + threshold pipeline on Google Earth Engine. It is written to
generalize: point `--aoi` at any water body (bbox or GeoJSON) and the same code runs.

## Pipeline

1. **Collections.** Sentinel-2 SR Harmonized (`COPERNICUS/S2_SR_HARMONIZED`, 2015→, 10-20 m)
   and/or Landsat Collection-2 Level-2 (L5/7/8/9, 1984→, 30 m). Green / SWIR1 / QA bands are
   renamed to a common schema per sensor (`waterarea.sensors`); red/blue are kept for true-color.
2. **Reflectance scaling.** Landsat SR = `DN·0.0000275 − 0.2`. The `−0.2` offset does **not**
   cancel in the MNDWI ratio's denominator, so scale+offset are applied **server-side before**
   the index. S2 Harmonized reflectance is a pure ×10000 scale that cancels in the ratio.
3. **Cloud/shadow masking + clear-fraction gate.** Per image, a clear mask is built from the QA
   band — S2 SCL clear classes {4,5,6,7,11}; Landsat QA_PIXEL bit0=fill, not-clear if any of
   bits {1,2,3,4}. Images whose clear fraction over the AOI is below `--min-clear-fraction` are
   dropped. (Note: SCL snow class 11 counts as *clear* for this gate — a snowy scene is not
   cloudy — so snow is handled separately at step 5, not here.)
4. **Compositing.** Surviving reflectance bands are median-composited per period (monthly or
   seasonal), **then** MNDWI = (green − SWIR)/(green + SWIR) is computed (median-of-bands).
5. **Snow/ice handling (essential for winter).** Snow/ice has a high MNDWI just like water
   (high green, low SWIR), so MNDWI+threshold alone classifies snow-covered land as water and
   inflates winter area catastrophically (a Jan-2021 test gave 12,469 km² — ~2.5× the physical
   maximum — before this step). A `snow` band (S2 SCL 11 / Landsat QA_PIXEL bit 5) is composited;
   pixels that are snow in ≥half the kept images form a snow mask. Then:
   - **AOI snow fraction** is computed. If it exceeds `--max-snow-fraction` (default 0.6) the
     period is **dropped** (`status=snow_contaminated`, area=NaN) — the scene is snow-dominated
     and the estimate can't be trusted.
   - Else if it exceeds `--snow-mask-threshold` (default 0.05), snow pixels are **excluded** from
     both the Otsu histogram and the water count (the winter fix: Jan-2021 → 4303 km²).
   - Else (negligible snow, e.g. peak summer at ~0.01) **no masking** is applied — over this
     hypersaline lake the few SCL-11 pixels are bright shallow **brine** at the shoreline, not
     ice, and masking them would wrongly under-count warm-month water (see uncertainty #6).
6. **Threshold → water mask.** Fixed cutoff (`--threshold-method fixed --threshold-value`) or
   Otsu (`--threshold-method otsu`) on a fixed 200-bucket MNDWI histogram over [−1, 1]. Water is
   MNDWI strictly greater than the cutoff.
7. **Area.** Water pixels counted at `scale` == the sensor's native pixel size (20 m S2 / 30 m
   Landsat) and converted: `area_km² = n_pixels · pixel_size² / 1e6`. Reduce-scale and area
   pixel-size are the same variable, so they can never drift.

The deterministic math (MNDWI, Otsu-on-histogram, pixel→area, QA clear-fraction) lives in the
unit-tested `waterarea` library; the GEE script reuses those exact functions on the numbers it
pulls back. Every attempted period emits a row; dropped periods carry NaN + a `status`
(`no_images` / `dropped_low_clear` / `snow_contaminated`) and are never interpolated.

## Thresholds chosen

- **Default Otsu** over a buffered AOI (land + water) whose MNDWI histogram is bimodal. Observed
  Urmia thresholds: ~0.22–0.32 (adapts per period). The default Urmia bbox
  `44.9,37.0,46.1,38.35` is buffered so Otsu can find the land/water split; a tightly-clipped AOI
  makes the histogram unimodal — use `--threshold-method fixed --threshold-value 0.0` there.
- **Snow gates:** `--max-snow-fraction 0.6` (drop) and `--snow-mask-threshold 0.05` (mask-above).
  Both are tunable; the per-month `snow_fraction` is reported so they can be re-tuned post-hoc.

## Uncertainty sources (read before trusting absolute values)

1. **Threshold sensitivity (reported).** The CSV/plot envelope is area recomputed at
   Otsu ± `--threshold-margin` (default 0.05). Narrow at high-stand (sharp bimodality), wider at
   low-stand. **Threshold sensitivity only** — it does NOT capture mixed shoreline pixels,
   brine over/under-inclusion, or compositing choice, and is not a total error bar.
2. **Cloud/shadow.** Mitigated by per-pixel masking + the clear-fraction gate + median
   compositing; residual thin cloud can still bias a period.
3. **Sentinel-2 ↔ Landsat splice.** 20 vs 30 m shoreline quantization and different SWIR
   bandwidths give a **systematic offset** where the sensors overlap. Use `--sensor both` over an
   overlap window to detect discontinuities and report the offset — not to validate to truth.
4. **Snow/ice — the winter risk (now handled, with residual traps).** MNDWI cannot separate snow
   from water; the step-5 snow logic removes the gross inflation, but two residual issues remain:
   - **Frozen-lake ambiguity (uncaught).** If the lake surface *freezes*, its pixels become snow
     → excluded → area reads artificially **low** with `status=ok`. Nothing distinguishes "lake
     shrank" from "lake froze." A low winter/early-spring reading (especially **Dec–Mar**) may be
     a frozen surface, not a real low-stand. Confirmed in the monthly series: ~5–6 winter months
     (e.g. 2022-03, 2023-12, 2025-03, 2026-01) show implausible single-month collapses of
     800–1100 km² that recover the next month, all with snow-masking active — treat winter troughs
     as unreliable, not as lake minima. The `--max-snow-fraction` drop catches only whole-scene
     snow-domination, not a frozen lake under clear skies.
   - **AOI-wide snow fraction is a crude drop criterion.** It counts mountain snow the mask
     already handles, so it can drop a month with a perfectly clear open lake just because the
     surrounding peaks are white. Re-tune against the reported per-month `snow_fraction`; a
     lake-footprint-restricted metric would be better.
5. **Salt crust / hypersaline shoreline.** The historically fragile zone: exposed crust and thin
   brine sit near the threshold exactly where the shoreline moves. Always `--thumbnail`
   spot-check a few masks against true-color.
6. **Brine vs ice at the shoreline (directional).** SCL/QA label bright shallow brine as
   snow/ice. When snow masking is active (snowy months), that brine is excluded → warm-shoulder
   area is biased **downward**. The `--snow-mask-threshold` keeps peak-summer brine (no masking
   below the threshold), but shoulder months with both mountain snow and shoreline brine will
   under-count. Directional (under-estimate), consistent with #5. **The mirror risk is upward:** a
   month whose snow fraction falls just *below* 0.05 has masking OFF, so residual snow/brine at the
   shoreline is counted as water and inflates area (e.g. 2019-04 = 5751 km², 2020-11 = 5082 km²,
   both single-month spikes with snow ≈ 0.04). Near-threshold months (snow ≈ 0.04–0.06) are the
   least reliable in both directions; spot-check them or tighten the threshold.
7. **Wet-footprint, not deep open water.** Absolute km² here is the MNDWI wet footprint — it
   catches shallow brine and salt-marsh sheets across Urmia's flat playa, so it runs *higher* than
   "open-water lake" figures in the press (which report near-total desiccation by autumn 2025,
   where this series shows ~3100 km² of wet footprint). Trust the **relative trend and seasonal
   phasing**; read absolute values as wet extent, not open-water volume proxy.
8. **Everything-in-the-box.** Area counts all water in the AOI (other reservoirs/rivers). A few
   stray specks are visible in the SE of the Urmia mask; clip the AOI or add a
   largest-connected-component step for a strict single-lake series.

### Landsat multi-decade record (1984–2026) — additional caveats

9. **`low_n` means spatial gaps, not just "fewer images" — biased DOWN.** A `low_n=True` year
   (n_clear < `--min-images-flag`, default 4) is not merely noisier: a single/few WRS-2 scenes
   cover only *part* of the wide AOI, and persistent cloud leaves interior data holes (visible in
   the 1990 mask: a central hole + a diagonal no-data wedge cutting off the SE). Water outside the
   footprint / in holes is uncounted, so low-n years read **too low**. The July series has 5
   flagged years: 1985, 1986, 1987, 1990, 2003 (July-2026 was dropped as a partial period).
10. **1986 = 1071 km² is an unreliable single-scene artifact — exclude it from any trend fit.**
    n_clear = 1 (one partial L5 scene); the value is physically impossible for a near-full 1986
    lake and is a coverage artifact, not a real drop. It is flagged `low_n` but is extreme enough
    to corrupt a naïve average/regression — drop it explicitly.
11. **High-stand years over-count by ~25–30% (wet footprint + low thresholds).** The 1990s peaks
    (1995 = 7705, 1994 = 7489, 1993 = 7161, 1998 = 7281, 1988 = 7135 km²) exceed Urmia's cited
    historical maximum (~5982–6100 km²) by ~26–29%. These years carry the lowest Otsu thresholds
    (~0.075–0.165 on TM), which pull in marsh/wet-margin/shallow-brine sheets across the flat
    playa (cf. #7). Read the 1990s highs as maximum *wet extent*, not lake open-water area.
12. **Landsat↔Sentinel-2 splice is negligible (measured).** Over the 2017–2024 July overlap,
    Landsat − S2 = **−2.9 km² mean (−0.07%)**, median −0.5 km², worst year −1.35% — well inside the
    threshold envelope. The 30 m vs 20 m + sensor-bandpass differences do **not** impose a
    systematic step, so the Landsat record splices onto the S2 record without correction.
13. **SLC-off (Landsat-7, post-2003).** Gap pixels are QA-flagged fill and masked; median
    compositing across offset passes fills the lake body. Verified: 2008 (L7+L5) and the only
    pure-L7 year **2012** both give a solid, stripe-free water mask; 2012 = 4280 km² sits on the
    trend. Residual striping stays in sparsely-covered land, not the lake; 2012 carries a slightly
    wider envelope. Every year's `missions` column shows the contributing satellites.
14. **Inter-annual threshold swing exceeds the ±0.05 envelope.** Consecutive early years can jump
    (1996–1998: 5885 → 4879 → 7281, tracking Otsu 0.205 → 0.225 → 0.125). The reported envelope is
    threshold-*sensitivity at fixed cutoff* (#1), not the year-to-year threshold variability; real
    inter-annual uncertainty is larger.
15. **Cross-sensor splice is warm-season ONLY — do NOT splice winter across S2 and Landsat.** The
    −0.07% offset in #12 is measured on the July/warm overlap. The seasonal S2-vs-Landsat overlap
    (2017–2026) shows near-perfect agreement in Q2 (−0.35%) and Q3 (+0.06%) but large divergence in
    **Q1 (mean −32%, worst −68%) and Q4 (mean −18%, worst −46%), with Landsat systematically
    lower**. Cause: the ice detectors differ (S2 SCL class 11 vs Landsat QA_PIXEL bit 5); Landsat
    excludes lake-surface ice more aggressively, so its winter area reads low (compounding the
    frozen-lake effect #4). Splice/compare the two sensors only in Q2/Q3; treat Q1/Q4 per-sensor.
    Quantified in `outputs/seasonal_overlap_comparison.csv` — not tuned away.

## Validation performed

- **N=1 lib-vs-server cross-check** (`--cross-check`): server MNDWI vs the numpy lib agree to
  ~3e-8; server QA clear-fraction matches the tested lib.
- **Visual spot-check** (`--thumbnail`): summer mask traces the shoreline, excludes islands, and
  does not classify the salt-crust ring as water. Winter mask (post-snow-mask) removes snow-covered
  land and cleanly traces the (unfrozen) lake.
- **Independent source** (`--jrc-validate`): JRC Global Surface Water 2020 = 5702 km² vs the
  non-snow-masked July 4686 km² (−17.8%; expected direction — JRC's annual seasonal+permanent
  footprint exceeds a single strict-threshold July date). Ours is conservative.
- **Winter failure mode** reproduced and fixed: pre-fix Jan-2021 = 12,469 km² (snow-as-water) →
  post-fix 4303 km² (snow-masked) or dropped when snow-dominated.

## Results (headline)

- **Annual July, Sentinel-2, Otsu, 2017–2024** (`outputs/urmia_july_s2_2017_2024.csv`) — computed
  with the *pre-snow-mask* pipeline (peak-summer, so snow masking would not fire anyway; July
  values match the snow-aware pipeline). Recovery peaks 2019–2020 (~4650–4690 km²), declines to a
  2023 low (~3400 km²).
- **Monthly, Sentinel-2, Otsu, 2017-01 … 2026-06** (`outputs/urmia_monthly_s2_2017_2026.csv`) —
  the snow-aware pipeline; intra-annual cycle on the multi-year trend, with snow-dominated winter
  months dropped (NaN + `status`, marked on the plot). See the CSV `status`/`snow_fraction`
  columns for every dropped month and its reason.
- **Annual July, Landsat, Otsu, 1984–2025** (`outputs/urmia_july_landsat_1984_2025.csv`) — the
  long drying record the S2 window cannot show: 1990s wet-extent highs ~6000–7700 km² → 2020s
  ~3300 km² (2025 = 3292). July-2026 is **excluded**: at run time it was a ~9-day partial month
  (n=3), reading 2540 km² — an incomplete-composite artifact, not a real crash (see partial-period
  note below). 5 low-n years remain in the series (ringed on the plot; 1986 is an unreliable
  single-scene artifact — caveat #10). `missions` column documents the L5→L7→L8→L9 splice.
  Directly comparable to the S2 series (splice offset −0.07%, caveat #12). Read absolute magnitudes
  as wet footprint, not open water (#7, #11); trust the multi-decade decline, which is unambiguous.
- **Seasonal (calendar-quarter), Sentinel-2 2017-Q1…2026-Q2** (`outputs/urmia_seasonal_s2_2017_2026.csv`)
  and **Landsat 1984-Q1…2026-Q2** (`outputs/urmia_seasonal_landsat_1984_2026.csv`) — snow-aware,
  status/low_n as above; winter Q1 quarters drop or read low. **Cross-sensor overlap comparison**
  (`outputs/seasonal_overlap_comparison.csv`): warm quarters agree ~0.1–0.35%, winter diverges
  (caveat #15).

**Partial-period rule:** never include a period whose window extends past the observation date —
an incomplete month/quarter composites from a handful of early scenes and reads artificially low.
Set `--end` to exclude the current incomplete period (the exclusive-end convention does this: e.g.
`--end 2026-07-01` drops both July-2026 monthly and Q3-2026 seasonal).
