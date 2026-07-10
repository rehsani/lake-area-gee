"""Plot the S2 and Landsat seasonal Urmia area series next to each other.

Two stacked panels sharing the x-axis: top = full Landsat record (1984-2026),
bottom = overlap years (2017-2026) with both sensors overlaid. Dropped quarters
appear as gaps; low-n Landsat quarters are ringed.

    uv run python plot_seasonal_compare.py [--outputs-dir outputs] [--out <png>]
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def load_series(path: Path) -> pd.DataFrame:
    """Load a seasonal CSV, parse dates, keep NaN rows so drops appear as gaps."""
    df = pd.read_csv(path, parse_dates=["period_start"])
    return df.sort_values("period_start")


def plot_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    color: str,
    label: str,
) -> None:
    """Draw one sensor's series with its uncertainty envelope."""
    ax.fill_between(df["period_start"], df["area_min_km2"], df["area_max_km2"], color=color, alpha=0.25, lw=0)
    ax.plot(df["period_start"], df["area_km2"], color=color, lw=1.2, label=label)
    if "low_n" in df.columns:
        low = df[df["low_n"] == True]  # noqa: E712 — CSV bools may parse as objects
        ax.scatter(low["period_start"], low["area_km2"], facecolors="none", edgecolors=color, s=45, lw=1.2, zorder=5, label=f"{label} low-n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare S2 and Landsat seasonal Urmia series.")
    parser.add_argument("--outputs-dir", default="outputs", help="Directory holding the seasonal CSVs.")
    parser.add_argument("--out", default=None, help="Output PNG (default: <outputs-dir>/seasonal_s2_vs_landsat.png)")
    args = parser.parse_args()

    outdir = Path(args.outputs_dir)
    ls = load_series(outdir / "urmia_seasonal_landsat_1984_2026.csv")
    s2 = load_series(outdir / "urmia_seasonal_s2_2017_2026.csv")
    out = Path(args.out) if args.out else outdir / "seasonal_s2_vs_landsat.png"

    fig, (ax_full, ax_overlap) = plt.subplots(2, 1, figsize=(12, 7), height_ratios=[1, 1])

    plot_panel(ax_full, ls, "tab:blue", "Landsat")
    ax_full.set_title("Landsat seasonal, 1984–2026")

    plot_panel(ax_overlap, ls[ls["period_start"] >= "2017-01-01"], "tab:blue", "Landsat")
    plot_panel(ax_overlap, s2, "tab:orange", "Sentinel-2")
    ax_overlap.set_title("Overlap 2017–2026: Landsat vs Sentinel-2")

    for ax in (ax_full, ax_overlap):
        ax.tick_params(direction="in", which="both")
        ax.set_ylabel("Area (km²)")
        ax.legend(loc="best", frameon=False)
    fig.subplots_adjust(hspace=0.25)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
