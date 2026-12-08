"""Classify urban areas by the SLR level at which a flood event first reaches them.

For each urban cell: the lowest SLR level whose unadapted flood map
(<results_dir>/<basin>/runs/<EVENT>_<tag>SLR/visuals/max_flood_depth.tif) has it
deeper than metrics.hmin. Cells flooded at 0 m are exposed today; cells that only
flood at higher SLR lie further inland or higher up. The classes give an order
for removing risk from the delta, most exposed first (e.g. retreat), and the
cumulative curve is the unadapted urban exposure against SLR.

Every SLR run on disk is used, also levels no longer in config/scenarios.yml.
Landuse (30 m) is taken to the flood-map grid with nearest neighbour, as
apply_retreat does, and limited to the model's land cells
(sfincs_skeleton/land_bed_level.nc), as the flood metrics are; the cumulative
curve then equals urban_exposed_km2 of each run. Writes to <results_dir>/<BASIN_ID>/figures/analysis/:
  90_slr_exposure_classes_<EVENT>.png  map of the classes + urban area per class
  90_slr_exposure_classes_<EVENT>.csv  urban area [km²] per class and cumulative
  90_slr_exposure_classes_<EVENT>.tif  first-flood SLR [m] per urban cell (nodata
                                        = not urban or not flooded at any level)
"""

import re

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
import yaml
from _common import REPO_ROOT, analysis_path, site_path
from matplotlib.colors import BoundaryNorm, ListedColormap
from rasterio.warp import Resampling, reproject

# ── settings ──
BASIN_ID = "123"
EVENT = "coast_100"  # flood event without the SLR tag

RUN_RE = re.compile(rf"^{EVENT}_(?P<tag>\d+)SLR$")
NOT_FLOODED = np.inf  # first-flood SLR of a cell no level floods


def tag_to_slr(tag):
    """Return the SLR [m] of a scenario tag: "0" -> 0, "075" -> 0.75, "1" -> 1."""
    return float(f"0.{tag[1:]}") if tag.startswith("0") and len(tag) > 1 else float(tag)


def slr_runs(runs_dir):
    """Return {SLR [m]: flood map path} of every EVENT run on disk, sorted by SLR."""
    runs = {}
    for d in runs_dir.iterdir():
        m = RUN_RE.match(d.name)
        tif = d / "visuals" / "max_flood_depth.tif"
        if m and tif.exists():
            runs[tag_to_slr(m["tag"])] = tif
    if not runs:
        raise FileNotFoundError(f"no {EVENT}_*SLR flood maps under {runs_dir}")
    return dict(sorted(runs.items()))


def urban_on_grid(landuse_tif, profile, urban_code):
    """Return the urban mask of `landuse_tif` on the flood-map grid (nearest neighbour)."""
    lulc = np.zeros((profile["height"], profile["width"]), dtype=np.int32)
    with rasterio.open(landuse_tif) as src:
        reproject(
            src.read(1).astype(np.int32),
            lulc,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=profile["transform"],
            dst_crs=profile["crs"],
            resampling=Resampling.nearest,
        )
    return lulc == urban_code


def land_on_grid(land_bed_level_nc, profile):
    """Return the model's land cells (sfincs_skeleton/land_bed_level.nc) on the flood-map grid.

    The same land the flood metrics count (land_area_km2, urban_exposed_km2).
    Rows are flipped only if its y order differs from the flood maps' (which
    may be stored south-up, transform.e > 0).
    """
    with xr.open_dataarray(land_bed_level_nc) as da:
        land = da.notnull().values
        nc_south_up = da.y.values[0] < da.y.values[-1]
    if nc_south_up != (profile["transform"].e > 0):
        land = land[::-1]
    if land.shape != (profile["height"], profile["width"]):
        raise ValueError(f"land grid {land.shape} differs from the flood maps")
    return land


def first_flood_slr(runs, hmin):
    """Return the lowest SLR [m] at which each cell is deeper than hmin, and the grid profile."""
    first = None
    for slr, tif in reversed(runs.items()):  # highest first, so lower levels overwrite
        with rasterio.open(tif) as src:
            depth, profile = src.read(1), src.profile
        wet = np.isfinite(depth) & (depth != profile["nodata"]) & (depth > hmin)
        if first is None:
            first = np.full(depth.shape, NOT_FLOODED, dtype=np.float32)
        first[wet] = slr
    return first, profile


def main():
    """Classify urban cells by first-flood SLR; write the map, table and raster."""
    cfg = yaml.safe_load(open(REPO_ROOT / "config" / "config.yml", encoding="utf-8"))
    hmin = cfg["metrics"]["hmin"]
    urban_code = cfg["metrics"]["urban_landuse_code"]
    basin = site_path("results_dir") / BASIN_ID
    domain = basin / "preprocessing_inputs" / "domain"

    runs = slr_runs(basin / "runs")
    levels = list(runs)
    print(f"{EVENT}: SLR levels {levels}")
    first, profile = first_flood_slr(runs, hmin)
    urban = urban_on_grid(
        domain / f"{BASIN_ID}_landuse_channels.tif", profile, urban_code
    ) & land_on_grid(basin / "sfincs_skeleton" / "land_bed_level.nc", profile)
    cell_km2 = abs(profile["transform"].a * profile["transform"].e) / 1e6

    # urban area per class (first-flood SLR level), and cumulative = exposure at that SLR
    rows = [
        dict(slr_m=s, new_urban_km2=float((urban & (first == s)).sum() * cell_km2))
        for s in levels
    ]
    t = pd.DataFrame(rows)
    t["cumulative_urban_km2"] = t.new_urban_km2.cumsum()
    never = float((urban & (first == NOT_FLOODED)).sum() * cell_km2)
    print(t.round(2).to_string(index=False))
    print(f"urban not flooded at any level (≤ {levels[-1]:g} m): {never:.1f} km²")

    stem = f"{EVENT}"
    t.round(3).to_csv(analysis_path(BASIN_ID, __file__, f"{stem}.csv"), index=False)
    out_tif = analysis_path(
        BASIN_ID, __file__, f"{stem}.tif"
    )  # same grid as the flood maps
    classes = np.where(urban & np.isfinite(first), first, -9999).astype(np.float32)
    prof = profile | dict(dtype="float32", nodata=-9999, count=1, compress="lzw")
    with rasterio.open(out_tif, "w", **prof) as dst:
        dst.write(classes, 1)

    # map + bars
    colours = plt.get_cmap("turbo_r")(np.linspace(0.05, 0.95, len(levels)))
    cmap = ListedColormap(colours)
    norm = BoundaryNorm(np.arange(len(levels) + 1) - 0.5, len(levels))
    idx = np.full(first.shape, np.nan, dtype=np.float32)
    for i, s in enumerate(levels):
        idx[urban & (first == s)] = i
    b = profile["transform"]
    y0, y1 = b.f, b.f + b.e * profile["height"]
    extent = (b.c, b.c + b.a * profile["width"], min(y0, y1), max(y0, y1))
    origin = "lower" if b.e > 0 else "upper"  # row 0 is the south edge when e > 0

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1.6, 1])
    )
    land = gpd.read_file(domain / f"{BASIN_ID}_land_polygons.gpkg").to_crs(
        profile["crs"]
    )
    land.plot(ax=ax, color="#e6e6e6", edgecolor="none", zorder=0)
    ax.imshow(
        np.ma.masked_invalid(idx),
        cmap=cmap,
        norm=norm,
        extent=extent,
        origin=origin,
        interpolation="nearest",
        zorder=1,
    )
    ax.imshow(
        np.ma.masked_where(~(urban & ~np.isfinite(first)), urban),
        cmap=ListedColormap(["0.45"]),
        extent=extent,
        origin=origin,
        interpolation="nearest",
        zorder=1,
    )
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Urban areas by SLR at which they first flood ({EVENT})", fontsize=10)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=ax, ticks=range(len(levels)), fraction=0.04, pad=0.02)
    cb.ax.set_yticklabels([f"{s:g} m" for s in levels])
    cb.set_label("First flooded at SLR")

    bx.bar(range(len(levels)), t.new_urban_km2, color=colours)
    bx.plot(
        range(len(levels)),
        t.cumulative_urban_km2,
        color="k",
        marker="o",
        ms=3,
        label="Cumulative (= exposure at that SLR)",
    )
    bx.set_xticks(range(len(levels)))
    bx.set_xticklabels([f"{s:g}" for s in levels], fontsize=8)
    bx.set_xlabel("SLR at which urban area first floods [m]")
    bx.set_ylabel("Urban area [km²]")
    bx.grid(axis="y", alpha=0.3)
    bx.legend(fontsize=8, frameon=False, loc="center right")
    bx.set_title(
        f"Not flooded at ≤ {levels[-1]:g} m (dark grey on map): {never:.0f} km²",
        fontsize=9,
    )
    fig.tight_layout()
    out_png = analysis_path(BASIN_ID, __file__, f"{stem}.png")
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_png}\n  and {out_tif}")


if __name__ == "__main__":
    main()
