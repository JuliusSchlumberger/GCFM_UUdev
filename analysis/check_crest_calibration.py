"""Check whether any calibrated weir segment is overtopped in the round-2 run.

Independent of rule modelled_depth_estimation's own bookkeeping (crest_surface /
edge_water_side_mask): each segment of the weir gpkg is compared with round 2's
SFINCS zsmax (max over every computational timestep) on both sides, since
SFINCS passes flow as soon as either side exceeds the crest.

Checks / reports:
  1. Per-segment margin = crest - max(zsmax left, zsmax right); < 0 means
     overtopped in round 2. Split into river-bank vs coastal segments
     (coastal = the water side is landuse==200 ocean).
  2. Crests SFINCS actually read (round2/sfincs.weir, 0.01 m precision) equal
     the gpkg crests, and all sit on the 0.01 m grid; every gpkg segment
     missing from sfincs.weir lies outside the active domain (no real gap).
  3. Centerline water level round 1 vs round 2 (calibration_state.csv), when
     round 1 ran (crest_source: round1) -- should be (near-)identical: the
     finite crests of round 2 hold back the same water the 1000 m walls of
     round 1 did.

Round 2 exists only with river_depth_modelling.verify_crests: true; with it and
analysis: true, rule analysis_crest_check runs this script.

Figure (<results_dir>/<basin_id>/figures/analysis/90_check_crest_calibration_margin.png):
weir segments coloured by margin (map) + margin histogram per segment type.

Usage:
    conda run -n <env> python analysis/check_crest_calibration.py [basin_id]
"""

from __future__ import annotations

import argparse
import logging

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from _common import (
    add_basin_id_argument,
    analysis_path,
    script_parser,
    site_path,
)
from matplotlib.collections import LineCollection
from scipy.spatial import cKDTree
from src.landuse import LANDUSE_SEA_CODE, OCEAN_WETLAND_CLASSES
from src.sfincs_map import max_over_time, model_mesh, read_map
from src.sfincs_run import read_weir_file

SIDE_OFFSET_M = 1.0


def build_parser() -> argparse.ArgumentParser:
    """Return the command-line parser."""
    parser = script_parser(__doc__)
    add_basin_id_argument(parser)
    return parser


def main() -> None:
    """Run the crest-calibration check for one basin and write its figure."""
    args = build_parser().parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    log = logging.getLogger(__name__)

    BASIN_ID = args.basin_id

    # results_dir is a site setting; see config/site.example.yml.
    RESULTS_DIR = site_path("results_dir")

    prep = RESULTS_DIR / BASIN_ID / "preprocessing_inputs"
    calib_root = prep / "depth_crest_calibration"
    round2 = calib_root / "round2"
    weir_path = prep / "domain" / f"{BASIN_ID}_coastal_protection_weir.gpkg"
    landuse_path = prep / "domain" / f"{BASIN_ID}_landuse_on_grid.tif"

    if not (round2 / "sfincs_map.nc").exists():
        raise SystemExit(
            f"{round2 / 'sfincs_map.nc'} not found: round 2 runs only with "
            "river_processing.river_depth_modelling.verify_crests: true"
        )

    # round 2 mesh + zsmax per cell
    mesh = model_mesh(round2)
    zsmax = max_over_time(read_map(round2 / "sfincs_map.nc", "zsmax"))

    with rasterio.open(landuse_path) as src:
        landuse = src.read(1)
        lu_inv = ~src.transform
    ocean = landuse == LANDUSE_SEA_CODE
    wetland = np.isin(landuse, OCEAN_WETLAND_CLASSES)

    # per-segment water level on both sides
    weir = gpd.read_file(weir_path)
    crest = weir["elevation"].to_numpy(float)
    n_seg = len(weir)

    # A point just off each side of the segment midpoint; weir segments lie on mesh faces.
    side_x = np.empty((n_seg, 2))
    side_y = np.empty((n_seg, 2))
    for i, geom in enumerate(weir.geometry):
        (x0, y0), (x1, y1) = geom.coords[0][:2], geom.coords[-1][:2]
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2
        if abs(y1 - y0) < abs(x1 - x0):
            side_x[i], side_y[i] = (mx, mx), (my - SIDE_OFFSET_M, my + SIDE_OFFSET_M)
        else:
            side_x[i], side_y[i] = (mx - SIDE_OFFSET_M, mx + SIDE_OFFSET_M), (my, my)
    side_cell = mesh.locate(side_x, side_y)
    on_mesh = side_cell >= 0
    zs_side = np.where(on_mesh, zsmax[np.maximum(side_cell, 0)], np.nan)
    side_active = on_mesh & mesh.active[np.maximum(side_cell, 0)]
    cols, rows = lu_inv * (side_x, side_y)
    rows, cols = np.floor(rows).astype(int), np.floor(cols).astype(int)
    on_lu = (
        (rows >= 0)
        & (rows < landuse.shape[0])
        & (cols >= 0)
        & (cols < landuse.shape[1])
    )
    rows, cols = (
        np.clip(rows, 0, landuse.shape[0] - 1),
        np.clip(cols, 0, landuse.shape[1] - 1),
    )
    is_coastal = (on_lu & ocean[rows, cols]).any(axis=1)
    touches_wetland = (on_lu & wetland[rows, cols]).any(axis=1)
    # Wetland edge: a wetland/lagoon cell (OCEAN_WETLAND_CLASSES) on one side and no
    # open sea, i.e. the dike along an ocean-linked wetland under
    # unprotected_ocean_wetlands. A label only: it does not prove which side is seaward.
    is_wetland_edge = touches_wetland & ~is_coastal
    categories = (
        ("river-bank / other", ~is_coastal & ~is_wetland_edge, "steelblue"),
        ("coastal (open sea)", is_coastal, "darkorange"),
        ("wetland edge", is_wetland_edge, "seagreen"),
    )

    zs_high = np.nanmax(np.where(np.isnan(zs_side), -np.inf, zs_side), axis=1)
    zs_high[np.isinf(zs_high)] = np.nan  # both sides dry / outside the grid
    margin = crest - zs_high
    overtopped = margin < 0

    log.info(
        f"Basin {BASIN_ID}: {n_seg} weir segment(s): "
        + ", ".join(f"{int(sel.sum())} {label}" for label, sel, _ in categories)
    )
    for label, sel, _ in categories:
        m = margin[sel]
        m = m[np.isfinite(m)]
        if len(m):
            log.info(
                f"  {label:18s}: margin crest - max(zsmax both sides): min {m.min():+.3f} m, "
                f"median {np.median(m):+.3f} m, max {m.max():+.3f} m, "
                f"overtopped {int((m < 0).sum())}/{len(m)}"
            )
    log.info(f"  segments with both sides dry: {int(np.isnan(margin).sum())}")
    if overtopped.any():
        worst = np.argsort(margin)[: min(10, int(overtopped.sum()))]
        log.warning("  OVERTOPPED segments (worst first):")
        for i in worst:
            log.warning(
                f"    #{i}: crest {crest[i]:.2f} m, zsmax sides {zs_side[i]}, margin {margin[i]:+.3f} m"
            )
    else:
        log.info("  -> no segment overtopped in round 2")

    # crests as SFINCS read them (round2/sfincs.weir)
    # hydromt drops segments outside the active region, so segments are matched by
    # midpoint; a dropped one next to an active cell is a real gap in the weir.
    # One crest per segment: this repo writes the same crest on every vertex.
    weir_file = read_weir_file(round2 / "sfincs.weir")
    file_mid, file_z = [], []
    for geom, crest_m in zip(weir_file.geometry, weir_file["elevation"]):
        pts = np.asarray(geom.coords)
        file_mid.append((pts[:-1] + pts[1:]) / 2)
        file_z.append(np.full(len(pts) - 1, crest_m))
    file_mid, file_z = np.concatenate(file_mid), np.concatenate(file_z)
    gpkg_mid = np.array(
        [g.interpolate(0.5, normalized=True).coords[0][:2] for g in weir.geometry]
    )
    dist, idx = cKDTree(file_mid).query(gpkg_mid)
    in_file = dist < 1.0
    dropped_real_gap = ~in_file & side_active.any(axis=1)
    log.info(
        f"  sfincs.weir: {int(in_file.sum())}/{n_seg} gpkg segment(s) present; "
        f"{int((~in_file & ~side_active.any(axis=1)).sum())} dropped outside the active domain (harmless), "
        f"{int(dropped_real_gap.sum())} dropped next to an ACTIVE cell (a real gap)"
    )
    if dropped_real_gap.any():
        log.warning("  -> the weir SFINCS ran with has gaps inside the active domain")
    log.info(
        f"  crest as read by SFINCS vs gpkg: max |diff| {np.max(np.abs(file_z[idx[in_file]] - crest[in_file])):.4f} m; "
        f"gpkg crests on the 0.01 m grid: {np.allclose(crest * 100, np.round(crest * 100))}"
    )

    # centerline water level, round 1 vs round 2
    states = [calib_root / f"round{r}" / "calibration_state.csv" for r in (1, 2)]
    if all(p.exists() for p in states):
        s1, s2 = (pd.read_csv(p) for p in states)
        d = (s2["zs_m"] - s1["zs_m"]).to_numpy()
        d = d[np.isfinite(d)]
        log.info(
            f"  centerline zs round 2 - round 1: min {d.min():+.3f} m, median {np.median(d):+.4f} m, "
            f"max {d.max():+.3f} m ({len(d)} cells)"
        )
    else:
        log.info(
            "  round 1 did not run (crest_source gvf): no round 1 vs round 2 comparison"
        )

    # figure
    fig, (ax_map, ax_hist) = plt.subplots(
        1, 2, figsize=(16, 7), gridspec_kw={"width_ratios": [1.4, 1]}
    )
    segs = [np.asarray(g.coords)[:, :2] for g in weir.geometry]
    vlim = 0.5
    lc = LineCollection(
        segs, cmap="RdBu", norm=plt.Normalize(-vlim, vlim), linewidths=1.6
    )
    lc.set_array(np.clip(np.nan_to_num(margin, nan=vlim), -vlim, vlim))
    ax_map.add_collection(lc)
    ax_map.autoscale()
    ax_map.set_aspect("equal")
    fig.colorbar(
        lc,
        ax=ax_map,
        label=f"crest - round-2 zsmax (m), clipped at ±{vlim} (red = overtopped)",
    )
    if overtopped.any():
        ov = np.array(
            [
                g.interpolate(0.5, normalized=True).coords[0][:2]
                for g in weir.geometry[overtopped]
            ]
        )
        ax_map.scatter(
            ov[:, 0],
            ov[:, 1],
            s=60,
            facecolors="none",
            edgecolors="lime",
            linewidths=2,
            label=f"{int(overtopped.sum())} overtopped",
            zorder=5,
        )
        ax_map.legend(loc="upper right")
    ax_map.set_title(
        f"Basin {BASIN_ID}: weir margin per segment, round 2 (verification)"
    )

    bins = np.linspace(min(-0.2, np.nanmin(margin)), min(np.nanmax(margin), 3.0), 60)
    for label, sel, color in categories:
        m = margin[sel]
        ax_hist.hist(m[np.isfinite(m)], bins=bins, alpha=0.7, color=color, label=label)
    ax_hist.axvline(0, color="black", linestyle="--", linewidth=1)
    ax_hist.set_xlabel("crest - max(zsmax both sides) (m)")
    ax_hist.set_ylabel("segments")
    ax_hist.set_title("Margin distribution (< 0 = overtopped)")
    ax_hist.legend()
    fig.tight_layout()
    out = analysis_path(BASIN_ID, __file__, "margin.png")
    fig.savefig(out, dpi=150)
    log.info(f"Figure written: {out}")


if __name__ == "__main__":
    main()
