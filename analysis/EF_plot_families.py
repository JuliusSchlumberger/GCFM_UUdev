"""Plot the urban area flooded per strategy family, one panel per family.

Set DEPTH_LIMITS below, then run:
    python analysis/EF_plot_families.py

Columns = accommodate_raise, retreat_dest, protect_closed_combi; steps of a family run
left to right, after no action. Rows = DEPTH_LIMITS: urban km2 with water deeper than
that limit. One line per SLR level. Lower is better. Steps of different families are
not matched in cost or effort. Basin, event, SLR levels and colours come from
EF_plot_risk_reduction.py; only finished runs are plotted.

Home elevation lowers the depth of every urban cell by the raise; retreat takes the
deepest flooded cells away first (moved_km2 in retreat_summary.json). Both follow
from the unadapted flood map. Protect-closed is read from its SFINCS flood maps. The
area above metrics.hmin is checked against each run's flood_metrics.csv.

Writes 90_EF_plot_families_<EVENT>.png and .csv to <results_dir>/<basin>/figures/analysis/.
"""

import json
from concurrent.futures import ProcessPoolExecutor

import EF_plot_risk_reduction as ef
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import yaml
from _common import REPO_ROOT, analysis_path, site_path
from matplotlib.lines import Line2D
from rasterio.warp import Resampling, reproject
from src.scenarios import slr_scenario_name

# ── settings ──
DEPTH_LIMITS = [0.05, 1.0]  # m, one row each; the first must be metrics.hmin
WORKERS = 4  # flood maps read at the same time
TITLES = {
    "accommodate_raise": "Accommodate: home elevation (m)",
    "retreat_dest": "Retreat: where people move",
    "protect_closed_combi": "Protect: levee raise (m), per pump capacity",
}
RETREAT_TICKS = {
    "urban": "Safer\nurban",
    "delta": "Safer\nland",
    "delta_25out": "+25%\nleave",
    "delta_50out": "+50%\nleave",
    "delta_75out": "+75%\nleave",
    "outside": "All\nleave",
}
PUMP_TICKS = {"pump600": "600 m³/s", "pump1200": "1200 m³/s", "pumpmax": "Max river"}
PROTECT_STEPS = ["0p0", "1p0", "2p0"]  # levee raises plotted
CHECK_KM2 = 0.02  # allowed difference from flood_metrics.csv (rounded to 0.01)


def exposed_areas(depth, cell_km2, lowered=0.0, moved_km2=0.0):
    """Return the area [km2] deeper than each of DEPTH_LIMITS.

    depth: depths [m] of the flooded urban cells. lowered: home elevation [m].
    moved_km2: area taken away, deepest cells first.
    """
    left = np.asarray(depth) - lowered
    return [
        max(0.0, float((left > limit).sum() * cell_km2) - moved_km2)
        for limit in DEPTH_LIMITS
    ]


def urban_depths(flood_map, landuse, urban_code):
    """Return the depths [m] of the flooded urban cells and the cell area [km2]."""
    with rasterio.open(flood_map) as src, rasterio.open(landuse) as lu:
        depth = src.read(1).astype("float32")
        code = np.zeros(depth.shape, "float32")
        reproject(
            rasterio.band(lu, 1),
            code,
            dst_transform=src.transform,
            dst_crs=src.crs,
            resampling=Resampling.nearest,
        )
        cell_km2 = abs(src.res[0] * src.res[1]) / 1e6
        wet = (code == urban_code) & (depth > DEPTH_LIMITS[0])
        if src.nodata is not None and not np.isnan(src.nodata):
            wet &= depth != src.nodata
    return depth[wet], cell_km2


def read_map(job):
    """Return the table rows that follow from one flood map (see jobs)."""
    slr, flood_map, landuse, urban_code, strategies = job
    depth, cell_km2 = urban_depths(flood_map, landuse, urban_code)
    rows = []
    for family, step, folder, lowered in strategies:
        moved = 0.0
        if family == "retreat_dest":
            moved = json.loads((folder / "retreat_summary.json").read_text())[
                "moved_km2"
            ]
        areas = exposed_areas(depth, cell_km2, lowered, moved)
        want = pd.read_csv(folder / "flood_metrics.csv")[ef.METRIC].iloc[0]
        if abs(areas[0] - want) > CHECK_KM2:
            raise ValueError(f"{folder}: {areas[0]:.2f} km2, flood_metrics.csv {want}")
        rows.append(
            {
                "slr_m": slr,
                "family": family,
                "step": step,
                **dict(zip(DEPTH_LIMITS, areas)),
            }
        )
    return rows


def jobs(runs_dir, landuse, urban_code, classes):
    """Return one job per flood map: the unadapted one per SLR, each protect run."""
    out = []
    for slr in ef.SLR_LEVELS:
        run = runs_dir / slr_scenario_name(ef.EVENT, slr)
        if not (run / "metrics" / "flood_metrics.csv").exists():
            print(f"  skipped {run.name}: no unadapted run")
            continue
        same_map = [("none", "none", run / "metrics", 0.0)]
        for family in ("accommodate_raise", "retreat_dest"):
            for step, m in classes[family].items():
                folder = run / "adaptation" / "post" / f"{family}_{step}"
                if (folder / "flood_metrics.csv").exists():
                    lowered = m.get("urban_raising", {}).get("raise_height", 0.0)
                    same_map.append((family, step, folder, lowered))
        base_map = run / "visuals" / "max_flood_depth.tif"
        out.append((slr, base_map, landuse, urban_code, same_map))
        family = "protect_closed_combi"
        for step in protect_positions():
            folder = run / "adaptation" / "pre" / f"{family}_{step}"
            if (folder / "flood_metrics.csv").exists():
                own = [(family, step, folder, 0.0)]
                out.append(
                    (slr, folder / "max_flood_depth.tif", landuse, urban_code, own)
                )
    return out


def protect_positions():
    """Return {step: x} of the protect strategies, a gap between pump capacities."""
    gap = len(PROTECT_STEPS) + 0.6
    return {
        f"{pump}_{up}": 1 + i * gap + j
        for i, pump in enumerate(PUMP_TICKS)
        for j, up in enumerate(PROTECT_STEPS)
    }


def plot(t, classes, out):
    """Draw one column per family and one row per depth limit."""
    from src.plots import save_figure  # GIS imports; not needed for the table

    pos = {f: {s: i + 1 for i, s in enumerate(classes[f])} for f in TITLES}
    pos["protect_closed_combi"] = protect_positions()
    fig, axes = plt.subplots(
        len(DEPTH_LIMITS),
        len(TITLES),
        figsize=(13, 3.8 * len(DEPTH_LIMITS)),
        sharey=True,
        squeeze=False,
        gridspec_kw=dict(width_ratios=[max(p.values()) + 1 for p in pos.values()]),
    )
    colours = dict(zip(ef.SLR_LEVELS, ef.SLR_COLOURS))
    for limit, row in zip(DEPTH_LIMITS, axes):
        for (family, title), ax in zip(TITLES.items(), row):
            x = pos[family]
            protect = family == "protect_closed_combi"
            for slr, q in t.groupby("slr_m"):
                y0 = q.loc[q.family == "none", limit].iloc[0]
                y = q[q.family == family].set_index("step")[limit]
                lines = [[(0, y0)] + [(x[s], y[s]) for s in x if s in y.index]]
                if protect:  # one line per pump capacity, no action on its own
                    lines = [[(0, y0)]] + [
                        [(x[s], y[s]) for s in x if s in y.index and s.startswith(p)]
                        for p in (f"{pump}_" for pump in PUMP_TICKS)
                    ]
                for line in filter(None, lines):
                    ax.plot(
                        *zip(*line),
                        "-o",
                        color=colours[slr],
                        lw=1.6,
                        ms=6,
                        mec="white",
                        mew=1,
                        clip_on=False,
                        zorder=3,
                    )
            if family == "accommodate_raise":
                raises = [m["urban_raising"] for m in classes[family].values()]
                ticks = [f"+{m['raise_height']:g}" for m in raises]
            elif protect:
                ticks = [f"+{float(s.split('_')[1].replace('p', '.')):g}" for s in x]
                for pump, name in PUMP_TICKS.items():
                    mid = np.mean([v for s, v in x.items() if s.startswith(f"{pump}_")])
                    ax.text(
                        mid,
                        -0.13,
                        name,
                        transform=ax.get_xaxis_transform(),
                        ha="center",
                        va="top",
                        fontsize=8,
                        color=ef.INK,
                    )
            else:
                ticks = [RETREAT_TICKS.get(s, s) for s in x]
            ax.set_xticks([0, *x.values()], ["No\naction", *ticks])
            ax.tick_params(length=0, labelsize=8)
            ax.grid(axis="y", color=ef.GRID, lw=0.8)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color(ef.AXIS)
            if limit == DEPTH_LIMITS[0]:
                ax.set_title(title, fontsize=10, loc="left", color=ef.INK)
        deep = limit > DEPTH_LIMITS[0]
        name = f"Urban area under > {limit:g} m water" if deep else "Urban area flooded"
        row[0].set_ylabel(f"{name} (km²)", fontsize=9, color=ef.INK)
        row[0].set_ylim(bottom=0)
    fig.legend(
        handles=[
            Line2D([], [], color=colours[s], marker="o", mec="white", label=f"{s:g} m")
            for s in sorted(set(t.slr_m))
        ],
        title="Global SLR",
        ncol=len(colours),
        loc="upper center",
        frameon=False,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.92), h_pad=2.5)
    save_figure(fig, out, dpi=200, bbox_inches="tight")


def main():
    """Tabulate and plot the exposed urban area of the three families."""
    config = yaml.safe_load((REPO_ROOT / "config" / "config.yml").read_text("utf-8"))
    metrics = config["metrics"]
    if DEPTH_LIMITS[0] != metrics["hmin"]:
        raise ValueError(f"DEPTH_LIMITS must start with metrics.hmin {metrics['hmin']}")
    strategies = yaml.safe_load(
        (REPO_ROOT / "config" / "adaptation_strategies.yml").read_text("utf-8")
    )
    classes = {f: strategies[f]["classes"] for f in TITLES}
    basin = site_path("results_dir") / ef.BASIN_ID
    landuse = (
        basin
        / "preprocessing_inputs"
        / "domain"
        / f"{ef.BASIN_ID}_landuse_channels.tif"
    )
    todo = jobs(basin / "runs", landuse, metrics["urban_landuse_code"], classes)
    with ProcessPoolExecutor(WORKERS) as pool:
        t = pd.DataFrame([r for rows in pool.map(read_map, todo) for r in rows])
    csv = analysis_path(ef.BASIN_ID, __file__, f"{ef.EVENT}.csv")
    png = analysis_path(ef.BASIN_ID, __file__, f"{ef.EVENT}.png")
    names = {limit: f"urban_km2_deeper_{limit:g}m" for limit in DEPTH_LIMITS}
    t.rename(columns=names).round(3).to_csv(csv, index=False)
    plot(t, classes, png)
    print(f"{len(t)} results, all equal to flood_metrics.csv\nWrote {png}\n  and {csv}")


if __name__ == "__main__":
    main()
