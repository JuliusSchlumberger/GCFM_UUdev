"""Figures of the synthetic check-valve test (analysis/valve_test_case.py)."""

from pathlib import Path

import _valve_models as vm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dike_drainage import CONFIG_STYLE, NO_DIKES, VALVES, WEIRS
from matplotlib.lines import Line2D
from src.figure_style import (
    EVENT_LABELS,
    LAND_COLOUR,
    OKABE_ITO,
    add_scale_bar,
    apply_style,
    figure_size,
    map_axes,
    panel_letters,
    save_figure,
    write_caption,
)

TERRAIN_LABEL = {"slope": "Slope", "bathtub": "Bathtub"}
TERRAIN_LINE = {"slope": (OKABE_ITO[1], "-"), "bathtub": (OKABE_ITO[5], "--")}
# Valve capacity and spacing: (config, label, colour, line style).
CAPACITY_STYLE = [
    (WEIRS, "No valves", *CONFIG_STYLE[WEIRS][1:3]),
    ("check_valves_c1", "Valve per 100 m, c = 1", OKABE_ITO[7], "-."),
    ("sluices", "Sluice per 2 km, c = 10", OKABE_ITO[3], (0, (4, 1, 1, 1, 1, 1))),
    ("check_valves_c10", "Valve per 100 m, c = 10", OKABE_ITO[2], (0, (1, 1))),
    (VALVES, "Valve per 100 m, c = 100", *CONFIG_STYLE[VALVES][1:3]),
]
SENSITIVITY_ROWS = [
    ("slope", "", "Slope"),
    ("slope", "_small_tide", "Slope, tide ±0.1 m"),
    ("slope_lateral_low", "", "Slope, low ground\naway from river"),
    ("bathtub_floor_1", "", "Bathtub, floor +1.0 m"),
    ("bathtub", "", "Bathtub, floor +0.5 m"),
    ("bathtub_floor_0", "", "Bathtub, floor 0 m"),
    ("bathtub_floor_-0.5", "", "Bathtub, floor -0.5 m"),
    ("bathtub", "_small_tide", "Bathtub, tide ±0.1 m"),
    ("bathtub_lateral_low", "", "Bathtub, low ground\naway from river"),
    ("bathtub_ditches", "", "Bathtub, ditches"),
]

# Width of sea shown left of the coast in the maps.
MAP_SEA_M = 2500
# Vertical offset of a marker within its row, so equal values do not hide each other.
DODGE = {WEIRS: 0.15, VALVES: 0.15, NO_DIKES: -0.15}


def _handles(configs):
    return [
        Line2D(
            [],
            [],
            color=CONFIG_STYLE[c][1],
            ls=CONFIG_STYLE[c][2],
            label=CONFIG_STYLE[c][0],
        )
        for c in configs
    ]


def fig_setup(
    case: dict, crest_m: np.ndarray, mean_level_m, peak_level_m, out: Path
) -> None:
    """Draw the long profiles and the forcing. *_level_m: river axis, one value per cell inland."""
    x, _ = vm.axes_m(case, 1)
    xl = x[x >= 0] / 1000
    fig = plt.figure(figsize=figure_size(150), layout="constrained")
    gs = fig.add_gridspec(3, 2, height_ratios=[1.7, 1, 1], width_ratios=[1.25, 1])
    ax = fig.add_subplot(gs[0, :])
    for t, (col, ls) in TERRAIN_LINE.items():
        z = vm.land_profile(case, t, None, x[x >= 0])
        ax.plot(
            xl, z, color=col, ls=ls, lw=1.4, label=f"Land, {TERRAIN_LABEL[t].lower()}"
        )
    bed = vm.bed_level(case, "slope", 1)[vm.grid_shape(case)[0] // 2]
    ax.plot(x / 1000, bed, color="0.35", lw=1.0, label="Sea and river bed")
    ax.plot(
        x / 1000,
        mean_level_m,
        color=OKABE_ITO[2],
        lw=1.0,
        ls="-",
        label="Mean water level",
    )
    ax.plot(
        x / 1000, peak_level_m, color=OKABE_ITO[2], lw=1.0, ls=":",
        label="Highest river level, river event",
    )  # fmt: skip
    ax.plot(xl, crest_m, color=OKABE_ITO[6], lw=1.0, ls="-.", label="River dike crest")
    ax.plot(
        [0, 0], [vm.land_profile(case, "slope", None, np.zeros(1))[0], case["sea"]["coastal_crest_m"]],
        color=OKABE_ITO[3], lw=2.2, solid_capstyle="butt", label="Coastal dike",
    )  # fmt: skip
    ax.set_xlabel("Distance inland from the coast (km)")
    ax.set_ylabel("Elevation (m +MSL)")
    ax.set_xlim(-5, 20)
    ax.set_ylim(-6, 8.5)
    ax.set_xticks(np.arange(-5, 21, 5))
    ax.legend(ncol=3, loc="upper left")
    t_hr = np.arange(0, vm.duration_hr(case) + 0.1, 0.5)
    ax_map = fig.add_subplot(gs[1:, 0])
    ax_q, ax_z = fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[2, 1])
    _, y = vm.axes_m(case, 1)
    half = case["river"]["width_m"] / 2
    top, east = y[-1] + case["grid"]["dx_m"] / 2, x[-1] + case["grid"]["dx_m"] / 2
    for side in (-1, 1):
        ax_map.fill_between(
            [0, east / 1000],
            side * half / 1000,
            side * top / 1000,
            color=LAND_COLOUR,
            lw=0,
        )
        ax_map.plot(
            [0, east / 1000],
            [side * half / 1000] * 2,
            color=OKABE_ITO[6],
            lw=1.0,
            ls="-.",
        )
        ax_map.plot(
            [0, 0],
            [side * half / 1000, side * top / 1000],
            color=OKABE_ITO[3],
            lw=2.2,
            solid_capstyle="butt",
        )
    ax_map.set_aspect("equal")
    ax_map.set_xlim(x[0] / 1000, east / 1000)
    ax_map.set_ylim(-top / 1000, top / 1000)
    ax_map.set_yticks([-5, 0, 5])
    ax_map.set_xticks(np.arange(-5, 21, 5))
    ax_map.set_xlabel("Distance inland from the coast (km)")
    ax_map.set_ylabel("Distance from the river (km)")
    ax_map.spines[["top", "right"]].set_visible(True)
    ax_q.plot(t_hr / 24, vm.discharge_m3s(case, t_hr, True), color=OKABE_ITO[5])
    ax_q.axhline(case["river"]["protection_m3s"], color="0.5", lw=0.8, ls=":")
    ax_q.set_ylabel("Discharge (m³/s)")
    ax_q.set_ylim(0, None)
    ax_z.plot(t_hr / 24, vm.sea_level_m(case, t_hr, True), color=OKABE_ITO[5], lw=0.8)
    ax_z.axhline(case["sea"]["coastal_crest_m"], color="0.5", lw=0.8, ls=":")
    ax_z.set_ylabel("Sea level (m +MSL)")
    for a in (ax_q, ax_z):
        a.set_xlabel("Time (days)")
        a.set_xlim(0, t_hr[-1] / 24)
        a.set_xticks(np.arange(0, 21, 5))
    panel_letters([ax, ax_map, ax_q, ax_z], xy=(-0.02, 1.01))
    path = out / "fig1_setup.png"
    save_figure(fig, path)
    plt.close(fig)
    s = case["sea"]
    write_caption(
        path,
        "The two deltas differ only in the land between the dikes: one falls steadily to the coast, the "
        "other has its lowest ground inland.\n"
        "(a) Profile along the river axis. Solid orange: land of the slope delta; dashed blue: land of the "
        "bathtub delta (level across the delta). Dark grey: sea and river bed; light blue solid: river and "
        "sea level at mean discharge, tidal mean; light blue dotted: highest level of the river event with "
        "all dikes (slope delta); dash-dotted orange-red: river dike crest, the confined level at "
        f"{case['river']['protection_m3s']:g} m3/s and at least the coastal crest "
        f"({s['coastal_crest_m']:g} m). Thick green: coastal dike, seen end-on. (b) Plan view: grey land, white sea and river, green coastal dike along the coast to both river banks, dash-dotted orange-red river dikes. (c) Discharge of the river and compound events; dotted: protection "
        "discharge. (d) Sea level of the coastal and compound events; dotted: coastal crest. Outside its "
        "event the discharge stays at its mean and the sea follows the tide. Synthetic; no uncertainty shown.",
    )


def fig_recession(ts: pd.DataFrame, case: dict, events, out: Path) -> None:
    """Draw volume and area on the protected land of the core runs: 4 rows x events."""
    fig, axes = plt.subplots(
        4, 3, figsize=figure_size(205), sharex=True, layout="constrained"
    )
    peak_d = (case["time"]["spinup_hr"] + case["time"]["lead_hr"]) / 24
    rows = [(t, q) for q in ("volume_mm3", "flooded_km2") for t in TERRAIN_LABEL]
    label = {
        "volume_mm3": "Water volume\n(million m³)",
        "flooded_km2": "Flooded area\n(km²)",
    }
    for i, (t, q) in enumerate(rows):
        for j, e in enumerate(events):
            ax = axes[i, j]
            for c, (_, col, ls, _) in CONFIG_STYLE.items():
                d = ts[(ts.terrain == t) & (ts.event == e) & (ts.config == c)]
                ax.plot(d.hour / 24 - peak_d, d[q], color=col, ls=ls, lw=1.1)
            ax.axvline(0, color="0.6", lw=0.6, ls=":")
            ax.set_xlim(-3, 14)
            if i == 0:
                ax.set_title(EVENT_LABELS[e])
            if i == 3:
                ax.set_xlabel("Days since the forcing peak")
            if j == 0:
                ax.set_ylabel(f"{TERRAIN_LABEL[t]}\n{label[q]}")
            else:
                ax.tick_params(labelleft=False)
        top = max(a.get_ylim()[1] for a in axes[i])
        for a in axes[i]:
            a.set_ylim(0, top)
    for q0 in (0, 2):
        top = max(axes[k, 0].get_ylim()[1] for k in (q0, q0 + 1))
        for a in axes[q0 : q0 + 2].ravel():
            a.set_ylim(0, top)
    fig.legend(handles=_handles(CONFIG_STYLE), loc="outside lower center", ncol=3)
    panel_letters(axes)
    path = out / "fig2_recession.png"
    save_figure(fig, path)
    plt.close(fig)
    write_caption(
        path,
        "After the event (day 3 on) all dikes with valves leave no more water on the protected land than no "
        "dikes; all dikes without valves keep the water that stands below the crests.\n"
        "Water volume (a-f) and flooded area (g-l) on all protected land, pixels deeper than 5 cm, for the "
        "slope delta (rows 1 and 3) and the bathtub delta (rows 2 and 4); columns: event. Colours and lines "
        "are the dike representations of the legend; a valve sits on every 100 m dike face "
        f"(c = {case['valves']['main_coef']:g}). Dotted line: forcing peak. The y axis is shared by the "
        "panels of a quantity. Deterministic runs; no uncertainty shown.",
    )


def fig_maps(case: dict, event: str, load_maps, out: Path) -> None:
    """Draw max depth, duration and end depth of one event: 2 terrains x 3 rows, 5 columns."""
    x, y = vm.axes_m(case, 1)
    r = case["grid"]["dx_m"] / 2
    sel = x >= -MAP_SEA_M
    ext = (x[sel][0] - r, x[-1] + r, y[0] - r, y[-1] + r)
    half = case["river"]["width_m"] / 2
    wet = vm.water_mask(case)[:, sel]
    kinds = [
        ("max_depth", "Max. depth (m)", "Blues", 2.0),
        ("duration_hr", "Duration (h)", "Oranges", 350.0),
        ("end_depth", "Depth after\n14 days (m)", "Blues", 2.0),
    ]
    fig, axes = plt.subplots(6, 5, figsize=figure_size(150), layout="constrained")
    for i, (t, (k, lab, cmap, vmax)) in enumerate(
        (t, kind) for t in TERRAIN_LABEL for kind in kinds
    ):
        for j, c in enumerate(CONFIG_STYLE):
            ax = axes[i, j]
            z = load_maps(t, event, c)[k][:, sel]
            for side in (-1, 1):
                ax.fill_between(
                    [0, ext[1]],
                    side * half,
                    side * ext[3],
                    color=LAND_COLOUR,
                    lw=0,
                    zorder=-1,
                )
            im = ax.imshow(
                np.ma.masked_where(wet | ~(z > 0.01), z), origin="lower", extent=ext,
                cmap=cmap, vmin=0, vmax=vmax, rasterized=True, interpolation="nearest",
            )  # fmt: skip
            for side in (-1, 1):
                if c != NO_DIKES:
                    ax.plot(
                        [0, 0],
                        [side * half, side * ext[3]],
                        color=OKABE_ITO[3],
                        lw=1.6,
                        solid_capstyle="butt",
                    )
                if c in (WEIRS, VALVES):
                    ax.plot(
                        [0, ext[1]],
                        [side * half] * 2,
                        color="black",
                        lw=0.6,
                        solid_capstyle="butt",
                    )
            ax.set_xlim(ext[:2])
            ax.set_ylim(ext[2:])
            map_axes(ax)
            if i == 0:
                ax.set_title(CONFIG_STYLE[c][0].replace(" + ", "\n+ "), fontsize=7)
            if j == 0:
                ax.set_ylabel(TERRAIN_LABEL[t])
        fig.colorbar(
            im, ax=axes[i].tolist(), label=lab, extend="max", shrink=0.95, aspect=8
        )
    add_scale_bar(axes[0, -1], 0.3)
    for i in range(6):
        axes[i, 0].text(
            -0.02, 1.02, f"({chr(ord('a') + i)})", transform=axes[i, 0].transAxes,
            ha="right", va="bottom", fontsize=9, fontweight="bold",
        )  # fmt: skip
    path = out / f"fig3_{event}_maps.png"
    save_figure(fig, path)
    plt.close(fig)
    write_caption(
        path,
        f"Where the water of the {event} event stays, for the five dike representations (columns).\n"
        "Rows a-c: slope delta; d-f: bathtub delta. Blue: highest flood depth (a, d) and depth 14 days after "
        "the forcing peak (c, f); orange: hours deeper than 5 cm (b, e), over the whole 20-day run. Values "
        "are 100 m cell means (c, f: water deeper than 5 cm only) on land; grey: dry land; white: sea (left) and "
        "river, where no values are drawn. Green line: coastal dike on the coast; black lines: river dikes on both "
        "banks; each only in the columns that have it. Dikes are weirs on cell edges, so they have no width and no "
        "depth or duration of their own. The river flows right to left. Model grid in metres (EPSG:32631, "
        "synthetic location); scale bar in (a), last column.",
    )


def fig_sensitivity(m: pd.DataFrame, day: int, out: Path) -> None:
    """Draw the water left `day` days after the peak of every terrain: weirs, valves, no dikes."""
    fig, axes = plt.subplots(
        1, 2, figsize=figure_size(105), sharey=True, sharex=True, layout="constrained"
    )
    col = f"volume_day{day}_mm3"
    for ax, event in zip(axes, ("river", "coast")):
        for i, (terrain, tide, _) in enumerate(SENSITIVITY_ROWS):
            vals = {}
            for c in (WEIRS, VALVES, NO_DIKES):
                r = m[
                    (m.terrain == terrain) & (m.event == event) & (m.config == c + tide)
                ]
                if len(r):
                    vals[c] = float(r[col].iloc[0])
                    if c == VALVES:
                        ax.plot(
                            float(r["below_floor_end_mm3"].iloc[0]), -i + DODGE[c], "|",
                            color="0.2", ms=9, mew=1.4, zorder=2, clip_on=False,
                        )  # fmt: skip
            if WEIRS in vals and VALVES in vals:
                ax.plot(
                    [vals[WEIRS], vals[VALVES]],
                    [-i + DODGE[WEIRS], -i + DODGE[VALVES]],
                    color="0.75",
                    lw=1.5,
                    zorder=1,
                )
            for c, v in vals.items():
                _, colour, _, marker = CONFIG_STYLE[c]
                ax.plot(
                    v,
                    -i + DODGE[c],
                    marker,
                    color=colour,
                    ms=4,
                    zorder=3,
                    ls="",
                    clip_on=False,
                )
        ax.set_title(EVENT_LABELS[event])
        ax.set_xlabel(f"Water on protected land, day {day} (million m³)")
        ax.grid(axis="x", lw=0.3, color="0.85")
        ax.set_xlim(0, None)
    axes[0].set_yticks(
        [-i for i in range(len(SENSITIVITY_ROWS))], [r[2] for r in SENSITIVITY_ROWS]
    )
    handles = [
        Line2D(
            [],
            [],
            color=CONFIG_STYLE[c][1],
            marker=CONFIG_STYLE[c][3],
            ls="",
            label=CONFIG_STYLE[c][0],
        )
        for c in (WEIRS, VALVES, NO_DIKES)
    ] + [
        Line2D(
            [],
            [],
            color="0.2",
            marker="|",
            ms=9,
            mew=1.4,
            ls="",
            label="Below gravity floor, with valves",
        )
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=4)
    panel_letters(axes)
    path = out / "fig4_sensitivity.png"
    save_figure(fig, path)
    plt.close(fig)
    write_caption(
        path,
        "After 14 days valves leave little more than the water that cannot drain by gravity.\n"
        f"Water volume on protected land {day} days after the forcing peak (pixels deeper than 5 cm), river "
        "(a) and coastal (b) event; a row without marks in (b) was not run. Orange-red circles: all dikes, "
        "no valves; blue squares: a valve on every face (c = 100); black triangles: no dikes; grey line: "
        "the difference valves make. Vertical tick: part of the water in the run with valves that lies "
        "below the gravity floor (lowest outside level of the last two tides, or the highest ground on the "
        "way to a valve) at the end of the run. Rows: terrain and tide variants; tide "
        "amplitude 0.5 m unless given. Without dikes the floors at 0 and -0.5 m already hold 15.5 and 41.8 "
        "million m3 of tidal water before the event. Markers of a row are offset vertically. Deterministic runs; no uncertainty shown.",
    )


def fig_capacity(ts: pd.DataFrame, case: dict, out: Path) -> None:
    """Draw the river-event recession for valve capacities and spacing."""
    fig, axes = plt.subplots(
        1, 2, figsize=figure_size(80), sharey=True, layout="constrained"
    )
    peak_d = (case["time"]["spinup_hr"] + case["time"]["lead_hr"]) / 24
    for ax, t in zip(axes, TERRAIN_LABEL):
        for c, _, colour, ls in CAPACITY_STYLE:
            d = ts[(ts.terrain == t) & (ts.event == "river") & (ts.config == c)]
            ax.plot(d.hour / 24 - peak_d, d.volume_mm3, color=colour, ls=ls)
        ax.set_title(TERRAIN_LABEL[t])
        ax.set_xlim(-3, 14)
        ax.set_xlabel("Days since the forcing peak")
    axes[0].set_ylim(0, None)
    axes[0].set_ylabel("Water on protected land (million m³)")
    handles = [
        Line2D([], [], color=k, ls=ls, label=lab) for _, lab, k, ls in CAPACITY_STYLE
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=3)
    panel_letters(axes)
    path = out / "fig5_valve_capacity.png"
    save_figure(fig, path)
    plt.close(fig)
    write_caption(
        path,
        "How fast the land drains depends on valve capacity and spacing.\n"
        "Water volume on protected land in the river event, slope (a) and bathtub (b) delta. Solid orange-red: "
        "no valves; purple dash-dotted, light-blue dotted and blue dashed: a valve on every 100 m face with "
        "c = 1, 10 and 100 m^2.5/s; green dash-dot-dot: one sluice per 2 km of dike, c = 10. Discharge of a "
        "valve is c sqrt(level difference), outward only. Deterministic runs; no uncertainty shown.",
    )


def fig_tank(tank: pd.DataFrame, out: Path) -> None:
    """Draw the tank verification."""
    fig, ax = plt.subplots(figsize=figure_size(65, 90), layout="constrained")
    style = {
        "valves": (OKABE_ITO[5], "s"),
        "weir only": (OKABE_ITO[6], "o"),
        "reversed valves": ("0.2", "x"),
    }
    for name, (colour, marker) in style.items():
        d = tank[tank.setup == name]
        ax.plot(d.hour, d.expected_m, color=colour, lw=0.8)
        ax.plot(
            d.hour[::4],
            d.level_m[::4],
            marker,
            color=colour,
            ms=4,
            ls="",
            label=name.capitalize(),
        )
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Level in the tank (m)")
    ax.set_ylim(0, 2.2)
    ax.legend()
    path = out / "figS1_tank.png"
    save_figure(fig, path)
    plt.close(fig)
    err = (tank.level_m - tank.expected_m).abs().max()
    write_caption(
        path,
        "The SFINCS check valve follows its discharge law and lets no water in.\n"
        "Level in a 60-cell tank behind a 5 m weir, outside level 0.5 m. Markers: SFINCS; lines: expected "
        "level. Blue squares: ten valves (c = 1) out of the tank; orange-red circles: weir only; crosses: "
        f"valves pointing into the tank. Largest difference {err:.4f} m.",
    )


def draw_all(case, crest_m, levels, ts, m, tank, load_maps, events, out: Path) -> None:
    apply_style()
    fig_setup(case, crest_m, *levels, out)
    fig_recession(ts, case, events, out)
    for e in events:
        fig_maps(case, e, load_maps, out)
    fig_sensitivity(m, 14, out)
    fig_capacity(ts, case, out)
    fig_tank(tank, out)
