"""Plot how much each fixed-size class strategy cuts urban exposure at each SLR.

Set BASIN_ID, EVENT, SLR_LEVELS and FAMILIES below, then run:
    python analysis/fixed_class_reduction.py

The strategies of the `classes:` families in config/adaptation_strategies.yml
follow one rule at every SLR level (post method): a home raise or levee keeps its
size; a retreat moves the people flooded at that level, as many as fit on dry land.
Groups on x = feasibility class (low, known, innov), strategies within each group; a strategy with
feasibility_limits_m3s (protect_closed_fixed) sits only in the basin's own class
(feasibility_class column of flood_metrics.csv, from its mean river discharge),
one dot column per design crest. y = reduction in urban exposure against the
unadapted run at the SAME SLR level,
    100 x (urban_exposed_km2 unadapted - adapted) / unadapted.
One dot per SLR level, joined by a vertical stem; dashed line = TARGET_PCT.

Reads each finished run's flood_metrics.csv:
  unadapted: <results_dir>/<basin>/runs/<EVENT>_<tag>SLR/metrics/flood_metrics.csv
  adapted:   <results_dir>/<basin>/runs/<EVENT>_<tag>SLR/adaptation/post/<strategy>/flood_metrics.csv
Writes 90_fixed_class_reduction_<EVENT>.png and .csv to
<results_dir>/<basin>/figures/analysis/.
"""

import sys

import matplotlib
import numpy as np
import pandas as pd
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _common import REPO_ROOT, analysis_path, site_path
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

sys.path.insert(0, str(REPO_ROOT / "workflow"))
from src.scenarios import slr_scenario_name

# ── settings ──
BASIN_ID = "123"
EVENT = "coast_100"  # flood event without the SLR tag
SLR_LEVELS = [0.1, 0.2, 0.3, 0.5, 1.0]  # m, global SLR
FAMILIES = [
    "accommodate_raise",
    "retreat_dest",
]  # x order; protect_closed_fixed also works
CLASSES = {"low": "Low-resource", "known": "Current known", "innov": "Innovative"}
HIGHLIGHT = ["low", "known"]  # classes with the green band; others faded by FADE
FADE = 0  # how far the other classes are blended to white (0 = not, 1 = white)
TARGET_PCT = 70  # acceptable residual exposure: dashed line and shaded band above it
METRIC = "urban_exposed_km2"

# Blue -> red = low -> high SLR, one per SLR_LEVELS entry; green is kept for the
# acceptable-risk band and line.
SLR_COLOURS = ["#2b7bba", "#f2c230", "#f08a24", "#d7301f", "#7f0000"]
INK, INK_2, GRID, AXIS, STEM = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#c2c2c2"
TARGET_GREEN, BAND_GREEN = "#2e7d32", "#e8f3e8"
GAP = 0.8  # extra x space between class groups
OVERLAP_PCT = 0.5  # dots closer than this on y (practically equal) go side by side
DOT_STEP = 0.13  # x distance between side-by-side dots


def strategy_labels(strategies_yml, runs_dir):
    """Return {strategy: x tick label} for the class strategies of FAMILIES."""
    raw = yaml.safe_load(open(strategies_yml, encoding="utf-8"))
    labels = {}
    for fam in FAMILIES:
        for cls, entry in raw[fam]["classes"].items():
            m = entry.get("measures", entry)
            name = f"{fam}_{cls}"
            if "urban_raising" in m:
                labels[name] = (
                    f"Home elevation\n+{m['urban_raising']['raise_height']:g} m"
                )
            elif "retreat" in m:
                dest = m["retreat"]["destination"]
                labels[name] = {
                    "urban": "Retreat\n(to safer urban)",
                    "delta": "Retreat\n(to safer land)",
                    "outside": "Retreat\n(out of delta)",
                }.get(dest, f"Retreat\n({dest})")
            elif "coastal_levee" in m:
                design = slr_scenario_name(EVENT, entry["design_slr_m"])
                crest = max_boundary_level(runs_dir, design)
                labels[name] = (
                    f"Levee + pumps\n{crest:.1f} m\n({entry['design_slr_m']:g} m SLR)"
                )
            else:
                labels[name] = name
    return labels


def max_boundary_level(runs_dir, scenario):
    """Return the max water level [m] of a run's sfincs.bzs (= the levee crest it sizes)."""
    bzs = np.atleast_2d(np.loadtxt(runs_dir / scenario / "sfincs" / "sfincs.bzs"))
    return float(bzs[:, 1:].max())


def load_reductions(runs_dir):
    """Return one row per SLR level and class strategy with its exposure reduction."""
    rows = []
    for slr in SLR_LEVELS:
        scenario = slr_scenario_name(EVENT, slr)
        base_csv = runs_dir / scenario / "metrics" / "flood_metrics.csv"
        if not base_csv.exists():
            print(f"  skipped {scenario}: no unadapted run")
            continue
        base = float(pd.read_csv(base_csv)[METRIC].iloc[0])
        for fam in FAMILIES:
            post = runs_dir / scenario / "adaptation" / "post"
            for csv in sorted(post.glob(f"{fam}_*/flood_metrics.csv")):
                r = pd.read_csv(csv).iloc[0]
                if "strategy_class" not in r:
                    continue  # not a class strategy (e.g. a scale family sharing the prefix)
                adapted = float(r[METRIC])
                rows.append(
                    dict(
                        slr_m=slr,
                        scenario=scenario,
                        family=fam,
                        strategy=r["strategy"],
                        strategy_class=r["strategy_class"],
                        group=r["feasibility_class"],
                        mean_discharge_m3s=r.get("mean_discharge_m3s", np.nan),
                        unadapted_km2=base,
                        adapted_km2=adapted,
                        reduction_pct=100 * (base - adapted) / base if base else np.nan,
                    )
                )
    if not rows:
        raise FileNotFoundError(f"no post results for {FAMILIES} under {runs_dir}")
    d = pd.DataFrame(rows)
    out = ~d.group.isin(list(CLASSES))
    for s in sorted(set(d.strategy[out])):
        print(f"  left out {s}: feasibility class {d.group[d.strategy == s].iloc[0]}")
    return d[~out]


def x_positions(d, order=()):
    """Return {strategy: x} and {class: (first x, last x)}.

    Grouped by class in CLASSES order; within a group FAMILIES order, then the
    strategies in `order` (e.g. their yml order, so crests run low to high),
    then any others by name.
    """
    fam_rank = {f: i for i, f in enumerate(FAMILIES)}
    rank = {s: i for i, s in enumerate(order)}
    pos, x, spans = {}, 0.0, {}
    for cls in CLASSES:
        g = d[d.group == cls].drop_duplicates("strategy")
        if g.empty:
            continue
        g = g.assign(
            r=g.family.map(fam_rank), o=g.strategy.map(rank).fillna(len(rank))
        ).sort_values(["r", "o", "strategy"])
        start = x
        for s in g.strategy:
            pos[s] = x
            x += 1
        spans[cls] = (start, x - 1)
        x += GAP
    return pos, spans


def class_colour(colour, cls):
    """Return colour, blended towards white if cls is not in HIGHLIGHT."""
    if cls in HIGHLIGHT:
        return colour
    rgb = np.array(to_rgb(colour))
    return tuple(rgb + (1 - rgb) * FADE)


def dot_offsets(values):
    """Return the x offset of each dot: 0, or side by side where values are practically equal.

    values: y values in SLR order. Values within OVERLAP_PCT of the next one form
    a cluster, spread evenly around the stem in SLR order.
    """
    values = np.asarray(values, dtype=float)
    offsets = np.zeros(len(values))
    order = np.argsort(values, kind="stable")
    breaks = np.flatnonzero(np.diff(values[order]) >= OVERLAP_PCT) + 1
    for cluster in np.split(order, breaks):
        cluster = np.sort(cluster)  # back to SLR order
        offsets[cluster] = (np.arange(len(cluster)) - (len(cluster) - 1) / 2) * DOT_STEP
    return offsets


def plot(d, labels, out):
    """Dot-stem chart: reduction per strategy at each SLR, grouped by class."""
    from src.plots import save_figure  # GIS imports; not needed for the tables

    pos, spans = x_positions(d, order=list(labels))
    fig, ax = plt.subplots(figsize=(1.0 * len(pos) + 2.5, 4.6))
    lo = min(0.0, np.floor(d.reduction_pct.min() / 10) * 10)
    top = 104
    xmin, xmax = -0.6, max(pos.values()) + 0.6

    half_gap = (1 + GAP) / 2  # class edge to separator
    for cls, (a, b) in spans.items():
        if cls in HIGHLIGHT:
            left, right = max(a - half_gap, xmin), min(b + half_gap, xmax)
            ax.fill_between(
                [left, right], TARGET_PCT, top, color=BAND_GREEN, zorder=0, lw=0
            )
    ax.axhline(TARGET_PCT, color=TARGET_GREEN, ls="--", lw=1.2, zorder=1)
    ax.text(
        xmax - 0.05,
        TARGET_PCT - 1.5,
        "acceptable risk",
        color=TARGET_GREEN,
        fontsize=8,
        ha="right",
        va="top",
    )

    for (s, cls), g in d.groupby(["strategy", "group"]):
        x = pos[s]
        g = g.sort_values("slr_m")
        ax.vlines(
            x,
            g.reduction_pct.min(),
            g.reduction_pct.max(),
            color=class_colour(STEM, cls),
            lw=2,
            zorder=2,
        )
        # Dots on the stem (may overlap), side by side only where practically equal.
        colours = dict(zip(SLR_LEVELS, SLR_COLOURS))
        for slr, v, dx in zip(g.slr_m, g.reduction_pct, dot_offsets(g.reduction_pct)):
            ax.plot(
                x + dx,
                v,
                "o",
                ms=9,
                color=class_colour(colours[slr], cls),
                mec="white",
                mew=1.5,
                zorder=3,
            )

    # class groups: header on top, dashed separator between groups
    for i, (cls, (a, b)) in enumerate(spans.items()):
        ax.text(
            (a + b) / 2,
            1.02,
            CLASSES[cls],
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=9,
            color=class_colour(INK_2, cls),
        )
        if i:
            ax.axvline(a - half_gap, color="0.45", ls="--", lw=1, zorder=1)

    ax.set_xticks(list(pos.values()))
    ax.set_xticklabels([labels.get(s, s) for s in pos], fontsize=7.5, color=INK)
    group = d.drop_duplicates("strategy").set_index("strategy").group
    for s, tick in zip(pos, ax.get_xticklabels()):
        tick.set_color(class_colour(INK, group[s]))
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", colors=INK_2, labelsize=8)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(lo, top)
    ax.set_ylabel(
        "Effectiveness (% less urban exposure than no action)", color=INK, fontsize=9
    )
    ax.set_xlabel("Resources required  →", color=INK, fontsize=9, labelpad=8)
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)

    handles = [
        Line2D(
            [],
            [],
            ls="none",
            marker="o",
            ms=9,
            color=c,
            mec="white",
            mew=1.5,
            label=f"{s:g} m",
        )
        for s, c in zip(SLR_LEVELS, SLR_COLOURS)
    ]
    leg = ax.legend(
        handles=handles,
        title="Global SLR tested",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
        fontsize=8,
        title_fontsize=8,
        alignment="left",
    )
    plt.setp(leg.get_texts(), color=INK)

    q = d.mean_discharge_m3s.dropna()
    note = (
        "Home elevation: same raise at every sea level. Retreat: people flooded at that sea level "
        "move, as many as fit\non land still dry at that level. Post-processed, no SFINCS re-run."
    )
    if len(q):
        own = d.group[d.mean_discharge_m3s.notna()].iloc[0]
        note += (
            f"\nLevee + pumps sit in the basin's own class ({own}: mean river "
            f"discharge {q.iloc[0]:.0f} m³/s); pumps sized to that discharge."
        )
    fig.text(0.01, -0.02, note, fontsize=7.5, color=INK_2, va="top")
    fig.tight_layout()
    save_figure(fig, out, dpi=200, bbox_inches="tight")


def main():
    """Tabulate and plot the exposure reduction of the class strategies."""
    runs_dir = site_path("results_dir") / BASIN_ID / "runs"
    d = load_reductions(runs_dir)
    labels = strategy_labels(
        REPO_ROOT / "config" / "adaptation_strategies.yml", runs_dir
    )
    csv = analysis_path(BASIN_ID, __file__, f"{EVENT}.csv")
    png = analysis_path(BASIN_ID, __file__, f"{EVENT}.png")
    d.round(3).to_csv(csv, index=False)
    print(d.round(1).to_string(index=False))
    plot(d, labels, png)
    print(f"\nWrote {png}\n  and {csv}")


if __name__ == "__main__":
    main()
