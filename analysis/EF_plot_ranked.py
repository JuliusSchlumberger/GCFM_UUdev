"""Rank the strategies of several families by how much they cut urban exposure.

Set FAMILIES, PUMPS and RANK_BY below, then run:
    python analysis/EF_plot_ranked.py                        # all families
    python analysis/EF_plot_ranked.py protect_closed_combi   # pumps x levee raise

One column per strategy, least effective on the left; one dot per SLR level, as in
EF_plot_risk_reduction.py, which gives the basin, event, SLR levels, reductions,
labels and colours. The strip under each column shows its family, or its pump capacity if
only protect_closed_combi is plotted. RANK_BY = "mean"
orders by the mean reduction over the SLR levels that every strategy has, an SLR
level (e.g. 0.5) by the reduction at that level. Dots at other levels are still drawn.
A line joins the dots of each SLR level; it runs straight past strategies without a
result at that level. The order is effectiveness only: cost is not included.

Writes 90_EF_plot_ranked_<EVENT>.png and .csv to <results_dir>/<basin>/figures/analysis/
(<EVENT>_<families> if given on the command line).
"""

import sys

import EF_plot_risk_reduction as ef
import matplotlib.pyplot as plt
import numpy as np
from _common import REPO_ROOT, analysis_path, site_path
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ── settings ──
# family: (legend name, strip colour)
FAMILIES = {
    "accommodate_raise": ("Accommodate", "#693996"),
    "retreat_dest": ("Retreat", "#c05125"),
    "protect_closed_combi": ("Protect-closed", "#4a9d97"),
}
PUMPS = {  # group of protect_closed_combi: (legend name, strip colour, tick label)
    "pump600": ("600 m³/s", "#a3d3cd", "Pumps 600"),
    "pump1200": ("1200 m³/s", "#4a9d97", "Pumps 1200"),
    "pumpmax": ("Max river discharge", "#17524e", "Pumps max"),
}
RANK_BY = "mean"  # "mean" over the SLR levels all strategies have, or one SLR level [m], e.g. 0.5
COLUMN_IN = 0.34  # column width [inch]
DOT_SIZE = 5  # marker size [pt]
DOT_STEP = 0.2  # x distance between side-by-side dots, in columns


def common_levels(t):
    """Return the SLR columns of t without missing values."""
    slrs = [c for c in t.columns if c not in ("family", "mean")]
    return [c for c in slrs if t[c].notna().all()]


def rank_strategies(d, rank_by):
    """Return one row per strategy (family, one column per SLR, mean), best last.

    The mean covers only the SLR levels that every strategy has (common_levels), so
    that it is comparable; raises if there are none.
    """
    t = d.pivot(index="strategy", columns="slr_m", values="reduction_pct")
    common = common_levels(t)
    if not common:
        raise ValueError("no SLR level has a result for every strategy")
    t["mean"] = t[common].mean(axis=1)
    t.insert(0, "family", d.drop_duplicates("strategy").set_index("strategy").family)
    if rank_by not in t.columns:
        raise ValueError(f"RANK_BY {rank_by!r} is not 'mean' or a tested SLR level")
    if rank_by != "mean" and rank_by not in common:
        raise ValueError(f"RANK_BY {rank_by!r}: not every strategy has this SLR level")
    by = [rank_by] if rank_by == "mean" else [rank_by, "mean"]  # mean breaks ties
    return t.sort_values(by, kind="stable")


def plot(t, labels, out):
    """Dot chart of the ranked strategies (t: best last)."""
    from src.plots import save_figure  # GIS imports; not needed for the table

    slrs = [c for c in t.columns if c not in ("family", "mean")]

    def pump(strategy, family):
        """Return the PUMPS key of a pre strategy, None for other families."""
        if family not in ef.PRE_FAMILIES:
            return None
        return strategy[len(family) + 1 :].split("_")[0]

    pumps = [pump(s, f) for s, f in t.family.items()]
    strips = [PUMPS[p] if all(pumps) else FAMILIES[f] for p, f in zip(pumps, t.family)]
    ticks = [labels.get(s, s).replace("\n", " ") for s in t.index]
    ticks = [
        f"{PUMPS[p][2]}, {k[0].lower()}{k[1:]}" if p else k
        for p, k in zip(pumps, ticks)
    ]
    colours = dict(zip(ef.SLR_LEVELS, ef.SLR_COLOURS))
    fig, ax = plt.subplots(figsize=(COLUMN_IN * len(t) + 2.5, 6.0))
    top, xmin, xmax = 104, -0.6, len(t) - 0.4
    lo = min(0.0, np.floor(t[slrs].min().min() / 10) * 10)
    if lo < 0:
        ax.axhline(0, color=ef.AXIS, lw=1, zorder=1)  # below: worse than no action
    line = {slr: ([], []) for slr in slrs}  # x and y of the dots per SLR level
    for x, (_, r) in enumerate(t.iterrows()):
        v = r[slrs].astype(float).dropna()
        offsets = ef.dot_offsets(v) * DOT_STEP / ef.DOT_STEP
        for slr, y, dx in zip(v.index, v, offsets):
            line[slr][0].append(x + dx)
            line[slr][1].append(y)
            ax.plot(
                x + dx,
                y,
                "o",
                ms=DOT_SIZE,
                color=colours[slr],
                mec="white",
                mew=1,
                zorder=3,
            )
        ax.fill_between(  # family strip just below the axis
            [x - 0.4, x + 0.4],
            -0.03,
            -0.01,
            transform=ax.get_xaxis_transform(),
            color=strips[x][1],
            lw=0,
            clip_on=False,
        )

    for slr, (xs, ys) in line.items():
        ax.plot(xs, ys, color=colours[slr], lw=1.2, alpha=0.7, zorder=2)

    ax.set_xticks(range(len(t)))
    ax.set_xticklabels(ticks, fontsize=7.5, color=ef.INK, rotation=90)
    ax.tick_params(axis="x", length=0, pad=12)
    ax.tick_params(axis="y", colors=ef.INK_2, labelsize=8)
    ax.set(xlim=(xmin, xmax), ylim=(lo, top))
    ax.set_ylabel(
        "Effectiveness (% less urban exposure than no action)",
        color=ef.INK,
        fontsize=9,
    )
    ax.set_xlabel(
        "Least effective  →  most effective", color=ef.INK, fontsize=9, labelpad=8
    )
    ax.grid(axis="y", color=ef.GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(ef.AXIS)

    def dot(slr):
        return Line2D(
            [],
            [],
            ls="-",
            lw=1.2,
            marker="o",
            ms=DOT_SIZE,
            color=colours[slr],
            mec="white",
            mew=1,
            label=f"{slr:g} m",
        )

    slr_handles = [dot(s) for s in slrs]
    groups = PUMPS if all(pumps) else FAMILIES
    fam_handles = [
        Patch(color=v[1], label=v[0]) for v in groups.values() if v in strips
    ]
    for handles, title, y in (
        (slr_handles, "Global SLR tested", 1.0),
        (fam_handles, "Pump capacity" if all(pumps) else "Strategy", 0.5),
    ):
        fig.legend(  # ax.legend would keep only the last one
            handles=handles,
            title=title,
            loc="upper left",
            bbox_to_anchor=(1.01, y),
            bbox_transform=ax.transAxes,
            frameon=False,
            fontsize=8,
            title_fontsize=8,
            alignment="left",
        )

    fig.tight_layout()
    save_figure(fig, out, dpi=200, bbox_inches="tight")


def main():
    """Rank, tabulate and plot the strategies of all or the given families."""
    quantity = "_".join([ef.EVENT, *sys.argv[1:]])
    ef.FAMILIES[:] = sys.argv[1:] or list(FAMILIES)
    runs_dir = site_path("results_dir") / ef.BASIN_ID / "runs"
    labels = ef.strategy_labels(
        REPO_ROOT / "config" / "adaptation_strategies.yml", runs_dir
    )
    d = ef.load_reductions(runs_dir)
    t = rank_strategies(d[d.strategy.isin(labels)], RANK_BY)
    csv = analysis_path(ef.BASIN_ID, __file__, f"{quantity}.csv")
    png = analysis_path(ef.BASIN_ID, __file__, f"{quantity}.png")
    t.round(3).to_csv(csv)
    print(t.round(1).to_string())
    basis = common_levels(t) if RANK_BY == "mean" else [RANK_BY]
    print(f"\nRanked on SLR level(s) [m]: {', '.join(f'{b:g}' for b in basis)}")
    plot(t, labels, png)
    print(f"\nWrote {png}\n  and {csv}")


if __name__ == "__main__":
    main()
