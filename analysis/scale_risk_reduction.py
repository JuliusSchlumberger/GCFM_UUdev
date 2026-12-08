"""Plot a flood metric against SLR, one line per implementation scale.

Set BASIN_ID, EVENTS, SLR_LEVELS, STRATEGIES and METRIC below, then run:
    python analysis/scale_risk_reduction.py

x = SLR level [m], y = METRIC (e.g. urban exposure [km²]). Black = the unadapted
run at each SLR level; one coloured line per strategy scale suffix
(_01 = 0.1 ... _1 = 1.0), blue = small scale, red = full scale. One panel per
strategy (rows) and event (columns); solid = modelled (pre), dashed =
post-processed (post). A post line that loses its protection stays flat up to
the first SLR level where it fails and rises straight to the black line there
(the check is all-or-nothing, so no slanted line in between). The .csv also holds the risk reduction,
100 x (baseline - adapted) / baseline, against the unadapted run at the SAME SLR
level (0 % = no effect, 100 % = no risk left, below 0 = more risk).

SLR levels above the series' design level (slr_series in config/scenarios.yml)
keep the design-level measures (rule adapt_metrics_post); a dotted vertical line
marks that design level, and the widening gap to the black line above it shows
how much the fixed design still removes as the sea rises.

Reads each finished run's flood_metrics.csv directly, so it works without
metrics_comparison.csv (e.g. with only post runs):
  baseline: <results_dir>/<basin>/runs/<scenario>/metrics/flood_metrics.csv
  adapted:  <results_dir>/<basin>/runs/<scenario>/adaptation/<pre|post>/<strategy>/flood_metrics.csv
with <scenario> = <event>_<tag>SLR (src.scenarios.slr_scenario_name). SLR levels
without results are skipped with a note. Writes
90_scale_risk_reduction_<strategies>_<metric>.png and .csv (strategies joined by
"_") to <results_dir>/<basin>/figures/analysis/.

Second figure, for the coastal-crest families in CREST_FAMILIES run with post
(<name>_tipping.png/.csv): design crest (scale x the design scenario's max
boundary water level) on x, the SLR level at which it fails on y, one line per
strategy; a bar down to the last level it still holds at (no interpolation), and
in grey the max boundary water level of each SLR run, the exact failure curve of
the all-or-nothing check, whose slope is the SLR bought per metre of crest.
"""

import re
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _common import REPO_ROOT, analysis_path, site_path
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
from pre_post_response_figures import pretty

sys.path.insert(0, str(REPO_ROOT / "workflow"))
from src.scenarios import design_scenario, load_scenarios, slr_scenario_name

# ── settings ──
BASIN_ID = "123"
EVENTS = ["coast_100"]  # events without the SLR tag, one panel column each
# m; as slr_series.slr_m in config/scenarios.yml (levels not defined there are skipped)
SLR_LEVELS = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
STRATEGIES = [
    "protect_closed"
    # "retreat"
]  # strategy families without the _01 ... _1 suffix, one row each
METRIC = "urban_exposed_km2"  # a key of METRIC_LABELS

METRIC_LABELS = {  # metric: (y-axis name, unit)
    "urban_exposed_km2": ("urban exposure", "km²"),
    "flooded_area_km2": ("flood extent", "km²"),
    "volume_m3": ("flood volume", "m³"),
    "mean_depth_m": ("mean flood depth", "m"),
}
EVENT_TITLES = {
    "coast": "Coastal flood",
    "river": "Fluvial flood",
    "compound": "Compound flood",
}
METHOD_STYLE = {
    "pre": dict(ls="-", marker="o", label="Modelled (re-run)"),
    "post": dict(ls="--", marker="s", label="Post-processed (not re-run)"),
}
STRATEGY_RE = re.compile(r"^(?P<family>.+)_(?P<scale>0\d|1)$")
# Families whose post result hinges on a coastal crest = scale x the design
# scenario's max boundary water level (coastal_levee / offshore_barrier); only
# these get the crest-vs-failure-SLR figure.
CREST_FAMILIES = ("protect_closed", "grey_protect_open", "advance")
# small scale blue -> full scale red; turbo keeps neighbouring scales apart
SCALE_CMAP = plt.get_cmap("turbo")


def scale_value(suffix):
    """Return the scale of a strategy suffix: "01" -> 0.1, "09" -> 0.9, "1" -> 1.0."""
    return 1.0 if suffix == "1" else int(suffix) / 10


def event_title(event):
    """Return a panel title, e.g. coast_100 -> "Coastal flood, RP100"."""
    kind, _, rp = event.partition("_")
    return f"{EVENT_TITLES.get(kind, kind.title())}{f', RP{rp}' if rp else ''}"


def step_to_baseline(x, y, baseline):
    """Return the line of a post result, with a vertical jump where protection fails.

    The post levee/barrier check is all-or-nothing: a design either holds at an
    SLR level or the result equals the unadapted run. Where a point that still
    protects is followed by one back on the unadapted value, the line stays flat
    up to that next SLR level and then rises straight to it, instead of a slanted
    line suggesting gradual loss. Elsewhere the points are joined as usual.
    """
    on_base = np.isclose(y, baseline, rtol=1e-3)
    xs, ys = [x[0]], [y[0]]
    for i in range(1, len(x)):
        if on_base[i] and not on_base[i - 1]:
            xs.append(x[i])  # corner: flat to the first failing level ...
            ys.append(y[i - 1])
        xs.append(x[i])  # ... then straight up
        ys.append(y[i])
    return np.array(xs), np.array(ys)


def scale_colours(scales):
    """Return a colour per implementation scale, spread over SCALE_CMAP."""
    pos = np.linspace(0.05, 0.95, len(scales)) if len(scales) > 1 else [0.6]
    return {s: SCALE_CMAP(p) for s, p in zip(scales, pos)}


def load_reductions(runs_dir, scenario_defs):
    """Return one row per event, SLR level, method, strategy family and scale."""
    rows = []
    for event in EVENTS:
        for slr in SLR_LEVELS:
            scenario = slr_scenario_name(event, slr)
            base_csv = runs_dir / scenario / "metrics" / "flood_metrics.csv"
            if scenario not in scenario_defs or not base_csv.exists():
                print(f"  skipped {scenario}: no baseline run")
                continue
            design = design_scenario(scenario_defs, scenario)
            baseline = float(pd.read_csv(base_csv)[METRIC].iloc[0])
            n_before = len(rows)
            for csv in sorted(
                (runs_dir / scenario / "adaptation").glob("*/*/flood_metrics.csv")
            ):
                method, strategy = csv.parts[-3], csv.parts[-2]
                m = STRATEGY_RE.match(strategy)
                if (
                    m is None
                    or method not in METHOD_STYLE
                    or m["family"] not in STRATEGIES
                ):
                    continue
                value = float(pd.read_csv(csv)[METRIC].iloc[0])
                rows.append(
                    dict(
                        event=event,
                        slr_m=slr,
                        scenario=scenario,
                        design_scenario=design,
                        method=method,
                        family=m["family"],
                        scale=scale_value(m["scale"]),
                        baseline=baseline,
                        adapted=value,
                        reduction_pct=100 * (baseline - value) / baseline
                        if baseline
                        else float("nan"),
                    )
                )
            if len(rows) == n_before:
                print(f"  skipped {scenario}: no adaptation results for {STRATEGIES}")
    if not rows:
        raise FileNotFoundError(
            f"no adaptation results for {STRATEGIES} in {EVENTS} at SLR {SLR_LEVELS} "
            f"under {runs_dir}"
        )
    return pd.DataFrame(rows).sort_values(
        ["event", "family", "method", "slr_m", "scale"]
    )


def plot(d, out):
    """Plot METRIC against SLR, one line per scale; rows = strategies, columns = events."""
    events = [e for e in EVENTS if e in set(d.event)]
    families = [f for f in STRATEGIES if f in set(d.family)]
    scales = sorted(set(d.scale))
    colours = scale_colours(scales)
    name, unit = METRIC_LABELS[METRIC]
    slr_of = dict(zip(d.scenario, d.slr_m))

    fig, axes = plt.subplots(
        len(families),
        len(events),
        figsize=(4.5 * len(events), 3.8 * len(families)),
        sharex=True,
        sharey=True,
        squeeze=False,
    )
    for i, fam in enumerate(families):
        for j, event in enumerate(events):
            ax = axes[i, j]
            g = d[(d.event == event) & (d.family == fam)]
            base = g.drop_duplicates("slr_m").sort_values("slr_m")
            ax.plot(
                base.slr_m, base.baseline, color="k", lw=2, marker="o", ms=4, zorder=3
            )
            for (scale, method), gg in g.groupby(["scale", "method"]):
                style = METHOD_STYLE[method]
                x, y = gg.slr_m.to_numpy(), gg.adapted.to_numpy()
                line_x, line_y = x, y
                if method == "post":
                    line_x, line_y = step_to_baseline(x, y, gg.baseline.to_numpy())
                ax.plot(line_x, line_y, color=colours[scale], ls=style["ls"])
                # markers only at the SLR levels that were run, not at step corners
                ax.plot(
                    x, y, color=colours[scale], ls="none", marker=style["marker"], ms=4
                )
            # Design levels whose measures are kept at higher SLR (rule adapt_metrics_post).
            for design in set(g.design_scenario[g.scenario != g.design_scenario]):
                if design in slr_of:
                    ax.axvline(slr_of[design], color="0.4", ls=":", lw=1.2, zorder=0)
            ax.set_xticks(sorted(set(g.slr_m)))
            ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
            ax.tick_params(axis="x", labelsize=8)
            ax.set_ylim(bottom=0)
            ax.grid(alpha=0.3)
            if i == 0:
                ax.set_title(event_title(event), fontsize=11)
            if i == len(families) - 1:
                ax.set_xlabel("Sea-level rise [m]")
            if j == 0:
                ax.set_ylabel(f"{pretty(fam)}\n{name} [{unit}]")

    handles = [Line2D([], [], color="k", lw=2, marker="o", ms=4, label="No adaptation")]
    handles += [
        Line2D([], [], color=colours[s], lw=2, label=f"Scale {s:g}") for s in scales
    ]
    handles += [
        Line2D([], [], color="0.3", ls=s["ls"], marker=s["marker"], label=s["label"])
        for m, s in METHOD_STYLE.items()
        if m in set(d.method)
    ]
    if (d.scenario != d.design_scenario).any():
        handles.append(
            Line2D(
                [],
                [],
                color="0.4",
                ls=":",
                lw=1.2,
                label="Design SLR (measures\nkept above it)",
            )
        )
    fig.tight_layout()
    # Legend to the right of the panels; bbox_inches="tight" widens the canvas to fit it.
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(1.0, 0.5),
        fontsize=8.5,
        frameon=False,
    )
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)


def max_boundary_level(runs_dir, scenario):
    """Return the max water level [m] over all boundary points and times of a run's sfincs.bzs.

    The same value src.adaptation_scaling resolves `max_coastal_water_level` to.
    """
    bzs = np.atleast_2d(np.loadtxt(runs_dir / scenario / "sfincs" / "sfincs.bzs"))
    return float(bzs[:, 1:].max())


def tipping_table(d, runs_dir):
    """Return per post strategy scale its crest and the SLR levels it holds to and fails at.

    crest_m = round(scale x max boundary level of the design scenario, 4), as
    src.adaptation_scaling sets the levee/barrier elevation. A scale holds at an
    SLR level where its result differs from the unadapted run (the all-or-nothing
    check passed). holds_to_slr_m: highest level it holds at (NaN: never holds);
    fails_at_slr_m: lowest level above that where it is back on the unadapted
    value (NaN: holds at every level run). No interpolation: the actual failure
    SLR lies between the two.
    """
    p = d[(d.method == "post") & d.family.isin(CREST_FAMILIES)]
    rows = []
    for (event, fam, scale), g in p.groupby(["event", "family", "scale"]):
        g = g.sort_values("slr_m")
        designs = set(g.design_scenario)
        if len(designs) != 1:
            print(
                f"  {event} {fam} {scale:g}: several design scenarios {designs} -- skipped"
            )
            continue
        design = designs.pop()
        crest = round(scale * max_boundary_level(runs_dir, design), 4)
        holds = ~np.isclose(g.adapted, g.baseline, rtol=1e-3)
        slr = g.slr_m.to_numpy()
        holds_to = slr[holds].max() if holds.any() else np.nan
        above = slr[~holds & (slr > (holds_to if holds.any() else -np.inf))]
        rows.append(
            dict(
                event=event,
                family=fam,
                scale=scale,
                design_scenario=design,
                crest_m=crest,
                holds_to_slr_m=holds_to,
                fails_at_slr_m=above.min() if above.size else np.nan,
            )
        )
    return pd.DataFrame(rows)


def plot_tipping(t, reference, out):
    """Plot design crest (x) against the SLR it fails at (y); one line per strategy.

    Marker = first SLR level run at which the design is overtopped; the bar below
    it reaches down to the last level it still holds at (failure lies in between).
    Triangle = holds at every level run. Grey = the max boundary water level of
    each SLR run: the crest a design needs to hold at that SLR, i.e. the exact
    failure curve of the all-or-nothing check; its slope is the SLR bought per
    metre of crest.
    """
    events = [e for e in EVENTS if e in set(t.event)]
    fig, axes = plt.subplots(
        1, len(events), figsize=(5.2 * len(events), 4.2), squeeze=False, sharey=True
    )
    colours = dict(zip(CREST_FAMILIES, plt.get_cmap("tab10").colors))
    top = max(SLR_LEVELS)
    for ax, event in zip(axes[0], events):
        ref = reference[reference.event == event].sort_values("slr_m")
        slope = np.polyfit(ref.max_level_m, ref.slr_m, 1)[0]
        ax.plot(
            ref.max_level_m,
            ref.slr_m,
            color="0.55",
            lw=2,
            marker="o",
            ms=3,
            zorder=1,
            label=f"Max boundary water level\n(≈{slope:.2f} m SLR per m crest)",
        )
        for fam, g in t[t.event == event].groupby("family", sort=False):
            g = g.sort_values("crest_m")
            c = colours[fam]
            fails = g.dropna(subset=["fails_at_slr_m"])
            ax.plot(
                fails.crest_m,
                fails.fails_at_slr_m,
                color=c,
                marker="s",
                ms=5,
                label=f"{pretty(fam)} (post): fails at",
                zorder=3,
            )
            # failure lies between the last level it holds at and the marker
            spans = fails.dropna(subset=["holds_to_slr_m"])
            ax.vlines(
                spans.crest_m,
                spans.holds_to_slr_m,
                spans.fails_at_slr_m,
                color=c,
                lw=4,
                alpha=0.3,
                zorder=2,
            )
            never = g[g.fails_at_slr_m.isna()]
            ax.plot(
                never.crest_m,
                [top] * len(never),
                ls="none",
                color=c,
                marker="^",
                ms=7,
                zorder=3,
                label=f"holds at all levels (≥ {top:g} m)" if len(never) else None,
            )
            for _, r in g.iterrows():
                y = top if np.isnan(r.fails_at_slr_m) else r.fails_at_slr_m
                ax.annotate(
                    f"{r.scale:g}",
                    (r.crest_m, y),
                    xytext=(4, -9),
                    textcoords="offset points",
                    fontsize=7,
                    color=c,
                )
        ax.set_title(event_title(event), fontsize=11)
        ax.set_xlabel("Design crest [m]  (scale x design max water level)")
        ax.set_yticks(SLR_LEVELS)
        ax.yaxis.set_major_formatter(FormatStrFormatter("%g"))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7.5, loc="upper left", frameon=False)
    axes[0, 0].set_ylabel("Sea-level rise at which it fails [m]")
    fig.tight_layout()
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    """Tabulate risk reduction and plot METRIC against SLR for the settings above."""
    runs_dir = site_path("results_dir") / BASIN_ID / "runs"
    d = load_reductions(
        runs_dir, load_scenarios(REPO_ROOT / "config" / "scenarios.yml")
    )

    name = f"{'_'.join(STRATEGIES)}_{METRIC}"
    csv = analysis_path(BASIN_ID, __file__, f"{name}.csv")
    png = analysis_path(BASIN_ID, __file__, f"{name}.png")
    d.round(3).to_csv(csv, index=False)
    print(d.round(2).to_string(index=False))
    plot(d, png)
    print(f"\nWrote {png}\n  and {csv}")

    # Crest vs failure SLR, for the coastal-crest strategies run with post.
    t = tipping_table(d, runs_dir)
    if t.empty:
        print(f"No post results for {CREST_FAMILIES}: no crest-vs-SLR figure.")
        return
    reference = pd.DataFrame(
        dict(event=e, slr_m=s, max_level_m=max_boundary_level(runs_dir, sc))
        for e, s, sc in d[["event", "slr_m", "scenario"]]
        .drop_duplicates()
        .itertuples(index=False)
    )
    tip_csv = analysis_path(BASIN_ID, __file__, f"{name}_tipping.csv")
    tip_png = analysis_path(BASIN_ID, __file__, f"{name}_tipping.png")
    t.round(3).to_csv(tip_csv, index=False)
    print(t.round(3).to_string(index=False))
    plot_tipping(t, reference, tip_png)
    print(f"\nWrote {tip_png}\n  and {tip_csv}")


if __name__ == "__main__":
    main()
