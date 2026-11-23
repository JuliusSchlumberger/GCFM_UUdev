"""Plot a flood metric against SLR, one line per implementation scale.

Set BASIN_ID, EVENTS, SLR_LEVELS, STRATEGIES and METRIC below, then run:
    python analysis/scale_risk_reduction.py

x = SLR level [m], y = METRIC (e.g. urban exposure [km²]). Black = the unadapted
run at each SLR level; one coloured line per strategy scale suffix
(_01 = 0.1 ... _1 = 1.0), light = small scale, dark = full scale. One panel per
strategy (rows) and event (columns); solid = modelled (pre), dashed =
post-processed (post). The .csv also holds the risk reduction,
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
SLR_LEVELS = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0]  # m; one line each
STRATEGIES = [
    "retreat"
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
SCALE_CMAP = plt.get_cmap("viridis_r")  # small scale light, full scale dark


def scale_value(suffix):
    """Return the scale of a strategy suffix: "01" -> 0.1, "09" -> 0.9, "1" -> 1.0."""
    return 1.0 if suffix == "1" else int(suffix) / 10


def event_title(event):
    """Return a panel title, e.g. coast_100 -> "Coastal flood, RP100"."""
    kind, _, rp = event.partition("_")
    return f"{EVENT_TITLES.get(kind, kind.title())}{f', RP{rp}' if rp else ''}"


def scale_colours(scales):
    """Return a colour per implementation scale, spread over SCALE_CMAP."""
    pos = np.linspace(0.15, 0.95, len(scales)) if len(scales) > 1 else [0.6]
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
                ax.plot(
                    gg.slr_m,
                    gg.adapted,
                    color=colours[scale],
                    ls=style["ls"],
                    marker=style["marker"],
                    ms=4,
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


if __name__ == "__main__":
    main()
