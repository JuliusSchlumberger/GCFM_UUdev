"""Schematic of how rule 14 chooses the length of a coast-only event run.

The surge is synthetic; window, timeline and boundary come from the pipeline's
own functions (src.surge, src.sfincs_run) with the values in config/config.yml.

Writes coast_event_length_schematic.png/.pdf/.txt to <results_dir>/figures/analysis/.

Usage: python analysis/coast_event_length.py
"""

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
import yaml
from _common import REPO_ROOT, analysis_path, script_parser
from src.figure_style import (
    EVENT_STYLE,
    OKABE_ITO,
    apply_style,
    figure_size,
    panel_letters,
    save_figure,
    write_caption,
)
from src.sfincs_run import event_timeline
from src.surge import build_design_surge_matrix, surge_event_window

RP_YR = 100.0
PROTECTION_M, HIGH_WATER_M, PEAK_M = 1.0, 0.15, 1.1
SURGE_TRAVEL_HR = 4.0  # illustrative; rule event_timing computes it per basin
# Hours over which the surge falls to 1/e of its peak (before, after).
SLOW_SURGE_HR, SHORT_SURGE_HR = (75.0, 200.0), (20.0, 25.0)

SEA = EVENT_STYLE["coast"]["color"]
ENVELOPE = OKABE_ITO[6]
CONTEXT = "0.45"


def synthetic_surge(scales_hr: tuple[float, float], hg: dict) -> xr.Dataset:
    """Build a one-station surge_forcing.nc-like dataset with a calm level of 0 m."""
    max_hr = float(hg["max_window_hr"])
    t = np.linspace(-max_hr, max_hr, int(round(2 * max_hr * 6)) + 1)
    scale = np.where(t < 0, scales_hr[0], scales_hr[1])
    shape = np.exp(-((np.abs(t) / scale) ** 1.2))
    tide = HIGH_WATER_M * np.cos(2.0 * np.pi * t / 12.42)
    return xr.Dataset(
        {
            "storm_tide_rp_table": (("station", "rp_yr"), [[PEAK_M]]),
            "station_calm_sea_level_m": ("station", [0.0]),
            "protection_level": ("station", [PROTECTION_M]),
            "hg_tide_m": (("station", "hg_time_hr"), tide[None]),
            "hg_surge_shape": (
                ("station", "hg_rp_yr", "hg_time_hr"),
                shape[None, None],
            ),
        },
        coords={"rp_yr": [RP_YR], "hg_rp_yr": [RP_YR], "hg_time_hr": t},
        attrs={
            "hg_ramp_hr": float(hg["ramp_hr"]),
            "hg_window_hr": float(hg["window_hr"]),
        },
    )


def run_boundary(
    ds: xr.Dataset, before_hr: float, after_hr: float
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Return (hours since the restart, level (m), peak hour, end hour) of the coast-only run."""
    peak_hr, _, end_hr = event_timeline(
        0.0,
        ds.attrs["hg_ramp_hr"],
        before_hr,
        after_hr,
        SURGE_TRAVEL_HR,
        0.0,
        0.0,
        0.0,
        surge_event=True,
        river_event=False,
    )
    run = ds.assign_coords(time=np.arange(0.0, end_hr + 0.05, 0.1))
    run.attrs.update(hg_peak_hr=peak_hr, hg_before_hr=before_hr, lead_days=0.0)
    return run["time"].values, build_design_surge_matrix(run, RP_YR)[0], peak_hr, end_hr


def _bracket(ax, x0: float, x1: float, y: float, text: str, ha: str = "center") -> None:
    ax.annotate(
        "",
        xy=(x0, y),
        xytext=(x1, y),
        arrowprops=dict(arrowstyle="<->", lw=0.6, color="0.25", shrinkA=0, shrinkB=0),
    )
    x = {"center": 0.5 * (x0 + x1), "left": x0, "right": x1}[ha]
    ax.text(x, y - 0.05, text, ha=ha, va="top", fontsize=7)


def window_panel(
    ax,
    ds: xr.Dataset,
    before_hr: float,
    after_hr: float,
    hg: dict,
    event_end: dict,
) -> None:
    """Draw the storm tide, its envelope, the protection level and the chosen window."""
    t = ds["hg_time_hr"].values
    envelope = (
        HIGH_WATER_M + (PEAK_M - HIGH_WATER_M) * ds["hg_surge_shape"].values[0, 0]
    )
    ax.axvspan(
        -float(hg["window_hr"]),
        float(event_end["min_after_peak_hr"]),
        color="0.93",
        linewidth=0,
        zorder=0,
    )
    ax.plot(t, ds["hg_tide_m"].values[0] + envelope - HIGH_WATER_M, color=SEA, lw=0.8)
    ax.plot(t, envelope, color=ENVELOPE, linestyle="--")
    ax.axhline(PROTECTION_M, color=CONTEXT, lw=0.8, linestyle=":")
    above = t[(t > 0) & (envelope >= PROTECTION_M)]
    if above.size:
        _bracket(
            ax,
            float(above[-1]),
            float(above[-1]) + float(event_end["after_protection_hr"]),
            1.3,
            f"{float(event_end['after_protection_hr']):g} h",
        )
    for x in (-before_hr, after_hr):
        ax.plot([x, x], [-0.3, 1.0], color="0.2", lw=0.8)
    _bracket(ax, -before_hr, 0.0, -0.3, f"before: {before_hr:.0f} h")
    _bracket(ax, 0.0, after_hr, -0.3, f"after: {after_hr:.0f} h")
    ax.set_xlim(-160, 160)
    ax.set_ylim(-0.6, 1.4)
    ax.set_yticks([0.0, PROTECTION_M])
    ax.set_yticklabels(["calm", "protection level"])
    ax.set_xlabel("Hours from the surge peak")


def timeline_panel(
    ax, ds: xr.Dataset, before_hr: float, after_hr: float, hg: dict
) -> None:
    """Draw the boundary of the run in (a) and the parts its length adds up from."""
    hours, level, peak_hr, end_hr = run_boundary(ds, before_hr, after_hr)
    ramp_hr = float(hg["ramp_hr"])
    ax.plot(hours, level, color=SEA)
    ax.axhline(PROTECTION_M, color=CONTEXT, lw=0.8, linestyle=":")
    ax.axhline(0.0, color=CONTEXT, lw=0.5)
    ax.plot(
        [ramp_hr], [level[np.argmin(np.abs(hours - ramp_hr))]], "o", color="0.2", ms=3
    )
    for x in (0.0, ramp_hr, peak_hr, peak_hr + after_hr, end_hr):
        ax.plot([x, x], [-0.3, -0.22], color="0.2", lw=0.8)
    _bracket(ax, 0.0, ramp_hr, -0.3, f"ramp\n{ramp_hr:g} h")
    _bracket(ax, ramp_hr, peak_hr, -0.3, f"before\n{before_hr:.0f} h")
    _bracket(ax, peak_hr, peak_hr + after_hr, -0.3, f"after\n{after_hr:.0f} h")
    _bracket(ax, peak_hr + after_hr, end_hr, -0.3, "surge\ntravel")
    ax.set_xlim(-6.0, end_hr + 6.0)
    ax.set_ylim(-0.75, 1.25)
    ax.set_yticks([0.0, PROTECTION_M])
    ax.set_yticklabels(["calm", "protection level"])
    ax.set_xlabel("Hours since the restart (end of the spin-up)")


def draw(hg: dict, event_end: dict):
    """Return the figure for the surge hydrograph and sfincs event_end config blocks."""
    slow, short = (synthetic_surge(s, hg) for s in (SLOW_SURGE_HR, SHORT_SURGE_HR))
    windows = [
        surge_event_window(ds, RP_YR, float(hg["window_hr"]), event_end, 1.0)
        for ds in (slow, short)
    ]
    fig, axes = plt.subplots(3, 1, figsize=figure_size(190.0), layout="constrained")
    window_panel(axes[0], slow, *windows[0], hg, event_end)
    window_panel(axes[1], short, *windows[1], hg, event_end)
    timeline_panel(axes[2], slow, *windows[0], hg)
    axes[0].text(
        0,
        1.42,
        "slow surge: the time above the protection level sets the end",
        ha="center",
        va="bottom",
    )
    axes[1].text(
        0,
        1.42,
        "short surge: the minimum sets the end",
        ha="center",
        va="bottom",
    )
    axes[0].annotate(
        "envelope\n(high water + surge)", (-150, 0.6), color=ENVELOPE, fontsize=7
    )
    axes[0].annotate("storm tide", (-118, -0.2), color=SEA, fontsize=7)
    axes[1].text(
        0,
        -0.56,
        f"minimum -{float(hg['window_hr']):g} / +{float(event_end['min_after_peak_hr']):g} h",
        ha="center",
        fontsize=7,
        color=CONTEXT,
    )
    panel_letters(axes)
    return fig, windows


def main() -> int:
    script_parser(__doc__).parse_args()
    apply_style()
    cfg = yaml.safe_load(
        (REPO_ROOT / "config" / "config.yml").read_text(encoding="utf-8")
    )
    hg = cfg["boundary_forcings"]["surge"]["hydrograph"]
    event_end = cfg["sfincs"]["boundary_setup"]["event_end"]
    fig, _ = draw(hg, event_end)
    path = analysis_path(None, __file__, "schematic.png")
    save_figure(fig, path)
    plt.close(fig)
    write_caption(
        path,
        "A coast-only run ends a fixed time after the surge falls below the coastal protection "
        "level for good, and lasts at least a minimum time either side of the peak.\n"
        "(a) Slow surge. Solid blue: storm tide (average tide + surge) at the sea boundary. Dashed "
        "orange-red: its envelope, tidal high water + surge. Dotted grey: coastal protection level; "
        "all above the calm sea level without sea-level rise. Before the peak the event starts where "
        f"the envelope first rises above the protection level, at least window_hr ({hg['window_hr']:g} h, "
        "or the basin's window_overrides_hr) before the peak. After the peak it ends "
        f"after_protection_hr ({event_end['after_protection_hr']:g} h, upper bracket) past the hour from "
        "which the envelope stays below the protection level at every station, at least "
        f"min_after_peak_hr ({event_end['min_after_peak_hr']:g} h); rounded up to the forcing step. Grey "
        "band: minimum window.\n"
        "(b) Short surge, same symbols: the envelope falls below the protection level so early that "
        "the minimum sets the end; an event that never reaches it gets the minimum too. No limb "
        f"exceeds max_after_peak_hr ({event_end['max_after_peak_hr']:g} h) after the peak or "
        f"max_window_hr ({hg['max_window_hr']:g} h), the length of the surge shapes, before it.\n"
        "(c) Boundary of the run in (a): run length = ramp_hr + before + after + surge travel time, "
        "rounded up to the forcing step. The boundary ramps (half-cosine) from calm to the first value "
        "of the cut hydrograph (dot); the surge travel time is the time of the surge peak from the "
        "boundary to the main river mouth.\n"
        "The surge, levels and travel time are synthetic; window, tail, minimum, maximum and ramp are "
        "the config.yml values. Functions: src.surge.surge_event_window, src.sfincs_run.event_timeline, "
        "src.surge.build_design_surge_matrix.",
    )
    print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
