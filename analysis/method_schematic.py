"""Draw the conceptual figure of the home elevation and retreat methods on a toy delta.

Run:
    python analysis/method_schematic.py

Columns = no action and each measure, rows = a lower and a higher sea level. Ground
heights, water levels and cities are made up; the rules are the pipeline's own
(post method): a raised urban cell is dry if depth - raise <= HMIN, and retreat moves
the deepest flooded urban cells to land dry at the same sea level, as many as fit
(src.adaptation_method_post.retreat_room). Percentages are illustrative.

Writes figs/method_schematic.png.
"""

import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _common import REPO_ROOT
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

sys.path.insert(0, str(REPO_ROOT / "workflow"))
from src.adaptation_method_post import retreat_room

# ── settings ──
WATER_LEVELS = {"Lower sea level": 0.88, "Higher sea level": 3.2}  # m, toy datum
DENSIFICATION = 0.2  # as config/adaptation_strategies.yml
HMIN = 0.05  # m
COLUMNS = [  # title, rule, home raise [m] or retreat destination
    ("No action", "Flooded urban area\nis exposed", 0.0),
    (
        "Home elevation +0.5 m",
        "All homes raised 0.5 m;\ndeeper water still floods",
        0.5,
    ),
    ("Home elevation +2 m", "All homes raised 2 m;\ndeeper water still floods", 2.0),
    (
        "Retreat to safer urban",
        "Flooded homes move into dry\ncity areas, until these are full",
        "urban",
    ),
    (
        "Retreat to safer land",
        "Flooded homes move to any dry\nland, until it is full",
        "delta",
    ),
    ("Retreat out of delta", "All flooded homes leave;\nno space limit", "outside"),
]
W, H, SUB = 44, 40, 10  # delta width and height [grid cells], sub-cells per cell
CITY, EXPOSED, SAFE = "#f4a77f", "#c62828", "#2e9e5b"
ROOM, WATER, RIVER, GRID = "#a77fd0", "#c3cbf5", "#00aeef", "#d9d9d9"
RIVERS = [  # x and y control points
    ([22, 18.5, 16, 17, 24], [40, 28, 16, 9, 0]),
    ([16, 8, 6.5, 9], [13.5, 9.5, 6, 0]),
    ([17.6, 26, 34.5, 36.5], [25, 17.5, 9, 0]),
    ([18.3, 26.5], [28, 31.5]),
]


def toy_delta():
    """Return x, y, land mask, urban mask and ground height [m] of the toy delta."""
    x, y = np.meshgrid(
        (np.arange(W * SUB) + 0.5) / SUB, (np.arange(H * SUB) + 0.5) / SUB
    )
    land = np.abs(x - W / 2) < W / 2 * (1 - y / H)
    bumps = 0.24 * np.sin(x / 4.3 + 0.6) + 0.16 * np.cos(x / 2.7 + y / 5)
    z = 1.6 * (0.075 * y + bumps * np.clip(y / 8, 0, 1))  # flat at the coast

    def city(cx, cy, a, b, lobe):
        t = np.arctan2(y - cy, x - cx)
        r = np.hypot((x - cx) / a, (y - cy) / b)
        return r < 1 + 0.1 * np.cos(3 * t + lobe)

    urban = (
        city(12, 5.6, 4, 4.3, 1)
        | city(31, 4.6, 4.8, 2.9, 0)
        | city(20.8, 19.5, 2.3, 4.4, 2)
    )
    return x, y, land, urban & land, z


def measure_state(i, depth, land, urban):
    """Return masks (exposed, safe, moved, room) and moved / flooded / room areas of column i."""
    wet = land & (depth > HMIN)
    none = np.zeros_like(land)
    measure = COLUMNS[i][2]
    if not isinstance(measure, str):
        exposed = urban & (depth - measure > HMIN)
        return exposed, urban & wet & ~exposed, none, none, None
    other = land & ~urban
    cell = 1 / SUB**2
    areas = retreat_room(wet, urban, other, measure, DENSIFICATION, cell)
    idx = np.flatnonzero(urban & wet)
    n = int(areas["moved_km2"] / cell + 1e-9)
    moved = none.copy()
    moved.flat[idx[np.argsort(-depth.ravel()[idx], kind="stable")[:n]]] = True
    room = {"urban": urban & ~wet, "delta": land & ~wet, "outside": none}[measure]
    return urban & wet & ~moved, none, moved, room, areas


def draw_panel(ax, x, y, land, urban, depth, i):
    """Draw one delta and return the reduction in exposed urban area [%]."""
    triangle = Polygon([(0, 0), (W / 2, H), (W, 0)], fc="white", ec="none", zorder=0)
    ax.add_patch(triangle)
    exposed, safe, moved, room, areas = measure_state(i, depth, land, urban)

    def fill(mask, colour, z, **kw):
        if mask.any():
            cs = ax.contourf(
                x, y, mask.astype(float), [0.5, 1.5], colors=[colour], zorder=z, **kw
            )
            cs.set_clip_path(triangle)

    for v in np.arange(0, W + 1, 1.5):
        ax.plot([v, v], [0, H], color=GRID, lw=0.5, zorder=1, clip_path=triangle)
    for v in np.arange(0, H + 1, 1.5):
        ax.plot([0, W], [v, v], color=GRID, lw=0.5, zorder=1, clip_path=triangle)
    fill(depth > HMIN, WATER, 2, alpha=0.75)
    fill(urban & ~moved, CITY, 3)
    fill(safe, SAFE, 4)
    fill(exposed, EXPOSED, 4)
    fill(room & ~urban, ROOM, 2.5, alpha=0.4)  # under the cities and rivers
    fill(room & urban, ROOM, 5)
    if moved.any():
        fill(moved, "white", 4)
        ax.contour(
            x,
            y,
            moved.astype(float),
            [0.5],
            colors="0.35",
            linewidths=1,
            linestyles="--",
            zorder=6,
        )
    for rx, ry in RIVERS:
        t, tt = np.linspace(0, 1, len(rx)), np.linspace(0, 1, 80)
        k = min(3, len(rx) - 1)
        ax.plot(
            np.polyval(np.polyfit(t, rx, k), tt),
            np.polyval(np.polyfit(t, ry, k), tt),
            color=RIVER,
            lw=1.5,
            zorder=3.5,
        )
    ax.add_patch(
        Polygon([(0, 0), (W / 2, H), (W, 0)], fc="none", ec="k", lw=1.8, zorder=8)
    )
    for v in np.arange(1, W, 2.7):
        ax.plot([v, v + 1.1], [-1, -2.8], color="#0070c0", lw=1.2)

    # arrows: from each coastal city's moved part to the destination
    ends = {
        "urban": [(19.5, 22.5), (22.5, 21)],
        "delta": [(20, 31), (25, 30)],
        "outside": [(-1, 22), (45, 22)],
    }
    for side, end in zip((x < W / 2, x >= W / 2), ends.get(COLUMNS[i][2], [])):
        part = moved & side & (y < 12)
        if part.sum() > 100:
            ax.annotate(
                "",
                end,
                (x[part].mean(), y[part].mean()),
                zorder=9,
                arrowprops=dict(
                    arrowstyle="-|>",
                    lw=1.6,
                    color="0.15",
                    connectionstyle="arc3,rad=0.12",
                ),
            )
    base = (urban & (depth > HMIN)).sum()
    return 100 * (base - exposed.sum()) / base, areas


def main():
    """Draw the panels, titles and legend."""
    from src.plots import save_figure  # GIS imports

    x, y, land, urban, z = toy_delta()
    fig, axs = plt.subplots(2, len(COLUMNS), figsize=(19, 7.6))
    for r, (row, level) in enumerate(WATER_LEVELS.items()):
        for i, (title, rule, _) in enumerate(COLUMNS):
            ax = axs[r, i]
            pct, areas = draw_panel(ax, x, y, land, urban, level - z, i)
            print(row, "|", title, f"{pct:.0f}%", areas)
            ax.set(xlim=(-3, W + 3), ylim=(-3, H + 1), aspect="equal")
            ax.axis("off")
            if i:
                ax.text(
                    W / 2,
                    -4,
                    f"{pct:.0f}% less exposed",
                    ha="center",
                    va="top",
                    fontsize=11,
                )
            if r == 0:
                ax.text(
                    W / 2,
                    H + 11,
                    title,
                    ha="center",
                    va="bottom",
                    fontsize=12.5,
                    fontweight="bold",
                )
                ax.text(
                    W / 2,
                    H + 10,
                    rule,
                    ha="center",
                    va="top",
                    fontsize=9.5,
                    color="0.3",
                )
        axs[r, 0].text(
            -5,
            H / 2,
            row,
            rotation=90,
            ha="center",
            va="center",
            fontsize=12.5,
            fontweight="bold",
        )
    handles = [
        Patch(fc=CITY, label="Urban, dry"),
        Patch(fc=EXPOSED, label="Urban, flooded (exposed)"),
        Patch(fc=SAFE, label="Flooded, but raised home stays dry"),
        Patch(fc="white", ec="0.35", ls="--", label="Homes moved away"),
        Patch(fc=ROOM, label="Dry city area taking in homes"),
        Patch(fc=ROOM, alpha=0.4, label="Dry land taking in homes"),
        Patch(fc=WATER, alpha=0.75, label="Flood"),
        Line2D([], [], color=RIVER, lw=1.5, label="River"),
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=8,
        frameon=False,
        fontsize=9.5,
        columnspacing=1.2,
    )
    fig.subplots_adjust(
        left=0.03, right=0.995, top=0.86, bottom=0.1, wspace=0.02, hspace=0.12
    )
    out = REPO_ROOT / "figs" / "method_schematic.png"
    save_figure(fig, out, dpi=200, bbox_inches="tight")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
