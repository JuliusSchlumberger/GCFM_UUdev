"""Water-level boundary where a river leaves the model inland, its level from a GVF rating curve.

Rule 11 fits the rating (exit_rating); add_exit_levels writes it into a run's
sfincs.bnd/.bzs from that run's own discharge forcing.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

# Written next to sfincs.bnd: which bnd points are river exits (bnd_index, reach_id).
RIVER_EXIT_FILE = "sfincs_river_exit.csv"
# Each exit is written as two bnd points this far apart: SFINCS blends a mask-2 cell's
# two nearest bnd points by distance (sfincs_boundaries.f90), so the pair gives the
# exit cells the exit level unblended.
EXIT_PAIR_OFFSET_M = 1.0
RATING_COLUMNS = [
    "reach_id",
    "node",
    "x",
    "y",
    "bed_m",
    "level_mean_m",
    "level_design_m",
    "q_in_mean_m3s",
    "q_in_design_m3s",
    "radius_m",
]


def exit_cells(cx, cy, mask, points_xy, radius_m: float) -> np.ndarray:
    """Return a flag per cell: mask-2 cells within radius_m of any exit point."""
    cx, cy, mask = np.asarray(cx), np.asarray(cy), np.asarray(mask)
    out = np.zeros(cx.size, bool)
    if len(points_xy):
        d, _ = cKDTree(np.asarray(points_xy, float)).query(np.c_[cx, cy])
        out = (mask == 2) & (d <= radius_m)
    return out


def exit_rating(
    net,
    bed_m,
    level_mean_m,
    level_design_m,
    q_in_mean_m3s: float,
    q_in_design_m3s: float,
    exit_reach,
    exit_points,
    cell_x,
    cell_y,
    is_exit_cell,
) -> pd.DataFrame:
    """Return one rating row per reach exit: its edge node's GVF level at two inflows.

    exit_points: where each exit_reach leaves the mesh, in the mesh CRS; x, y is the
    centre of the exit cell (is_exit_cell) nearest it, radius_m the distance to the
    farthest exit cell closer to this exit than to any other. level_mean_m / level_design_m:
    GVF levels (m +MSL) per node at the network's mean and design discharge, whose
    summed inflows are q_in_mean_m3s / q_in_design_m3s. Raises ValueError when an exit
    has no exit cell, its reach is not in the network, a level is not above the bed,
    or the design level or inflow is not above the mean one.
    """
    rows = []
    cells = np.flatnonzero(np.asarray(is_exit_cell))
    if len(exit_reach) and not cells.size:
        raise ValueError("exit_rating: no exit cell in the mesh")
    if len(exit_reach) and not q_in_design_m3s > q_in_mean_m3s > 0:
        raise ValueError(
            f"exit_rating: design inflow {q_in_design_m3s:g} m3/s must exceed the mean inflow "
            f"{q_in_mean_m3s:g} m3/s > 0"
        )
    node_x, node_y = np.asarray(net.node_x, float), np.asarray(net.node_y, float)
    cell_x, cell_y = np.asarray(cell_x, float), np.asarray(cell_y, float)
    exit_points = list(exit_points)
    owner = (
        cKDTree([(pt.x, pt.y) for pt in exit_points]).query(
            np.c_[cell_x[cells], cell_y[cells]]
        )[1]
        if cells.size and exit_points
        else np.array([], int)
    )
    for i_exit, (reach, point) in enumerate(zip(exit_reach, exit_points)):
        if reach not in net.reach_nodes:
            raise ValueError(f"exit_rating: exit reach {reach} is not in the network")
        ids = np.asarray(net.reach_nodes[reach], int)
        node = int(
            ids[np.argmin(np.hypot(node_x[ids] - point.x, node_y[ids] - point.y))]
        )
        own = cells[owner == i_exit]
        if not own.size:
            raise ValueError(
                f"exit_rating: exit of reach {reach} has no exit cell nearest to it"
            )
        dist = np.hypot(cell_x[own] - point.x, cell_y[own] - point.y)
        c = own[np.argmin(dist)]
        bed, lm, ld = (
            float(bed_m[node]),
            float(level_mean_m[node]),
            float(level_design_m[node]),
        )
        if not ld > lm > bed:
            raise ValueError(
                f"exit_rating: reach {reach} node {node} needs design level {ld:+.2f} m > mean "
                f"level {lm:+.2f} m > bed {bed:+.2f} m"
            )
        rows.append(
            {
                "reach_id": reach,
                "node": node,
                "x": float(cell_x[c]),
                "y": float(cell_y[c]),
                "bed_m": bed,
                "level_mean_m": lm,
                "level_design_m": ld,
                "q_in_mean_m3s": float(q_in_mean_m3s),
                "q_in_design_m3s": float(q_in_design_m3s),
                "radius_m": float(dist.max()) + EXIT_PAIR_OFFSET_M,
            }
        )
    return pd.DataFrame(rows, columns=RATING_COLUMNS)


def exit_level_m(rating: pd.DataFrame, q_in_m3s) -> np.ndarray:
    """Return exit levels (m +MSL), shape (len(q_in_m3s), len(rating)), for summed inflows.

    Depth above bed_m is a power law in the summed inflow through both rating points,
    depth = d_mean (q / q_mean) ** b with b = ln(d_design / d_mean) / ln(q_design / q_mean),
    extrapolated outside them. Assumes the exit keeps the share of the inflow it has in
    the GVF and ignores the travel time from the inflow to the exit.
    """
    q = np.maximum(np.asarray(q_in_m3s, float), 0.0)[:, None]
    bed = rating["bed_m"].to_numpy()
    d_mean = rating["level_mean_m"].to_numpy() - bed
    d_design = rating["level_design_m"].to_numpy() - bed
    q_mean, q_design = (
        rating["q_in_mean_m3s"].to_numpy(),
        rating["q_in_design_m3s"].to_numpy(),
    )
    b = np.log(d_design / d_mean) / np.log(q_design / q_mean)
    return bed + d_mean * (q / q_mean) ** b


def _mesh_cells(qtr_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with xr.open_dataset(qtr_path) as g:
        fn = g["mesh2d_face_nodes"].values
        fn = np.where(np.isfinite(fn), fn, fn[:, :1]).astype(int)
        fn -= fn.min()
        nx, ny = g["mesh2d_node_x"].values[fn], g["mesh2d_node_y"].values[fn]
        mask = g["mask"].values
    return 0.5 * (nx.max(1) + nx.min(1)), 0.5 * (ny.max(1) + ny.min(1)), mask


def check_exit_isolation(cx, cy, mask, bnd_xy, is_exit_point) -> None:
    """Raise ValueError unless each mask-2 cell's two nearest bnd points are all exit or all sea.

    SFINCS gives a mask-2 cell the distance-weighted level of its two nearest bnd
    points: a sea cell next to an exit point would take part of the river level.
    """
    cells = np.flatnonzero(np.asarray(mask) == 2)
    is_exit_point = np.asarray(is_exit_point, bool)
    if not cells.size or len(bnd_xy) < 2:
        return
    _, k = cKDTree(np.asarray(bnd_xy, float)).query(np.c_[cx[cells], cy[cells]], k=2)
    mixed = is_exit_point[k[:, 0]] != is_exit_point[k[:, 1]]
    if mixed.any():
        raise ValueError(
            f"{int(mixed.sum())} water-level boundary cell(s) blend a river exit with a sea point, "
            f"first at ({cx[cells[mixed][0]]:.0f}, {cy[cells[mixed][0]]:.0f}): the exit lies too close to the sea boundary"
        )
    if is_exit_point.any() and not is_exit_point[k[:, 0]].any():
        raise ValueError(
            "no water-level boundary cell takes a river exit point as its nearest"
        )


def add_exit_levels(
    root: str | Path,
    rating: pd.DataFrame,
    qtr_path: str | Path,
    bnd_file: str = "sfincs.bnd",
    bzs_file: str = "sfincs.bzs",
    dis_file: str = "sfincs.dis",
) -> None:
    """Append rating's exit levels to root's bnd/bzs files and write RIVER_EXIT_FILE.

    The level series uses the summed discharge of root's dis file at each bzs time
    (seconds since tref in both). Existing bnd points within an exit's radius_m (sea
    points hydromt placed on the exit cells) are dropped with their level column.
    qtr_path: the run's quadtree mesh, for check_exit_isolation. No-op for an empty
    rating.
    """
    if rating.empty:
        return
    root = Path(root)
    bnd = np.loadtxt(root / bnd_file, ndmin=2)[:, :2]
    bzs = np.loadtxt(root / bzs_file, ndmin=2)
    dis = np.loadtxt(root / dis_file, ndmin=2)
    if bzs.shape[1] - 1 != len(bnd):
        raise ValueError(
            f"{root / bzs_file}: {bzs.shape[1] - 1} level column(s) for {len(bnd)} bnd point(s)"
        )
    xy = rating[["x", "y"]].to_numpy()
    d_exit, k_exit = cKDTree(xy).query(bnd)
    keep = d_exit > rating["radius_m"].to_numpy()[k_exit]
    if not keep.any():
        raise ValueError(
            f"{root / bnd_file}: every bnd point lies on a river exit, none on the sea"
        )
    bnd, bzs = bnd[keep], bzs[:, np.r_[True, keep]]
    if len(bnd) == 1:
        # A lone sea point would be every sea cell's nearest and the exit its second.
        bnd = np.vstack([bnd, bnd + [EXIT_PAIR_OFFSET_M, 0.0]])
        bzs = np.c_[bzs, bzs[:, 1]]
    q_in = np.interp(bzs[:, 0], dis[:, 0], dis[:, 1:].sum(axis=1))
    level = np.repeat(exit_level_m(rating, q_in), 2, axis=1)
    pair = np.repeat(xy, 2, axis=0)
    pair[1::2, 0] += EXIT_PAIR_OFFSET_M
    bnd_all = np.vstack([bnd, pair])
    is_exit = np.r_[np.zeros(len(bnd), bool), np.ones(len(pair), bool)]
    check_exit_isolation(*_mesh_cells(Path(qtr_path)), bnd_all, is_exit)
    np.savetxt(root / bnd_file, bnd_all, fmt="%.1f")
    np.savetxt(
        root / bzs_file,
        np.c_[bzs, level],
        fmt=["%.1f"] + ["%.3f"] * (bzs.shape[1] - 1 + level.shape[1]),
    )
    pd.DataFrame(
        {
            "bnd_index": np.arange(len(bnd), len(bnd_all)),
            "reach_id": np.repeat(rating["reach_id"].to_numpy(), 2),
        }
    ).to_csv(root / RIVER_EXIT_FILE, index=False)


def river_exit_bnd_indices(run_dir: str | Path) -> np.ndarray:
    """Return the 0-based bnd indices of run_dir's river exit points (none without RIVER_EXIT_FILE)."""
    path = Path(run_dir) / RIVER_EXIT_FILE
    if not path.is_file():
        return np.array([], int)
    return pd.read_csv(path)["bnd_index"].to_numpy(int)


def sea_bnd_indices(run_dir: str | Path, n_points: int) -> np.ndarray:
    """Return the 0-based indices of run_dir's n_points bnd points that are open sea, not river exits."""
    return np.setdiff1d(np.arange(n_points), river_exit_bnd_indices(run_dir))


def sea_boundary_cells(
    run_dir: str | Path, cx, cy, mask, bnd_file: str = "sfincs.bnd"
) -> np.ndarray:
    """Return a flag per cell: mask-2 cells whose nearest bnd point of run_dir is open sea.

    SFINCS gives a mask-2 cell the level of its nearest bnd points, so a cell
    nearest to a river exit point is that exit's boundary, not the sea's.
    """
    cx, cy = np.asarray(cx, float), np.asarray(cy, float)
    out = np.asarray(mask) == 2
    exits = river_exit_bnd_indices(run_dir)
    if exits.size and out.any():
        bnd = np.loadtxt(Path(run_dir) / bnd_file, ndmin=2)[:, :2]
        _, nearest = cKDTree(bnd).query(np.c_[cx[out], cy[out]])
        out[np.flatnonzero(out)[np.isin(nearest, exits)]] = False
    return out


def read_sea_bzs(run_dir: str | Path, bzs_file: str = "sfincs.bzs") -> np.ndarray:
    """Return run_dir's bzs table, time (s) column first, with the river exit columns left out."""
    path = Path(run_dir) / bzs_file
    if not path.is_file():
        raise FileNotFoundError(f"{path} not found: the run has no water-level forcing")
    data = np.loadtxt(path, ndmin=2)
    return data[:, np.r_[0, 1 + sea_bnd_indices(run_dir, data.shape[1] - 1)]]


def read_sea_bnd(run_dir: str | Path, bnd_file: str = "sfincs.bnd") -> np.ndarray:
    """Return run_dir's open-sea bnd points (x, y), river exit points left out."""
    xy = np.loadtxt(Path(run_dir) / bnd_file, ndmin=2)
    return xy[sea_bnd_indices(run_dir, len(xy))]


def max_sea_level_m(run_dir: str | Path, bzs_file: str = "sfincs.bzs") -> float:
    """Return the highest open-sea boundary level (m) of run_dir's bzs file, river exits left out."""
    return float(read_sea_bzs(run_dir, bzs_file)[:, 1:].max())
