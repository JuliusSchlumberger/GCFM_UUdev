"""End the river network at the open sea: cut it in wide sea, extend mouths short of it (rule 08)."""

from __future__ import annotations

import logging
from collections import deque
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from affine import Affine
from rasterio.warp import Resampling, reproject, transform_bounds
from scipy import ndimage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from shapely.geometry import LineString
from shapely.ops import substring
from src.gvf_target import orient_downstream
from src.landuse import LANDUSE_SEA_CODE, OCEAN_WETLAND_CLASSES, WORLDCOVER_WATER
from src.river_network import build_downstream_adjacency, normalize_reach_id

log = logging.getLogger(__name__)


def open_sea_grid(
    landuse_source_path: str | Path, crs, cell_m: float
) -> tuple[np.ndarray, np.ndarray, Affine]:
    """Return (land use, open-sea mask, transform) on a ``cell_m`` grid in ``crs``.

    Land use resampled by mode; open sea: land-use 200 (src.landuse),
    8-connected to the grid edge.
    """
    with rasterio.open(landuse_source_path) as src:
        left, bottom, right, top = transform_bounds(src.crs, crs, *src.bounds)
        width, height = (
            max(1, int(np.ceil((right - left) / cell_m))),
            max(1, int(np.ceil((top - bottom) / cell_m))),
        )
        transform = Affine(cell_m, 0.0, left, 0.0, -cell_m, top)
        landuse = np.zeros((height, width), dtype=np.uint8)
        reproject(
            rasterio.band(src, 1),
            landuse,
            dst_transform=transform,
            dst_crs=crs,
            resampling=Resampling.mode,
        )
    labels, _ = ndimage.label(landuse == LANDUSE_SEA_CODE, structure=np.ones((3, 3)))
    edge = np.unique(np.r_[labels[0], labels[-1], labels[:, 0], labels[:, -1]])
    return landuse, np.isin(labels, edge[edge > 0]), transform


def open_sea_width_m(sea: np.ndarray, cell_m: float) -> np.ndarray:
    """Return the local width (m) of the open sea ``sea`` (src.open_sea.open_sea_grid), 0 off it.

    Width = 2 x distance to the nearest cell that is not open sea; beyond the
    grid edge counts as sea where the sea touches it, so the open ocean is not
    narrowed at the border.
    """
    padded = np.pad(sea, 1, mode="edge")
    dist = ndimage.distance_transform_edt(padded)[1:-1, 1:-1]
    return (2.0 * cell_m * dist).astype(np.float32)


def _first_wide_run(wide: np.ndarray, step_m: float, persist_m: float) -> float | None:
    need = max(1, int(round(persist_m / step_m)))
    run = 0
    for i, flag in enumerate(wide):
        run = run + 1 if flag else 0
        if run >= need:
            return (i - run + 1) * step_m
    return None


def stop_at_open_sea(
    rivers_m: gpd.GeoDataFrame,
    sea_width_m: np.ndarray,
    transform: Affine,
    seeds: set[str],
    *,
    min_width_m: float,
    persist_m: float,
    stub_m: float,
    step_m: float,
) -> tuple[gpd.GeoDataFrame, dict[str, str]]:
    """Cut every flow path where it enters open sea wider than ``min_width_m``.

    rivers_m: network in the CRS of ``sea_width_m`` (metres). Along each reach,
    sampled every ``step_m`` downstream, a flow path enters wide sea at the
    first point from which it runs ``persist_m`` through sea at least
    ``min_width_m`` wide. The reach keeps ``stub_m`` beyond that point, as
    SWORD's mouth reaches run past the coastline, or all of itself when it ends
    within that; reaches that no seed reaches any more without passing such a
    point leave the network. Narrow sea (a tidal channel the sea class runs up)
    does not cut.

    Returns the network (trimmed reaches with shortened lines and
    ``reach_length``) and {reach: "open sea" (dropped) or "open sea, trimmed"}.
    """
    down = build_downstream_adjacency(rivers_m)
    oriented, flipped = orient_downstream(rivers_m, down)
    flipped = {normalize_reach_id(r) for r in flipped}
    ids = oriented["reach_id"].map(normalize_reach_id).tolist()
    lines = dict(zip(ids, oriented.geometry))
    height, width = sea_width_m.shape

    cut: dict[str, float | None] = {}
    for r, line in lines.items():
        s = np.arange(0.0, line.length + 1e-9, step_m)
        pts = [line.interpolate(v) for v in s]
        rows, cols = rasterio.transform.rowcol(
            transform, [p.x for p in pts], [p.y for p in pts]
        )
        rows, cols = np.asarray(rows), np.asarray(cols)
        inside = (rows >= 0) & (rows < height) & (cols >= 0) & (cols < width)
        sampled = np.zeros(len(pts), dtype=np.float32)
        sampled[inside] = sea_width_m[rows[inside], cols[inside]]
        cut[r] = _first_wide_run(sampled >= min_width_m, step_m, persist_m)

    active = {r: r in seeds for r in ids}
    queue = deque(r for r in ids if active[r])
    passed: set[str] = set()
    while queue:
        r = queue.popleft()
        if r in passed or cut[r] is not None:
            continue
        passed.add(r)
        for d in down.get(r, []):
            if not active[d]:
                active[d] = True
                queue.append(d)

    edits = {r: "open sea" for r in ids if not active[r]}
    out = rivers_m[~rivers_m["reach_id"].map(normalize_reach_id).isin(edits)].copy()
    trimmed = []
    for idx, r in zip(out.index, out["reach_id"].map(normalize_reach_id)):
        line = lines[r]
        if cut[r] is None or cut[r] + stub_m >= line.length:
            continue
        new = substring(line, 0.0, cut[r] + stub_m)
        removed_m = line.length - new.length
        out.at[idx, "geometry"] = new.reverse() if r in flipped else new
        if "reach_length" in out.columns:
            out.at[idx, "reach_length"] = float(out.at[idx, "reach_length"]) - removed_m
        edits[r] = "open sea, trimmed"
        trimmed.append(f"{r} (-{removed_m / 1e3:.1f} km)")
    dropped = sorted(r for r, e in edits.items() if e == "open sea")
    log.info(
        f"Open sea (wider than {min_width_m:g} m over {persist_m:g} m): "
        f"{len(trimmed)} reach(es) end there, kept {stub_m:g} m into it: {trimmed}; "
        f"{len(dropped)} reach(es) beyond it dropped: {dropped}"
    )
    return out, edits


# Step cost per metre through a cell: water and sea at the length itself, so the
# extension follows the channel to the sea; wetland and dry land cost more, so
# it crosses them only where no water path of comparable length exists.
MOUTH_PATH_COST = {"water": 1.0, "wetland": 3.0, "land": 10.0}
_WATER_CLASSES = (WORLDCOVER_WATER, LANDUSE_SEA_CODE)
_WETLAND_CLASSES = tuple(c for c in OCEAN_WETLAND_CLASSES if c not in _WATER_CLASSES)


def _cell_cost(landuse: np.ndarray) -> np.ndarray:
    cost = np.full(landuse.shape, MOUTH_PATH_COST["land"])
    cost[np.isin(landuse, _WETLAND_CLASSES)] = MOUTH_PATH_COST["wetland"]
    cost[np.isin(landuse, _WATER_CLASSES)] = MOUTH_PATH_COST["water"]
    return cost


def _path_to_sea(
    cost: np.ndarray,
    sea: np.ndarray,
    start: tuple[int, int],
    cell_m: float,
    max_m: float,
) -> list[tuple[int, int]] | None:
    """Least-cost 8-connected cell path from ``start`` to open sea, at most ``max_m`` long."""
    radius = int(np.ceil(max_m / cell_m))
    r0, c0 = max(start[0] - radius, 0), max(start[1] - radius, 0)
    r1 = min(start[0] + radius + 1, cost.shape[0])
    c1 = min(start[1] + radius + 1, cost.shape[1])
    win_cost, win_sea = cost[r0:r1, c0:c1], sea[r0:r1, c0:c1]
    h, w = win_cost.shape
    idx = np.arange(h * w).reshape(h, w)
    rows, cols, weights = [], [], []
    for dr, dc in ((0, 1), (1, 0), (1, 1), (1, -1)):
        a = idx[: h - dr, max(-dc, 0) : w - max(dc, 0)]
        b = idx[dr:, max(dc, 0) : w - max(-dc, 0)]
        step = cell_m * np.hypot(dr, dc)
        wgt = 0.5 * step * (win_cost.ravel()[a.ravel()] + win_cost.ravel()[b.ravel()])
        rows += [a.ravel(), b.ravel()]
        cols += [b.ravel(), a.ravel()]
        weights += [wgt, wgt]
    graph = csr_matrix(
        (np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
        shape=(h * w, h * w),
    )
    src = idx[start[0] - r0, start[1] - c0]
    dist, pred = dijkstra(
        graph,
        indices=src,
        return_predecessors=True,
        limit=max_m * MOUTH_PATH_COST["land"],
    )
    targets = np.flatnonzero(win_sea.ravel() & np.isfinite(dist))
    for t in targets[np.argsort(dist[targets], kind="stable")]:
        path = [int(t)]
        while path[-1] != src:
            path.append(int(pred[path[-1]]))
        cells = [(p // w + r0, p % w + c0) for p in reversed(path)]
        length = cell_m * sum(
            np.hypot(a[0] - b[0], a[1] - b[1]) for a, b in zip(cells, cells[1:])
        )
        if length <= max_m:
            return cells
    return None


def extend_mouths_to_open_sea(
    rivers_m: gpd.GeoDataFrame,
    landuse: np.ndarray,
    sea: np.ndarray,
    transform: Affine,
    *,
    max_m: float,
) -> tuple[gpd.GeoDataFrame, dict[str, str]]:
    """Extend every mouth reach that ends off the open sea to the nearest open-sea cell.

    rivers_m: network in the CRS of the grids (metres); landuse, sea: from
    :func:`open_sea_grid`. A mouth is a reach with no downstream reach; it ends
    off the open sea where its last vertex lies outside ``sea``. The extension
    follows the least-cost cell path (``MOUTH_PATH_COST``: water, then wetland,
    then dry land) to the first open-sea cell, no longer than ``max_m``; the
    reach keeps its width and discharge over it. A mouth with no such path
    keeps its line and is reported. Adds ``mouth_extension_m`` (0 elsewhere).

    Returns the network and {reach: "extended to open sea" or "off open sea"}.
    """
    cell_m = abs(transform.a)
    down = build_downstream_adjacency(rivers_m)
    oriented, flipped = orient_downstream(rivers_m, down)
    flipped = {normalize_reach_id(r) for r in flipped}
    lines = dict(zip(oriented["reach_id"].map(normalize_reach_id), oriented.geometry))
    cost = _cell_cost(landuse)
    out = rivers_m.copy()
    out["mouth_extension_m"] = 0.0
    edits: dict[str, str] = {}
    extended, stranded = [], []
    for idx, r in zip(out.index, out["reach_id"].map(normalize_reach_id)):
        if down.get(r):
            continue
        line = lines[r]
        x_end, y_end = line.coords[-1][:2]
        row, col = rasterio.transform.rowcol(transform, x_end, y_end)
        if not (0 <= row < sea.shape[0] and 0 <= col < sea.shape[1]) or sea[row, col]:
            continue
        cells = _path_to_sea(cost, sea, (int(row), int(col)), cell_m, max_m)
        if cells is None:
            edits[r] = "off open sea"
            stranded.append(r)
            continue
        xs, ys = rasterio.transform.xy(
            transform, [c[0] for c in cells[1:]], [c[1] for c in cells[1:]]
        )
        tail = LineString([(x_end, y_end), *zip(xs, ys)]).simplify(0.5 * cell_m)
        new = LineString([c[:2] for c in line.coords] + list(tail.coords)[1:])
        added_m = new.length - line.length
        out.at[idx, "geometry"] = new.reverse() if r in flipped else new
        if "reach_length" in out.columns:
            out.at[idx, "reach_length"] = float(out.at[idx, "reach_length"]) + added_m
        out.at[idx, "mouth_extension_m"] = added_m
        edits[r] = "extended to open sea"
        extended.append(f"{r} (+{added_m / 1e3:.1f} km)")
    log.info(
        f"Mouths off the open sea: {len(extended)} extended to it (at most {max_m / 1e3:g} km): "
        f"{extended}"
    )
    if stranded:
        log.warning(
            f"Mouth reach(es) {stranded} end off the open sea with no path to it within "
            f"{max_m / 1e3:g} km; they keep their line"
        )
    return out, edits
