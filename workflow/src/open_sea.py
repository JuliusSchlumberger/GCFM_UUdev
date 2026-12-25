"""End the river network where it enters wide open sea (rule clean_river_network)."""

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
from shapely.ops import substring
from src.gvf_target import orient_downstream
from src.landuse import LANDUSE_SEA_CODE
from src.river_network import build_downstream_adjacency, normalize_reach_id

log = logging.getLogger(__name__)


def open_sea_width_m(
    landuse_source_path: str | Path, crs, cell_m: float
) -> tuple[np.ndarray, Affine]:
    """Return the local width (m) of open sea on a ``cell_m`` grid in ``crs``, 0 off the sea.

    Open sea: land-use 200 (src.landuse), resampled by mode, 8-connected to the
    grid edge. Width = 2 x distance to the nearest cell that is not open sea;
    beyond the grid edge counts as sea where the sea touches it, so the open
    ocean is not narrowed at the border.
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
    sea = np.isin(labels, edge[edge > 0])
    padded = np.pad(sea, 1, mode="edge")
    dist = ndimage.distance_transform_edt(padded)[1:-1, 1:-1]
    return (2.0 * cell_m * dist).astype(np.float32), transform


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
