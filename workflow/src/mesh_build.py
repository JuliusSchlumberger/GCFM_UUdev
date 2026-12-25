"""Build the quadtree mesh of a basin: coarse base cells, refined along channels and the coast.

The regular grid of the grid definition is the frame: its active mask (codes 0-3),
land use and rule 11's burned channels (subgrid pixels) set where the mesh is fine
and which mesh cells are active. Entry point: ``build_mesh``.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import shapely
from affine import Affine
from rasterio.features import shapes
from scipy.ndimage import binary_dilation
from src.grid import Mesh
from src.landuse import LANDUSE_SEA_CODE

log = logging.getLogger(__name__)

_SIDES = ("mu", "md", "nu", "nd")


@dataclass(frozen=True)
class MeshSpec:
    """Target cell sizes (m) and refinement settings (config ``sfincs.grid.mesh``)."""

    base_cell_m: float
    channel_cell_m: float
    channel_bank_buffer_m: float
    coast_cell_m: float
    coast_band_half_width_m: float
    refinement_tile_m: float
    active_fraction_min: float

    @classmethod
    def from_config(cls, cfg: dict) -> MeshSpec:
        return cls(**{k: float(cfg[k]) for k in cls.__dataclass_fields__})


@dataclass(frozen=True)
class MeshLevels:
    """The spec resolved on a frame cell size: base cell and refinement levels."""

    base_cell_m: float
    channel_level: int
    coast_level: int

    @classmethod
    def resolve(cls, spec: MeshSpec, frame_cell_m: float) -> MeshLevels:
        """Return the levels for a frame cell size and ``spec``.

        Base = frame cell x the power of two nearest ``spec.base_cell_m`` (at
        least 1x); each refinement goes deep enough that its cells are at most
        the target size.
        """
        k = max(0, round(math.log2(spec.base_cell_m / frame_cell_m)))
        base = frame_cell_m * 2**k

        def level(target: float) -> int:
            return max(0, math.ceil(math.log2(base / target) - 1e-9))

        return cls(base, level(spec.channel_cell_m), level(spec.coast_cell_m))

    def cell_m(self, level: int) -> float:
        return self.base_cell_m / 2**level


def burned_channel_polygons(burn_raster: str | Path, bank_buffer_m: float) -> list:
    """Rule 11's burned channel pixels grown by ``bank_buffer_m``, as polygons."""
    with rasterio.open(burn_raster) as src:
        a = src.read(1)
        nodata, transform, res = src.nodata, src.transform, abs(src.transform.a)
    burn = np.isfinite(a) & (a != nodata) if nodata is not None else np.isfinite(a)
    del a
    r = int(np.ceil(bank_buffer_m / res))
    yy, xx = np.mgrid[-r : r + 1, -r : r + 1]
    grown = binary_dilation(burn, structure=(xx**2 + yy**2) <= r * r) if r else burn
    polys = [
        shapely.geometry.shape(g)
        for g, v in shapes(grown.astype(np.uint8), mask=grown, transform=transform)
        if v == 1
    ]
    return [g.simplify(res / 2) for g in polys if g.area > 0]


def tile_polygons(polys: list, tile_m: float, tol_m: float) -> list:
    """Simplify ``polys`` by ``tol_m`` and cut them into single polygons on a ``tile_m`` grid.

    hydromt tests every cell in a refinement polygon's bounding box, so one
    network-wide polygon costs the whole delta at the finest level; tiles keep
    each bounding box local.
    """
    if not polys:
        return []
    geom = shapely.union_all([g.simplify(tol_m) for g in polys])
    x0, y0, x1, y1 = geom.bounds
    xs = np.arange(np.floor(x0 / tile_m), np.ceil(x1 / tile_m)) * tile_m
    ys = np.arange(np.floor(y0 / tile_m), np.ceil(y1 / tile_m)) * tile_m
    boxes = np.array(
        [shapely.box(x, y, x + tile_m, y + tile_m) for x in xs for y in ys]
    )
    boxes = boxes[shapely.intersects(geom, boxes)]
    parts = shapely.get_parts(shapely.get_parts(shapely.intersection(geom, boxes)))
    return [g for g in parts if isinstance(g, shapely.Polygon) and g.area > 0]


def coast_band_polygons(
    landuse: np.ndarray,
    frame_mask: np.ndarray,
    frame_transform: Affine,
    half_width_m: float,
) -> list:
    """Band of ``half_width_m`` either side of the sea's edge inside the active frame.

    The coastline is the boundary of land use 200, kept one frame cell inside the
    active area so the domain edge itself is not refined.
    """
    sea = (landuse == LANDUSE_SEA_CODE).astype(np.uint8)
    sea_union = shapely.union_all(
        [
            shapely.geometry.shape(g)
            for g, v in shapes(sea, transform=frame_transform)
            if v == 1
        ]
    )
    active = (frame_mask > 0).astype(np.uint8)
    domain = shapely.union_all(
        [
            shapely.geometry.shape(g)
            for g, v in shapes(active, transform=frame_transform)
            if v == 1
        ]
    )
    coast = sea_union.boundary.intersection(domain.buffer(-abs(frame_transform.a)))
    if coast.is_empty:
        return []
    band = coast.buffer(half_width_m).simplify(10.0)
    return [g for g in getattr(band, "geoms", [band]) if g.area > 0]


def _cell_geometry(ds, base_cell_m: float):
    size = base_cell_m / 2.0 ** (ds["level"].values - 1)
    return np.asarray(ds.ugrid.grid.face_x), np.asarray(ds.ugrid.grid.face_y), size


def _frame_fractions(
    xc, yc, size, frame_mask: np.ndarray, frame_transform: Affine
) -> dict:
    """Share of each mesh cell in the frame's active (> 0), code-2 and code-3 cells.

    Sampled at points half a frame cell apart (one point in cells smaller than that).
    """
    frame_m = abs(frame_transform.a)
    sample_m = frame_m / 2
    k = np.maximum(1, np.round(size / sample_m).astype(int))
    out = {key: np.zeros(xc.size) for key in ("active", "msk2", "msk3")}
    inv = ~frame_transform
    nrow, ncol = frame_mask.shape
    for kk in np.unique(k):
        sel = np.flatnonzero(k == kk)
        off = (np.arange(kk) + 0.5) / kk - 0.5
        ox, oy = np.meshgrid(off, off)
        px = xc[sel, None] + ox.ravel()[None, :] * size[sel, None]
        py = yc[sel, None] + oy.ravel()[None, :] * size[sel, None]
        c, r = inv * (px, py)
        r, c = np.floor(r).astype(int), np.floor(c).astype(int)
        inside = (r >= 0) & (r < nrow) & (c >= 0) & (c < ncol)
        code = np.where(
            inside, frame_mask[np.clip(r, 0, nrow - 1), np.clip(c, 0, ncol - 1)], 0
        )
        out["active"][sel] = (code > 0).mean(1)
        out["msk2"][sel] = (code == 2).mean(1)
        out["msk3"][sel] = (code == 3).mean(1)
    return out


def _edge_cells(ds, active: np.ndarray) -> np.ndarray:
    """Active cells with a missing or inactive neighbour on some side."""
    edge = np.zeros(active.size, bool)
    for side in _SIDES:
        n1, n2 = ds[f"{side}1"].values, ds[f"{side}2"].values
        bad1 = (n1 > 0) & ~active[np.maximum(n1 - 1, 0)]
        bad2 = (n2 > 0) & ~active[np.maximum(n2 - 1, 0)]
        edge |= (n1 <= 0) | bad1 | bad2
    return edge & active


def coarser_than_requested(xc, yc, size, polys: list, cell_m: float) -> int:
    """Cells touching a refinement polygon that are still coarser than ``cell_m``."""
    if not polys:
        return 0
    tree = shapely.STRtree(polys)
    boxes = shapely.box(xc - size / 2, yc - size / 2, xc + size / 2, yc + size / 2)
    hit = np.unique(tree.query(boxes, predicate="intersects")[0])
    return int(np.sum(size[hit] > cell_m + 1e-6))


def build_mesh(
    qt,
    grid_def: dict,
    frame_mask: np.ndarray,
    landuse: np.ndarray,
    burn_raster: str | Path,
    spec: MeshSpec,
) -> tuple[Mesh, dict]:
    """Create the refined, cut quadtree mesh in the SfincsModel ``qt`` (its ``quadtree_grid``).

    ``frame_mask`` (codes 0-3) and ``landuse`` are on the grid definition's regular
    grid, rows from y0 upward. A mesh cell is active when at least
    ``active_fraction_min`` of it lies in active frame cells; active cells on the
    mesh edge take code 3 (outflow) or 2 (water-level boundary) where they overlap
    frame cells with that code. Inactive cells are cut. Raises if a cell touching
    a refinement polygon stayed coarser than asked (hydromt's index-0 refinement bug).
    """
    frame_m = float(grid_def["dx"])
    if float(grid_def.get("rotation", 0.0)) != 0.0:
        raise ValueError("rotated grids are not supported")
    nrow, ncol = int(grid_def["nmax"]), int(grid_def["mmax"])
    if frame_mask.shape != (nrow, ncol) or landuse.shape != (nrow, ncol):
        raise ValueError(
            f"frame rasters {frame_mask.shape}/{landuse.shape} != grid {(nrow, ncol)}"
        )
    levels = MeshLevels.resolve(spec, frame_m)
    base = levels.base_cell_m
    frame_transform = Affine(
        frame_m, 0.0, float(grid_def["x0"]), 0.0, frame_m, float(grid_def["y0"])
    )

    channel = tile_polygons(
        burned_channel_polygons(burn_raster, spec.channel_bank_buffer_m),
        spec.refinement_tile_m,
        levels.cell_m(levels.channel_level),
    )
    coast = coast_band_polygons(
        landuse, frame_mask, frame_transform, spec.coast_band_half_width_m
    )
    refinement = [
        (p, levels.channel_level) for p in channel if levels.channel_level > 0
    ]
    refinement += [(p, levels.coast_level) for p in coast if levels.coast_level > 0]
    ref_gdf = (
        gpd.GeoDataFrame(
            {"refinement_level": [lev for _, lev in refinement]},
            geometry=[p for p, _ in refinement],
            crs=int(grid_def["epsg"]),
        )
        if refinement
        else None
    )
    qt.quadtree_grid.create(
        x0=float(grid_def["x0"]),
        y0=float(grid_def["y0"]),
        nmax=math.ceil(nrow * frame_m / base),
        mmax=math.ceil(ncol * frame_m / base),
        dx=base,
        dy=base,
        rotation=0.0,
        epsg=int(grid_def["epsg"]),
        refinement_polygons=ref_gdf,
    )
    ds = qt.quadtree_grid.data
    xc, yc, size = _cell_geometry(ds, base)
    info = {
        "base_cell_m": base,
        "channel_cell_m": levels.cell_m(levels.channel_level),
        "coast_cell_m": levels.cell_m(levels.coast_level),
        "channel_polygons": len(channel),
        "coast_polygons": len(coast),
        "cells_uncut": int(xc.size),
    }
    for name, polys, lev in (
        ("channel", channel, levels.channel_level),
        ("coast", coast, levels.coast_level),
    ):
        coarse = coarser_than_requested(xc, yc, size, polys, levels.cell_m(lev))
        if coarse:
            raise RuntimeError(
                f"{coarse} cell(s) touching the {name} refinement are coarser than {levels.cell_m(lev):g} m"
            )

    fr = _frame_fractions(xc, yc, size, frame_mask, frame_transform)
    active = fr["active"] >= spec.active_fraction_min
    edge = _edge_cells(ds, active)
    mask = np.where(active, 1, 0).astype(np.int8)
    mask[edge & (fr["msk2"] > 0)] = 2
    mask[edge & (fr["msk3"] > 0)] = 3
    ds["mask"] = ds["mask"].copy(data=mask.astype(ds["mask"].dtype))
    qt.quadtree_grid.cut_inactive_cells()
    mesh = Mesh.from_quadtree(qt.quadtree_grid.data.ugrid.to_dataset())
    info["cells_active"] = int(mesh.n_cells)
    info["cell_sizes_m"] = {
        f"{s:g}": int((mesh.size == s).sum()) for s in np.unique(mesh.size)
    }
    info["cells_mask2"] = int((mesh.mask == 2).sum())
    info["cells_mask3"] = int((mesh.mask == 3).sum())
    log.info("Mesh: %s", info)
    return mesh, info
