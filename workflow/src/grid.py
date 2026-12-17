"""Define the SFINCS model grid once per basin and share it across rules.

The base grid is an axis-aligned regular lattice. Rule build_sfincs_grid (04) writes
``{basin_id}_sfincs_grid.json`` (``build_grid_def``); later rules read it
(``load_grid_def``) and build every SfincsModel from it (``create_model_grid``).
``Mesh`` holds the cells and faces of a quadtree on that base grid; a base grid
without refinement is a one-level quadtree.

Conventions (as in hydromt_sfincs ``sf.grid.data``):

- ``transform = translation(x0, y0) * scale(dx, dy)``, ``dy`` POSITIVE: row 0
  is the southern side, so row = SFINCS n index, col = SFINCS m index.
- The cell centre of (row, col) is ``transform * (col + 0.5, row + 0.5)``.
- ``rotation`` is always 0; it is stored because SFINCS requires it.
"""

import hashlib
import json
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import xarray as xr
from affine import Affine
from shapely.geometry import Polygon


def cell_size_m(transform) -> float:
    """Return the pixel size along the column axis (m); valid for any transform orientation."""
    return float(math.hypot(transform.a, transform.d))


def cell_area_m2(transform) -> float:
    """Return the pixel area (m2); valid for any transform orientation."""
    return float(abs(transform.a * transform.e - transform.b * transform.d))


def footprint(transform, shape) -> Polygon:
    """Return the true outline of a raster (shape = (rows, cols)) in its own CRS."""
    rows, cols = shape
    return Polygon(
        [transform * c for c in [(0, 0), (cols, 0), (cols, rows), (0, rows)]]
    )


def build_grid_def(domain: gpd.GeoDataFrame, resolution_m: float) -> dict:
    """Return the JSON-serialisable grid definition with square cells of resolution_m.

    The grid lies on multiples of resolution_m in the domain's projected CRS and
    covers the domain completely, so every cell the domain touches exists.
    Holds the SFINCS grid parameters (x0, y0, dx, dy, mmax, nmax, rotation,
    epsg) plus the equivalent affine six-tuple and raster shape.
    """
    crs = domain.crs
    if crs is None or not crs.is_projected:
        raise ValueError(f"domain needs a projected CRS in metres, got {crs}")
    xmin, ymin, xmax, ymax = domain.total_bounds
    x0 = math.floor(xmin / resolution_m) * resolution_m
    y0 = math.floor(ymin / resolution_m) * resolution_m
    mmax = math.ceil(xmax / resolution_m) - math.floor(xmin / resolution_m)
    nmax = math.ceil(ymax / resolution_m) - math.floor(ymin / resolution_m)
    transform = Affine.translation(x0, y0) * Affine.scale(resolution_m, resolution_m)
    return {
        "resolution": float(resolution_m),
        "crs": crs.to_string(),
        "epsg": int(crs.to_epsg()),
        "x0": float(x0),
        "y0": float(y0),
        "dx": float(resolution_m),
        "dy": float(resolution_m),
        "mmax": int(mmax),
        "nmax": int(nmax),
        "rotation": 0.0,
        "height": int(nmax),
        "width": int(mmax),
        # affine six-tuple (a, b, c, d, e, f) -- Affine(*transform) rebuilds it.
        "transform": list(transform)[:6],
    }


def load_grid_def(path: str | Path) -> dict:
    """Read ``{basin_id}_sfincs_grid.json`` with transform as Affine.

    Adds ``shape`` as (rows, cols) = (nmax, mmax).
    """
    with open(path) as fh:
        grid_def = json.load(fh)
    grid_def["transform"] = Affine(*grid_def["transform"])
    grid_def["shape"] = (int(grid_def["nmax"]), int(grid_def["mmax"]))
    return grid_def


def create_model_grid(sf, grid_def: dict) -> None:
    """Create sf's regular grid from the shared grid definition.

    Raises ValueError if the resulting transform differs from the definition.
    """
    sf.grid.create(
        x0=grid_def["x0"],
        y0=grid_def["y0"],
        dx=grid_def["dx"],
        dy=grid_def["dy"],
        nmax=grid_def["nmax"],
        mmax=grid_def["mmax"],
        rotation=grid_def["rotation"],
        epsg=grid_def["epsg"],
    )
    t = sf.grid.data.raster.transform
    if not t.almost_equals(grid_def["transform"], precision=1e-6):
        raise ValueError(
            f"SfincsModel grid transform {tuple(t)[:6]} differs from the shared "
            f"grid definition {tuple(grid_def['transform'])[:6]}"
        )


class Mesh:
    """Cells and faces of a SFINCS quadtree mesh (hydromt_sfincs ``quadtree_grid`` layout).

    Cells are ordered by level, then m, then n, as hydromt_sfincs writes them; a
    one-level mesh has the regular grid's ``sfincs.ind`` order, index
    ``(m - 1) * nmax + (n - 1)``. ``level``, ``n`` and ``m`` are 1-based as in
    ``sfincs.nc``; a level-l cell is ``dx / 2**(l - 1)`` wide and ``n``/``m``
    count cells of its own level from the base grid's origin.

    Faces are the uv points in SFINCS's subgrid-table order (``npuv``): per cell
    its right neighbours (``mu1``, ``mu2``), then its upper ones (``nu1``,
    ``nu2``). A face between two levels belongs to the finer cell, so a coarse
    cell next to two fine ones has two faces. ``face_dir`` 0 is a u face (flow in
    x), 1 a v face. Rotated grids are not supported.
    """

    def __init__(
        self,
        x0: float,
        y0: float,
        dx: float,
        nmax: int,
        mmax: int,
        epsg: int,
        level: np.ndarray,
        n: np.ndarray,
        m: np.ndarray,
        mask: np.ndarray,
    ):
        self.x0, self.y0, self.dx = float(x0), float(y0), float(dx)
        self.nmax, self.mmax, self.epsg = int(nmax), int(mmax), int(epsg)
        self.level = np.asarray(level, dtype=np.int32)
        self.n = np.asarray(n, dtype=np.int64)
        self.m = np.asarray(m, dtype=np.int64)
        self.mask = np.asarray(mask, dtype=np.int8)
        order = np.lexsort((self.n, self.m, self.level))
        if not np.array_equal(order, np.arange(self.level.size)):
            raise ValueError("Mesh cells must be ordered by level, then m, then n")
        self.size = self.dx / 2.0 ** (self.level - 1)
        self.x = self.x0 + (self.m - 0.5) * self.size
        self.y = self.y0 + (self.n - 0.5) * self.size
        self._levels = np.unique(self.level)
        self._keys = {}
        for lev in self._levels:
            sel = np.flatnonzero(self.level == lev)
            self._keys[int(lev)] = (
                self._key(lev, self.n[sel] - 1, self.m[sel] - 1),
                sel,
            )
        self.mu1, self.mu2 = self._neighbours(0)
        self.nu1, self.nu2 = self._neighbours(1)
        nb = np.c_[self.mu1, self.mu2, self.nu1, self.nu2]
        cell, col = np.nonzero(nb >= 0)  # row-major: per cell mu1, mu2, nu1, nu2
        self.face_a = cell
        self.face_b = nb[cell, col]
        self.face_dir = (col >= 2).astype(np.int8)
        self.face_length = np.minimum(self.size[self.face_a], self.size[self.face_b])

    @property
    def n_cells(self) -> int:
        return int(self.level.size)

    @property
    def n_faces(self) -> int:
        return int(self.face_a.size)

    @property
    def active(self) -> np.ndarray:
        return self.mask > 0

    @property
    def cell_area_m2(self) -> np.ndarray:
        return self.size**2

    def _key(self, lev, n0, m0):
        return m0 * (self.nmax * 2 ** (int(lev) - 1) + 1) + n0

    def _find(self, lev, n0, m0) -> np.ndarray:
        """Cell index of 0-based (n0, m0) at level lev, -1 where there is none."""
        out = np.full(np.shape(n0), -1, dtype=np.int64)
        if int(lev) not in self._keys:
            return out
        keys, idx = self._keys[int(lev)]
        nmax_l, mmax_l = (
            self.nmax * 2 ** (int(lev) - 1),
            self.mmax * 2 ** (int(lev) - 1),
        )
        ok = (n0 >= 0) & (n0 < nmax_l) & (m0 >= 0) & (m0 < mmax_l)
        want = self._key(lev, n0[ok], m0[ok])
        pos = np.clip(np.searchsorted(keys, want), 0, max(len(keys) - 1, 0))
        hit = keys[pos] == want if len(keys) else np.zeros(want.shape, bool)
        res = np.full(want.shape, -1, dtype=np.int64)
        res[hit] = idx[pos[hit]]
        out[ok] = res
        return out

    def _neighbours(self, axis: int) -> tuple[np.ndarray, np.ndarray]:
        # axis 0: right (m + 1), axis 1: up (n + 1); rules of hydromt_sfincs QuadtreeBuilder.get_neighbors
        nb1 = np.full(self.n_cells, -1, dtype=np.int64)
        nb2 = np.full(self.n_cells, -1, dtype=np.int64)
        for lev in self._levels:
            sel = np.flatnonzero(self.level == lev)
            n0, m0 = self.n[sel] - 1, self.m[sel] - 1
            along, across = (m0, n0) if axis == 0 else (n0, m0)

            def at(level, a, c):
                return self._find(level, c, a) if axis == 0 else self._find(level, a, c)

            same = at(lev, along + 1, across)
            nb1[sel] = same
            if (
                lev > 1
            ):  # a coarser neighbour sits next to the outer column/row of its children only
                coarse = at(lev - 1, along // 2 + 1, across // 2)
                coarse[along % 2 == 0] = -1
                nb1[sel] = np.where(coarse >= 0, coarse, nb1[sel])
            fine1 = at(lev + 1, 2 * along + 2, 2 * across)
            fine2 = at(lev + 1, 2 * along + 2, 2 * across + 1)
            nb1[sel] = np.where(fine1 >= 0, fine1, nb1[sel])
            nb2[sel] = fine2
        return nb1, nb2

    @classmethod
    def from_grid_def(cls, grid_def: dict, mask: np.ndarray | None = None) -> "Mesh":
        """One-level mesh of the regular grid; mask is (nmax, mmax) as in ``sf.grid.data``, default all active."""
        nmax, mmax = int(grid_def["nmax"]), int(grid_def["mmax"])
        if float(grid_def.get("rotation", 0.0)) != 0.0:
            raise ValueError("rotated grids are not supported")
        mm, nn = np.meshgrid(np.arange(1, mmax + 1), np.arange(1, nmax + 1))
        if mask is None:
            mask = np.ones((nmax, mmax), dtype=np.int8)
        if np.shape(mask) != (nmax, mmax):
            raise ValueError(
                f"mask shape {np.shape(mask)} != (nmax, mmax) {(nmax, mmax)}"
            )
        return cls(
            grid_def["x0"],
            grid_def["y0"],
            grid_def["dx"],
            nmax,
            mmax,
            grid_def["epsg"],
            np.ones(nmax * mmax),
            nn.ravel(order="F"),
            mm.ravel(order="F"),
            np.asarray(mask).ravel(order="F"),
        )

    @classmethod
    def from_quadtree(cls, src: str | Path | xr.Dataset) -> "Mesh":
        """Read hydromt_sfincs' ``sfincs.nc``; its neighbour arrays must match the ones derived here."""
        if isinstance(src, (str, Path)):
            with xr.open_dataset(src) as ds:
                return cls.from_quadtree(ds.load())
        ds = src
        if float(ds.attrs.get("rotation", 0.0)) != 0.0:
            raise ValueError("rotated grids are not supported")
        if float(ds.attrs["dx"]) != float(ds.attrs["dy"]):
            raise ValueError("Mesh needs square cells (dx == dy)")
        epsg = (
            int(ds["crs"].attrs.get("epsg", ds["crs"].values))
            if "crs" in ds
            else int(ds.attrs["epsg"])
        )
        mesh = cls(
            ds.attrs["x0"],
            ds.attrs["y0"],
            ds.attrs["dx"],
            ds.attrs["nmax"],
            ds.attrs["mmax"],
            epsg,
            ds["level"].values,
            ds["n"].values,
            ds["m"].values,
            ds["mask"].values,
        )
        for name in ("mu1", "mu2", "nu1", "nu2"):
            if name in ds and not np.array_equal(
                ds[name].values - 1, getattr(mesh, name)
            ):
                raise ValueError(
                    f"{name} in {src if isinstance(src, (str, Path)) else 'dataset'} differs from the mesh's"
                )
        return mesh

    def cut_inactive(self) -> "Mesh":
        """Mesh of the active cells only, in the same order (as ``quadtree_grid.cut_inactive_cells``)."""
        keep = self.active
        return Mesh(
            self.x0,
            self.y0,
            self.dx,
            self.nmax,
            self.mmax,
            self.epsg,
            self.level[keep],
            self.n[keep],
            self.m[keep],
            self.mask[keep],
        )

    def locate(self, x, y) -> np.ndarray:
        """Index of the cell containing each point, -1 outside the mesh; a point on a face goes to the cell above/right."""
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        out = np.full(x.shape, -1, dtype=np.int64)
        for lev in self._levels[::-1]:
            size = self.dx / 2.0 ** (int(lev) - 1)
            todo = out < 0
            n0 = np.floor((y[todo] - self.y0) / size).astype(np.int64)
            m0 = np.floor((x[todo] - self.x0) / size).astype(np.int64)
            out[todo] = self._find(lev, n0, m0)
        return out

    def face_segments(self) -> np.ndarray:
        """End points (x0, y0, x1, y1) of every face; a face spans the smaller of its two cells."""
        a, b = self.face_a, self.face_b
        small = np.where(self.size[a] <= self.size[b], a, b)
        half = 0.5 * self.size[small]
        u = self.face_dir == 0
        xe = np.where(u, self.x[a] + 0.5 * self.size[a], self.x[small] - half)
        ye = np.where(u, self.y[small] - half, self.y[a] + 0.5 * self.size[a])
        x1 = np.where(u, xe, self.x[small] + half)
        y1 = np.where(u, self.y[small] + half, ye)
        return np.c_[xe, ye, x1, y1]

    def fingerprint(self) -> str:
        """SHA-256 of the base grid, the cells and the mask; subgrid tables and restarts carry it."""
        h = hashlib.sha256(
            json.dumps(
                [self.x0, self.y0, self.dx, self.nmax, self.mmax, self.epsg]
            ).encode()
        )
        for arr in (
            self.level.astype("<i4"),
            self.n.astype("<i8"),
            self.m.astype("<i8"),
            self.mask.astype("<i1"),
        ):
            h.update(arr.tobytes())
        return h.hexdigest()
