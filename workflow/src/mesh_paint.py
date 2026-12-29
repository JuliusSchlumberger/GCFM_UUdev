"""Paint a quadtree mesh onto a regular raster at its finest cell size, and map back.

The raster tracers (weirs, adaptation lines) run on the paint grid unchanged: class
rasters are painted per mesh cell, so every class boundary lies on a mesh face, and
the traced pixel edges are regrouped into one segment per face (``to_faces``).
"""

from __future__ import annotations

import logging

import geopandas as gpd
import numpy as np
import rasterio
import shapely
from affine import Affine
from shapely.geometry import LineString, MultiLineString
from src.grid import Mesh, cell_size_m

log = logging.getLogger(__name__)

_CORNER_TOL = 1e-6  # in pixels: traced vertices lie on pixel corners


def _cell_dtype(n_cells: int) -> type:
    return np.int32 if n_cells < np.iinfo(np.int32).max else np.int64


class PaintGrid:
    """Raster at the mesh's finest cell size (rows = y ascending, as hydromt's regular grid).

    ``cell`` holds the mesh cell index of every pixel; a one-level mesh paints onto
    the regular grid itself.
    """

    def __init__(self, mesh: Mesh):
        self.mesh = mesh
        top = int(mesh.level.max())
        scale = 2 ** (top - 1)
        self.dx = mesh.dx / scale
        self.shape = (mesh.nmax * scale, mesh.mmax * scale)
        self.transform = Affine(self.dx, 0.0, mesh.x0, 0.0, self.dx, mesh.y0)
        self.pixels_per_cell = (2 ** (top - mesh.level)).astype(np.int64)
        k = self.pixels_per_cell
        r0, c0 = (mesh.n - 1) * k, (mesh.m - 1) * k
        cell = np.full(self.shape, -1, dtype=_cell_dtype(mesh.n_cells))
        for kk in np.unique(k):
            sel = np.flatnonzero(k == kk)
            for dr in range(kk):
                for dc in range(kk):
                    cell[r0[sel] + dr, c0[sel] + dc] = sel
        self.cell = cell
        self._face_keys, self._face_order = self._face_lookup()

    @property
    def cell_size_m(self) -> float:
        return cell_size_m(self.transform)

    def grid_arrays(self, crs, cell_elevation: np.ndarray):
        """The tracer's ``GridArrays`` on the paint grid: valid where the cell is active with an elevation."""
        from src.protection_weir import GridArrays

        z = np.asarray(cell_elevation, dtype=np.float32)
        return GridArrays(
            crs,
            self.paint(z, np.float32(np.nan)),
            self.paint(self.mesh.active & np.isfinite(z), False),
            self.cell_size_m,
            self.transform,
        )

    def paint(self, values: np.ndarray, fill) -> np.ndarray:
        """Per-cell ``values`` on the paint grid, ``fill`` where no cell."""
        values = np.asarray(values)
        out = np.full(
            self.shape,
            fill,
            dtype=np.result_type(values.dtype, np.min_scalar_type(fill)),
        )
        has = self.cell >= 0
        out[has] = values[self.cell[has]]
        return out

    def per_cell(self, raster: np.ndarray, how: str) -> np.ndarray:
        """Aggregate a paint-grid raster per mesh cell.

        ``how``: "any" (bool), "majority" (bool, at least half the cell's pixels),
        "mean", "max" (NaN pixels ignored; NaN where all are), or "mode" (most
        frequent value; ties go to the smallest).
        """
        has = self.cell >= 0
        idx, vals = self.cell[has], np.asarray(raster)[has]
        n = self.mesh.n_cells
        if how == "any":
            out = np.zeros(n, dtype=bool)
            out[idx[vals.astype(bool)]] = True
            return out
        count = np.bincount(idx, minlength=n)
        if how == "majority":
            return (
                np.bincount(idx, weights=vals.astype(bool), minlength=n) >= 0.5 * count
            )
        if how == "mean":
            return np.bincount(idx, weights=vals.astype(float), minlength=n) / count
        if how == "max":
            out = np.full(n, np.nan)
            np.fmax.at(out, idx, vals.astype(float))
            return out
        if how == "mode":
            uniq, inv = np.unique(vals, return_inverse=True)
            counts = np.zeros((n, uniq.size), dtype=np.int64)
            np.add.at(counts, (idx, inv), 1)
            return uniq[counts.argmax(axis=1)]
        raise ValueError(f"per_cell: unknown how={how!r}")

    def sample_raster(self, path, how: str, fill=0) -> np.ndarray:
        """Per-cell value of a raster in the mesh CRS, read at the paint pixel centres (nearest)."""
        with rasterio.open(path) as src:
            arr, t = src.read(1), src.transform
        if t.b != 0.0 or t.d != 0.0:
            raise ValueError(f"{path}: rotated rasters are not supported")
        rows_p, cols_p = np.arange(self.shape[0]) + 0.5, np.arange(self.shape[1]) + 0.5
        xs = self.transform.c + cols_p * self.dx
        ys = self.transform.f + rows_p * self.dx
        cols = np.floor((xs - t.c) / t.a).astype(np.int64)
        rows = np.floor((ys - t.f) / t.e).astype(np.int64)
        ok_c = (cols >= 0) & (cols < arr.shape[1])
        ok_r = (rows >= 0) & (rows < arr.shape[0])
        on = np.full(self.shape, fill, dtype=arr.dtype)
        on[np.ix_(ok_r, ok_c)] = arr[np.ix_(rows[ok_r], cols[ok_c])]
        return self.per_cell(on, how)

    def _face_lookup(self) -> tuple[np.ndarray, np.ndarray]:
        a, b = self.mesh.face_a, self.mesh.face_b
        keys = np.minimum(a, b) * self.mesh.n_cells + np.maximum(a, b)
        order = np.argsort(keys, kind="stable")
        return keys[order], order

    def _faces_between(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """Face index between cells a and b, -1 where none."""
        if not self._face_keys.size:
            return np.full(a.shape, -1, dtype=np.int64)
        a, b = a.astype(np.int64), b.astype(np.int64)  # keys reach n_cells**2
        keys = np.minimum(a, b) * self.mesh.n_cells + np.maximum(a, b)
        pos = np.clip(
            np.searchsorted(self._face_keys, keys), 0, self._face_keys.size - 1
        )
        hit = (a >= 0) & (b >= 0) & (a != b) & (self._face_keys[pos] == keys)
        return np.where(hit, self._face_order[pos], -1)

    def paint_faces(self, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Per-face ``values`` as (u, v) rasters, NaN where no face.

        u[r, c] is the face between pixels (r, c) and (r, c + 1), v[r, c] between
        (r, c) and (r + 1, c); pixels of one cell have no face between them.
        """
        values = np.asarray(values, dtype=np.float32)
        out = []
        for a, b in (
            (self.cell[:, :-1], self.cell[:, 1:]),
            (self.cell[:-1, :], self.cell[1:, :]),
        ):
            face = self._faces_between(a, b)
            arr = np.full(self.shape, np.nan, dtype=np.float32)
            view = arr[:, :-1] if a.shape[1] < self.shape[1] else arr[:-1, :]
            view[face >= 0] = values[face[face >= 0]]
            out.append(arr)
        return out[0], out[1]

    def _corner(self, x: float, y: float) -> tuple[int, int]:
        c, r = (~self.transform) * (x, y)
        ci, ri = round(c), round(r)
        if abs(c - ci) > _CORNER_TOL or abs(r - ri) > _CORNER_TOL:
            raise ValueError(f"vertex ({x}, {y}) is not on a paint-grid corner")
        return int(ci), int(ri)

    def _cell_at(self, r: int, c: int) -> int:
        if 0 <= r < self.shape[0] and 0 <= c < self.shape[1]:
            return int(self.cell[r, c])
        return -1

    def _unit_edges(self, geom):
        """Pixel edges ((c0, r0), (c1, r1)) along an axis-parallel line on pixel corners."""
        parts = geom.geoms if isinstance(geom, MultiLineString) else [geom]
        for part in parts:
            pts = [self._corner(x, y) for x, y, *_ in part.coords]
            for (c0, r0), (c1, r1) in zip(pts[:-1], pts[1:]):
                if c0 != c1 and r0 != r1:
                    raise ValueError("line segment is not along a pixel edge")
                n = abs(c1 - c0) + abs(r1 - r0)
                dc, dr = np.sign(c1 - c0), np.sign(r1 - r0)
                for i in range(n):
                    yield (
                        (c0 + i * dc, r0 + i * dr),
                        (c0 + (i + 1) * dc, r0 + (i + 1) * dr),
                    )

    def edge_key(self, p, q) -> tuple:
        """Face of a pixel edge: (cell, cell) sorted, or (cell, -1, side) on the raster edge.

        Raises when both sides are one cell (the edge crosses a cell's interior).
        """
        (c0, r0), (c1, r1) = p, q
        if r0 == r1:  # horizontal: pixels below and above
            c = min(c0, c1)
            a, b, axis = self._cell_at(r0 - 1, c), self._cell_at(r0, c), 1
        else:
            r = min(r0, r1)
            a, b, axis = self._cell_at(r, c0 - 1), self._cell_at(r, c0), 0
        if a == b:
            raise ValueError(
                f"pixel edge {p}-{q} lies inside mesh cell {a}, not on a face"
                if a >= 0
                else f"pixel edge {p}-{q} lies outside the mesh"
            )
        if a < 0 or b < 0:
            return (max(a, b), -1, axis, int(b < 0))
        return (min(a, b), max(a, b), axis, 0)

    def to_faces(
        self, gdf: gpd.GeoDataFrame, uniform: tuple[str, ...] = ()
    ) -> gpd.GeoDataFrame:
        """One 2-point segment per mesh face that the lines of ``gdf`` run along.

        Lines lie on pixel corners (traced on this grid). Attributes come from the
        face's first pixel edge; columns in ``uniform`` must agree over the face.
        A line that is a whole face keeps its own geometry and direction.
        """
        if gdf.empty:
            return gdf.copy()
        groups: dict[tuple, list] = {}
        for i, geom in enumerate(gdf.geometry):
            for p, q in self._unit_edges(geom):
                groups.setdefault(self.edge_key(p, q), []).append((i, p, q))
        rows, geoms = [], []
        for edges in groups.values():
            src = [i for i, _, _ in edges]
            for col in uniform:
                vals = gdf[col].iloc[src].to_numpy()
                if not all(_same(v, vals[0]) for v in vals):
                    raise ValueError(
                        f"to_faces: {col!r} differs along one mesh face: {sorted(set(map(str, vals)))}"
                    )
            i0 = src[0]
            corners = [p for _, p, _ in edges] + [q for _, _, q in edges]
            lo, hi = min(corners), max(corners)
            geom = gdf.geometry.iloc[i0]
            whole = (
                len(edges) == len(list(self._unit_edges(geom)))
                and len(set(src)) == 1
                and len(geom.coords) == 2
            )
            geoms.append(
                geom
                if whole
                else LineString([self.transform * lo, self.transform * hi])
            )
            rows.append(i0)
        out = gdf.iloc[rows].copy()
        out = out.set_geometry(geoms, crs=gdf.crs)
        return out.reset_index(drop=True)

    def _inner_cell(self, p, q) -> int:
        # The cell a pixel edge lies inside, -1 if it lies on a face or the raster edge.
        (c0, r0), (c1, r1) = p, q
        if r0 == r1:
            c = min(c0, c1)
            a, b = self._cell_at(r0 - 1, c), self._cell_at(r0, c)
        else:
            r = min(r0, r1)
            a, b = self._cell_at(r, c0 - 1), self._cell_at(r, c0)
        return a if a == b and a >= 0 else -1

    def _ring(self, cell: int) -> list:
        # The pixel corners around the cell's boundary, in order.
        rows, cols = np.nonzero(self.cell == cell)
        r0, r1, c0, c1 = (
            int(rows.min()),
            int(rows.max()) + 1,
            int(cols.min()),
            int(cols.max()) + 1,
        )
        return (
            [(c, r0) for c in range(c0, c1)]
            + [(c1, r) for r in range(r0, r1)]
            + [(c, r1) for c in range(c1, c0, -1)]
            + [(c0, r) for r in range(r1, r0, -1)]
        )

    def _perimeter(self, ring: list, p, q) -> list:
        # Pixel corners from p to q along a cell's ring, the shorter way round.
        i, j = ring.index(tuple(p)), ring.index(tuple(q))
        forward = ring[i : j + 1] if i <= j else ring[i:] + ring[: j + 1]
        backward = (ring[j : i + 1] if j <= i else ring[j:] + ring[: i + 1])[::-1]
        return forward if len(forward) <= len(backward) else backward

    def route_along_faces(self, gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
        """Pixel edges of ``gdf``'s lines with every stretch through a cell's interior moved onto its faces.

        Rows with equal attributes are merged into lines first (a traced line may
        come as one row per pixel edge). A stretch that enters and leaves a cell
        goes round the cell's boundary, the shorter way; a line end inside a cell
        is cut back to where it enters it (a weir inside one cell blocks nothing).
        Returns one row per pixel edge, with its line's attributes.
        """
        if gdf.empty:
            return gdf.copy()
        cols = [c for c in gdf.columns if c != gdf.geometry.name]
        groups = gdf.groupby(cols, sort=False, dropna=False) if cols else [((), gdf)]
        rows, geoms = [], []
        for _, group in groups:
            merged = shapely.line_merge(group.geometry.union_all())
            for part in getattr(merged, "geoms", [merged]):
                rows.append(group.index[0])
                geoms.append(self._route_line(part))
        out = gdf.loc[rows].set_geometry(geoms, crs=gdf.crs).reset_index(drop=True)
        return self.to_pixel_edges(out)

    def _route_line(self, geom: LineString) -> LineString:
        edges = list(self._unit_edges(geom))
        pts: list = []
        k = 0
        while k < len(edges):
            p, q = edges[k]
            cell = self._inner_cell(p, q)
            if cell < 0:
                pts += [p, q] if not pts or pts[-1] != p else [q]
                k += 1
                continue
            j = k
            while j < len(edges) and self._inner_cell(*edges[j]) == cell:
                j += 1
            ring = self._ring(cell)
            exit_ = edges[j - 1][1]
            if tuple(p) in ring and tuple(exit_) in ring:
                path = self._perimeter(ring, p, exit_)
                pts += path[1:] if pts and pts[-1] == path[0] else path
            k = j
        stack: list = []  # drop back-tracks (a -> b -> a), which put a weir on a spurious face
        for pt in pts:
            if len(stack) >= 2 and stack[-2] == pt:
                stack.pop()
            elif not stack or stack[-1] != pt:
                stack.append(pt)
        if len(stack) < 2:
            raise ValueError("route_along_faces: the line lies inside one mesh cell")
        return LineString([self.transform * pt for pt in stack])

    def to_pixel_edges(self, gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
        """Split every line into 2-point pixel edges, each keeping its line's attributes."""
        if gdf.empty:
            return gdf.copy()
        rows, geoms = [], []
        for i, geom in enumerate(gdf.geometry):
            edges = list(self._unit_edges(geom))
            if len(edges) == 1 and len(geom.coords) == 2:
                rows.append(i)
                geoms.append(geom)
                continue
            for p, q in edges:
                rows.append(i)
                geoms.append(LineString([self.transform * p, self.transform * q]))
        out = gdf.iloc[rows].copy()
        out = out.set_geometry(geoms, crs=gdf.crs)
        return out.reset_index(drop=True)


def _same(a, b) -> bool:
    if isinstance(a, float) and isinstance(b, float):
        return (np.isnan(a) and np.isnan(b)) or a == b
    if isinstance(a, (list, np.ndarray)) or isinstance(b, (list, np.ndarray)):
        return np.array_equal(np.asarray(a, dtype=object), np.asarray(b, dtype=object))
    return a == b
