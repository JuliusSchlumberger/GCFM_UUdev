"""Write SFINCS models as quadtree meshes and give readers their regular raster template.

Rules 11 and 12a build a regular hydromt model in memory; ``QuadtreeTwin`` writes
its grid as a one-level ``sfincs.nc``, the refined mesh built on it
(src.mesh_build, rule 11) or rule 11's mesh read back (rule 12a), with a
quadtree subgrid table.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import weakref
from collections.abc import Callable
from pathlib import Path

import hydromt  # noqa: F401  (registers the .raster accessor)
import numpy as np
import xarray as xr
from src.grid import Mesh
from src.hydromt_sfincs_patch import (
    map_on_block_threads,
    raster_catalog_entry,
)
from src.io import compress_netcdf, fresh_path, zlib_encoding

log = logging.getLogger(__name__)
_TWINS: weakref.WeakKeyDictionary = weakref.WeakKeyDictionary()

QTR_FILE = "sfincs.nc"
SUBGRID_FILE = "sfincs_subgrid.nc"
# Files of a subgrid table that a model with the same mesh can copy.
SUBGRID_TABLE_FILES = (
    SUBGRID_FILE,
    "subgrid/dep_subgrid.tif",
    "subgrid/manning_subgrid.tif",
)
REGULAR_GRID_KEYS = {
    "mskfile": "sfincs.msk",
    "indexfile": "sfincs.ind",
    "depfile": "sfincs.dep",
}
GRID_KEYS = ("x0", "y0", "dx", "dy", "nmax", "mmax", "rotation", "epsg")
# The regular builder's defaults where the quadtree builder's differ, so both build the same table.
SUBGRID_SOURCES_FILE = "subgrid_sources.json"
SUBGRID_DEFAULTS = {"max_gradient": 99999.0, "zmin": -99999.0, "manning_level": 0.0}
_TIFS = {
    "dep_subgrid_lev0.tif": "dep_subgrid.tif",
    "manning_subgrid_lev0.tif": "manning_subgrid.tif",
}


def write_quadtree_inp(
    root: str | Path, drop: tuple[str, ...] = (), add: dict[str, str] | None = None
) -> None:
    """Point ``root``'s sfincs.inp at ``sfincs.nc`` and delete the regular grid files it named.

    ``drop``: further keys whose files are deleted; ``add``: further keys to set.
    """
    root = Path(root)
    inp = root / "sfincs.inp"
    lines = inp.read_text().splitlines()
    add = {"qtrfile": QTR_FILE, **(add or {})}
    keep, removed = [], []
    for line in lines:
        key = line.partition("=")[0].strip().lower()
        if key in REGULAR_GRID_KEYS or key in drop:
            removed.append(line.partition("=")[2].strip())
        elif key not in add:
            keep.append(line)
    keep += [f"{k:<20} = {v}" for k, v in add.items()]
    inp.write_text("\n".join(keep) + "\n")
    for name in removed:
        path = root / name.replace("\\", "/")
        if path.parent == root and path.is_file():
            path.unlink()


class QuadtreeTwin:
    """Quadtree copy of a regular SfincsModel's grid and mask, with its subgrid table.

    One level copies ``sf``'s grid and mask. After ``adopt_built_mesh`` the twin
    keeps the refined mesh built on ``self.qt`` (src.mesh_build) and takes cell
    elevation and initial levels per mesh cell (``set_cell_elevation``,
    ``zsini``). The twin shares ``sf``'s data catalog and root, so its subgrid
    geotiffs land in ``<root>/subgrid`` like the regular builder's. Call
    ``write`` after every ``sf.write()``.
    """

    def __init__(self, sf):
        from hydromt_sfincs import SfincsModel

        self._sf = sf
        self.qt = SfincsModel(root=str(sf.root.path), mode="w+", write_gis=False)
        self.qt.data_catalog = sf.data_catalog
        self._grid_params: dict | None = None
        self._built: Mesh | None = None
        self._cell_z: np.ndarray | None = None
        self.zsini: np.ndarray | None = None
        self.sources: dict | None = None
        self.baseline_dep_tif: Path | None = None

    def adopt_built_mesh(self) -> Mesh:
        """Keep the mesh built on ``self.qt`` instead of copying ``sf``'s grid; return it."""
        self._built = Mesh.from_quadtree(self.qt.quadtree_grid.data.ugrid.to_dataset())
        self._cell_z = np.full(self._built.n_cells, np.nan, dtype=np.float32)
        return self._built

    def adopt_mesh_file(self, path: str | Path) -> Mesh:
        """Keep the mesh and cell elevation of an existing ``sfincs.nc``; return the mesh."""
        import xugrid as xu
        from pyproj import CRS

        # As SfincsQuadtreeGrid.read, which needs a readable model root with its sfincs.inp.
        ds = xu.load_dataset(Path(path))
        ds.close()
        if ds.grid.crs is None:
            with xr.open_dataset(path) as raw:
                ds.grid.set_crs(CRS.from_wkt(raw["crs"].attrs["crs_wkt"]))
        ds = ds.rename({"msk": "mask"}) if "msk" in ds else ds
        grid = self.qt.quadtree_grid
        grid._data, grid.nr_cells = ds, ds.sizes["mesh2d_nFaces"]
        self.qt._grid_type = "quadtree"  # as SfincsQuadtreeGrid.create sets it
        self.qt.config.set("epsg", ds.grid.crs.to_epsg())
        mesh = self.adopt_built_mesh()
        self._cell_z = np.asarray(
            self.qt.quadtree_grid.data["z"].values, dtype=np.float32
        )
        return mesh

    def use_sources(self, path: str | Path, baseline_dep_tif: str | Path) -> None:
        """Rebuild tables from a ``write_subgrid_sources`` record, as its table was built.

        ``baseline_dep_tif``: the regular dep_subgrid.tif of that table; pixels
        that differ from it are laid over the recorded sources.
        """
        path = Path(path)
        record = json.loads(path.read_text())
        self._sf.data_catalog.from_dict(
            {
                name: raster_catalog_entry(path.parent / uri)
                for name, uri in record["uris"].items()
            }
        )
        self.sources = record
        self.baseline_dep_tif = Path(baseline_dep_tif)

    @property
    def refined(self) -> bool:
        return self._built is not None

    def close_boundary_cells(self, cells: np.ndarray) -> None:
        """Make ``cells`` of the built mesh plain active cells (mask 1)."""
        if self._built is None:
            raise ValueError("close_boundary_cells: needs a built mesh")
        ds = self.qt.quadtree_grid.data
        mask = np.asarray(ds["mask"].values).copy()
        mask[cells] = 1
        ds["mask"] = ds["mask"].copy(data=mask)
        self._built.mask[cells] = 1

    def set_cell_elevation(self, z: np.ndarray) -> None:
        """Cell elevation per mesh cell of the built mesh, for readers of ``sfincs.nc``."""
        z = np.asarray(z, dtype=np.float32)
        if self._built is None or z.shape != (self._built.n_cells,):
            raise ValueError(
                "set_cell_elevation: needs a built mesh and one value per cell"
            )
        self._cell_z = z

    @classmethod
    def of(cls, sf) -> QuadtreeTwin:
        """The twin of ``sf``, created on first use."""
        if sf not in _TWINS:
            _TWINS[sf] = cls(sf)
        return _TWINS[sf]

    def _sync(self) -> None:
        if self._built is not None:
            ds = self.qt.quadtree_grid.data
            ds["z"] = ds["z"].copy(data=self._cell_z.astype(ds["z"].dtype))
            if Path(self.qt.root.path) != Path(self._sf.root.path):
                self.qt.root.set(str(self._sf.root.path), mode="w+")
            return
        params = {k: self._sf.config.get(k) for k in GRID_KEYS}
        params["rotation"] = params["rotation"] or 0.0
        if float(params["rotation"]) != 0.0:
            raise ValueError("rotated grids are not supported")
        if params != self._grid_params:
            self.qt.quadtree_grid.create(**params)
            self._grid_params = params
        mask = self._sf.grid.mask.values
        ds = self.qt.quadtree_grid.data
        ds["mask"] = ds["mask"].copy(
            data=np.asarray(mask).ravel(order="F").astype(ds["mask"].dtype)
        )
        if (
            "dep" in self._sf.grid.data
        ):  # cell elevation, for readers of the skeleton (SFINCS uses the table)
            dep = np.asarray(self._sf.grid.data["dep"].values).ravel(order="F")
            ds["z"] = ds["z"].copy(data=dep.astype(ds["z"].dtype))
        if Path(self.qt.root.path) != Path(self._sf.root.path):
            self.qt.root.set(str(self._sf.root.path), mode="w+")

    def mesh(self) -> Mesh:
        """The twin's mesh, with ``sf``'s current mask (one level) or the built mesh."""
        if self._built is not None:
            return self._built
        self._sync()
        return Mesh.from_quadtree(self.qt.quadtree_grid.data.ugrid.to_dataset())

    def cell_elevation(self) -> np.ndarray:
        """Cell elevation per mesh cell (``sf``'s dep, or as set on a built mesh), NaN where unset."""
        if self._built is not None:
            return self._cell_z.copy()
        self._sync()
        return np.asarray(self.qt.quadtree_grid.data["z"].values, dtype=np.float32)

    @property
    def table(self) -> xr.Dataset:
        return self.qt.quadtree_subgrid.data

    def create_subgrid(
        self, regular_elevation_list: list[dict] | None = None, **kwargs
    ) -> None:
        """Build the quadtree subgrid table; ``kwargs`` as for ``sf.subgrid.create``.

        On a built mesh hydromt writes one dep geotiff per level
        (``dep_subgrid_lev{level - 1}.tif``, read by ``LevelSubgrid``) when
        ``write_level_tifs`` (default: ``write_dep_tif``); the
        ``dep_subgrid.tif`` and ``manning_subgrid.tif`` that flood maps read are
        merged on ``sf``'s regular subgrid pixels from ``regular_elevation_list``
        (default ``elevation_list``), NaN outside the mesh.
        """
        self._sync()
        kwargs = {**SUBGRID_DEFAULTS, **kwargs}
        if self._built is not None:
            self._create_refined(regular_elevation_list, kwargs)
            return
        kwargs.pop("write_level_tifs", None)
        self.qt.quadtree_subgrid.create(**kwargs)
        tif_dir = Path(self._sf.root.path) / "subgrid"
        for src, dst in _TIFS.items():
            if (tif_dir / src).is_file():
                self._regular_tif(
                    tif_dir / src, tif_dir / dst, dst.startswith("manning"), kwargs
                )
                (tif_dir / src).unlink()

    def _create_refined(
        self, regular_elevation_list: list[dict] | None, kwargs: dict
    ) -> None:
        # The per-level geotiffs are full-frame rasters about 0.4 GB each on a
        # large delta; only LevelSubgrid reads them.
        write_level_tifs = kwargs.pop("write_level_tifs", kwargs.get("write_dep_tif"))
        self.qt.quadtree_subgrid.create(
            **{
                **kwargs,
                "write_dep_tif": bool(write_level_tifs),
                "write_man_tif": False,
            }
        )
        tif_dir = Path(self._sf.root.path) / "subgrid"
        if not write_level_tifs:  # an earlier build's, no longer matching the table
            for stale in tif_dir.glob("dep_subgrid_lev*.tif"):
                stale.unlink()
        regular = {
            **kwargs,
            "elevation_list": regular_elevation_list or kwargs["elevation_list"],
        }
        for flag, name, manning in (
            ("write_dep_tif", "dep_subgrid.tif", False),
            ("write_man_tif", "manning_subgrid.tif", True),
        ):
            if kwargs.get(flag):
                self._regular_tif_on_mesh(tif_dir / name, manning, regular)
            else:
                (tif_dir / name).unlink(missing_ok=True)

    def _regular_tif_on_mesh(
        self, dst: Path, manning: bool, kwargs: dict, tile_px: int = 2048
    ) -> None:
        import rasterio
        from affine import Affine
        from rasterio.windows import Window

        px = int(kwargs["nr_subgrid_pixels"])
        nmax, mmax = int(self._sf.config.get("nmax")), int(self._sf.config.get("mmax"))
        x0, y0, dx = (float(self._sf.config.get(k)) for k in ("x0", "y0", "dx"))
        dxp = dx / px
        height, width = nmax * px, mmax * px
        fresh_path(dst)
        profile = dict(
            driver="GTiff",
            width=width,
            height=height,
            count=1,
            dtype="float32",
            crs=f"EPSG:{int(self._sf.config.get('epsg'))}",
            transform=Affine(dxp, 0.0, x0, 0.0, dxp, y0),
            nodata=np.nan,
            tiled=True,
            blockxsize=256,
            blockysize=256,
            compress="deflate",
            BIGTIFF="IF_SAFER",
        )
        sources = self._parsed_sources(manning, kwargs)

        def tile(window: Window) -> np.ndarray:
            xs = x0 + (window.col_off + np.arange(window.width) + 0.5) * dxp
            ys = y0 + (window.row_off + np.arange(window.height) + 0.5) * dxp
            values = np.asarray(
                self._strip(xs, ys, manning, kwargs, sources), dtype=np.float32
            )
            xx, yy = np.meshgrid(xs, ys)
            values[self._built.locate(xx, yy) < 0] = np.nan
            return values

        windows = [
            Window(c0, r0, min(tile_px, width - c0), min(tile_px, height - r0))
            for r0 in range(0, height, tile_px)
            for c0 in range(0, width, tile_px)
        ]
        with rasterio.open(dst, "w", **profile) as out:
            for window, values in zip(
                windows, map_on_block_threads(tile, windows), strict=True
            ):
                out.write(values, 1, window=window)

    def subgrid_elevation(self, xs: np.ndarray, ys: np.ndarray, **kwargs) -> np.ndarray:
        """Merged subgrid elevation at pixel centres ``xs`` x ``ys`` (rows from the south).

        ``kwargs`` as for ``create_subgrid`` (``elevation_list``, ``nr_subgrid_pixels``);
        the builder's per-block merge on a few pixels.
        """
        return np.asarray(
            self._strip(xs, ys, False, {**SUBGRID_DEFAULTS, **kwargs}), dtype=np.float32
        )

    def _parsed_sources(self, manning: bool, kwargs: dict) -> dict:
        res = float(self._sf.config.get("dx")) / kwargs["nr_subgrid_pixels"]
        sources = {
            "elevation": self.qt._parse_elevation_list(
                kwargs["elevation_list"], res=res
            )
        }
        if manning and kwargs.get("roughness_list"):
            sources["roughness"] = self.qt._parse_roughness_list(
                kwargs["roughness_list"]
            )
        return sources

    def _strip(
        self,
        x: np.ndarray,
        y: np.ndarray,
        manning: bool,
        kwargs: dict,
        sources: dict | None = None,
    ) -> np.ndarray:
        # The quadtree builder's per-block steps (subgrid_quadtree_builder.py) on a few pixels.
        from hydromt_sfincs.workflows.merge import merge_multi_dataarrays

        sources = sources or self._parsed_sources(manning, kwargs)
        like = xr.DataArray(
            np.zeros((y.size, x.size), np.float32),
            coords={"y": y, "x": x},
            dims=("y", "x"),
        )
        like.raster.set_crs(int(self._sf.config.get("epsg")))
        dep = merge_multi_dataarrays(
            da_list=sources["elevation"],
            da_like=like,
            buffer_cells=kwargs.get("buffer_cells", 0),
            interp_method=kwargs.get("interp_method", "linear"),
        )
        dep = dep.raster.interpolate_na(method="rio_idw", extrapolate=True)
        dep = np.minimum(np.maximum(dep, kwargs["zmin"]), kwargs.get("zmax", 999999.0))
        if not manning:
            return dep.values
        fill = xr.where(
            dep >= kwargs["manning_level"],
            kwargs.get("manning_land", 0.04),
            kwargs.get("manning_water", 0.02),
        )
        if not kwargs.get("roughness_list"):
            return fill.values
        man = merge_multi_dataarrays(
            da_list=sources["roughness"],
            da_like=like,
            interp_method="linear",
            buffer_cells=kwargs.get("buffer_cells", 0),
        )
        return man.where(~np.isnan(man), fill).values

    def _regular_tif(self, src: Path, dst: Path, manning: bool, kwargs: dict) -> None:
        """Rewrite the builder's level-0 geotiff on the regular grid's pixels, NaN in inactive cells.

        The builder's raster starts half a cell before x0, y0 and leaves the last
        half cell along the east and north edges empty (each block is written
        without its trailing half cell); those pixels are filled here.
        """
        import rasterio
        from affine import Affine

        px = int(kwargs["nr_subgrid_pixels"])
        half = px // 2
        nmax, mmax = int(self._sf.config.get("nmax")), int(self._sf.config.get("mmax"))
        x0, y0, dx = (float(self._sf.config.get(k)) for k in ("x0", "y0", "dx"))
        dxp = dx / px
        height, width = nmax * px, mmax * px
        with rasterio.open(src) as s:
            values = s.read(
                1, window=rasterio.windows.Window(half, half, width, height)
            )
            profile = s.profile
        xs = x0 + (np.arange(width) + 0.5) * dxp
        ys = y0 + (np.arange(height) + 0.5) * dxp
        pad = (
            half + 3 * px
        )  # a wider template resamples the strip as the builder's block does
        values[:, -half:] = self._strip(xs[-pad:], ys, manning, kwargs)[:, -half:]
        values[-half:, :] = self._strip(xs, ys[-pad:], manning, kwargs)[-half:, :]
        active = np.repeat(
            np.repeat(np.asarray(self._sf.grid.mask.values) > 0, px, 0), px, 1
        )
        values[~active] = np.nan
        profile.update(
            width=width, height=height, transform=Affine(dxp, 0.0, x0, 0.0, dxp, y0)
        )
        with rasterio.open(fresh_path(dst), "w", **profile) as d:
            d.write(values.astype(np.float32), 1)

    def write_table(self, root: str | Path | None = None) -> None:
        root = Path(root or self._sf.root.path)
        table = self.table
        if not len(table.data_vars):
            raise ValueError("QuadtreeTwin.write_table: no subgrid table built")
        table.to_netcdf(fresh_path(root / SUBGRID_FILE), encoding=zlib_encoding(table))

    def write_grid(self, root: str | Path | None = None) -> None:
        self._sync()
        root = Path(root or self._sf.root.path)
        root.mkdir(parents=True, exist_ok=True)
        self.qt.quadtree_grid.write(str(root / QTR_FILE))
        # hydromt writes it uncompressed; SFINCS reads the zlib file unchanged.
        compress_netcdf(root / QTR_FILE)

    def write(self, root: str | Path | None = None, table: bool = True) -> None:
        """Write ``sfincs.nc`` (and the subgrid table) into ``root`` and point its sfincs.inp at them.

        On a built mesh also ``sfincs.ini`` from ``zsini`` (one value per cell,
        -9999 dry); its roughness is in the table, so the manningfile goes.
        """
        root = Path(root or self._sf.root.path)
        self.write_grid(root)
        if table:
            self.write_table(root)
        if self._built is None:
            write_quadtree_inp(root)
            return
        add = {}
        if self.zsini is not None:
            zsini = np.asarray(self.zsini, dtype=np.float32)
            if zsini.shape != (self._built.n_cells,):
                raise ValueError(
                    f"zsini: {zsini.shape}, the mesh has {self._built.n_cells} cells"
                )
            np.where(np.isfinite(zsini), zsini, np.float32(-9999.0)).astype(
                "<f4"
            ).tofile(root / "sfincs.ini")
            add["inifile"] = "sfincs.ini"
        write_quadtree_inp(root, drop=("manningfile", "inifile"), add=add)


class LevelSubgrid:
    """Per-cell subgrid elevation blocks from the per-level geotiffs of a built mesh's table.

    hydromt writes ``dep_subgrid_lev{level - 1}.tif`` on the level's uv-point
    grid, half a cell off the cell grid; a cell's block is located by
    coordinates. Blocks are rows from the south, as the paint grid. The builder
    leaves the trailing half cell of each level's outermost row and column
    unwritten; ``fill(xs, ys)`` (e.g. ``QuadtreeTwin.subgrid_elevation``) gives
    those pixels, merged at the same pixel centres.
    """

    def __init__(
        self,
        tif_dir: str | Path,
        mesh: Mesh,
        fill: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
    ):
        self._dir, self._mesh, self._open, self._fill = Path(tif_dir), mesh, {}, fill
        self.n_filled = 0

    def _src(self, level: int):
        import rasterio

        if level not in self._open:
            path = self._dir / f"dep_subgrid_lev{level - 1}.tif"
            if not path.is_file():
                raise FileNotFoundError(
                    f"{path}: no subgrid geotiff for mesh level {level}"
                )
            self._open[level] = rasterio.open(path)
        return self._open[level]

    def block(self, cell: int) -> np.ndarray:
        from rasterio.windows import Window

        mesh = self._mesh
        lev, size = int(mesh.level[cell]), float(mesh.size[cell])
        src = self._src(lev)
        t = src.transform
        n_px = int(round(size / abs(t.a)))
        x_w = mesh.x0 + (int(mesh.m[cell]) - 1) * size
        y_edge = mesh.y0 + (int(mesh.n[cell]) - (1 if t.e > 0 else 0)) * size
        col = int(round((x_w - t.c) / t.a))
        row = int(round((y_edge - t.f) / t.e))
        out = src.read(
            1, window=Window(col, row, n_px, n_px), boundless=True, fill_value=np.nan
        )
        out = out.astype(np.float32)
        out = out if t.e > 0 else out[::-1]
        if self._fill is not None and np.isnan(out).any():
            # A few pixels of context each side, as the builder's block has.
            px = size / n_px
            pad = np.arange(-n_px, 2 * n_px) + 0.5
            xs = x_w + pad * px
            ys = mesh.y0 + (int(mesh.n[cell]) - 1) * size + pad * px
            filled = self._fill(xs, ys)[n_px : 2 * n_px, n_px : 2 * n_px]
            out = np.where(np.isnan(out), filled, out).astype(np.float32)
            self.n_filled += 1
        return out

    def close(self) -> None:
        for src in self._open.values():
            src.close()
        self._open.clear()


def copy_subgrid_table(src_root: Path, dst_root: Path) -> bool:
    """Copy ``src_root``'s subgrid table into ``dst_root`` if both ``sfincs.nc`` hold the same mesh."""
    a = Mesh.from_quadtree(src_root / QTR_FILE).fingerprint()
    b = Mesh.from_quadtree(dst_root / QTR_FILE).fingerprint()
    if a != b:
        log.info("Mesh of %s differs: subgrid table not reusable", src_root)
        return False
    # Copies, not hard links: Snakemake touches a rule's outputs after the job,
    # and a linked output would make its own input newer than the outputs.
    for name in SUBGRID_TABLE_FILES:
        shutil.copyfile(src_root / name, fresh_path(dst_root / name))
    log.info("Subgrid table copied from %s (same mesh)", src_root)
    return True


def regular_mask(mesh: Mesh) -> xr.DataArray:
    """The one-level ``mesh`` as hydromt_sfincs' regular ``grid.mask`` (dims y, x; y ascending)."""
    if (mesh.level != 1).any():
        raise ValueError("regular_mask: the mesh has refined cells")
    values = np.zeros((mesh.nmax, mesh.mmax), dtype=np.uint8)
    values[mesh.n - 1, mesh.m - 1] = mesh.mask
    da = xr.DataArray(
        values,
        name="mask",
        coords={
            "y": ("y", mesh.y0 + (np.arange(mesh.nmax) + 0.5) * mesh.dx),
            "x": ("x", mesh.x0 + (np.arange(mesh.mmax) + 0.5) * mesh.dx),
        },
        dims=("y", "x"),
        attrs={"_FillValue": 0},
    )
    da.raster.set_crs(mesh.epsg)
    return da


def write_subgrid_sources(
    root: str | Path,
    catalog: dict,
    elevation_list: list[dict],
    regular_elevation_list: list[dict],
    roughness_list: list[dict],
) -> Path:
    """Record the sources a table in ``root`` was built from; paths relative to ``root``.

    ``catalog``: the data-catalog entries (name -> entry with "uri") the lists name.
    """
    root = Path(root)
    names = {d["elevation"] for d in elevation_list + regular_elevation_list} | {
        d["manning"] for d in roughness_list
    }
    record = {
        "elevation_list": elevation_list,
        "regular_elevation_list": regular_elevation_list,
        "roughness_list": roughness_list,
        "uris": {
            name: os.path.relpath(Path(catalog[name]["uri"]).resolve(), root.resolve())
            for name in sorted(names)
        },
    }
    out = root / SUBGRID_SOURCES_FILE
    out.write_text(json.dumps(record, indent=1))
    return out


def cell_min(mesh: Mesh, da: xr.DataArray) -> np.ndarray:
    """Per mesh cell, the lowest finite pixel of ``da`` whose centre lies in it (NaN if none)."""
    xx, yy = np.meshgrid(da.raster.xcoords.values, da.raster.ycoords.values)
    cell = mesh.locate(xx, yy).ravel()
    values = np.asarray(da.values, dtype=np.float64).ravel()
    keep = (cell >= 0) & np.isfinite(values)
    out = np.full(mesh.n_cells, np.inf)
    np.minimum.at(out, cell[keep], values[keep])
    return np.where(np.isfinite(out), out, np.nan)


def frame_mask(mesh: Mesh, grid_def: dict) -> xr.DataArray:
    """The regular frame of ``grid_def`` as a ``grid.mask``: each frame cell takes the mask code of the mesh cell at its centre."""
    frame = Mesh.from_grid_def(grid_def)
    if not (np.isclose(frame.x0, mesh.x0) and np.isclose(frame.y0, mesh.y0)):
        raise ValueError("frame_mask: the frame and the mesh have different origins")
    da = regular_mask(frame)
    xx, yy = np.meshgrid(da["x"].values, da["y"].values)
    cell = mesh.locate(xx, yy)
    da.values[:] = np.where(cell >= 0, mesh.mask[np.maximum(cell, 0)], 0).astype(
        np.uint8
    )
    return da


def set_regular_grid(sf, mesh: Mesh, grid_def: dict | None = None) -> None:
    """Give a SfincsModel read from a mesh model a regular ``grid`` (config and mask).

    One level: the mesh itself. Refined: the frame of ``grid_def`` with the mask
    code of the mesh cell at each frame cell centre (a raster template, not the model).
    """
    if (mesh.level != 1).any():
        if grid_def is None:
            raise ValueError(
                "set_regular_grid: a refined mesh needs the frame's grid_def"
            )
        mask = frame_mask(mesh, grid_def)
    else:
        mask = regular_mask(mesh)
    dx = float(mask["x"][1] - mask["x"][0])
    sf.grid.create(
        x0=mesh.x0,
        y0=mesh.y0,
        dx=dx,
        dy=dx,
        nmax=mask.shape[0],
        mmax=mask.shape[1],
        rotation=0.0,
        epsg=mesh.epsg,
    )
    sf.grid.set(mask, name="mask")


def mesh_grid_data(model_dir: str | Path) -> xr.Dataset:
    """A mesh model's mask, dep and manning painted on a raster of its finest cells.

    dep is ``sfincs.nc``'s z; manning the manningfile per active cell, else the
    cell mean of ``subgrid/manning_subgrid.tif`` (area-averaged onto the finest
    cells first). dep and manning are -9999 where unknown, mask 0 outside the mesh.
    """
    import rasterio
    from rasterio.warp import Resampling, reproject
    from src.mesh_paint import PaintGrid
    from src.sfincs_map import model_mesh
    from src.sfincs_run import parse_sfincs_inp

    model_dir = Path(model_dir)
    mesh = model_mesh(model_dir)
    paint = PaintGrid(mesh)
    inp = parse_sfincs_inp(model_dir / "sfincs.inp")
    coords = {
        "y": mesh.y0 + (np.arange(paint.shape[0]) + 0.5) * paint.dx,
        "x": mesh.x0 + (np.arange(paint.shape[1]) + 0.5) * paint.dx,
    }

    def painted(values: np.ndarray) -> xr.DataArray:
        v = np.where(np.isfinite(values), values, -9999.0).astype(np.float32)
        return xr.DataArray(
            paint.paint(v, np.float32(-9999.0)),
            coords=coords,
            dims=("y", "x"),
            attrs={"_FillValue": -9999.0},
        )

    with xr.open_dataset(model_dir / inp["qtrfile"].replace("\\", "/")) as ds:
        z = ds["z"].values.astype(float)
    data = {
        "mask": xr.DataArray(
            paint.paint(mesh.mask.astype(np.uint8), np.uint8(0)),
            coords=coords,
            dims=("y", "x"),
        ),
        "dep": painted(z),
    }
    man_tif = model_dir / "subgrid" / "manning_subgrid.tif"
    if "manningfile" in inp:
        man = np.full(mesh.n_cells, np.nan)
        man[mesh.active] = np.fromfile(
            model_dir / inp["manningfile"].replace("\\", "/"), dtype="<f4"
        )
        data["manning"] = painted(man)
    elif man_tif.exists():
        with rasterio.open(man_tif) as src:
            fine = np.full(paint.shape, np.nan, dtype=np.float32)
            reproject(
                src.read(1),
                fine,
                src_transform=src.transform,
                src_crs=src.crs,
                src_nodata=src.nodata,
                dst_transform=paint.transform,
                dst_crs=src.crs,
                dst_nodata=np.nan,
                resampling=Resampling.average,
            )
        has = (paint.cell >= 0) & np.isfinite(fine)
        n = np.bincount(paint.cell[has], minlength=mesh.n_cells)
        with np.errstate(invalid="ignore"):
            man = (
                np.bincount(paint.cell[has], weights=fine[has], minlength=mesh.n_cells)
                / n
            )
        data["manning"] = painted(np.where(mesh.active, man, np.nan))
    ds = xr.Dataset(data)
    ds.raster.set_crs(mesh.epsg)
    return ds
