"""Write SFINCS models as quadtree meshes and give readers their regular raster template.

Rules 11 and 12a build a regular hydromt model in memory; ``QuadtreeTwin`` writes
its grid as a one-level ``sfincs.nc`` with a quadtree subgrid table.
"""

from __future__ import annotations

import logging
import shutil
import weakref
from pathlib import Path

import hydromt  # noqa: F401  (registers the .raster accessor)
import numpy as np
import xarray as xr
from src.grid import Mesh
from src.hydromt_sfincs_patch import SUBGRID_ZLIB_LEVEL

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
SUBGRID_DEFAULTS = {"max_gradient": 99999.0, "zmin": -99999.0, "manning_level": 0.0}
_TIFS = {
    "dep_subgrid_lev0.tif": "dep_subgrid.tif",
    "manning_subgrid_lev0.tif": "manning_subgrid.tif",
}


def write_quadtree_inp(root: str | Path) -> None:
    """Point ``root``'s sfincs.inp at ``sfincs.nc`` and delete the regular grid files it named."""
    root = Path(root)
    inp = root / "sfincs.inp"
    lines = inp.read_text().splitlines()
    keep, removed = [], []
    for line in lines:
        key = line.partition("=")[0].strip().lower()
        if key in REGULAR_GRID_KEYS:
            removed.append(line.partition("=")[2].strip())
        elif key != "qtrfile":
            keep.append(line)
    keep.append(f"{'qtrfile':<20} = {QTR_FILE}")
    inp.write_text("\n".join(keep) + "\n")
    for name in removed:
        path = root / name.replace("\\", "/")
        if path.parent == root and path.is_file():
            path.unlink()


class QuadtreeTwin:
    """One-level quadtree copy of a regular SfincsModel's grid and mask, with its subgrid table.

    The twin shares ``sf``'s data catalog and root, so its subgrid geotiffs land in
    ``<root>/subgrid`` like the regular builder's. Call ``write`` after every
    ``sf.write()``.
    """

    def __init__(self, sf):
        from hydromt_sfincs import SfincsModel

        self._sf = sf
        self.qt = SfincsModel(root=str(sf.root.path), mode="w+", write_gis=False)
        self.qt.data_catalog = sf.data_catalog
        self._grid_params: dict | None = None

    @classmethod
    def of(cls, sf) -> QuadtreeTwin:
        """The twin of ``sf``, created on first use."""
        if sf not in _TWINS:
            _TWINS[sf] = cls(sf)
        return _TWINS[sf]

    def _sync(self) -> None:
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
        """The twin's mesh, with ``sf``'s current mask."""
        self._sync()
        return Mesh.from_quadtree(self.qt.quadtree_grid.data.ugrid.to_dataset())

    def cell_elevation(self) -> np.ndarray:
        """Cell elevation per mesh cell (``sf``'s dep), NaN where unset."""
        self._sync()
        return np.asarray(self.qt.quadtree_grid.data["z"].values, dtype=np.float32)

    @property
    def table(self) -> xr.Dataset:
        return self.qt.quadtree_subgrid.data

    def create_subgrid(self, **kwargs) -> None:
        """Build the quadtree subgrid table; ``kwargs`` as for ``sf.subgrid.create``."""
        self._sync()
        kwargs = {**SUBGRID_DEFAULTS, **kwargs}
        self.qt.quadtree_subgrid.create(**kwargs)
        tif_dir = Path(self._sf.root.path) / "subgrid"
        for src, dst in _TIFS.items():
            if (tif_dir / src).is_file():
                self._regular_tif(
                    tif_dir / src, tif_dir / dst, dst.startswith("manning"), kwargs
                )
                (tif_dir / src).unlink()

    def _strip(
        self, x: np.ndarray, y: np.ndarray, manning: bool, kwargs: dict
    ) -> np.ndarray:
        # The quadtree builder's per-block steps (subgrid_quadtree_builder.py) on a few pixels.
        from hydromt_sfincs.workflows.merge import merge_multi_dataarrays

        res = float(self._sf.config.get("dx")) / kwargs["nr_subgrid_pixels"]
        like = xr.DataArray(
            np.zeros((y.size, x.size), np.float32),
            coords={"y": y, "x": x},
            dims=("y", "x"),
        )
        like.raster.set_crs(int(self._sf.config.get("epsg")))
        dep = merge_multi_dataarrays(
            da_list=self.qt._parse_elevation_list(kwargs["elevation_list"], res=res),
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
            da_list=self.qt._parse_roughness_list(kwargs["roughness_list"]),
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
        with rasterio.open(dst, "w", **profile) as d:
            d.write(values.astype(np.float32), 1)

    def write_table(self, root: str | Path | None = None) -> None:
        root = Path(root or self._sf.root.path)
        table = self.table
        if not len(table.data_vars):
            raise ValueError("QuadtreeTwin.write_table: no subgrid table built")
        root.mkdir(parents=True, exist_ok=True)
        encoding = {
            v: {"zlib": True, "complevel": SUBGRID_ZLIB_LEVEL} for v in table.data_vars
        }
        table.to_netcdf(root / SUBGRID_FILE, encoding=encoding)

    def write_grid(self, root: str | Path | None = None) -> None:
        self._sync()
        root = Path(root or self._sf.root.path)
        root.mkdir(parents=True, exist_ok=True)
        self.qt.quadtree_grid.write(str(root / QTR_FILE))

    def write(self, root: str | Path | None = None, table: bool = True) -> None:
        """Write ``sfincs.nc`` (and the subgrid table) into ``root`` and point its sfincs.inp at them."""
        root = Path(root or self._sf.root.path)
        self.write_grid(root)
        if table:
            self.write_table(root)
        write_quadtree_inp(root)


def copy_subgrid_table(src_root: Path, dst_root: Path) -> bool:
    """Copy ``src_root``'s subgrid table into ``dst_root`` if both ``sfincs.nc`` hold the same mesh."""
    a = Mesh.from_quadtree(src_root / QTR_FILE).fingerprint()
    b = Mesh.from_quadtree(dst_root / QTR_FILE).fingerprint()
    if a != b:
        log.info("Mesh of %s differs: subgrid table not reusable", src_root)
        return False
    for name in SUBGRID_TABLE_FILES:
        (dst_root / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src_root / name, dst_root / name)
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


def set_regular_grid(sf, mesh: Mesh) -> None:
    """Give a SfincsModel read from a one-level mesh model its regular ``grid`` (config and mask)."""
    if (mesh.level != 1).any():
        raise ValueError("set_regular_grid: the mesh has refined cells")
    sf.grid.create(
        x0=mesh.x0,
        y0=mesh.y0,
        dx=mesh.dx,
        dy=mesh.dx,
        nmax=mesh.nmax,
        mmax=mesh.mmax,
        rotation=0.0,
        epsg=mesh.epsg,
    )
    sf.grid.set(regular_mask(mesh), name="mask")


def regular_grid_data(model_dir: str | Path) -> xr.Dataset:
    """A one-level mesh model's mask, dep and manning as hydromt_sfincs' regular ``grid.data``.

    dep is ``sfincs.nc``'s z, manning the manningfile (per active cell, mesh order);
    both are -9999 where unknown.
    """
    from src.sfincs_map import model_mesh
    from src.sfincs_run import parse_sfincs_inp

    model_dir = Path(model_dir)
    mesh = model_mesh(model_dir)
    mask = regular_mask(mesh)
    inp = parse_sfincs_inp(model_dir / "sfincs.inp")
    rows, cols = mesh.n - 1, mesh.m - 1

    def on_grid(values: np.ndarray) -> xr.DataArray:
        out = np.full(mask.shape, -9999.0, dtype=np.float32)
        out[rows, cols] = np.where(np.isfinite(values), values, -9999.0)
        return mask.copy(data=out).rename(None).assign_attrs(_FillValue=-9999.0)

    with xr.open_dataset(model_dir / inp["qtrfile"].replace("\\", "/")) as ds:
        dep = on_grid(ds["z"].values)
    data = {"mask": mask, "dep": dep}
    if "manningfile" in inp:
        man = np.full(mesh.n_cells, np.nan)
        man[mesh.active] = np.fromfile(
            model_dir / inp["manningfile"].replace("\\", "/"), dtype="<f4"
        )
        data["manning"] = on_grid(man)
    ds = xr.Dataset(data)
    ds.raster.set_crs(mesh.epsg)
    return ds
