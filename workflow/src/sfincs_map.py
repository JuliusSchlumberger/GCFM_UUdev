"""Read a SFINCS model's mesh and its sfincs_map.nc per cell, in Mesh order.

Regular runs (sfincs.inp with mskfile/indexfile) and quadtree runs (qtrfile)
are read the same way; entry points ``model_mesh``, ``MapCells`` and ``read_map``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr
from src.grid import Mesh
from src.sfincs_restart import read_ind
from src.sfincs_run import parse_sfincs_inp

QUADTREE_FACE_DIM = "nmesh2d_face"


def _input_path(model_dir: Path, value: str) -> Path:
    return model_dir / value.replace("\\", "/")


def model_mesh(model_dir: str | Path) -> Mesh:
    """Mesh, with its active mask, of the model whose sfincs.inp is in ``model_dir``."""
    model_dir = Path(model_dir)
    inp = parse_sfincs_inp(model_dir / "sfincs.inp")
    if "qtrfile" in inp:
        with xr.open_dataset(_input_path(model_dir, inp["qtrfile"])) as ds:
            return Mesh.from_quadtree(ds)
    missing = {"mskfile", "indexfile"} - inp.keys()
    if missing:
        raise ValueError(
            f"{model_dir / 'sfincs.inp'}: no qtrfile and no {sorted(missing)}"
        )
    if float(inp["dx"]) != float(inp["dy"]):
        raise ValueError(
            f"{model_dir / 'sfincs.inp'}: Mesh needs square cells (dx == dy)"
        )
    nmax, mmax = int(inp["nmax"]), int(inp["mmax"])
    ind0 = read_ind(_input_path(model_dir, inp["indexfile"]))
    msk = np.fromfile(_input_path(model_dir, inp["mskfile"]), dtype="u1")
    if msk.size != ind0.size:
        raise ValueError(
            f"{model_dir}: {msk.size} mask values for {ind0.size} active cells in the index file"
        )
    mask = np.zeros(nmax * mmax, dtype=np.int8)
    mask[ind0] = msk
    grid_def = {
        "x0": float(inp["x0"]),
        "y0": float(inp["y0"]),
        "dx": float(inp["dx"]),
        "nmax": nmax,
        "mmax": mmax,
        "epsg": int(float(inp["epsg"])),
        "rotation": float(inp.get("rotation", 0.0)),
    }
    return Mesh.from_grid_def(grid_def, mask.reshape((nmax, mmax), order="F"))


def same_mesh(model_dir_a: str | Path, model_dir_b: str | Path) -> bool:
    """Whether two models have the same cells and active mask (Mesh fingerprint)."""
    return (
        model_mesh(model_dir_a).fingerprint() == model_mesh(model_dir_b).fingerprint()
    )


class MapCells:
    """Positions of a sfincs_map.nc's cells in a Mesh, for reading variables per mesh cell.

    Regular maps have dims (n, m) with x/y centres; quadtree maps a face
    dimension with mesh2d_face_x/y. Map cells are matched on their centres;
    a mesh cell absent from the map (quadtree maps may omit inactive cells)
    reads as NaN.
    """

    def __init__(self, ds: xr.Dataset, mesh: Mesh):
        if QUADTREE_FACE_DIM in ds.dims:
            self.dims: tuple[str, ...] = (QUADTREE_FACE_DIM,)
            x, y = ds["mesh2d_face_x"].values, ds["mesh2d_face_y"].values
        else:
            self.dims = ("n", "m")
            x, y = ds["x"].values, ds["y"].values
        self.shape = x.shape
        x, y = x.ravel().astype(float), y.ravel().astype(float)
        cell = mesh.locate(x, y)
        if (cell < 0).any():
            raise ValueError(
                f"{int((cell < 0).sum())} map cell centre(s) lie outside the mesh"
            )
        # Float32 map coordinates: a few decimetres of rounding at UTM northings.
        off = np.maximum(np.abs(mesh.x[cell] - x), np.abs(mesh.y[cell] - y))
        if (off > 0.05 * mesh.size[cell]).any():
            raise ValueError(
                "map cell centres do not coincide with the mesh's: map of another mesh"
            )
        if np.unique(cell).size != cell.size:
            raise ValueError(
                "several map cells fall in one mesh cell: map of another mesh"
            )
        self.pos = np.full(mesh.n_cells, -1, dtype=np.int64)
        self.pos[cell] = np.arange(cell.size)

    def read(
        self, ds: xr.Dataset, var: str, cells: np.ndarray | None = None
    ) -> xr.DataArray:
        """``ds[var]`` at mesh ``cells`` (default all), the spatial dims replaced by a last dim "cell"."""
        pos = self.pos if cells is None else self.pos[np.asarray(cells)]
        on_map = pos >= 0
        take = np.where(on_map, pos, 0)
        if len(self.dims) == 1:
            index = {self.dims[0]: xr.DataArray(take, dims="cell")}
        else:
            n_idx, m_idx = np.unravel_index(take, self.shape)
            index = {
                "n": xr.DataArray(n_idx, dims="cell"),
                "m": xr.DataArray(m_idx, dims="cell"),
            }
        src = ds[var]
        if take.size > 0.1 * np.prod(self.shape):
            src = src.load()  # one read beats point-wise lazy indexing of most cells
        elif take.size:
            # Point-wise lazy indexing reads cell by cell (hours for 10^4 cells of a
            # 10^6-cell map); one contiguous read of the block spanning them instead.
            block = {
                d: slice(int(idx.min()), int(idx.max()) + 1) for d, idx in index.items()
            }
            src = src.isel(block).load()
            index = {d: idx - block[d].start for d, idx in index.items()}
        da = src.isel(index)
        if not on_map.all():
            da = da.where(xr.DataArray(on_map, dims="cell"))
        return da.transpose(..., "cell")


def max_over_time(da: xr.DataArray) -> np.ndarray:
    """Per-cell maximum over every non-cell dim, NaN where never finite."""
    return da.max(dim=[d for d in da.dims if d != "cell"]).values


def fold_max_fields(map_nc: str | Path, earlier_map_nc: str | Path) -> None:
    """Raise zsmax and zvolmax of map_nc in place to their maximum over both maps.

    For a run continued from a restart: map_nc then holds the maxima over the
    whole run. Both maps must share the mesh; dry cells carry the fill value
    (-99999), below any level.
    """
    import netCDF4

    with netCDF4.Dataset(earlier_map_nc) as old, netCDF4.Dataset(map_nc, "a") as new:
        for name in ("zsmax", "zvolmax"):
            if name not in new.variables or name not in old.variables:
                continue
            a, b = new[name], old[name]
            a.set_auto_mask(False)
            b.set_auto_mask(False)
            if a.shape[1:] != b.shape[1:]:
                raise ValueError(
                    f"fold_max_fields: {name} of {map_nc} and {earlier_map_nc} differ in shape"
                )
            a[:] = np.maximum(a[:], b[:].max(axis=0, keepdims=True))


def nearest_active_cells(mesh: Mesh, x, y) -> tuple[np.ndarray, np.ndarray]:
    """Active mesh cell nearest each point (mesh CRS) and the distance to its centre (m)."""
    from scipy.spatial import cKDTree

    active = np.flatnonzero(mesh.active)
    dist, k = cKDTree(np.column_stack([mesh.x[active], mesh.y[active]])).query(
        np.column_stack([np.asarray(x, dtype=float), np.asarray(y, dtype=float)])
    )
    return active[k], dist


def read_map(
    map_path: str | Path,
    var: str,
    cells: np.ndarray | None = None,
    decode_times: bool = True,
) -> xr.DataArray:
    """``var`` of a sfincs_map.nc at mesh ``cells`` (default all), dims (time-like, "cell").

    The mesh is that of the model in the map's directory. Cells absent from the
    map and SFINCS fill values (< -1000) read as NaN; coordinates x and y are
    the cell centres. Frames are read one at a time, so a few cells of a long
    compressed map read quickly.
    """
    map_path = Path(map_path)
    mesh = model_mesh(map_path.parent)
    cells = np.arange(mesh.n_cells) if cells is None else np.asarray(cells)
    with xr.open_dataset(map_path, decode_times=decode_times) as ds:
        map_cells = MapCells(ds, mesh)
        da = ds[var]
        lead = [d for d in da.dims if d not in map_cells.dims]
        if len(lead) > 1:
            raise ValueError(
                f"read_map: {var} has more than one non-spatial dim {lead}"
            )
        da = da.transpose(*lead, *map_cells.dims)
        pos = map_cells.pos[cells]
        on_map = pos >= 0
        take = np.where(on_map, pos, 0)

        def pick(frame) -> np.ndarray:
            v = np.asarray(frame, dtype=np.float32).reshape(-1)[take]
            return np.where(on_map & (v > -1000.0), v, np.nan)

        if lead:
            values = np.stack(
                [pick(da.isel({lead[0]: i}).values) for i in range(da.sizes[lead[0]])]
            )
            coords = {lead[0]: ds[lead[0]].values} if lead[0] in ds.coords else {}
        else:
            values, coords = pick(da.values), {}
    return xr.DataArray(
        values,
        dims=(*lead, "cell"),
        coords={
            **coords,
            "cell": cells,
            "x": ("cell", mesh.x[cells]),
            "y": ("cell", mesh.y[cells]),
        },
        name=var,
    )
