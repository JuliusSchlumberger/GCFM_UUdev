"""Read a SFINCS model's mesh and its sfincs_map.nc per cell, in Mesh order.

Regular runs (sfincs.inp with mskfile/indexfile) and quadtree runs (qtrfile)
are read the same way; entry points ``model_mesh`` and ``MapCells``.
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
        da = src.isel(index)
        if not on_map.all():
            da = da.where(xr.DataArray(on_map, dims="cell"))
        return da.transpose(..., "cell")


def max_over_time(da: xr.DataArray) -> np.ndarray:
    """Per-cell maximum over every non-cell dim, NaN where never finite."""
    return da.max(dim=[d for d in da.dims if d != "cell"]).values
