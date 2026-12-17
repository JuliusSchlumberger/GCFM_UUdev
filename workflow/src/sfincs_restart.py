"""Read and patch the water level in a SFINCS binary restart (.rst) file.

Per mesh cell: read_restart_zs, write_restart_zs and patch_restart_zs.

The format is undocumented; this layout was reverse-engineered and validated on
basin 2433835 (byte-exact round-trip; zs matches mod.grid.mask in sfincs.ind
order on all 263,907 cells, zs-zb >= 0 everywhere, ~46% of cells dry).

Fortran unformatted sequential records, each `[int32 length][data][int32 length]`
(both length markers must match):
    0: 1 int32   (unidentified header/flag)
    1: N float32 (zs, water surface elevation, one value per ACTIVE cell,
                  in sfincs.ind's active-cell order)
    2: ~2N float32 (unidentified, likely flux/velocity state)
    3: small float32 array (unidentified)
Only record 1 (zs) is modified; every other record is copied byte-for-byte.

sfincs.ind: a header int32 (active-cell count) followed by that many int32
1-based FORTRAN (column-major) flat indices into the (nmax, mmax) grid:
`np.unravel_index(ind - 1, (nmax, mmax), order="F")` gives each active cell's
(row, col), in zs order. mod.grid.mask has the same (nmax, mmax) grid.
"""

from __future__ import annotations

import struct
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from src.grid import Mesh


def _read_records(path: Path) -> list[bytes]:
    """Parse a Fortran unformatted sequential file into its raw data records."""
    with open(path, "rb") as f:
        data = f.read()

    records: list[bytes] = []
    pos = 0
    while pos < len(data):
        if pos + 4 > len(data):
            raise ValueError(f"{path}: truncated record header at byte {pos}")
        (rec_len,) = struct.unpack_from("<i", data, pos)
        start = pos + 4
        end = start + rec_len
        if end + 4 > len(data):
            raise ValueError(
                f"{path}: record at byte {pos} claims length {rec_len}, exceeds file size"
            )
        (rec_len2,) = struct.unpack_from("<i", data, end)
        if rec_len2 != rec_len:
            raise ValueError(
                f"{path}: record at byte {pos} has mismatched length markers "
                f"({rec_len} != {rec_len2}) -- not a valid Fortran unformatted file, "
                f"or this format assumption is wrong for this file"
            )
        records.append(data[start:end])
        pos = end + 4
    return records


def _write_records(path: Path, records: list[bytes]) -> None:
    out = bytearray()
    for rec in records:
        n = len(rec)
        out += struct.pack("<i", n) + rec + struct.pack("<i", n)
    with open(path, "wb") as f:
        f.write(bytes(out))


def read_ind(ind_path: Path) -> np.ndarray:
    """0-based (row, col) for each active cell, in sfincs.ind's own order.

    Returns:
        (rows, cols): two (n_active,) int arrays.
    """
    ind_raw = np.fromfile(ind_path, dtype="<i4")
    n_active = int(ind_raw[0])
    if len(ind_raw) - 1 != n_active:
        raise ValueError(
            f"{ind_path}: header count {n_active} does not match "
            f"{len(ind_raw) - 1} index entries actually present"
        )
    return ind_raw[1:] - 1  # 1-based Fortran -> 0-based flat index


def patch_restart_zs(
    src_rst_path: Path,
    dst_rst_path: Path,
    mesh: Mesh,
    active_cell_mask: np.ndarray,
    dz: np.ndarray | float,
) -> int:
    """Write a copy of `src_rst_path` with zs shifted by `dz` where the mask is True.

    Everything but zs is byte-identical; `src_rst_path` is never modified in place.
    `mesh` is the one-level mesh of the model the restart belongs to.
    `active_cell_mask` is an (nmax, mmax) bool array (rows as mod.grid.mask), True
    where zs is shifted. `dz` is a scalar or (nmax, mmax) array in metres added to
    zs (negative to follow a DEM lowering). Returns the number of active cells patched.
    """
    grid_shape = (mesh.nmax, mesh.mmax)
    if active_cell_mask.shape != grid_shape:
        raise ValueError(
            f"active_cell_mask shape {active_cell_mask.shape} != mesh (nmax, mmax) {grid_shape}"
        )
    rows, cols = mesh.n - 1, mesh.m - 1
    zs = read_restart_zs(src_rst_path, mesh).astype(np.float64)
    select = active_cell_mask[rows, cols] & mesh.active
    zs[select] += dz if np.isscalar(dz) else np.asarray(dz)[rows, cols][select]
    write_restart_zs(src_rst_path, dst_rst_path, mesh, zs)
    return int(select.sum())


def _zs_record(records: list[bytes], rst_path: Path, n_active: int) -> np.ndarray:
    if len(records) < 2 or len(records[1]) != 4 * n_active:
        size = len(records[1]) // 4 if len(records) > 1 else 0
        raise ValueError(
            f"{rst_path}: zs record holds {size} cells, the mesh {n_active} active cells: "
            f"restart of another mesh"
        )
    return np.frombuffer(records[1], dtype="<f4")


def read_restart_zs(rst_path: str | Path, mesh: Mesh) -> np.ndarray:
    """Water level per mesh cell from a restart, NaN at inactive cells.

    zs is stored per active cell in Mesh order: sfincs.ind's ascending order
    on a regular grid, the quadtree file's order on a quadtree.
    """
    rst_path = Path(rst_path)
    zs_active = _zs_record(_read_records(rst_path), rst_path, int(mesh.active.sum()))
    out = np.full(mesh.n_cells, np.nan, dtype=np.float32)
    out[mesh.active] = zs_active
    return out


def write_restart_zs(
    src_rst_path: str | Path, dst_rst_path: str | Path, mesh: Mesh, zs: np.ndarray
) -> None:
    """Write a copy of ``src_rst_path`` with water level ``zs`` (per mesh cell) at the active cells."""
    src_rst_path = Path(src_rst_path)
    records = _read_records(src_rst_path)
    _zs_record(records, src_rst_path, int(mesh.active.sum()))
    zs_active = np.asarray(zs)[mesh.active]
    if not np.isfinite(zs_active).all():
        raise ValueError("write_restart_zs: zs is not finite at every active cell")
    records[1] = zs_active.astype("<f4").tobytes()
    dst_rst_path = Path(dst_rst_path)
    dst_rst_path.parent.mkdir(parents=True, exist_ok=True)
    _write_records(dst_rst_path, records)
