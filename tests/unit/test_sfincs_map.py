"""Tests for src.sfincs_map and the Mesh-ordered restart functions of src.sfincs_restart."""

import struct

import numpy as np
import pytest
import xarray as xr
from src.sfincs_map import MapCells, max_over_time, model_mesh, same_mesh
from src.sfincs_restart import read_restart_zs, write_restart_zs

X0, Y0, DX, NMAX, MMAX = 1000.0, 2000.0, 50.0, 4, 6


def _regular_model(root, mask):
    """Write sfincs.inp, sfincs.ind and sfincs.msk of a regular model with ``mask`` (nmax, mmax)."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "sfincs.inp").write_text(
        f"x0 = {X0}\ny0 = {Y0}\ndx = {DX}\ndy = {DX}\nnmax = {NMAX}\nmmax = {MMAX}\n"
        "epsg = 32631\nmskfile = sfincs.msk\nindexfile = sfincs.ind\n"
    )
    flat = mask.ravel(order="F")
    active = np.flatnonzero(flat)
    np.r_[active.size, active + 1].astype("<i4").tofile(root / "sfincs.ind")
    flat[active].astype("u1").tofile(root / "sfincs.msk")


def _mask():
    mask = np.ones((NMAX, MMAX), dtype=np.int8)
    mask[0, :2] = 0
    mask[3, 5] = 2
    return mask


def _regular_map(zs):
    n, m = np.meshgrid(np.arange(NMAX), np.arange(MMAX), indexing="ij")
    return xr.Dataset(
        {"zs": (("time", "n", "m"), zs)},
        coords={
            "x": (("n", "m"), X0 + (m + 0.5) * DX),
            "y": (("n", "m"), Y0 + (n + 0.5) * DX),
        },
    )


def _rst(path, zs_active):
    recs = [
        struct.pack("<i", 7),
        zs_active.astype("<f4").tobytes(),
        np.zeros(5, "<f4").tobytes(),
    ]
    path.write_bytes(
        b"".join(
            struct.pack("<i", len(r)) + r + struct.pack("<i", len(r)) for r in recs
        )
    )


def test_regular_model_mesh_has_the_written_mask(tmp_path):
    _regular_model(tmp_path, _mask())
    mesh = model_mesh(tmp_path)
    assert mesh.n_cells == NMAX * MMAX
    assert np.array_equal(mesh.mask, _mask().ravel(order="F"))


def test_regular_map_reads_in_mesh_order(tmp_path):
    _regular_model(tmp_path, _mask())
    mesh = model_mesh(tmp_path)
    zs = np.random.default_rng(0).random((3, NMAX, MMAX))
    ds = _regular_map(zs)
    out = MapCells(ds, mesh).read(ds, "zs")
    assert out.dims == ("time", "cell")
    assert np.array_equal(out.values, zs[:, mesh.n - 1, mesh.m - 1])
    assert np.array_equal(max_over_time(out), zs.max(axis=0)[mesh.n - 1, mesh.m - 1])


def test_quadtree_map_in_any_order_without_inactive_cells_reads_nan_there(tmp_path):
    _regular_model(tmp_path, _mask())
    mesh = model_mesh(tmp_path)
    keep = np.flatnonzero(mesh.active)[::-1]
    zs = np.arange(keep.size, dtype=float)[None, :]
    ds = xr.Dataset(
        {"zs": (("time", "nmesh2d_face"), zs)},
        coords={
            "mesh2d_face_x": ("nmesh2d_face", mesh.x[keep]),
            "mesh2d_face_y": ("nmesh2d_face", mesh.y[keep]),
        },
    )
    out = MapCells(ds, mesh).read(ds, "zs").values[0]
    assert np.array_equal(out[keep], zs[0])
    assert np.isnan(out[~mesh.active]).all()


def test_map_of_a_shifted_grid_is_rejected(tmp_path):
    _regular_model(tmp_path, _mask())
    ds = _regular_map(np.zeros((1, NMAX, MMAX)))
    ds = ds.assign_coords(x=ds["x"] + 0.3 * DX)
    with pytest.raises(ValueError, match="another mesh"):
        MapCells(ds, model_mesh(tmp_path))


def test_same_mesh_follows_the_mask(tmp_path):
    _regular_model(tmp_path / "a", _mask())
    _regular_model(tmp_path / "b", _mask())
    other = _mask()
    other[2, 2] = 0
    _regular_model(tmp_path / "c", other)
    assert same_mesh(tmp_path / "a", tmp_path / "b")
    assert not same_mesh(tmp_path / "a", tmp_path / "c")


def test_restart_zs_round_trips_in_mesh_order(tmp_path):
    _regular_model(tmp_path, _mask())
    mesh = model_mesh(tmp_path)
    n_active = int(mesh.active.sum())
    _rst(tmp_path / "a.rst", np.arange(n_active, dtype=float))
    zs = read_restart_zs(tmp_path / "a.rst", mesh)
    assert np.isnan(zs[~mesh.active]).all()
    assert np.array_equal(zs[mesh.active], np.arange(n_active))
    write_restart_zs(tmp_path / "a.rst", tmp_path / "b.rst", mesh, zs + 1.0)
    assert np.array_equal(
        read_restart_zs(tmp_path / "b.rst", mesh)[mesh.active],
        np.arange(n_active) + 1.0,
    )
    src, dst = (tmp_path / "a.rst").read_bytes(), (tmp_path / "b.rst").read_bytes()
    assert len(src) == len(dst) and src[:12] == dst[:12] and src[-28:] == dst[-28:]


def test_restart_of_another_mesh_is_rejected(tmp_path):
    _regular_model(tmp_path, _mask())
    _rst(tmp_path / "a.rst", np.zeros(5))
    with pytest.raises(ValueError, match="another mesh"):
        read_restart_zs(tmp_path / "a.rst", model_mesh(tmp_path))
