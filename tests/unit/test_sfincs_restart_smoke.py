"""Smoke tests for reading, writing and patching Fortran restart files in src.sfincs_restart."""

import struct

import numpy as np
import pytest
from src.grid import Mesh
from src.sfincs_restart import (
    patch_restart_zs,
    read_ind,
    read_restart_zs,
    write_restart_zs,
)

SHAPE = (4, 5)
GRID_DEF = {"x0": 0.0, "y0": 0.0, "dx": 10.0, "nmax": 4, "mmax": 5, "epsg": 32631}


def _record(payload: bytes) -> bytes:
    return struct.pack("<i", len(payload)) + payload + struct.pack("<i", len(payload))


def _fixture(tmp_path):
    active = np.ones(SHAPE, dtype=bool)
    active[0, 0] = False
    flat = np.flatnonzero(active.ravel(order="F")) + 1  # 1-based Fortran order
    ind_path = tmp_path / "sfincs.ind"
    np.concatenate([[flat.size], flat]).astype("<i4").tofile(ind_path)

    zs = np.linspace(0.0, 1.9, flat.size).astype("<f4")
    records = [
        np.array([7], dtype="<i4").tobytes(),
        zs.tobytes(),
        np.arange(2 * flat.size, dtype="<f4").tobytes(),
        np.array([1.5, 2.5], dtype="<f4").tobytes(),
    ]
    rst_path = tmp_path / "sfincs.rst"
    rst_path.write_bytes(b"".join(_record(r) for r in records))
    mesh = Mesh.from_grid_def(GRID_DEF, active.astype(np.int8))
    return ind_path, rst_path, flat, zs, records, mesh


def test_read_ind_returns_zero_based_flat_indices(tmp_path):
    ind_path, _, flat, _, _, _ = _fixture(tmp_path)
    ind0 = read_ind(ind_path)
    np.testing.assert_array_equal(ind0, flat - 1)
    assert ind0.min() >= 0


def test_patch_shifts_only_selected_zs_and_copies_other_records(tmp_path):
    _, rst_path, flat, zs, records, mesh = _fixture(tmp_path)
    select = (mesh.n >= 3) & (mesh.m >= 4)  # the cells of rows 2-3, columns 3-4
    dst = tmp_path / "out" / "patched.rst"
    n = patch_restart_zs(rst_path, dst, mesh, select, dz=-0.5)
    assert n == 4

    data = dst.read_bytes()
    pos, out_records = 0, []
    while pos < len(data):
        (length,) = struct.unpack_from("<i", data, pos)
        out_records.append(data[pos + 4 : pos + 4 + length])
        pos += length + 8
    assert len(out_records) == len(records)
    for i in (0, 2, 3):
        assert out_records[i] == records[i]

    rows, cols = np.unravel_index(flat - 1, SHAPE, order="F")
    hit = (rows >= 2) & (cols >= 3)
    new_zs = np.frombuffer(out_records[1], dtype="<f4")
    np.testing.assert_array_equal(new_zs[~hit], zs[~hit])
    np.testing.assert_allclose(new_zs[hit], zs[hit] - 0.5, atol=1e-6)


def test_empty_selection_round_trips_byte_identical(tmp_path):
    *_, rst_path, _, _, _, mesh = _fixture(tmp_path)
    dst = tmp_path / "copy.rst"
    n = patch_restart_zs(
        rst_path, dst, mesh, np.zeros(mesh.n_cells, dtype=bool), dz=1.0
    )
    assert n == 0
    assert dst.read_bytes() == rst_path.read_bytes()


def test_mismatched_record_markers_are_rejected(tmp_path):
    *_, rst_path, _, _, _, mesh = _fixture(tmp_path)
    bad = bytearray(rst_path.read_bytes())
    bad[4 + 4 : 4 + 4 + 4] = struct.pack("<i", 99)  # trailing marker of record 0
    rst_path.write_bytes(bytes(bad))
    with pytest.raises(ValueError, match="mismatched length markers"):
        patch_restart_zs(
            rst_path, tmp_path / "x.rst", mesh, np.ones(mesh.n_cells, bool), 0.1
        )


def test_restart_zs_round_trips_in_mesh_order(tmp_path):
    _, rst_path, flat, zs_file, _, mesh = _fixture(tmp_path)
    zs = read_restart_zs(rst_path, mesh)
    assert np.isnan(zs[~mesh.active]).all()
    assert np.array_equal(zs[mesh.active], zs_file)
    out = tmp_path / "out.rst"
    write_restart_zs(rst_path, out, mesh, zs + 1.0)
    np.testing.assert_allclose(
        read_restart_zs(out, mesh)[mesh.active], zs_file + 1.0, rtol=1e-6
    )
    src, dst = rst_path.read_bytes(), out.read_bytes()
    after_zs = 12 + 8 + 4 * flat.size
    assert len(src) == len(dst)
    assert src[:12] == dst[:12] and src[after_zs:] == dst[after_zs:]


def test_restart_of_another_mesh_is_rejected(tmp_path):
    _, rst_path, *_ = _fixture(tmp_path)
    with pytest.raises(ValueError, match="another mesh"):
        read_restart_zs(rst_path, Mesh.from_grid_def(GRID_DEF))
