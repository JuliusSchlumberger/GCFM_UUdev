"""Smoke tests for src.grid.Mesh against hydromt_sfincs quadtree grids on synthetic domains."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import box
from src.grid import Mesh

EPSG = 32631
X0, Y0, DX, NMAX, MMAX = 300000.0, 4500000.0, 400.0, 5, 6


def _hydromt_quadtree(tmp_path: Path, refine: bool) -> Path:
    from hydromt_sfincs import SfincsModel

    sf = SfincsModel(root=str(tmp_path / "model"), mode="w+")
    polygons = None
    if refine:  # a two-level patch inside a one-level patch, away from the domain edge
        polygons = gpd.GeoDataFrame(
            {"refinement_level": [1, 2]},
            geometry=[
                box(X0 + 900, Y0 + 500, X0 + 1700, Y0 + 1300),
                box(X0 + 1100, Y0 + 700, X0 + 1300, Y0 + 900),
            ],
            crs=EPSG,
        )
    sf.quadtree_grid.create(
        x0=X0,
        y0=Y0,
        nmax=NMAX,
        mmax=MMAX,
        dx=DX,
        dy=DX,
        rotation=0.0,
        epsg=EPSG,
        refinement_polygons=polygons,
    )
    path = tmp_path / "sfincs.nc"
    sf.quadtree_grid.write(str(path))
    return path


def _grid_def() -> dict:
    return {
        "x0": X0,
        "y0": Y0,
        "dx": DX,
        "nmax": NMAX,
        "mmax": MMAX,
        "epsg": EPSG,
        "rotation": 0.0,
    }


def test_one_level_mesh_equals_hydromt_unrefined_quadtree(tmp_path):
    qt = Mesh.from_quadtree(_hydromt_quadtree(tmp_path, refine=False))
    reg = Mesh.from_grid_def(_grid_def())
    for name in (
        "level",
        "n",
        "m",
        "x",
        "y",
        "face_a",
        "face_b",
        "face_dir",
        "face_length",
    ):
        assert np.array_equal(getattr(qt, name), getattr(reg, name)), name
    assert qt.epsg == EPSG
    assert reg.n_faces == (MMAX - 1) * NMAX + (NMAX - 1) * MMAX


def test_one_level_mesh_has_sfincs_ind_order():
    reg = Mesh.from_grid_def(_grid_def())
    assert np.array_equal((reg.m - 1) * NMAX + (reg.n - 1), np.arange(NMAX * MMAX))


def test_refined_mesh_neighbours_match_hydromt(tmp_path):
    mesh = Mesh.from_quadtree(
        _hydromt_quadtree(tmp_path, refine=True)
    )  # raises if mu/nu arrays differ
    assert set(np.unique(mesh.level)) == {1, 2, 3}
    assert mesh.cell_area_m2.sum() == pytest.approx(NMAX * MMAX * DX**2)


def test_refined_faces_cover_every_shared_side(tmp_path):
    mesh = Mesh.from_quadtree(_hydromt_quadtree(tmp_path, refine=True))
    seg = mesh.face_segments()
    length = np.hypot(seg[:, 2] - seg[:, 0], seg[:, 3] - seg[:, 1])
    assert np.allclose(length, mesh.face_length)
    # the right side of every cell not on the domain's east edge is covered exactly once
    east = mesh.x + 0.5 * mesh.size >= X0 + MMAX * DX - 1e-6
    u = mesh.face_dir == 0
    a_right = np.zeros(mesh.n_cells)
    np.add.at(a_right, mesh.face_a[u], mesh.face_length[u])
    assert np.allclose(a_right[~east], mesh.size[~east])
    assert not a_right[east].any()


def test_face_segments_lie_on_the_shared_side(tmp_path):
    mesh = Mesh.from_quadtree(_hydromt_quadtree(tmp_path, refine=True))
    seg = mesh.face_segments()
    mid_x, mid_y = 0.5 * (seg[:, 0] + seg[:, 2]), 0.5 * (seg[:, 1] + seg[:, 3])
    eps = 1e-6
    u = mesh.face_dir == 0
    left = mesh.locate(mid_x - eps * u, mid_y - eps * ~u)
    right = mesh.locate(mid_x + eps * u, mid_y + eps * ~u)
    assert np.array_equal(left, mesh.face_a)
    assert np.array_equal(right, mesh.face_b)


def test_locate_returns_the_containing_cell(tmp_path):
    mesh = Mesh.from_quadtree(_hydromt_quadtree(tmp_path, refine=True))
    rng = np.random.default_rng(0)
    x = rng.uniform(X0, X0 + MMAX * DX, 500)
    y = rng.uniform(Y0, Y0 + NMAX * DX, 500)
    idx = mesh.locate(x, y)
    assert (idx >= 0).all()
    assert (np.abs(x - mesh.x[idx]) <= 0.5 * mesh.size[idx]).all()
    assert (np.abs(y - mesh.y[idx]) <= 0.5 * mesh.size[idx]).all()


def test_locate_outside_the_mesh_returns_minus_one():
    mesh = Mesh.from_grid_def(_grid_def())
    assert (mesh.locate([X0 - 1, X0 + MMAX * DX + 1], [Y0 + 10, Y0 + 10]) == -1).all()


def test_cut_inactive_keeps_order_and_drops_their_faces():
    mask = np.ones((NMAX, MMAX), dtype=np.int8)
    mask[0, :] = 0
    mesh = Mesh.from_grid_def(_grid_def(), mask)
    cut = mesh.cut_inactive()
    assert cut.n_cells == mesh.active.sum()
    assert np.array_equal(cut.x, mesh.x[mesh.active])
    assert cut.n_faces == (MMAX - 1) * (NMAX - 1) + (NMAX - 2) * MMAX
    assert (cut.locate(mesh.x[~mesh.active], mesh.y[~mesh.active]) == -1).all()


def test_fingerprint_changes_with_the_mask():
    mask = np.ones((NMAX, MMAX), dtype=np.int8)
    a = Mesh.from_grid_def(_grid_def(), mask).fingerprint()
    mask[2, 3] = 2
    assert Mesh.from_grid_def(_grid_def(), mask).fingerprint() != a
    assert Mesh.from_grid_def(_grid_def(), np.ones((NMAX, MMAX))).fingerprint() == a


def test_mesh_rejects_cells_out_of_hydromt_order():
    with pytest.raises(ValueError, match="ordered"):
        Mesh(X0, Y0, DX, NMAX, MMAX, EPSG, [1, 1], [2, 1], [1, 1], [1, 1])
