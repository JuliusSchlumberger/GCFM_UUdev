"""Tests for the inland river exit rating and exit levels in src.river_exit."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import Point
from src.river_exit import (
    RIVER_EXIT_FILE,
    add_exit_levels,
    exit_cells,
    exit_level_m,
    exit_rating,
    max_sea_level_m,
    read_sea_bnd,
    read_sea_bzs,
    sea_bnd_indices,
    sea_boundary_cells,
)

CELL_M = 100.0
NCOL, NROW = 20, 10


def _mesh():
    # 100 m cells; sea (mask 2) along the west edge, a river exit (mask 2) on the east
    # edge at y 450-550 m, the rest active.
    cx, cy = np.meshgrid(np.arange(NCOL) * CELL_M + 50, np.arange(NROW) * CELL_M + 50)
    cx, cy = cx.ravel(), cy.ravel()
    mask = np.ones(cx.size, int)
    mask[cx == 50] = 2
    mask[(cx == NCOL * CELL_M - 50) & (np.abs(cy - 500) < 100)] = 2
    return cx, cy, mask


def _write_qtr(path, cx, cy, mask):
    h = CELL_M / 2
    nodes_x = np.stack([cx - h, cx + h, cx + h, cx - h], 1).ravel()
    nodes_y = np.stack([cy - h, cy - h, cy + h, cy + h], 1).ravel()
    xr.Dataset(
        {
            "mesh2d_face_nodes": (
                ("nFaces", "nMax"),
                np.arange(cx.size * 4).reshape(-1, 4),
            ),
            "mesh2d_node_x": ("nNodes", nodes_x),
            "mesh2d_node_y": ("nNodes", nodes_y),
            "mask": ("nFaces", mask),
        }
    ).to_netcdf(path)


def _rating(**kw):
    row = dict(
        reach_id="9",
        node=5,
        x=NCOL * CELL_M - 50,
        y=450.0,
        bed_m=-1.0,
        level_mean_m=3.0,
        level_design_m=7.0,
        q_in_mean_m3s=100.0,
        q_in_design_m3s=1000.0,
        radius_m=160.0,
    )
    row.update(kw)
    return pd.DataFrame([row])


def test_rating_passes_through_both_gvf_levels_and_rises_with_inflow():
    q = np.array([10.0, 100.0, 400.0, 1000.0, 2000.0])
    level = exit_level_m(_rating(), q)[:, 0]
    assert level[1] == pytest.approx(3.0) and level[3] == pytest.approx(7.0)
    assert (np.diff(level) > 0).all()
    assert (level > -1.0).all(), "never below the bed"


def test_rating_takes_the_exit_node_and_its_nearest_exit_cell():
    cx, cy, mask = _mesh()
    x = np.arange(8) * 300.0 + 100
    net = SimpleNamespace(
        reach_nodes={"9": np.arange(8)}, node_x=x, node_y=np.full(8, 500.0)
    )
    flag = exit_cells(cx, cy, mask, [(2000.0, 500.0)], 160.0)
    assert flag.sum() == 2 and (cx[flag] == 1950).all(), "the sea column is no exit"
    r = exit_rating(
        net,
        np.full(8, -1.0),
        np.full(8, 3.0),
        np.full(8, 7.0),
        100.0,
        1000.0,
        ["9"],
        [Point(2000.0, 500.0)],
        cx,
        cy,
        flag,
    )
    assert r.loc[0, "node"] == 6 and r.loc[0, "x"] == 1950
    assert 0 < r.loc[0, "radius_m"] < 200
    with pytest.raises(ValueError, match="design level"):
        exit_rating(
            net,
            np.full(8, -1.0),
            np.full(8, 7.0),
            np.full(8, 3.0),
            100.0,
            1000.0,
            ["9"],
            [Point(2000.0, 500.0)],
            cx,
            cy,
            flag,
        )


def _run(tmp_path, bnd_xy):
    cx, cy, mask = _mesh()
    _write_qtr(tmp_path / "sfincs.nc", cx, cy, mask)
    t = np.array([0.0, 3600.0, 7200.0])
    np.savetxt(tmp_path / "sfincs.bnd", np.asarray(bnd_xy), fmt="%.1f")
    np.savetxt(
        tmp_path / "sfincs.bzs", np.c_[t, np.full((3, len(bnd_xy)), 0.5)], fmt="%.2f"
    )
    np.savetxt(
        tmp_path / "sfincs.dis",
        np.c_[t, [60.0, 300.0, 600.0], [40.0, 100.0, 400.0]],
        fmt="%.1f",
    )
    return tmp_path / "sfincs.nc"


def test_exit_levels_follow_the_summed_inflow_and_stay_out_of_the_sea_maximum(tmp_path):
    # Two sea points on the west edge and one hydromt would put on the exit cells.
    qtr = _run(tmp_path, [(50.0, 200.0), (50.0, 800.0), (1950.0, 520.0)])
    add_exit_levels(tmp_path, _rating(), qtr)
    bnd = np.loadtxt(tmp_path / "sfincs.bnd", ndmin=2)
    bzs = np.loadtxt(tmp_path / "sfincs.bzs", ndmin=2)
    assert len(bnd) == 4 and bzs.shape == (3, 5), "the sea point on the exit is dropped"
    np.testing.assert_allclose(bnd[2:, 0], [1950.0, 1951.0])
    np.testing.assert_allclose(bzs[:, 3], bzs[:, 4])
    np.testing.assert_allclose(
        bzs[:, 3], exit_level_m(_rating(), [100.0, 400.0, 1000.0])[:, 0], atol=1e-3
    )
    assert pd.read_csv(tmp_path / RIVER_EXIT_FILE)["bnd_index"].tolist() == [2, 3]
    assert sea_bnd_indices(tmp_path, 4).tolist() == [0, 1]
    assert max_sea_level_m(tmp_path) == pytest.approx(0.5)
    np.testing.assert_allclose(read_sea_bnd(tmp_path), bnd[:2])
    np.testing.assert_allclose(read_sea_bzs(tmp_path), bzs[:, :3])


def test_exit_next_to_a_sea_point_fails_the_isolation_check(tmp_path):
    # A sea point beside the exit, just outside its radius: exit cell (1950, 550) has
    # it nearer than the exit pair at (1950, 450).
    qtr = _run(tmp_path, [(50.0, 200.0), (50.0, 800.0), (1950.0, 560.0)])
    with pytest.raises(ValueError, match="blend a river exit with a sea point"):
        add_exit_levels(tmp_path, _rating(radius_m=100.0), qtr)


def test_a_lone_sea_point_gets_a_twin_so_no_sea_cell_takes_the_exit(tmp_path):
    qtr = _run(tmp_path, [(50.0, 200.0)])
    add_exit_levels(tmp_path, _rating(), qtr)
    bnd = np.loadtxt(tmp_path / "sfincs.bnd", ndmin=2)
    assert len(bnd) == 4 and sea_bnd_indices(tmp_path, 4).tolist() == [0, 1]


def test_no_exit_leaves_the_forcing_untouched(tmp_path):
    qtr = _run(tmp_path, [(50.0, 200.0), (50.0, 800.0)])
    before = (tmp_path / "sfincs.bzs").read_text()
    add_exit_levels(tmp_path, _rating().iloc[:0], qtr)
    assert (tmp_path / "sfincs.bzs").read_text() == before
    assert not (tmp_path / RIVER_EXIT_FILE).exists()
    assert sea_bnd_indices(tmp_path, 2).tolist() == [0, 1]


def test_wave_target_is_the_sea_not_a_nearer_river_exit(tmp_path):
    from src.event_timing import gravity_wave_travel

    # A 1 x 12 channel: sea boundary at column 11, a river exit at column 1;
    # the wave starts at column 3, nearer the exit.
    mask = np.ones(12, int)
    mask[[0, 1, 11]] = 2
    cx, cy = np.arange(12) * 100.0 + 50.0, np.full(12, 50.0)
    np.savetxt(tmp_path / "sfincs.bnd", [[1150.0, 50.0], [50.0, 50.0], [51.0, 50.0]])
    pd.DataFrame({"bnd_index": [1, 2], "reach_id": ["r", "r"]}).to_csv(
        tmp_path / "sfincs_river_exit.csv", index=False
    )
    sea = sea_boundary_cells(tmp_path, cx, cy, mask)
    assert sea.tolist() == [False] * 11 + [True]
    depth, wet = np.full((1, 12), 4.0), np.ones((1, 12), bool)
    _, km_any = gravity_wave_travel(depth, wet, (0, 3), (mask == 2)[None], 100.0)
    _, km_sea = gravity_wave_travel(depth, wet, (0, 3), sea[None], 100.0)
    assert (km_any, km_sea) == (0.2, 0.8)


def test_without_exits_every_water_level_cell_is_sea(tmp_path):
    mask = np.array([1, 2, 2, 0])
    assert sea_boundary_cells(tmp_path, np.zeros(4), np.zeros(4), mask).tolist() == [
        False,
        True,
        True,
        False,
    ]
