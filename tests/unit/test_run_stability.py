"""Tests for the run stability checks of src.sfincs_run: level reversal, swing check on a map, metrics, failed runs."""

import matplotlib
import numpy as np
import pandas as pd
import pytest
import xarray as xr

matplotlib.use("Agg")
import geopandas as gpd
from shapely.geometry import LineString
from src.grid import Mesh
from src.sfincs_run import (
    UNSTABLE_MAP_NAME,
    level_reversal_m,
    river_cells,
    river_network_stability,
    stability_metrics,
    stop_failed_run,
)


def _write_inp(run_dir, alpha):
    """sfincs.inp, sfincs.ind and sfincs.msk of the 5 x 10 grid of 100 m cells, all active."""
    (run_dir / "sfincs.inp").write_text(
        f"epsg = 32631\nalpha = {alpha}\nx0 = 0\ny0 = 0\ndx = 100\ndy = 100\nnmax = 5\nmmax = 10\n"
        "mskfile = sfincs.msk\nindexfile = sfincs.ind\n"
    )
    np.r_[50, np.arange(1, 51)].astype("<i4").tofile(run_dir / "sfincs.ind")
    np.ones(50, dtype="u1").tofile(run_dir / "sfincs.msk")


def _run_dir(tmp_path, swing_m):
    """Write a 5 x 10 hourly sfincs_map.nc whose river row (n = 2) swings by swing_m."""
    x, y = np.meshgrid(np.arange(10) * 100.0 + 50.0, np.arange(5) * 100.0 + 50.0)
    zs = np.zeros((24, 5, 10))
    zs[:, 2, 4] = np.where(np.arange(24) % 2, swing_m, 0.0)
    ds = xr.Dataset(
        {"zs": (("time", "n", "m"), zs), "x": (("n", "m"), x), "y": (("n", "m"), y)},
        coords={"time": pd.date_range("2000-01-01", periods=24, freq="h")},
    )
    ds.to_netcdf(tmp_path / "sfincs_map.nc")
    _write_inp(tmp_path, 0.5)
    rivers = gpd.GeoDataFrame(
        geometry=[LineString([(0.0, 250.0), (1000.0, 250.0)])], crs="EPSG:32631"
    )
    return tmp_path, rivers


def test_swinging_river_cell_marks_the_run_unstable(tmp_path):
    run, rivers = _run_dir(tmp_path, 3.0)
    s = river_network_stability(run, rivers, 1.0)
    assert s["unstable"] and s["cells_over"] == 1 and s["alpha"] == 0.5
    assert s["max_swing_m"] == pytest.approx(3.0)
    assert (s["x"], s["y"]) == (450.0, 250.0)


def test_quiet_river_is_stable(tmp_path):
    run, rivers = _run_dir(tmp_path, 0.1)
    s = river_network_stability(run, rivers, 1.0)
    assert not s["unstable"]


def test_metrics_carry_the_swing_and_alpha(tmp_path):
    path = tmp_path / "stability.csv"
    pd.DataFrame(
        [
            {
                "alpha": 0.25,
                "max_swing_m": 0.1,
                "cells_over": 0,
                "cells": 9,
                "x": 0,
                "y": 0,
                "unstable": False,
            }
        ]
    ).to_csv(path, index=False)
    assert stability_metrics(path) == {"max_swing_m": 0.1, "alpha": 0.25}


def _settling_run(tmp_path, end_step_m):
    """Write a 48 h river map whose river row rises by end_step_m between the last two 12 h windows."""
    x, y = np.meshgrid(np.arange(10) * 100.0 + 50.0, np.arange(5) * 100.0 + 50.0)
    zs = np.zeros((48, 5, 10))
    zs[36:, 2, :] = end_step_m
    ds = xr.Dataset(
        {"zs": (("time", "n", "m"), zs), "x": (("n", "m"), x), "y": (("n", "m"), y)},
        coords={"time": pd.date_range("2000-01-01", periods=48, freq="h")},
    )
    ds.to_netcdf(tmp_path / "sfincs_map.nc")
    _write_inp(tmp_path, 0.25)
    rivers = gpd.GeoDataFrame(
        geometry=[LineString([(0.0, 250.0), (1000.0, 250.0)])], crs="EPSG:32631"
    )
    return tmp_path, rivers


@pytest.mark.parametrize("step_m", [0.2, -0.2])
def test_river_still_moving_at_the_end_is_not_steady(tmp_path, step_m):
    from src.sfincs_run import river_network_steady

    run, rivers = _settling_run(tmp_path, step_m)
    s = river_network_steady(run, rivers, 12.0, 0.05)
    assert not s["steady"] and s["cells_changing"] == 10
    assert s["max_level_change_m"] == pytest.approx(0.2)


def test_settled_river_is_steady(tmp_path):
    from src.sfincs_run import river_network_steady

    run, rivers = _settling_run(tmp_path, 0.01)
    assert river_network_steady(run, rivers, 12.0, 0.05)["steady"]


def test_steady_rise_is_not_a_reversal():
    zs = np.cumsum(np.full((50, 3), 1.5), axis=0)
    assert np.all(level_reversal_m(zs) == 0.0)


def test_dip_and_recovery_count_with_the_smaller_step():
    zs = np.array([[9.37], [11.56], [10.55], [11.09], [12.39], [13.78]])
    assert level_reversal_m(zs)[0] == pytest.approx(0.54)


def test_dip_that_stays_down_is_not_a_reversal():
    assert level_reversal_m(np.array([[0.0], [3.0], [1.0], [1.0]]))[0] == 0.0


def test_sawtooth_counts_with_the_smallest_of_three_steps():
    zs = np.array([[0.0], [3.0], [1.0], [3.5], [1.5]])
    assert level_reversal_m(zs)[0] == pytest.approx(2.0)


def test_level_turning_non_finite_is_infinite_reversal():
    zs = np.array([[0.0, np.nan], [1.0, np.nan], [np.nan, np.nan]])
    rev = level_reversal_m(zs)
    assert np.isinf(rev[0]) and rev[1] == 0.0


def test_river_cells_follow_the_line_only():
    mesh = Mesh.from_grid_def(
        {"x0": 0.0, "y0": 0.0, "dx": 100.0, "nmax": 5, "mmax": 10, "epsg": 32631}
    )
    rivers = gpd.GeoDataFrame(geometry=[LineString([(0.0, 250.0), (1200.0, 250.0)])])
    cells = river_cells(mesh, rivers, 50.0)
    assert set(mesh.n[cells].tolist()) == {3}
    assert sorted(mesh.m[cells].tolist()) == list(range(1, 11))


def test_failed_run_keeps_its_map_and_names_the_remedy(tmp_path):
    (tmp_path / "sfincs_map.nc").write_bytes(b"map")
    with pytest.raises(RuntimeError, match="UNSTABLE.*Map kept.*alpha_overrides"):
        stop_failed_run(tmp_path, "UNSTABLE: swing.", "set sfincs.alpha_overrides")
    assert not (tmp_path / "sfincs_map.nc").exists()
    assert (tmp_path / UNSTABLE_MAP_NAME).read_bytes() == b"map"
