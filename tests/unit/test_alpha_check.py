"""Tests for the alpha check helpers of src.sfincs_run."""

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import LineString
from src.grid import Mesh
from src.sfincs_run import (
    UNSTABLE_MAP_NAME,
    level_reversal_m,
    river_cells,
    stop_failed_run,
)


def test_steady_rise_is_not_a_reversal():
    zs = np.cumsum(np.full((50, 3), 1.5), axis=0)
    assert np.all(level_reversal_m(zs) == 0.0)


def test_single_dip_is_not_a_swing():
    # Chao Phraya round-1 start: overshoot, one 1 m dip, then a steady rise.
    zs = np.array([[9.37], [11.56], [10.55], [11.09], [12.39], [13.78]])
    assert level_reversal_m(zs)[0] == pytest.approx(0.54)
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
