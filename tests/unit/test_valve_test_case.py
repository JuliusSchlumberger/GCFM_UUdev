"""Tests for the synthetic deltas of analysis/valve_test_case.py (no SFINCS runs)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))
import _valve_models as vm  # noqa: E402
import dike_drainage as dd  # noqa: E402
import valve_test_case as vtc  # noqa: E402
from src.grid import Mesh  # noqa: E402


@pytest.fixture(scope="module")
def case():
    return vm.load_case()


def test_slope_falls_to_the_coast_and_bathtub_has_its_low_inland(case):
    x = np.linspace(0, 20000, 401)
    slope = vm.land_profile(case, "slope", None, x)
    tub = vm.land_profile(case, "bathtub", None, x)
    assert np.all(np.diff(slope) > 0)
    low = x[np.argmin(tub)]
    assert 0 < low < 20000
    assert tub.min() == pytest.approx(case["bathtub_floor_m"])
    assert tub[0] > tub.min() and tub[-1] > tub[0]


def test_floor_moves_only_the_bathtub_low(case):
    x = np.linspace(0, 20000, 401)
    tub = vm.land_profile(case, "bathtub", None, x)
    low = vm.land_profile(case, "bathtub", -0.5, x)
    assert low.min() == pytest.approx(-0.5)
    assert np.allclose(low[x <= 500], tub[x <= 500])
    moved = np.abs(low - tub)
    assert moved[x >= 14000].max() < 0.1 * moved.max()


def test_terrains_share_river_and_sea_bed(case):
    a = vm.bed_level(case, "slope", 1)
    b = vm.bed_level(case, "bathtub", 1, lateral_drop_m=0.8)
    wet = vm.water_mask(case)
    assert np.array_equal(a[wet], b[wet])
    assert not np.allclose(a[~wet], b[~wet])


def test_lateral_low_leaves_the_land_beside_dikes(case):
    drop = vm.bed_level(case, "bathtub", 1) - vm.bed_level(
        case, "bathtub", 1, lateral_drop_m=0.8
    )
    for land, _ in vm.dike_faces(case):
        assert drop[land] < 0.05
    assert drop.max() == pytest.approx(0.8, abs=0.01)


def test_ditches_lower_the_land_only_along_lines(case):
    diff = vm.bed_level(case, "bathtub", 10) - vm.bed_level(
        case, "bathtub", 10, ditch_depth_m=1.0
    )
    land = np.kron(~vm.water_mask(case), np.ones((10, 10), bool))
    assert set(np.unique(diff[land].round(3))) == {0.0, 1.0}
    assert np.all(diff[~land] == 0)
    assert 0.01 < diff[land].mean() < 0.1


def test_dike_faces_join_land_to_water_and_follow_the_weir_file(case, tmp_path):
    faces = vm.dike_faces(case)
    wet = vm.water_mask(case)
    assert all(wet[w] and not wet[d] for d, w in faces)
    g = case["grid"]
    vm.write_weir(
        tmp_path / "sfincs.weir", faces, [2.0] * len(faces), g["x0"], g["y0"], g["dx_m"]
    )
    mesh = Mesh.from_grid_def(
        {
            "x0": g["x0"],
            "y0": g["y0"],
            "dx": g["dx_m"],
            "nmax": wet.shape[0],
            "mmax": wet.shape[1],
            "epsg": 32631,
            "rotation": 0.0,
        }
    )
    nm = list(zip(mesh.n - 1, mesh.m - 1))
    read = dd.weir_faces(tmp_path / "sfincs.weir", mesh)
    assert {frozenset((nm[a], nm[b])) for a, b in read} == {frozenset(f) for f in faces}


def test_sluices_are_a_small_share_of_faces_on_both_dikes(case):
    faces = vm.dike_faces(case)
    sluices = vtc.pick_sluices(case, faces)
    sea = vm.sea_mask(case)
    assert 0 < len(sluices) < len(faces) / 10
    assert {bool(sea[w]) for _, w in sluices} == {True, False}


def test_coastal_configs_keep_only_sea_faces(case):
    faces = vm.dike_faces(case)
    sea = vm.sea_mask(case)
    sel, valves, coef = vtc.dikes_of(case, vtc.COASTAL_VALVES, faces)
    assert sel and all(sea[faces[k][1]] for k in sel)
    assert len(valves) == len(sel) and coef > 0
    assert vtc.dikes_of(case, vtc.NO_DIKES, faces) == ([], [], 0.0)
    assert vtc.dikes_of(case, vtc.WEIRS, faces)[1] == []


def test_forcing_peaks_at_the_configured_hour(case):
    t = np.arange(0, vm.duration_hr(case) + 0.1, 0.5)
    peak = case["time"]["spinup_hr"] + case["time"]["lead_hr"]
    q = vm.discharge_m3s(case, t, True)
    z = vm.sea_level_m(case, t, True)
    assert t[np.argmax(q)] == peak and q.max() == pytest.approx(
        case["river"]["peak_m3s"]
    )
    assert t[np.argmax(z)] == peak and z.max() == pytest.approx(case["sea"]["peak_m"])
    assert np.all(vm.discharge_m3s(case, t, False) == case["river"]["mean_m3s"])


def test_gravity_floor_is_the_highest_point_on_the_way_out():
    # Outlet at the left (outside level 0.2), a 1 m sill at column 2, a pit behind it.
    bed = np.array([[0.0, 0.1, 1.0, -0.5, 0.3]])
    floor = vm.gravity_floor(bed, np.ones(bed.shape, bool), {(0, 0): 0.2})
    assert floor.tolist() == [[0.2, 0.2, 1.0, 1.0, 1.0]]


def test_gravity_floor_takes_the_lowest_outlet_and_stays_out_of_water():
    bed = np.zeros((1, 5))
    protected = np.array([[True, True, False, True, True]])
    floor = vm.gravity_floor(bed, protected, {(0, 0): 0.8, (0, 1): 0.4})
    assert floor[0, :2].tolist() == [0.4, 0.4]
    assert np.isinf(floor[0, 2:]).all()


def test_tank_solution_falls_to_the_outside_level():
    t = np.linspace(0, 4e5, 100)
    z = vtc.tank_solution_m(t)
    assert z[0] == pytest.approx(vtc.TANK_START_M)
    assert np.all(np.diff(z) <= 0) and z[-1] == pytest.approx(vtc.TANK_OUTSIDE_M)


def test_jobs_are_unique_and_core_is_complete(case):
    jobs = vtc.jobs(case)
    assert len(set(jobs)) == len(jobs)
    core = [j for j in jobs if j[0] in vtc.CORE and j[2] in vtc.CONFIG_STYLE]
    assert len(core) == len(vtc.CORE) * len(vtc.EVENTS) * len(vtc.CONFIG_STYLE)
