"""Tests for the model-building helpers of analysis/dike_drainage.py."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))
import dike_drainage as dd  # noqa: E402
from src.grid import Mesh  # noqa: E402


def _mesh(nmax, mmax):
    return Mesh.from_grid_def(
        {
            "x0": 0.0,
            "y0": 0.0,
            "dx": 100.0,
            "nmax": nmax,
            "mmax": mmax,
            "epsg": 32631,
            "rotation": 0.0,
        }
    )


def _cell(mesh, n, m):
    return int(np.flatnonzero((mesh.n - 1 == n) & (mesh.m - 1 == m))[0])


def test_weir_faces_gives_both_cells_of_every_100m_segment(tmp_path):
    mesh = _mesh(3, 3)
    weir = tmp_path / "sfincs.weir"
    # One vertical polyline of two segments (x = 100, y 0-200) and one horizontal segment (y = 100, x 0-100).
    weir.write_text(
        "w1\n3 4\n100.0 0.0 1.0 0.6\n100.0 100.0 1.0 0.6\n100.0 200.0 1.0 0.6\nw2\n2 4\n0.0 100.0 1.0 0.6\n100.0 100.0 1.0 0.6\n"
    )
    c = lambda n, m: _cell(mesh, n, m)  # noqa: E731
    assert dd.weir_faces(weir, mesh) == [
        (c(0, 0), c(0, 1)),
        (c(1, 0), c(1, 1)),
        (c(0, 0), c(1, 0)),
    ]


def test_coastal_weir_keeps_only_polylines_beside_sea(tmp_path):
    mesh = _mesh(2, 2)
    weir = tmp_path / "sfincs.weir"
    # w1 separates cells (0,0)|(0,1), w2 separates (1,0)|(1,1); only (0,0) is sea.
    weir.write_text(
        "w1\n2 4\n100.0 0.0 1.0 0.6\n100.0 100.0 1.0 0.6\nw2\n2 4\n100.0 100.0 2.0 0.6\n100.0 200.0 2.0 0.6\n"
    )
    sea = np.zeros(mesh.n_cells, bool)
    sea[_cell(mesh, 0, 0)] = True
    info = dd.coastal_weir(weir, tmp_path / "out.weir", sea, mesh)
    assert info == {"coastal_polylines": 1, "river_polylines_removed": 1}
    assert dd.weir_faces(tmp_path / "out.weir", mesh) == [
        (_cell(mesh, 0, 0), _cell(mesh, 0, 1))
    ]


def test_check_valves_follow_the_given_weir_file(tmp_path, monkeypatch):
    import xarray as xr

    sp = tmp_path / "spin"
    sp.mkdir()
    (sp / "sfincs.inp").write_text(
        "x0 = 0\ny0 = 0\ndx = 100\ndy = 100\nnmax = 2\nmmax = 2\nepsg = 32631\n"
        "mskfile = sfincs.msk\nindexfile = sfincs.ind\n"
    )
    np.r_[4, 1, 2, 3, 4].astype("<i4").tofile(sp / "sfincs.ind")
    np.ones(4, "u1").tofile(sp / "sfincs.msk")
    # Column 0 dry land, column 1 water; all cells active.
    zs = np.array([[[np.nan, 1.0], [np.nan, 1.0]]])
    n, m = np.meshgrid(np.arange(2), np.arange(2), indexing="ij")
    xr.Dataset(
        {"zs": (("time", "n", "m"), zs), "zb": (("n", "m"), np.zeros((2, 2)))},
        coords={
            "x": (("n", "m"), (m + 0.5) * 100.0),
            "y": (("n", "m"), (n + 0.5) * 100.0),
        },
    ).to_netcdf(sp / "sfincs_map.nc")
    monkeypatch.setattr(dd, "production_spinup", lambda b: sp)
    weir = tmp_path / "coastal.weir"
    weir.write_text("w1\n2 4\n100.0 0.0 1.0 0.6\n100.0 100.0 1.0 0.6\n")
    info = dd.write_check_valves("0", tmp_path, 100.0, weir)
    assert info == {"valves": 1, "faces": 1, "faces_without_valve": 0}
    # From the land cell (0, 0) to the water cell (0, 1).
    assert (tmp_path / "sfincs.drn").read_text() == "50.0 50.0 150.0 50.0 3 100\n"


def test_extend_event_mirrors_rising_limb_and_calms_sea(tmp_path, monkeypatch):
    sp = tmp_path / "spin"
    sp.mkdir()
    np.savetxt(sp / "sfincs.dis", [[0.0, 100.0], [3600.0, 100.0]])
    np.savetxt(sp / "sfincs.bzs", [[0.0, -0.05], [3600.0, -0.05]])
    monkeypatch.setattr(dd, "production_spinup", lambda b: sp)
    run = tmp_path / "run"
    run.mkdir()
    # Rises from the mean (100) to 500 in 10 h, peaks at 600, ends at 500.
    hours = np.arange(0, 21)
    q = np.r_[
        np.linspace(100, 500, 11), 550, 600, 600, 550, 500, 500, 500, 500, 500, 500
    ]
    np.savetxt(run / "sfincs.dis", np.column_stack([hours * 3600.0, q]))
    np.savetxt(run / "sfincs.bzs", np.column_stack([hours * 3600.0, np.full(21, 1.0)]))
    rows = [
        ("tref", "20000101 000000"),
        ("tstop", "20000101 200000"),
        ("disfile", "sfincs.dis"),
        ("bzsfile", "sfincs.bzs"),
    ]
    rows = dd.extend_event(run, rows, "0")
    assert dict(rows)["tstop"] == "20000108 200000"
    dis = np.loadtxt(run / "sfincs.dis")
    after = dis[21:, 1]
    assert np.all(np.diff(after) <= 1e-9)  # falls monotonically
    assert after[4] > 100.0 and np.allclose(
        after[10:], 100.0
    )  # mean reached after 10 h
    bzs = np.loadtxt(run / "sfincs.bzs")
    assert np.allclose(bzs[21 + 5 :, 1], -0.05)  # calm after the 6 h blend


def test_recession_table_times_the_share_left_after_the_peak():
    import pandas as pd

    x = np.r_[0.0, 10.0, 8.0, 6.0, 4.0, 2.0, 0.0]
    ts = pd.DataFrame(
        {
            "scenario": "s",
            "config": "c",
            "hour": np.arange(1, 8),
            **{v: x for v in dd.RECESSION_VARS},
        }
    )
    monkey = dd.TIDE_SMOOTH_HR
    dd.TIDE_SMOOTH_HR = 1
    try:
        t = dd.recession_table(ts, {"s": 1.0}).iloc[0]
    finally:
        dd.TIDE_SMOOTH_HR = monkey
    # Own peak at hour 2, one hour after the forcing peak; half left at hour 5.
    assert t["peak_lag_hr"] == 1 and t["t50_hr"] == 4 and t["t25_hr"] == 5


def test_forcing_peak_hour_takes_discharge_or_else_sea_level(tmp_path):
    (tmp_path / "sfincs.inp").write_text(
        "tref = 20000101 000000\ntstart = 20000101 020000\n"
    )
    np.savetxt(tmp_path / "sfincs.dis", [[0, 5, 5], [18000, 5, 5], [36000, 5, 5]])
    np.savetxt(tmp_path / "sfincs.bzs", [[0, 0.1], [18000, 0.9], [36000, 0.2]])
    assert dd.forcing_peak_hour(tmp_path) == 3.0
    np.savetxt(tmp_path / "sfincs.dis", [[0, 5, 5], [18000, 5, 5], [36000, 50, 5]])
    assert dd.forcing_peak_hour(tmp_path) == 8.0


def test_peak_vs_end_gives_share_of_added_water_left():
    import pandas as pd

    m = pd.DataFrame(
        [
            {
                "scenario": "s",
                "config": "c",
                "flooded_area_km2": 10.0,
                "flooded_end_km2": 4.0,
                "flooded_protected_km2": 8.0,
                "flooded_protected_end_km2": 2.0,
                "urban_exposed_km2": 1.0,
                "urban_exposed_end_km2": 0.5,
                "urban_exposed_start_km2": 0.0,
                "unstable": False,
            }
        ]
    )
    ts = pd.DataFrame(
        {
            "scenario": "s",
            "config": "c",
            "hour": [1, 2, 3],
            "flooded_land_km2": [2.0, 10.0, 4.0],
            "flooded_protected_km2": [0.0, 8.0, 2.0],
            "volume_land_m3": [100.0, 500.0, 300.0],
            "volume_protected_m3": [0.0, 400.0, 100.0],
        }
    )
    t = dd.peak_vs_end(m, ts).set_index("metric")
    assert t.loc["volume_land_m3", "end_share"] == 0.6
    assert t.loc["volume_land_m3", "added_left_share"] == 0.5
    assert t.loc["flooded_land_km2", "added_left_share"] == 0.25
    assert t.loc["urban_exposed_km2", "added_left_share"] == 0.5


def test_copy_model_makes_referenced_files_local_and_drops_keys(tmp_path):
    src = tmp_path / "run"
    shared = tmp_path / "skeleton"
    src.mkdir()
    shared.mkdir()
    (shared / "sfincs.dep").write_text("dep")
    (shared / "sfincs.weir").write_text("weir")
    (tmp_path / "spin.rst").write_text("rst")
    (src / "sfincs.inp").write_text(
        "alpha = 0.5\ndepfile = ..\\skeleton\\sfincs.dep\nweirfile = ..\\skeleton\\sfincs.weir\nrstfile = old.rst\n"
    )
    rows = dict(
        dd.copy_model(
            src, tmp_path / "variant", tmp_path / "spin.rst", drop=("weirfile",)
        )
    )
    assert rows == {"alpha": "0.5", "depfile": "sfincs.dep", "rstfile": "spin.rst"}
    assert (tmp_path / "variant" / "sfincs.dep").read_text() == "dep"
    assert not (tmp_path / "variant" / "sfincs.weir").exists()
