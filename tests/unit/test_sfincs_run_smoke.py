"""Smoke tests for src.sfincs_run: run-folder files, weir files, discharge points, event windows, remaining rise."""

import os
from pathlib import Path
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from pyproj import CRS
from rasterio.transform import from_origin
from shapely.geometry import LineString, box
from src.sfincs_run import (
    crossing_of_source,
    event_timeline,
    forward_geometry_files,
    full_width_source_cells,
    observation_levels,
    parse_sfincs_inp,
    place_discharge_points,
    read_discharge_by_crossing,
    read_weir_file,
    remaining_rise_m,
    update_sfincs_inp,
    write_sfincs_inp,
    write_weir_file,
)


def test_forward_geometry_files_skips_missing_empty_and_excluded(tmp_path):
    source = tmp_path / "skeleton"
    dest = tmp_path / "events" / "run1"
    source.mkdir()
    dest.mkdir(parents=True)
    (source / "sfincs.dep").write_bytes(b"\x00" * 8)
    (source / "sfincs.weir").write_bytes(b"")
    (source / "sfincs.rst").write_bytes(b"\x01")
    cfg = {
        "depfile": "sfincs.dep",
        "weirfile": "sfincs.weir",
        "rstfile": "sfincs.rst",
        "mskfile": "sfincs.msk",
        "tref": "20200101 000000",
    }
    lines = forward_geometry_files(cfg, source, dest, exclude=frozenset({"rstfile"}))
    assert len(lines) == 1
    key, rel = (part.strip() for part in lines[0].split("="))
    assert key == "depfile"
    assert not os.path.isabs(rel)
    assert (dest / rel).resolve() == (source / "sfincs.dep").resolve()


def _fake_model(tmp_path, gdf):
    path = tmp_path / "sfincs.weir"
    return SimpleNamespace(
        weirs=SimpleNamespace(data=gdf),
        crs=CRS.from_epsg(32631),
        config=SimpleNamespace(get_set_file_variable=lambda **_: str(path)),
    ), path


def _weir_values(path):
    rows = [line.split() for line in path.read_text().splitlines()]
    return [r for r in rows if len(r) == 4]


def test_weir_file_keeps_centimetre_crest(tmp_path):
    gdf = gpd.GeoDataFrame(
        {"elevation": [2.37, 1.04], "par1": [0.6, 0.6]},
        geometry=[LineString([(0, 0), (100, 0)]), LineString([(100, 0), (100, 100)])],
        crs="EPSG:32631",
    )
    sf, path = _fake_model(tmp_path, gdf)
    written = write_weir_file(sf)
    assert written == path and path.exists()
    vertices = _weir_values(path)
    assert len(vertices) == 4
    crests = sorted({r[2] for r in vertices})
    assert crests == ["1.04", "2.37"]


def test_read_weir_file_gives_one_line_per_polyline_with_its_highest_crest(tmp_path):
    path = tmp_path / "sfincs.weir"
    path.write_text(
        "weir0\n2 4\n0 0 3.0 0.6\n500 0 3.5 0.6\n"
        "weir1\n2 4\n500 0 4.0 0.6\n1000 0 4.0 0.6\n"
    )
    gdf = read_weir_file(path)
    assert list(gdf["elevation"]) == [3.5, 4.0]
    assert all(g.geom_type == "LineString" for g in gdf.geometry)


def test_weir_file_skipped_without_weirs(tmp_path):
    empty = gpd.GeoDataFrame(
        {"elevation": [], "par1": []}, geometry=[], crs="EPSG:32631"
    )
    sf, path = _fake_model(tmp_path, empty)
    assert write_weir_file(sf) is None
    assert not path.exists()


def test_write_sfincs_inp_settings_override_skeleton_and_restart_is_never_forwarded(
    tmp_path,
):
    skeleton = tmp_path / "skeleton"
    skeleton.mkdir()
    for name in ("sfincs.dep", "sfincs.ini", "old.rst", "sfincs.bzs"):
        (skeleton / name).write_bytes(b"x")
    cfg = {
        "mmax": "4",
        "zsini": "0.0",
        "depfile": "sfincs.dep",
        "inifile": "sfincs.ini",
        "rstfile": "old.rst",
        "bzsfile": "sfincs.bzs",
    }
    run = tmp_path / "runs" / "sfincs"
    run.mkdir(parents=True)

    path = write_sfincs_inp(
        run / "sfincs.inp",
        cfg,
        skeleton,
        {"zsini": -9999.0, "tref": "20000101 000000"},
        {"bzsfile": "event.bzs", "disfile": None},
        exclude_files=frozenset({"inifile"}),
    )
    out = parse_sfincs_inp(path)

    assert out["mmax"] == "4"
    assert out["zsini"] == "-9999.0"
    assert Path(out["depfile"]) == Path("../../skeleton/sfincs.dep")
    assert out["bzsfile"] == "event.bzs"
    assert "rstfile" not in out and "inifile" not in out and "disfile" not in out
    assert (
        list(out).index("depfile")
        < list(out).index("tref")
        < list(out).index("bzsfile")
    )


def test_write_sfincs_inp_copies_the_drn_into_each_run_folder(tmp_path):
    skeleton = tmp_path / "skeleton"
    skeleton.mkdir()
    (skeleton / "sfincs.dep").write_bytes(b"x")
    (skeleton / "sfincs.drn").write_text("0 0 100 0 1 5.0\n")
    cfg = {"depfile": "sfincs.dep", "drnfile": "sfincs.drn"}
    run = tmp_path / "runs" / "sfincs"
    run.mkdir(parents=True)

    out = parse_sfincs_inp(write_sfincs_inp(run / "sfincs.inp", cfg, skeleton, {}, {}))

    assert out["drnfile"] == "sfincs.drn"
    assert (run / "sfincs.drn").read_text() == (skeleton / "sfincs.drn").read_text()
    assert Path(out["depfile"]) == Path("../../skeleton/sfincs.dep")

    own = tmp_path / "runs" / "adapted"
    own.mkdir()
    out = parse_sfincs_inp(
        write_sfincs_inp(
            own / "sfincs.inp",
            cfg,
            skeleton,
            {},
            {"drnfile": "sfincs.drn"},
            exclude_files=frozenset({"drnfile"}),
        )
    )
    assert out["drnfile"] == "sfincs.drn"
    assert not (own / "sfincs.drn").exists()


def test_observation_levels_put_completely_dry_points_at_their_bed_level():
    import xarray as xr

    his = xr.Dataset(
        {
            "point_zs": (
                ("time", "stations"),
                np.array([[np.nan, 1.5], [0.4, np.nan]]),
            ),
            "point_zb": (("stations",), np.array([-0.2, 0.3])),
        }
    )
    levels = observation_levels(his)
    assert levels.dims == ("time", "stations")
    np.testing.assert_allclose(levels.values, [[-0.2, 1.5], [0.4, 0.3]])


GRID_TRANSFORM = from_origin(0.0, 1000.0, 100.0, 100.0)  # 10 x 10 cells of 100 m


def _discharge_model(created, active=None):
    region = gpd.GeoDataFrame(geometry=[box(0, 0, 1000, 1000)], crs="EPSG:32631")
    mask = (
        np.ones((10, 10), dtype=np.uint8) if active is None else active.astype(np.uint8)
    )
    return SimpleNamespace(
        crs=CRS.from_epsg(32631),
        grid=SimpleNamespace(
            region=region,
            data={
                "mask": SimpleNamespace(
                    values=mask, raster=SimpleNamespace(transform=GRID_TRANSFORM)
                )
            },
        ),
        discharge_points=SimpleNamespace(create=lambda **kw: created.update(kw)),
    )


def _rivers():
    # Reach 1 runs along y = 550 (row 4); 250 m wide, so a cross-section covers rows 3-5.
    return gpd.GeoDataFrame(
        {"reach_id": ["1", "2"], "width": [250.0, 100.0]},
        geometry=[
            LineString([(0, 550), (1000, 550)]),
            LineString([(4900, 550), (5100, 550)]),
        ],
        crs="EPSG:32631",
    )


def _centerline_cells():
    xy = [(150.0, 550.0), (250.0, 550.0), (5000.0, 550.0)]
    return gpd.GeoDataFrame(
        {
            "reach_id": ["1", "1", "2"],
            "row": [4, 4, 4],
            "col": [1, 2, 50],
            "x": [x for x, _ in xy],
            "y": [y for _, y in xy],
        },
        geometry=gpd.points_from_xy(*zip(*xy)),
        crs="EPSG:32631",
    )


def _crossings(xy):
    return gpd.GeoDataFrame(
        {"index": range(len(xy))},
        geometry=gpd.points_from_xy(*zip(*xy)),
        crs="EPSG:32631",
    ).to_crs("EPSG:4326")


def test_place_discharge_points_drops_outside_crossing_and_spreads_the_rest():
    created = {}
    times = pd.date_range("2000-01-01", periods=3, freq="h")
    discharge = pd.DataFrame({0: [10.0] * 3, 1: [20.0] * 3, 2: [30.0] * 3}, index=times)
    kept = place_discharge_points(
        _discharge_model(created),
        _crossings([(5010.0, 560.0), (160.0, 570.0), (240.0, 530.0)]),
        discharge,
        _centerline_cells(),
        ["2", "1", "1"],
        100.0,
        _rivers(),
    )
    assert kept["index"].tolist() == [1, 2]
    assert kept["n_source_cells"].tolist() == [3, 3]
    ts = created["timeseries"].to_numpy()
    np.testing.assert_allclose(ts[:, :3].sum(axis=1), discharge[1])
    np.testing.assert_allclose(ts[:, 3:].sum(axis=1), discharge[2])
    np.testing.assert_allclose(ts[:, :3], 20.0 / 3)
    np.testing.assert_allclose(
        kept.to_crs("EPSG:32631").geometry.x, [150.0, 250.0], atol=1e-3
    )


def test_discharge_point_names_are_src_crossing_index_and_cell_number():
    created = {}
    times = pd.date_range("2000-01-01", periods=2, freq="h")
    discharge = pd.DataFrame({0: [10.0] * 2, 1: [20.0] * 2}, index=times)
    crossings = _crossings([(160.0, 570.0), (240.0, 530.0)]).assign(index=[4, 7])
    place_discharge_points(
        _discharge_model(created),
        crossings,
        discharge,
        _centerline_cells(),
        ["1", "1"],
        100.0,
        _rivers(),
    )
    assert created["locations"]["name"].tolist() == [
        "src4_0",
        "src4_1",
        "src4_2",
        "src7_0",
        "src7_1",
        "src7_2",
    ]
    assert [crossing_of_source(n) for n in created["locations"]["name"]] == [
        "src4"
    ] * 3 + ["src7"] * 3


def test_source_moves_along_the_reach_to_the_first_full_width_cross_section():
    active = np.ones((10, 10), dtype=bool)
    active[3, :2] = (
        False  # the channel's northern cells near the inflow are outside the domain
    )
    line = LineString([(0, 550), (1000, 550)])
    centre, cells, shift_m, full = full_width_source_cells(
        line, 150.0, 250.0, active, GRID_TRANSFORM, 100.0
    )
    assert full
    assert shift_m == pytest.approx(100.0)
    assert centre.x == pytest.approx(250.0)
    assert sorted(map(tuple, cells)) == [(3, 2), (4, 2), (5, 2)]


def test_source_keeps_the_most_active_cells_when_no_full_cross_section_exists():
    active = np.ones((10, 10), dtype=bool)
    active[3, :] = False
    line = LineString([(0, 550), (1000, 550)])
    _, cells, shift_m, full = full_width_source_cells(
        line, 150.0, 250.0, active, GRID_TRANSFORM, 100.0, max_shift_m=300.0
    )
    assert not full
    assert shift_m == 0.0
    assert sorted(map(tuple, cells)) == [(4, 1), (5, 1)]


def test_discharge_by_crossing_sums_the_spread_sources(tmp_path):
    (tmp_path / "sfincs.inp").write_text("disfile = sfincs.dis\nsrcfile = sfincs.src\n")
    (tmp_path / "sfincs.src").write_text(
        '1 1 "src0_0"\n2 1 "src0_1"\n5 5 "src3_0"\n9 9\n'
    )
    np.savetxt(tmp_path / "sfincs.dis", [[0, 1, 2, 10, 7], [3600, 3, 4, 20, 8]])
    t, q = read_discharge_by_crossing(tmp_path)
    np.testing.assert_array_equal(t, [0, 3600])
    np.testing.assert_array_equal(q, [[3, 7], [10, 20], [7, 8]])


def test_place_discharge_points_raises_when_no_crossing_is_inside():
    created = {}
    discharge = pd.DataFrame({0: [1.0]}, index=pd.date_range("2000-01-01", periods=1))
    with pytest.raises(RuntimeError, match="outside the active SFINCS region"):
        place_discharge_points(
            _discharge_model(created),
            _crossings([(5010.0, 560.0)]),
            discharge,
            _centerline_cells(),
            ["2"],
            100.0,
            _rivers(),
        )
    assert not created


# event_timeline(start, surge_ramp, surge_before, surge_after, surge_travel,
#                river_lead, river_tail, lag, surge_event, river_event)
def test_long_river_lead_starts_at_the_restart_and_the_surge_waits_for_it():
    surge_hr, river_hr, end_hr = event_timeline(
        48.0,
        6.0,
        60.0,
        60.0,
        0.2,
        200.0,
        158.0,
        -58.7,
        surge_event=True,
        river_event=True,
    )
    assert river_hr == pytest.approx(48.0 + 200.0)
    assert surge_hr - river_hr == pytest.approx(58.7)
    assert end_hr == pytest.approx(max(surge_hr + 60.0 + 0.2, river_hr + 158.0))


def test_long_surge_lead_starts_at_the_restart_and_the_river_is_padded():
    surge_hr, river_hr, _ = event_timeline(
        48.0,
        6.0,
        60.0,
        60.0,
        0.2,
        20.0,
        50.0,
        -15.6,
        surge_event=True,
        river_event=True,
    )
    assert surge_hr == 48.0 + 6.0 + 60.0
    assert river_hr == pytest.approx(surge_hr - 15.6)
    assert river_hr - 20.0 > 48.0  # the river ramp starts after the restart


def test_river_alone_ends_with_its_tail_and_surge_alone_with_its_window():
    _, river_hr, end_hr = event_timeline(
        48.0,
        6.0,
        60.0,
        60.0,
        0.2,
        100.0,
        120.0,
        -15.6,
        surge_event=False,
        river_event=True,
    )
    assert (river_hr, end_hr) == (148.0, 268.0)
    surge_hr, _, end_hr = event_timeline(
        48.0,
        6.0,
        80.0,
        95.0,
        0.2,
        100.0,
        120.0,
        -15.6,
        surge_event=True,
        river_event=False,
    )
    assert surge_hr == 48.0 + 6.0 + 80.0
    assert end_hr == pytest.approx(surge_hr + 95.2)


def test_remaining_rise_matches_geometric_approach():
    # Window means of z = A - c r^i: the rest after the last window is c r^2.
    a, c, r = 3.0, 0.4, 0.73
    means = np.array([[a - c * r**i] for i in range(3)])
    assert np.allclose(remaining_rise_m(means, ratio_max=0.9), c * r**2)


def test_remaining_rise_is_zero_for_flat_and_falling_cells():
    means = np.array([[1.0, 2.0], [1.0, 1.9], [1.0, 1.85]])
    assert np.array_equal(remaining_rise_m(means, ratio_max=0.9), [0.0, 0.0])


def test_remaining_rise_of_non_shrinking_rise_is_capped():
    # Last rise 1 mm after a fall (noise): at most ratio_max / (1 - ratio_max) times it.
    means = np.array([[1.000], [0.999], [1.000]])
    out = remaining_rise_m(means, ratio_max=0.9)
    assert np.isfinite(out).all() and out[0] <= 9 * 0.001 + 1e-12


def test_remaining_rise_rejects_ratio_max_of_one():
    with pytest.raises(ValueError):
        remaining_rise_m(np.zeros((3, 1)), ratio_max=1.0)


def test_update_sfincs_inp_sets_drops_and_appends(tmp_path):
    inp = tmp_path / "sfincs.inp"
    inp.write_text(
        "tstart               = 20000101 000000\ninifile              = sfincs.ini\nalpha                = 0.5\n"
    )
    update_sfincs_inp(
        inp, {"tstart": "20000107 060000", "rstfile": "a.rst"}, drop=("inifile",)
    )
    cfg = parse_sfincs_inp(inp)
    assert cfg == {"tstart": "20000107 060000", "alpha": "0.5", "rstfile": "a.rst"}
