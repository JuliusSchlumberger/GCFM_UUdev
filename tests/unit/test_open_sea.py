"""Unit tests for src.open_sea: sea-width map, the cut at wide open sea, the mouth extension."""

import geopandas as gpd
import numpy as np
import rasterio
from affine import Affine
from shapely.geometry import LineString
from src.open_sea import (
    extend_mouths_to_open_sea,
    open_sea_grid,
    open_sea_width_m,
    stop_at_open_sea,
)

CRS = "EPSG:32631"
# 100 m cells over x -1000..9000, y -1000..7000
TRANSFORM = Affine(100.0, 0.0, -1000.0, 0.0, -100.0, 7000.0)
SHAPE = (80, 100)


def _network():
    rows = [
        ("1", "[2, 3]", LineString([(0, 5000), (2000, 5000)])),
        ("2", "[4]", LineString([(2000, 5000), (6000, 5000)])),
        ("3", "[]", LineString([(2000, 5000), (2000, 1000)])),
        ("4", "[]", LineString([(6000, 5000), (8000, 5000)])),
    ]
    return gpd.GeoDataFrame(
        {
            "reach_id": [r[0] for r in rows],
            "rch_id_dn": [r[1] for r in rows],
            "reach_length": [r[2].length for r in rows],
        },
        geometry=[r[2] for r in rows],
        crs=CRS,
    )


def _sea_width():
    width = np.zeros(SHAPE, dtype=np.float32)
    x = TRANSFORM.c + TRANSFORM.a * (np.arange(SHAPE[1]) + 0.5)
    y = TRANSFORM.f + TRANSFORM.e * (np.arange(SHAPE[0]) + 0.5)
    xx, yy = np.meshgrid(x, y)
    width[xx >= 3000] = 5000.0  # a wide bay east of x = 3 km
    # a narrow tidal channel south
    width[(np.abs(xx - 2000) < 150) & (yy < 4000)] = 300.0
    return width


def _cut(**kw):
    args = dict(min_width_m=2000.0, persist_m=1000.0, stub_m=200.0, step_m=50.0) | kw
    return stop_at_open_sea(_network(), _sea_width(), TRANSFORM, {"1"}, **args)


def test_reach_into_wide_sea_ends_with_stub_and_beyond_is_dropped():
    out, edits = _cut()
    assert edits == {"2": "open sea, trimmed", "4": "open sea"}
    reach2 = out.set_index("reach_id").loc["2"]
    # enters the wide bay at x = 3000 (first sample inside), keeps 200 m
    assert abs(reach2.geometry.coords[-1][0] - 3200.0) <= 50.0
    assert abs(reach2.reach_length - reach2.geometry.length) < 1e-6


def test_narrow_sea_channel_is_not_cut():
    out, _ = _cut()
    reach3 = out.set_index("reach_id").loc["3"]
    assert reach3.geometry.equals(_network().set_index("reach_id").loc["3"].geometry)


def test_narrow_channel_is_cut_when_threshold_below_its_width():
    _, edits = _cut(min_width_m=200.0)
    assert edits.get("3") == "open sea, trimmed"


def test_trimmed_line_keeps_its_vertex_direction():
    net = _network()
    net.loc[net.reach_id == "2", "geometry"] = LineString([(6000, 5000), (2000, 5000)])
    out, _ = stop_at_open_sea(
        net,
        _sea_width(),
        TRANSFORM,
        {"1"},
        min_width_m=2000.0,
        persist_m=1000.0,
        stub_m=200.0,
        step_m=50.0,
    )
    coords = out.set_index("reach_id").loc["2"].geometry.coords
    assert coords[-1] == (2000.0, 5000.0) and coords[0][0] > 3000.0


def test_sea_width_map_ignores_inland_sea_class_and_measures_bay(tmp_path):
    lu = np.full((400, 400), 40, dtype=np.uint8)  # 10 m cells, 4 x 4 km
    lu[:, :100] = 200  # sea along the west edge, 1 km wide inside the grid
    lu[200:205, 100:300] = 200  # 50 m channel off the sea
    lu[50:80, 300:330] = 200  # inland patch, not connected to the edge
    path = tmp_path / "landuse.tif"
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=400,
        width=400,
        count=1,
        dtype="uint8",
        crs=CRS,
        transform=Affine(10.0, 0.0, 500000.0, 0.0, -10.0, 5000000.0),
    ) as dst:
        dst.write(lu, 1)
    landuse, sea, transform = open_sea_grid(path, CRS, 10.0)
    width = open_sea_width_m(sea, 10.0)
    assert width.shape == (400, 400) and transform.a == 10.0
    assert landuse[0, 0] == 200 and not sea[60, 310]
    assert width[60, 310] == 0.0  # inland patch
    assert width[202, 200] <= 60.0  # channel
    assert width[300, 50] >= 1000.0  # open sea continues beyond the grid edge


def _coast():
    """Sea west of x = 1 km; a water channel from the sea to (4000, 5000) through
    marsh, a straight crossing of dry land south of it."""
    landuse = np.full(SHAPE, 40, dtype=np.uint8)
    x = TRANSFORM.c + TRANSFORM.a * (np.arange(SHAPE[1]) + 0.5)
    y = TRANSFORM.f + TRANSFORM.e * (np.arange(SHAPE[0]) + 0.5)
    xx, yy = np.meshgrid(x, y)
    landuse[(xx > 1000) & (yy > 4000)] = 90
    landuse[(np.abs(yy - 5050) < 100) & (xx > 1000)] = 80
    landuse[xx < 1000] = 200
    return landuse, landuse == 200


def _mouth_net(end):
    line = LineString([(8000, 5000), end])
    return gpd.GeoDataFrame(
        {"reach_id": ["1"], "rch_id_dn": ["[]"], "reach_length": [line.length]},
        geometry=[line],
        crs=CRS,
    )


def test_mouth_off_sea_runs_along_water_to_nearest_sea_cell():
    landuse, sea = _coast()
    out, edits = extend_mouths_to_open_sea(
        _mouth_net((4000, 5050)), landuse, sea, TRANSFORM, max_m=20000.0
    )
    reach = out.iloc[0]
    assert edits == {"1": "extended to open sea"}
    x_end, y_end = reach.geometry.coords[-1]
    assert 900 <= x_end <= 1000 and abs(y_end - 5050) <= 100
    # the shortest way to the sea, not a detour: about the 3 km straight line
    assert 2900 <= reach.mouth_extension_m <= 3300
    assert abs(reach.reach_length - reach.geometry.length) < 1e-6


def test_mouth_on_sea_or_beyond_the_cap_keeps_its_line():
    landuse, sea = _coast()
    on_sea, edits = extend_mouths_to_open_sea(
        _mouth_net((500, 5050)), landuse, sea, TRANSFORM, max_m=20000.0
    )
    assert edits == {} and on_sea.iloc[0].mouth_extension_m == 0.0
    far, edits = extend_mouths_to_open_sea(
        _mouth_net((4000, 5050)), landuse, sea, TRANSFORM, max_m=1000.0
    )
    assert edits == {"1": "off open sea"}
    assert far.iloc[0].geometry.equals(_mouth_net((4000, 5050)).iloc[0].geometry)
