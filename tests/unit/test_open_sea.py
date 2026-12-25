"""Unit tests for src.open_sea: sea-width map and the network cut at wide open sea."""

import geopandas as gpd
import numpy as np
import rasterio
from affine import Affine
from shapely.geometry import LineString
from src.open_sea import open_sea_width_m, stop_at_open_sea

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
    width, transform = open_sea_width_m(path, CRS, 10.0)
    assert width.shape == (400, 400) and transform.a == 10.0
    assert width[60, 310] == 0.0  # inland patch
    assert width[202, 200] <= 60.0  # channel
    assert width[300, 50] >= 1000.0  # open sea continues beyond the grid edge
