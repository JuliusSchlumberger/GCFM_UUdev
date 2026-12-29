"""Smoke tests for src.adaptation_method_post parameter validation."""

import numpy as np
import pytest
from src.adaptation_method_post import (
    _unpumped_river_volume_m3,
    validate_measure_params,
)

METHOD = "postprocessing"
MEASURE_DEF = {
    "params": {
        "elevation": {"min": 0.0, "max": 10.0, "required_for": [METHOD]},
        "width_m": {"min": 1.0, "max": 500.0},
        "locations": {"required_for": [METHOD]},
    }
}


def test_valid_params_pass():
    params = {"elevation": 3.0, "width_m": 50, "locations": "x.geojson"}
    validate_measure_params("coastal_levee", params, METHOD, MEASURE_DEF)


def test_bounds_are_inclusive():
    for elevation in (0.0, 10.0):
        params = {"elevation": elevation, "locations": "x.geojson"}
        validate_measure_params("coastal_levee", params, METHOD, MEASURE_DEF)


@pytest.mark.parametrize("value", [-0.1, 10.5])
def test_out_of_bounds_param_is_rejected(value):
    params = {"elevation": value, "locations": "x.geojson"}
    with pytest.raises(ValueError, match="'elevation'.*out of bounds"):
        validate_measure_params("coastal_levee", params, METHOD, MEASURE_DEF)


def test_missing_required_param_is_rejected():
    with pytest.raises(ValueError, match="'locations' is required"):
        validate_measure_params(
            "coastal_levee", {"elevation": 2.0}, METHOD, MEASURE_DEF
        )


def test_required_only_for_its_own_method():
    validate_measure_params("coastal_levee", {}, "other_method", MEASURE_DEF)


def test_resolved_current_protection_dict_skips_bounds_check():
    params = {"elevation": {"current": True, "fill_crest": 99.0}, "locations": "x"}
    validate_measure_params("coastal_levee", params, METHOD, MEASURE_DEF)


@pytest.mark.parametrize("volume", [0.0, 5.0, 40.0, 1e6])
def test_uniform_layer_removes_requested_volume_capped_by_available_water(volume):
    from src.adaptation_method_post import _uniform_layer_depth

    depths = np.array([0.1, 0.5, 1.0, 2.0, 3.0])
    cell_area = 10.0
    d = _uniform_layer_depth(depths, volume, cell_area)
    removed = np.minimum(depths, d).sum() * cell_area
    assert 0.0 <= d <= depths.max()
    assert removed == pytest.approx(min(volume, depths.sum() * cell_area))


def test_uniform_layer_depth_is_monotonic_in_volume():
    from src.adaptation_method_post import _uniform_layer_depth

    depths = np.array([0.2, 0.4, 1.5])
    ds = [_uniform_layer_depth(depths, v, 1.0) for v in np.linspace(0, 3, 13)]
    assert np.all(np.diff(ds) >= 0)


def test_unpumped_volume_is_total_discharge_above_capacity(tmp_path):
    (tmp_path / "sfincs.inp").write_text(
        "tref = 20200101 000000\ntstart = 20200101 000000\ntstop = 20200101 020000\n"
    )
    # two points, total 100 -> 300 m3/s linearly over 2 h
    np.savetxt(tmp_path / "sfincs.dis", [[0, 50.0, 50.0], [7200, 150.0, 150.0]])
    vols = [
        _unpumped_river_volume_m3(str(tmp_path), q) for q in (0.0, 100.0, 200.0, 300.0)
    ]
    assert vols[0] == pytest.approx(
        200.0 * 7200, rel=0.01
    )  # mean total discharge x 2 h
    assert vols[2] == pytest.approx(0.5 * 100.0 * 3600, rel=0.02)  # triangle above 200
    assert vols[3] == 0.0
    assert np.all(np.diff(vols) <= 0)
    assert _unpumped_river_volume_m3(str(tmp_path / "none"), 10.0) == 0.0


def test_lagoon_storage_is_coastline_length_times_width_times_depth(tmp_path):
    import geopandas as gpd
    from shapely.geometry import LineString
    from src.adaptation_method_post import _lagoon_storage_m3

    path = tmp_path / "coast.geojson"
    gpd.GeoDataFrame(
        geometry=[
            LineString([(0, 0), (1000, 0)]),
            LineString([(0, 50), (0, 550)]),
            None,
        ],
        crs="EPSG:32631",
    ).to_file(path)
    # 1500 m coastline (the empty feature skipped) x 2000 m x 0.1 m
    assert _lagoon_storage_m3(str(path), 2000.0, 0.1) == pytest.approx(300_000.0)
    assert _lagoon_storage_m3(str(path), 2000.0, 0.0) == 0.0


LAGOON_NODATA = -9999.0


def _run_lagoon_storage(tmp_path, flood, attr, depth, hmin=0.05):
    """Run apply_lagoon_storage on a 1-row raster of 100 m2 cells, 100 m coastline x 10 m."""
    import geopandas as gpd
    import rasterio
    from rasterio.transform import from_origin
    from shapely.geometry import LineString
    from src.adaptation_method_post import apply_lagoon_storage

    prof = dict(
        driver="GTiff",
        height=1,
        width=flood.shape[1],
        count=1,
        crs="EPSG:32631",
        transform=from_origin(0, 10, 10, 10),
    )
    with rasterio.open(
        tmp_path / "flood.tif", "w", dtype="float32", nodata=LAGOON_NODATA, **prof
    ) as dst:
        dst.write(flood, 1)
    with rasterio.open(
        tmp_path / "attribution_mask.tif", "w", dtype="uint8", **prof
    ) as dst:
        dst.write(attr, 1)
    coast = tmp_path / "coast.geojson"
    gpd.GeoDataFrame(
        geometry=[LineString([(0, 0), (100, 0)])], crs="EPSG:32631"
    ).to_file(coast)

    out = apply_lagoon_storage(
        str(tmp_path / "flood.tif"),
        str(tmp_path / "sfincs"),
        str(tmp_path / "out"),
        str(coast),
        10.0,
        depth,
        hmin=hmin,
    )
    with rasterio.open(out["out_raster"]) as src:
        return src.read(1)


def test_lagoon_storage_removes_its_volume_from_river_coastal_and_compound(tmp_path):
    flood = np.array([[0.5, 1.0, 2.0, LAGOON_NODATA, 0.3]], dtype="float32")
    attr = np.array([[1, 2, 3, 2, 4]], dtype="uint8")  # 4: embanked water, kept

    # 100 m coastline x 10 m x 0.1 m = 100 m3 -> a 1/3 m layer off the 3 cells
    new = _run_lagoon_storage(tmp_path, flood, attr, depth=0.1)
    np.testing.assert_allclose(new[0, :3], flood[0, :3] - 1 / 3, rtol=1e-5)
    assert new[0, 3] == LAGOON_NODATA and new[0, 4] == pytest.approx(0.3)
    assert (flood[0, :3] - new[0, :3]).sum() * 100 == pytest.approx(100.0, rel=1e-5)


def test_lagoon_storage_counts_cells_left_at_or_below_hmin_as_dry(tmp_path):
    # 100 m x 10 m x 0.074 m = 74 m3 -> a 0.37 m layer off both cells: 0.03 m
    # is left in the first (dry at hmin = 0.05 m, as the baseline map), 0.63 m
    # in the second.
    flood = np.array([[0.4, 1.0]], dtype="float32")
    attr = np.array([[1, 2]], dtype="uint8")
    new = _run_lagoon_storage(tmp_path, flood, attr, depth=0.074, hmin=0.05)
    assert new[0, 0] == LAGOON_NODATA
    assert new[0, 1] == pytest.approx(0.63, rel=1e-5)


def test_bool_param_rejects_non_bool_value():
    spec = {
        "params": {
            "merge": {"min": None, "max": None, "type": "bool", "required_for": []}
        }
    }
    validate_measure_params("coastal_levee", {"merge": False}, METHOD, spec)
    with pytest.raises(ValueError, match="'merge'.*true or false"):
        validate_measure_params("coastal_levee", {"merge": "no"}, METHOD, spec)


# ── design scenario: retreat / urban raising pick cells on the design flood map ──
# Two identical rows of 5 cells (one row would lose its y dimension when
# squeezed), all urban (50) but the last (60): design floods cells 0-2, the
# higher-SLR event floods cells 0-3 deeper. Expected values are given per row.
NODATA = -9999.0


def _rows(row, dtype="float32"):
    return np.array([row, row], dtype=dtype)


DESIGN = _rows([0.5, 1.0, 2.0, NODATA, 0.8])
EVENT = _rows([0.9, 1.5, 2.6, 0.7, 1.2])
LANDUSE = _rows([50, 50, 50, 50, 60], "uint8")


def _write(path, data, dtype, nodata=None):
    import rasterio
    from rasterio.transform import from_origin

    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=data.shape[0],
        width=data.shape[1],
        count=1,
        crs="EPSG:32631",
        transform=from_origin(0, 10, 10, 10),
        dtype=dtype,
        nodata=nodata,
    ) as dst:
        dst.write(data, 1)
    return str(path)


def _design_maps(tmp_path):
    return (
        _write(tmp_path / "event.tif", EVENT, "float32", NODATA),
        _write(tmp_path / "design.tif", DESIGN, "float32", NODATA),
        _write(tmp_path / "landuse.tif", LANDUSE, "uint8"),
    )


def _read(path):
    import rasterio

    with rasterio.open(path) as src:
        return src.read(1)


def test_retreat_picks_cells_on_the_design_map(tmp_path):
    from src.adaptation_method_post import apply_retreat

    event, design, landuse = _design_maps(tmp_path)
    kw = dict(scenario_root="", landuse_path=landuse, retreat_fraction=1.0)
    out = apply_retreat(event, str(tmp_path / "a"), design_flood_map_path=design, **kw)
    # cell 3 floods only in the event: not retreated; flood map unchanged
    np.testing.assert_array_equal(
        _read(out["landuse_path"]), _rows([60, 60, 60, 50, 60])
    )
    np.testing.assert_array_equal(_read(out["out_raster"]), EVENT)

    # deepest third of the design-flooded urban cells: cell 2 only
    kw["retreat_fraction"] = 0.34
    out = apply_retreat(event, str(tmp_path / "b"), design_flood_map_path=design, **kw)
    np.testing.assert_array_equal(
        _read(out["landuse_path"]), _rows([50, 50, 60, 50, 60])
    )


def test_retreat_without_design_map_uses_the_evaluated_map(tmp_path):
    from src.adaptation_method_post import apply_retreat

    event, _, landuse = _design_maps(tmp_path)
    out = apply_retreat(
        event,
        str(tmp_path / "a"),
        scenario_root="",
        landuse_path=landuse,
        retreat_fraction=1.0,
    )
    np.testing.assert_array_equal(
        _read(out["landuse_path"]), _rows([60, 60, 60, 60, 60])
    )


def test_urban_raising_keeps_event_depth_above_the_design_depth(tmp_path):
    from src.adaptation_method_post import apply_urban_raising

    event, design, landuse = _design_maps(tmp_path)
    out = apply_urban_raising(
        event,
        "",
        str(tmp_path / "a"),
        raise_fraction=1.0,
        landuse_path=landuse,
        design_flood_map_path=design,
    )
    new = _read(out["out_raster"])
    # raised cells 0-2 keep event - design (0.4, 0.5, 0.6); cell 3 (not raised in the
    # design) and cell 4 (not urban) keep their full event depth
    np.testing.assert_allclose(new, _rows([0.4, 0.5, 0.6, 0.7, 1.2]), rtol=1e-5)


def test_urban_raising_on_its_own_design_map_dries_every_raised_cell(tmp_path):
    from src.adaptation_method_post import apply_urban_raising

    _, design, landuse = _design_maps(tmp_path)
    out = apply_urban_raising(
        design, "", str(tmp_path / "a"), raise_fraction=1.0, landuse_path=landuse
    )
    np.testing.assert_array_equal(
        _read(out["out_raster"]), _rows([NODATA, NODATA, NODATA, NODATA, 0.8])
    )


def test_urban_raising_residual_at_or_below_threshold_is_dry(tmp_path):
    from src.adaptation_method_post import apply_urban_raising

    event, design, landuse = _design_maps(tmp_path)
    out = apply_urban_raising(
        event,
        "",
        str(tmp_path / "a"),
        raise_fraction=1.0,
        freeboard=0.42,
        landuse_path=landuse,
        design_flood_map_path=design,
    )
    # residuals 0.4-0.42 < 0 and 0.5-0.42 = 0.08; 0.6-0.42 = 0.18
    np.testing.assert_allclose(
        _read(out["out_raster"]), _rows([NODATA, 0.08, 0.18, 0.7, 1.2]), rtol=1e-4
    )


def test_urban_raising_by_height_lowers_every_urban_cell_whatever_the_design_map(
    tmp_path,
):
    from src.adaptation_method_post import apply_urban_raising

    event, design, landuse = _design_maps(tmp_path)
    out = apply_urban_raising(
        event,
        "",
        str(tmp_path / "a"),
        raise_height=1.0,
        hmin=0.05,
        landuse_path=landuse,
        design_flood_map_path=design,  # ignored: cell 3 is lowered too
    )
    # urban cells 0-3: 0.9-1 and 0.7-1 dry, 1.5-1 = 0.5, 2.6-1 = 1.6; cell 4 not urban
    np.testing.assert_allclose(
        _read(out["out_raster"]), _rows([NODATA, 0.5, 1.6, NODATA, 1.2]), rtol=1e-5
    )
    # depth left at or below hmin is dry: 1.5 - 1.45 = 0.05 -> dry; 2.6 - 1.45 = 1.15
    out = apply_urban_raising(
        event,
        "",
        str(tmp_path / "b"),
        raise_height=1.45,
        hmin=0.05,
        landuse_path=landuse,
    )
    np.testing.assert_allclose(
        _read(out["out_raster"]), _rows([NODATA, NODATA, 1.15, NODATA, 1.2]), rtol=1e-5
    )


@pytest.mark.parametrize(
    "kw", [{}, {"raise_fraction": 1.0, "raise_height": 1.0}], ids=["neither", "both"]
)
def test_urban_raising_needs_exactly_one_of_fraction_and_height(tmp_path, kw):
    from src.adaptation_method_post import apply_urban_raising

    event, _, landuse = _design_maps(tmp_path)
    with pytest.raises(
        ValueError, match="exactly one of raise_fraction and raise_height"
    ):
        apply_urban_raising(
            event, "", str(tmp_path / "a"), landuse_path=landuse, hmin=0.05, **kw
        )


# ── retreat to a destination: the cells flooded on this map move to land dry on it ──
# Same 2 x 5 grid (cell 1e-4 km2), cells 0-3 urban, cell 4 other land.
CELL = 1e-4  # km2


@pytest.mark.parametrize(
    "destination, depth_row, room_cells, moved_cells, lulc_row",
    [
        # 4 cells flooded, room 0.5 x 4 dry urban cells = 2: the deepest (cell 0) move
        ("urban", [0.9, 0.2, NODATA, NODATA, NODATA], 2, 2, [60, 50, 50, 50, 60]),
        # higher water: 6 flooded, room 0.5 x 2 = 1, so fewer can move
        ("urban", [1.5, 0.8, 0.6, NODATA, NODATA], 1, 1, None),
        # + other land 1:1 (cell 4, 2 cells): room 4, all 4 flooded move
        ("delta", [0.9, 0.2, NODATA, NODATA, NODATA], 4, 4, [60, 60, 50, 50, 60]),
        # everyone flooded leaves the delta, no limit
        ("outside", [1.5, 0.8, 0.6, NODATA, NODATA], None, 6, [60, 60, 60, 50, 60]),
    ],
)
def test_retreat_to_destination_moves_as_many_as_fit(
    tmp_path, destination, depth_row, room_cells, moved_cells, lulc_row
):
    import json

    import xarray as xr
    from src.adaptation_method_post import apply_retreat

    land_nc = tmp_path / "land_bed_level.nc"
    xr.DataArray(
        np.zeros((2, 5)),
        dims=("y", "x"),
        coords={"y": [5.0, -5.0], "x": np.arange(5, 50, 10.0)},
    ).to_netcdf(land_nc)
    out = apply_retreat(
        _write(tmp_path / "flood.tif", _rows(depth_row), "float32", NODATA),
        str(tmp_path / "out"),
        scenario_root="",
        landuse_path=_write(tmp_path / "landuse.tif", LANDUSE, "uint8"),
        destination=destination,
        densification=0.5,
        land_bed_level=str(land_nc),
        hmin=0.05,
    )
    summary = json.loads((tmp_path / "out" / "retreat_summary.json").read_text())
    assert summary["moved_km2"] == pytest.approx(moved_cells * CELL)
    if room_cells is None:
        assert summary["room_km2"] is None
    else:
        assert summary["room_km2"] == pytest.approx(room_cells * CELL)
    lulc = _read(out["landuse_path"])
    assert (lulc[:, :4] == 60).sum() == moved_cells
    if lulc_row is not None:
        np.testing.assert_array_equal(lulc, _rows(lulc_row))
    np.testing.assert_allclose(_read(out["out_raster"]), _rows(depth_row))  # unchanged


@pytest.mark.parametrize(
    "outside_share, moved, left",
    [
        (0.0, 3, 0),  # 10 flooded, 3 fit
        (0.25, 5.5, 2.5),  # + 25 % of the 10 flooded, not of the 7 left over
        (0.75, 10, 7),  # only the 7 that do not fit leave
    ],
)
def test_retreat_outside_share_caps_who_leaves_once_full(outside_share, moved, left):
    from src.adaptation_method_post import retreat_room

    # cells 0-9 urban and flooded, 10-11 urban and dry, 12-13 other land and dry
    i = np.arange(14)
    got = retreat_room(i < 10, i < 12, i >= 12, "delta", 0.5, 1.0, outside_share)
    assert got["room_km2"] == pytest.approx(3)  # 0.5 x 2 + 2
    assert got["moved_km2"] == pytest.approx(moved)
    assert got["left_delta_km2"] == pytest.approx(left)


def test_retreat_outside_share_unused_while_there_is_room():
    from src.adaptation_method_post import retreat_room

    i = np.arange(6)
    got = retreat_room(i < 2, i < 2, i >= 2, "delta", 0.0, 1.0, 0.5)
    assert got["moved_km2"] == 2 and got["left_delta_km2"] == 0


def test_retreat_room_refuses_an_unknown_destination():
    from src.adaptation_method_post import retreat_room

    urban = np.array([True, True])
    with pytest.raises(ValueError, match="destination must be one of"):
        retreat_room(~urban, urban, ~urban, "moon", 1.0, 1.0)


@pytest.mark.parametrize(
    "kw",
    [{}, {"retreat_fraction": 1.0, "destination": "urban"}],
    ids=["neither", "both"],
)
def test_retreat_needs_exactly_one_of_fraction_and_destination(tmp_path, kw):
    from src.adaptation_method_post import apply_retreat

    event, _, landuse = _design_maps(tmp_path)
    with pytest.raises(
        ValueError, match="exactly one of retreat_fraction and destination"
    ):
        apply_retreat(
            event, str(tmp_path / "a"), scenario_root="", landuse_path=landuse, **kw
        )
