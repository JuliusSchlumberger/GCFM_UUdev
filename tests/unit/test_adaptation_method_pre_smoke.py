"""Smoke tests for src.adaptation_method_pre parameter validation."""

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import LineString
from src.adaptation_method_pre import _levee_crests, validate_measure_params

METHOD = "preprocessing"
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


def test_bool_param_rejects_non_bool_value():
    spec = {
        "params": {
            "merge": {"min": None, "max": None, "type": "bool", "required_for": []}
        }
    }
    validate_measure_params("coastal_levee", {"merge": False}, METHOD, spec)
    with pytest.raises(ValueError, match="'merge'.*true or false"):
        validate_measure_params("coastal_levee", {"merge": "no"}, METHOD, spec)


def test_raise_by_lifts_matched_segments_and_new_stretches_get_the_design_crest():
    baseline = gpd.GeoDataFrame(geometry=[LineString([(0, 0, 3.0), (500, 0, 3.0)])])
    new = gpd.GeoDataFrame(
        geometry=[LineString([(0, 0), (500, 0)]), LineString([(0, 1000), (500, 1000)])]
    )
    crests = _levee_crests(new, 5.0, baseline, 2.0, raise_by=0.5)
    assert np.allclose(crests, [3.5, 5.0])
    assert _levee_crests(new, 5.0, baseline, 2.0) == 5.0


def _write_rows(path, row, dtype):
    import rasterio
    from rasterio.transform import from_origin

    data = np.array([row, row], dtype=dtype)
    with rasterio.open(
        path, "w", driver="GTiff", height=2, width=len(row), count=1,
        crs="EPSG:32631", transform=from_origin(0, 10, 10, 10), dtype=dtype,
    ) as dst:  # fmt: skip
        dst.write(data, 1)
    return str(path)


def test_urban_raising_by_height_lifts_every_urban_cell_without_the_flood_map(
    tmp_path, monkeypatch
):
    from types import SimpleNamespace

    import rioxarray as rxr
    import src.adaptation_method_pre as pre

    def _open(path):
        return rxr.open_rasterio(path).squeeze(drop=True)

    rebuilt = {}
    monkeypatch.setattr(
        pre,
        "_rebuild_subgrid",
        lambda mod, dep, dep_new, *a: rebuilt.update(new=dep_new),
    )
    mod = SimpleNamespace(
        data_catalog=SimpleNamespace(get_rasterdataset=_open),
        root=SimpleNamespace(path=str(tmp_path)),
    )
    pre.apply_urban_raising(
        mod,
        raise_height=2.0,
        dep_subgrid=_write_rows(tmp_path / "dep.tif", [1, 1, 1, 1, 1], "float32"),
        landuse_path=_write_rows(tmp_path / "lu.tif", [50, 50, 50, 50, 60], "uint8"),
        flood_map_path=str(tmp_path / "not_read.tif"),
        roughness_native_path="unused",
    )
    np.testing.assert_allclose(rebuilt["new"].values, [[3, 3, 3, 3, 1]] * 2)


def test_urban_raising_pre_needs_exactly_one_of_fraction_and_height():
    from src.adaptation_method_pre import apply_urban_raising

    with pytest.raises(
        ValueError, match="exactly one of raise_fraction and raise_height"
    ):
        apply_urban_raising(None, raise_fraction=1.0, raise_height=1.0)
