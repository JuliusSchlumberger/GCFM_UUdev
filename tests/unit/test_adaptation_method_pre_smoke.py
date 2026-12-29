"""Smoke tests for src.adaptation_method_pre: parameter validation, levee and retention crests, subgrid rebuild."""

import geopandas as gpd
import numpy as np
import pytest
import xarray as xr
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


BASELINE_CREST_AS_Z = gpd.GeoDataFrame(
    geometry=[LineString([(0, 0, 3.0), (500, 0, 3.0)])]
)
# SfincsWeirs.read(): 2D lines, crests per vertex in the "elevation" column.
BASELINE_CREST_AS_COLUMN = gpd.GeoDataFrame(
    {"elevation": [[3.0, 3.0]]}, geometry=[LineString([(0, 0), (500, 0)])]
)


@pytest.mark.parametrize(
    "baseline",
    [BASELINE_CREST_AS_Z, BASELINE_CREST_AS_COLUMN],
    ids=["crest_as_z", "crest_as_column"],
)
def test_raise_by_lifts_matched_segments_and_new_stretches_get_the_design_crest(
    baseline,
):
    new = gpd.GeoDataFrame(
        geometry=[LineString([(0, 0), (500, 0)]), LineString([(0, 1000), (500, 1000)])]
    )
    crests = _levee_crests(new, 5.0, baseline, 2.0, raise_by=0.5)
    assert np.allclose(crests, [3.5, 5.0])
    assert _levee_crests(new, 5.0, baseline, 2.0) == 5.0


def test_retention_crest_is_the_vertex_mean_for_z_and_column_crests():
    from src.adaptation_method_pre import _mean_vertex_crest

    as_z = gpd.GeoDataFrame(
        geometry=[
            LineString([(0, 0, 2.0), (50, 0, 4.0), (100, 0, 6.0)]),
            LineString([(0, 50, 3.0), (50, 50, 3.0)]),
        ]
    )
    as_column = gpd.GeoDataFrame(
        {"elevation": [[2.0, 4.0, 6.0], 3.0]},
        geometry=[
            LineString([(0, 0), (50, 0), (100, 0)]),
            LineString([(0, 50), (50, 50)]),
        ],
    )
    expected = np.mean([2.0, 4.0, 6.0, 3.0, 3.0])
    assert _mean_vertex_crest(as_z) == pytest.approx(expected)
    assert _mean_vertex_crest(as_column) == pytest.approx(expected)


def test_retention_crest_rejects_weirs_without_crest():
    from src.adaptation_method_pre import _mean_vertex_crest

    no_crest = gpd.GeoDataFrame(
        {"elevation": [None]}, geometry=[LineString([(0, 0), (50, 0)])]
    )
    with pytest.raises(ValueError, match="crest missing"):
        _mean_vertex_crest(no_crest)


def test_subgrid_rebuild_uses_the_baseline_table_settings(monkeypatch):
    from types import SimpleNamespace

    from src import adaptation_method_pre
    from src.adaptation_method_pre import _rebuild_subgrid

    calls, catalog = [], {}
    mod = SimpleNamespace(data_catalog=SimpleNamespace(from_dict=catalog.update))
    twin = SimpleNamespace(refined=False, create_subgrid=lambda **kw: calls.append(kw))
    monkeypatch.setattr(adaptation_method_pre.QuadtreeTwin, "of", lambda m: twin)
    _rebuild_subgrid(
        mod, "dep.tif", "man.tif", None, 10, {"nr_levels": 20, "nrmax": 2000}
    )
    assert calls[0]["nr_levels"] == 20 and calls[0]["nrmax"] == 2000
    with pytest.raises(ValueError, match="subgrid_table"):
        _rebuild_subgrid(mod, "dep.tif", "man.tif", None, 10, None)


def test_subgrid_rebuild_opens_path_inputs_in_chunks_and_passes_arrays_through(
    monkeypatch,
):
    from types import SimpleNamespace

    from src import adaptation_method_pre
    from src.adaptation_method_pre import _rebuild_subgrid

    calls, catalog = [], {}
    mod = SimpleNamespace(data_catalog=SimpleNamespace(from_dict=catalog.update))
    twin = SimpleNamespace(refined=False, create_subgrid=lambda **kw: calls.append(kw))
    monkeypatch.setattr(adaptation_method_pre.QuadtreeTwin, "of", lambda m: twin)
    dep_new = xr.DataArray(np.zeros((2, 2)), dims=("y", "x"))
    _rebuild_subgrid(
        mod, dep_new, "man.tif", None, 10, {"nr_levels": 20, "nrmax": 2000}
    )
    assert calls[0]["elevation_list"][0]["elevation"] is dep_new
    manning = calls[0]["roughness_list"][0]["manning"]
    assert catalog[manning]["uri"] == "man.tif"
    assert set(catalog[manning]["driver"]["options"]["chunks"]) == {"x", "y"}
