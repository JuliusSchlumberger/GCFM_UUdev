"""Smoke tests for the cross-section helpers of src/river_depth_calibration.py."""

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import LineString, Point
from src.river_depth_calibration import (
    bifurcation_cross_sections,
    bifurcation_split_table,
    mouth_sections,
)

CRS = "EPSG:32631"


def test_mouth_section_sits_upstream_of_the_mouth_and_spans_the_channel():
    x = np.arange(0.0, 5001.0, 500.0)  # reach runs east, mouth at x = 5000
    nodes = gpd.GeoDataFrame(
        {
            "reach_id": ["1"] * len(x),
            "node_id": np.arange(len(x)),
            "chainage_m": x,
            "width_m": 200.0,
            "is_mouth": x == x[-1],
        },
        geometry=[Point(v, 0.0) for v in x],
        crs=CRS,
    )
    (sec,) = mouth_sections(nodes, upstream_m=1000.0, margin_m=150.0).itertuples()
    assert sec.name == "mouth_1"
    assert (sec.x, sec.y) == pytest.approx((4000.0, 0.0))
    (x0, y0), (x1, y1) = sec.geometry.coords
    assert x0 == pytest.approx(4000.0) and x1 == pytest.approx(
        4000.0
    )  # across the reach
    assert abs(y1 - y0) == pytest.approx(200.0 + 2 * 150.0)


def _y_junction(extra=()):
    ids, dn, width, geom = (
        ["1", "2", "3"],
        ["2 3", "", ""],
        [300.0, 200.0, 100.0],
        [
            LineString([(0, 0), (10000, 0)]),
            LineString([(10000, 0), (20000, 0)]),
            LineString([(10000, 0), (15000, 5000)]),
        ],
    )
    for rid, d, w, g in extra:
        ids.append(rid), dn.append(d), width.append(w), geom.append(g)
    return gpd.GeoDataFrame(
        {"reach_id": ids, "rch_id_dn": dn, "width": width}, geometry=geom, crs=CRS
    )


def test_bifurcation_sections_sit_mid_reach_on_parent_and_each_arm():
    rivers = _y_junction()
    crs = bifurcation_cross_sections(rivers, ["1"], margin_m=100.0).set_index("name")
    assert sorted(crs.index) == ["bif_1_2", "bif_1_3", "bif_1_in"]
    assert crs.loc["bif_1_in", "role"] == "parent"
    arm2 = crs.loc["bif_1_2", "geometry"]
    assert arm2.length == pytest.approx(200.0 + 2 * 100.0)
    assert arm2.centroid.x == pytest.approx(15000.0) and abs(arm2.centroid.y) < 1e-6
    assert crs.loc["bif_1_in", "geometry"].centroid.x == pytest.approx(5000.0)
    for name, own in (("bif_1_2", 1), ("bif_1_3", 2), ("bif_1_in", 0)):
        hits = [
            k
            for k, g in enumerate(rivers.geometry)
            if crs.loc[name, "geometry"].intersects(g)
        ]
        assert hits == [own], f"{name} crosses only its own reach"


def test_short_arm_hands_its_section_to_the_next_reach_down():
    rivers = _y_junction()
    rivers.loc[1, "geometry"] = LineString(
        [(10000, 0), (10500, 0)]
    )  # 500 m < 3 x 300 m
    rivers.loc[1, "rch_id_dn"] = "4"
    rivers = pd.concat(
        [
            rivers,
            _y_junction([("4", "", 200.0, LineString([(10500, 0), (20000, 0)]))]).iloc[
                [3]
            ],
        ],
        ignore_index=True,
    )
    crs = bifurcation_cross_sections(rivers, ["1"], margin_m=100.0).set_index("name")
    assert crs.loc["bif_1_2", "arm_reach"] == "2"
    assert crs.loc["bif_1_2", "section_reach"] == "4"
    assert crs.loc["bif_1_2", "geometry"].centroid.x == pytest.approx(15250.0)


def test_section_slides_along_its_reach_past_a_nearby_reach():
    rivers = _y_junction([("5", "", 50.0, LineString([(15000, 150), (15000, 1000)]))])
    line = (
        bifurcation_cross_sections(rivers, ["1"], margin_m=100.0)
        .set_index("name")
        .loc["bif_1_2", "geometry"]
    )
    assert line.centroid.x == pytest.approx(14000.0)
    assert not line.intersects(rivers.geometry.iloc[3])


def test_section_without_a_clear_position_fails_loudly():
    rivers = _y_junction([("5", "", 50.0, LineString([(10500, 100), (20000, 100)]))])
    with pytest.raises(ValueError, match="no position on reach 2"):
        bifurcation_cross_sections(rivers, ["1"], margin_m=100.0)


def test_split_table_shares_sum_to_one_and_error_is_symmetric():
    sections = pd.DataFrame(
        {
            "name": ["bif_1_in", "bif_1_2", "bif_1_3"],
            "role": ["parent", "arm", "arm"],
            "parent_reach": ["1", "1", "1"],
            "arm_reach": ["1", "2", "3"],
        }
    )
    t = bifurcation_split_table(
        sections,
        {"bif_1_in": 100.0, "bif_1_2": 55.0, "bif_1_3": 45.0},
        {"2": 37.0, "3": 63.0},
    )
    assert t["arm_reach"].tolist() == ["2", "3"]
    assert t["share_sfincs"].sum() == pytest.approx(1.0)
    assert t["share_routed"].tolist() == pytest.approx([0.37, 0.63])
    assert t["abs_error"].tolist() == pytest.approx([0.18, 0.18])
    assert t["mass_error"].tolist() == pytest.approx([0.0, 0.0]) and t["reliable"].all()


def test_split_whose_arms_outgrow_the_parent_is_unreliable():
    sections = pd.DataFrame(
        {
            "name": ["bif_1_in", "bif_1_2", "bif_1_3"],
            "role": ["parent", "arm", "arm"],
            "parent_reach": ["1", "1", "1"],
            "arm_reach": ["1", "2", "3"],
        }
    )
    t = bifurcation_split_table(
        sections,
        {"bif_1_in": 100.0, "bif_1_2": 95.0, "bif_1_3": 60.0},
        {"2": 50.0, "3": 50.0},
    )
    assert t["mass_error"].iloc[0] == pytest.approx(0.55)
    assert not t["reliable"].any()
