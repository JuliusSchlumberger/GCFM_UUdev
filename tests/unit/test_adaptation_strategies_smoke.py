"""Smoke tests for src.adaptation_strategies on a tiny synthetic config."""

from pathlib import Path

import pytest
from src.adaptation_strategies import (
    expand_strategies,
    location_path,
    resolve_locations,
    scale_tag,
)

MEASURES = {
    "adaptation_measures": {
        "dike": {
            "params": {
                "crest": {"scale": True, "min": 0.0, "max": 10.0},
                "locations": {},
            }
        },
        "pumps": {"params": {"discharge": {"scale": True}, "keep": {}}},
    }
}
SCENARIOS = {
    "coast": {"event": "coastal"},
    "river": {"event": "river"},
    "plain": {},
}
FILES = {
    "strategies_file": "strategies.yml",
    "measures_file": "measures.yml",
    "scenarios_file": "scenarios.yml",
}


def _strategies(**dike_params):
    return {
        "scales": [0.5, 1.0],
        "wall": {
            "measures": {
                "dike": {"locations": "site/dike.geojson", **dike_params},
            }
        },
        "pump": {
            "measures": {
                "pumps": {"discharge": "max_discharge", "keep": {"fixed": 3}},
            }
        },
    }


def _expand(strategies):
    return expand_strategies(strategies, MEASURES, SCENARIOS, **FILES)


def test_scale_tag_drops_the_decimal_point():
    assert [scale_tag(s) for s in (0.4, 0.9, 1.0)] == ["04", "09", "1"]


def test_each_family_expands_into_one_strategy_per_scale():
    exp = _expand(_strategies(crest=4.0))
    assert list(exp.defs) == ["wall_05", "wall_1", "pump_05", "pump_1"]
    assert exp.defs["wall_05"]["family"] == "wall"
    assert exp.defs["wall_05"]["scale"] == 0.5
    assert set(exp.families) == {"wall", "pump"}


def test_scaled_param_multiplied_and_unscaled_params_kept():
    exp = _expand(_strategies(crest=4.0))
    dike = exp.strategy_def_for("wall_05", "plain")["measures"]["dike"]
    assert dike == {"locations": "site/dike.geojson", "crest": 2.0}


def test_per_event_value_follows_scenario_event():
    exp = _expand(_strategies(crest={"coastal": 4.0, "river": 2.0, "compound": 6.0}))
    assert exp.strategy_def_for("wall_1", "coast")["measures"]["dike"]["crest"] == 4.0
    assert exp.strategy_def_for("wall_1", "river")["measures"]["dike"]["crest"] == 2.0
    with pytest.raises(ValueError, match="no `event:` in scenarios.yml"):
        exp.strategy_def_for("wall_1", "plain")


def test_derived_param_stays_a_marker_and_fixed_value_unscaled():
    exp = _expand(_strategies(crest=4.0))
    pumps = exp.strategy_def_for("pump_05", "coast")["measures"]["pumps"]
    assert pumps == {
        "discharge": {"from_forcing": "max_discharge", "scale": 0.5},
        "keep": 3,
    }


def test_out_of_range_value_fails_at_expansion():
    with pytest.raises(ValueError, match=r"crest=12 outside \[0.0, 10.0\]"):
        _expand(_strategies(crest=12.0))


def test_unknown_measure_fails_with_measures_file_name():
    strategies = _strategies(crest=1.0)
    strategies["wall"]["measures"]["moat"] = {}
    with pytest.raises(ValueError, match="'moat' not defined in measures.yml"):
        _expand(strategies)


def test_auto_location_resolves_to_the_basin_lines_and_others_to_raw_root(tmp_path):
    lines_dir = (tmp_path / "results" / "1" / "adaptation_lines").as_posix()
    assert (
        location_path("auto/pump_river_mouth", "/raw", lines_dir, "1")
        == f"{lines_dir}/pump_river_mouth.geojson"
    )
    assert location_path("site/dike.geojson", "/raw", lines_dir, "1") == str(
        Path("/raw") / "site/dike.geojson"
    )
    assert location_path("site_{basin_id}/dike.geojson", "/raw", lines_dir, "1") == str(
        Path("/raw") / "site_1/dike.geojson"
    )


def test_auto_location_becomes_absolute_and_survives_the_raw_root_join(tmp_path):
    exp = _expand(_strategies(crest=4.0, locations="auto/coastal_protection_weir_PC"))
    lines_dir = tmp_path / "adaptation_lines"
    sdef = resolve_locations(exp.strategy_def_for("wall_1", "plain"), lines_dir, "1")
    resolved = sdef["measures"]["dike"]["locations"]
    assert resolved == f"{lines_dir.as_posix()}/coastal_protection_weir_PC.geojson"
    assert Path("/raw") / resolved == Path(resolved)
    assert sdef["measures"]["dike"]["crest"] == 4.0
    plain = resolve_locations(
        _expand(_strategies(crest=4.0)).strategy_def_for("wall_1", "plain"),
        lines_dir,
        "1",
    )
    assert plain["measures"]["dike"]["locations"] == "site/dike.geojson"
    per_basin = resolve_locations(
        _expand(
            _strategies(crest=4.0, locations="site_{basin_id}/dike.geojson")
        ).strategy_def_for("wall_1", "plain"),
        lines_dir,
        "7",
    )
    assert per_basin["measures"]["dike"]["locations"] == "site_7/dike.geojson"


def test_inlet_resolves_like_locations(tmp_path):
    sdef = {
        "measures": {
            "water_retention": {
                "locations": "{basin_id}/zone.geojson",
                "inlet": "{basin_id}/inlet.geojson",
                "storage_fraction": 1,
            }
        }
    }
    out = resolve_locations(sdef, tmp_path, "7")["measures"]["water_retention"]
    assert out == {
        "locations": "7/zone.geojson",
        "inlet": "7/inlet.geojson",
        "storage_fraction": 1,
    }


def test_unknown_auto_line_fails_at_expansion():
    with pytest.raises(ValueError, match="unknown adaptation line 'moat'"):
        _expand(_strategies(crest=1.0, locations="auto/moat"))


def _with_classes(**classes):
    strategies = _strategies(crest=4.0)
    strategies["wall_fixed"] = {"classes": classes}
    return strategies


def test_class_family_gives_one_strategy_per_class_next_to_the_scales():
    exp = _expand(
        _with_classes(low={"dike": {"crest": 1.0}}, innov={"dike": {"crest": 3.0}})
    )
    assert list(exp.defs) == [
        "wall_05", "wall_1", "pump_05", "pump_1", "wall_fixed_low", "wall_fixed_innov",
    ]  # fmt: skip
    assert exp.defs["wall_fixed_low"] == {
        "family": "wall_fixed",
        "scale": None,
        "class": "low",
        "methods": ("pre", "post"),
        "design_slr_m": None,
        "feasibility_limits_m3s": None,
        "measures": {"dike": {"crest": 1.0}},
    }
    assert exp.defs["wall_05"]["scale"] == 0.5  # scale families unchanged
    assert exp.strategy_def_for("wall_fixed_low", "plain") == {
        "measures": {"dike": {"crest": 1.0}},
        "class": "low",
    }
    assert "class" not in exp.strategy_def_for("wall_05", "plain")


def test_class_design_slr_and_feasibility_limits_are_strategy_options():
    strategies = _with_classes(
        crest03SLR={"design_slr_m": 0.3, "pumps": {"discharge": "mean_discharge"}}
    )
    strategies["wall_fixed"]["feasibility_limits_m3s"] = {"low": 600, "innov": 2400}
    exp = _expand(strategies)
    sdef = exp.defs["wall_fixed_crest03SLR"]
    assert sdef["design_slr_m"] == 0.3
    assert sdef["measures"] == {"pumps": {"discharge": "mean_discharge"}}
    assert exp.strategy_def_for("wall_fixed_crest03SLR", "coast") == {
        "measures": {
            "pumps": {"discharge": {"from_forcing": "mean_discharge", "scale": 1.0}}
        },
        "class": "crest03SLR",
        "feasibility_limits_m3s": {"low": 600, "innov": 2400},
    }


@pytest.mark.parametrize(
    "option, value, match",
    [
        ("design_slr_m", -0.1, "design_slr_m must be a number >= 0"),
        ("design_slr_m", "0.3", "design_slr_m must be a number >= 0"),
        (
            "feasibility_limits_m3s",
            {"low": 1200, "known": 600},
            "increasing discharges",
        ),
        ("feasibility_limits_m3s", {}, "increasing discharges"),
    ],
)
def test_bad_class_options_fail_at_expansion(option, value, match):
    if option == "design_slr_m":
        strategies = _with_classes(low={"design_slr_m": value, "dike": {"crest": 1.0}})
    else:
        strategies = _with_classes(low={"dike": {"crest": 1.0}})
        strategies["wall_fixed"][option] = value
    with pytest.raises(ValueError, match=match):
        _expand(strategies)


@pytest.mark.parametrize(
    ("measures", "same"),
    [
        (
            {
                "coastal_levee": {"elevation": "current_protection", "raise_by": 0.5},
                "pumps": {"discharge": "max_discharge"},
            },
            True,
        ),
        ({"coastal_levee": {"elevation": "max_coastal_water_level"}}, False),
        ({"retreat": {"retreat_fraction": 1.0}}, False),  # picks cells on a flood map
    ],
)
def test_same_design_at_every_slr(measures, same):
    from src.adaptation_strategies import same_design_at_every_slr

    assert same_design_at_every_slr({"measures": measures}) is same


def test_class_with_only_options_and_no_measures_fails():
    with pytest.raises(ValueError, match="classes.low needs a measures mapping"):
        _expand(_with_classes(low={"design_slr_m": 0.3}))


@pytest.mark.parametrize(
    "q, cls",
    [
        (0.0, "low"),
        (599.9, "low"),
        (600.0, "known"),
        (1545.6, "innov"),
        (2400.0, "infeasible"),
    ],
)
def test_feasibility_class_is_the_first_limit_above_the_discharge(q, cls):
    from src.adaptation_strategies import feasibility_class

    assert feasibility_class(q, {"low": 600, "known": 1200, "innov": 2400}) == cls


def test_family_methods_default_to_both_and_can_be_limited():
    strategies = _with_classes(low={"dike": {"crest": 1.0}})
    strategies["wall_fixed"]["methods"] = ["post"]
    exp = _expand(strategies)
    assert exp.defs["wall_fixed_low"]["methods"] == ("post",)
    assert exp.defs["wall_05"]["methods"] == ("pre", "post")


@pytest.mark.parametrize("methods", [[], ["post", "rerun"]])
def test_bad_family_methods_fail_at_expansion(methods):
    strategies = _strategies(crest=4.0)
    strategies["wall"]["methods"] = methods
    with pytest.raises(ValueError, match="wall.methods must be a non-empty subset"):
        _expand(strategies)


def test_class_values_are_absolute_and_derived_keywords_resolve_at_scale_1():
    exp = _expand(
        _with_classes(
            low={"dike": {"crest": 2.5}},
            known={"pumps": {"discharge": "max_discharge", "keep": {"fixed": 3}}},
        )
    )
    assert exp.strategy_def_for("wall_fixed_low", "plain")["measures"]["dike"] == {
        "crest": 2.5
    }
    assert exp.strategy_def_for("wall_fixed_known", "coast")["measures"]["pumps"] == {
        "discharge": {"from_forcing": "max_discharge", "scale": 1.0},
        "keep": 3,
    }


def test_class_value_out_of_range_fails_at_expansion():
    with pytest.raises(ValueError, match=r"crest=12 outside \[0.0, 10.0\]"):
        _expand(_with_classes(low={"dike": {"crest": 12.0}}))


@pytest.mark.parametrize(
    "family, match",
    [
        ({"classes": {}}, "classes is empty"),
        ({"classes": {"low": {}}}, "classes.low needs a measures mapping"),
        (
            {"measures": {"dike": {"crest": 1.0}}, "classes": {"low": {"dike": {}}}},
            "both `measures` and `classes`",
        ),
        ({"classes": {"low": {"moat": {}}}}, "'moat' not defined in measures.yml"),
    ],
)
def test_bad_class_family_fails_at_expansion(family, match):
    strategies = _strategies(crest=4.0)
    strategies["wall_fixed"] = family
    with pytest.raises(ValueError, match=match):
        _expand(strategies)


def test_class_name_clashing_with_a_scale_strategy_fails():
    # scale family wall_fixed_low x scale 1.0 and class family wall_fixed x
    # class low_1 both give wall_fixed_low_1
    with pytest.raises(ValueError, match="'wall_fixed_low_1' generated twice"):
        _expand(
            {
                "scales": [1.0],
                "wall_fixed_low": {"measures": {"dike": {"crest": 4.0}}},
                "wall_fixed": {"classes": {"low_1": {"dike": {"crest": 1.0}}}},
            }
        )
