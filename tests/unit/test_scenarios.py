"""Tests for src.scenarios: SLR-series expansion, design scenarios and target patterns."""

import pytest
from src.scenarios import (
    design_scenario,
    expand_slr_series,
    load_scenarios,
    match_scenarios,
    slr_scenario_name,
    slr_tag,
)

COAST = {"surge_rp_yr": 100, "river_rp_yr": "Mean", "event": "coastal"}


def _series(**over):
    series = {
        "design_slr_m": 0.3,
        "slr_m": [0.5, 1.0],
        "events": {"coast_100": dict(COAST)},
    }
    series.update(over)
    return series


@pytest.mark.parametrize(
    "slr, tag",
    [(0.0, "0"), (0.3, "03"), (0.5, "05"), (0.75, "075"), (1.0, "1"), (1.5, "15")],
)
def test_slr_tag_matches_the_existing_naming(slr, tag):
    assert slr_tag(slr) == tag


def test_slr_scenario_name():
    assert slr_scenario_name("coast_100", 0.3) == "coast_100_03SLR"
    assert slr_scenario_name("mean", 1.0) == "mean_1SLR"


def test_series_generates_every_level_with_the_design_scenario():
    defs = expand_slr_series({"slr_series": _series()})
    assert set(defs) == {"coast_100_03SLR", "coast_100_05SLR", "coast_100_1SLR"}
    assert defs["coast_100_1SLR"] == {
        **COAST,
        "slr_m": 1.0,
        "design_scenario": "coast_100_03SLR",
    }
    assert "design_scenario" not in defs["coast_100_03SLR"]


def test_hand_written_design_level_is_kept_if_it_matches():
    written = {**COAST, "slr_m": 0.3, "note": "hand"}
    defs = expand_slr_series({"coast_100_03SLR": written, "slr_series": _series()})
    assert defs["coast_100_03SLR"] is written


def test_hand_written_scenario_that_differs_from_the_template_raises():
    written = {**COAST, "surge_rp_yr": 500, "slr_m": 0.3}
    with pytest.raises(ValueError, match="different forcing"):
        expand_slr_series({"coast_100_03SLR": written, "slr_series": _series()})


def test_series_without_required_key_raises():
    with pytest.raises(KeyError, match="design_slr_m"):
        expand_slr_series({"slr_series": {"slr_m": [1.0], "events": {}}})


def test_no_series_leaves_the_scenarios_unchanged():
    defs = {"default": {**COAST, "slr_m": 0.3}}
    assert expand_slr_series(defs) == defs


def test_load_scenarios_reads_and_expands(tmp_path):
    path = tmp_path / "scenarios.yml"
    path.write_text(
        "default: {surge_rp_yr: 100, river_rp_yr: Mean, slr_m: 0.3, event: coastal}\n"
        "slr_series:\n  design_slr_m: 0.3\n  slr_m: [0.5]\n"
        "  events:\n    coast_100: {surge_rp_yr: 100, river_rp_yr: Mean, event: coastal}\n"
    )
    assert set(load_scenarios(path)) == {
        "default",
        "coast_100_03SLR",
        "coast_100_05SLR",
    }


def test_design_scenario_defaults_to_itself_and_follows_the_series():
    defs = expand_slr_series({"slr_series": _series()})
    assert design_scenario(defs, "coast_100_03SLR") == "coast_100_03SLR"
    assert design_scenario(defs, "coast_100_1SLR") == "coast_100_03SLR"


def test_design_scenario_must_be_the_same_flood_event():
    defs = {
        "a": {**COAST, "slr_m": 1.0, "design_scenario": "b"},
        "b": {**COAST, "surge_rp_yr": 500, "slr_m": 0.3},
    }
    with pytest.raises(ValueError, match="different flood event"):
        design_scenario(defs, "a")
    with pytest.raises(ValueError, match="not defined"):
        design_scenario({"a": {**COAST, "design_scenario": "x"}}, "a")


def test_match_scenarios_expands_globs_in_order_without_duplicates():
    defs = expand_slr_series({"default": {}, "slr_series": _series()})
    assert match_scenarios(["default", "coast_100_*SLR", "coast_100_1SLR"], defs) == [
        "default",
        "coast_100_03SLR",
        "coast_100_05SLR",
        "coast_100_1SLR",
    ]
    with pytest.raises(ValueError, match="matches no scenario"):
        match_scenarios(["river_*"], defs)


def test_slr_variant_is_the_same_event_at_another_slr():
    from src.scenarios import slr_variant

    defs = expand_slr_series({"slr_series": _series()})
    assert slr_variant(defs, "coast_100_1SLR", 0.3) == "coast_100_03SLR"
    assert slr_variant(defs, "coast_100_03SLR", 0.3) == "coast_100_03SLR"
    with pytest.raises(ValueError, match="'coast_100_2SLR'.*not defined"):
        slr_variant(defs, "coast_100_1SLR", 2.0)
    with pytest.raises(ValueError, match="not an <event>_<tag>SLR scenario"):
        slr_variant({"default": dict(COAST, slr_m=0.3)}, "default", 0.3)
