"""Smoke tests for the table helpers in analysis/EF_plot_risk_reduction.py."""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis"))

import EF_plot_risk_reduction as fcr  # noqa: E402


@pytest.fixture(autouse=True)
def all_families(monkeypatch):
    """Test with every family, whichever ones the script currently plots."""
    monkeypatch.setattr(
        fcr, "FAMILIES", ["accommodate_raise", "protect_closed_fixed", "retreat_dest"]
    )


def _write(path, **row):
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row]).to_csv(path, index=False)


@pytest.fixture
def runs(tmp_path):
    """Unadapted runs at 0.1 and 1.0 m; one raise, one retreat, one crest strategy."""
    for tag, base in (("01", 100.0), ("1", 200.0)):
        sc = tmp_path / f"coast_100_{tag}SLR"
        _write(sc / "metrics" / "flood_metrics.csv", urban_exposed_km2=base)
        post = sc / "adaptation" / "post"
        _write(
            post / "accommodate_raise_low" / "flood_metrics.csv",
            strategy="accommodate_raise_low",
            strategy_class="low",
            feasibility_class="low",
            urban_exposed_km2=base / 2,
        )
        _write(
            post / "retreat_dest_known" / "flood_metrics.csv",
            strategy="retreat_dest_known",
            strategy_class="known",
            feasibility_class="known",
            urban_exposed_km2=base / 4,
        )
        _write(
            post / "protect_closed_fixed_crest0SLR" / "flood_metrics.csv",
            strategy="protect_closed_fixed_crest0SLR",
            strategy_class="crest0SLR",
            feasibility_class="innov",
            mean_discharge_m3s=1545.6,
            urban_exposed_km2=base,
        )
        _write(  # a scale strategy sharing a prefix: no class columns, left out
            post / "accommodate_raise_x" / "flood_metrics.csv",
            strategy="accommodate_raise_x",
            urban_exposed_km2=0.0,
        )
    return tmp_path


def test_load_reductions(runs, monkeypatch):
    monkeypatch.setattr(fcr, "SLR_LEVELS", [0.1, 0.5, 1.0])  # 0.5 has no run: skipped
    d = fcr.load_reductions(runs)
    assert sorted(set(d.slr_m)) == [0.1, 1.0]
    assert "accommodate_raise_x" not in set(d.strategy)
    red = d.set_index(["strategy", "slr_m"]).reduction_pct
    assert red["accommodate_raise_low", 0.1] == pytest.approx(50)
    assert red["retreat_dest_known", 1.0] == pytest.approx(75)
    assert red["protect_closed_fixed_crest0SLR", 1.0] == pytest.approx(0)
    assert set(d.group) == {"low", "known", "innov"}


def test_steps_of_a_family_form_one_group(runs, monkeypatch):
    monkeypatch.setattr(fcr, "SLR_LEVELS", [0.1])
    _write(
        runs
        / "coast_100_01SLR/adaptation/post/accommodate_raise_1p5/flood_metrics.csv",
        strategy="accommodate_raise_1p5",
        strategy_class="1p5",
        feasibility_class="1p5",
        urban_exposed_km2=20.0,
    )
    _write(
        runs
        / "coast_100_01SLR/adaptation/post/retreat_dest_delta_25out/flood_metrics.csv",
        strategy="retreat_dest_delta_25out",
        strategy_class="delta_25out",
        feasibility_class="delta_25out",
        urban_exposed_km2=20.0,
    )
    d = fcr.load_reductions(runs).set_index("strategy")
    assert d.group["accommodate_raise_1p5"] == "raise"
    assert d.group["retreat_dest_delta_25out"] == "retreat"
    assert d.group["accommodate_raise_low"] == "low"


def test_modelled_family_read_from_pre_and_grouped_by_pump(runs, monkeypatch):
    monkeypatch.setattr(fcr, "SLR_LEVELS", [0.1])
    monkeypatch.setattr(fcr, "FAMILIES", ["protect_closed_combi"])
    pre = runs / "coast_100_01SLR/adaptation/pre"
    for cls, km2 in (("pump600_0p0", 110.0), ("pumpmax_2p0", 5.0)):
        _write(
            pre / f"protect_closed_combi_{cls}" / "flood_metrics.csv",
            urban_exposed_km2=km2,
        )
    d = fcr.load_reductions(runs).set_index("strategy")
    low, top = "protect_closed_combi_pump600_0p0", "protect_closed_combi_pumpmax_2p0"
    assert d.group.to_dict() == {low: "pump600", top: "pumpmax"}
    assert d.reduction_pct[low] == pytest.approx(-10)  # worse than no action
    assert d.reduction_pct[top] == pytest.approx(95)


def test_infeasible_left_out(runs, monkeypatch):
    for tag in ("01", "1"):
        csv = (
            runs
            / f"coast_100_{tag}SLR"
            / "adaptation"
            / "post"
            / "protect_closed_fixed_crest0SLR"
            / "flood_metrics.csv"
        )
        t = pd.read_csv(csv).assign(feasibility_class="infeasible")
        t.to_csv(csv, index=False)
    d = fcr.load_reductions(runs)
    assert "protect_closed_fixed_crest0SLR" not in set(d.strategy)


def test_x_positions_group_by_class_then_family():
    d = pd.DataFrame(
        dict(
            strategy=[
                "retreat_dest_innov",
                "protect_closed_fixed_crest1SLR",
                "protect_closed_fixed_crest03SLR",
                "protect_closed_fixed_crest0SLR",
                "accommodate_raise_innov",
                "accommodate_raise_low",
            ],
            family=[
                "retreat_dest",
                "protect_closed_fixed",
                "protect_closed_fixed",
                "protect_closed_fixed",
                "accommodate_raise",
                "accommodate_raise",
            ],
            group=["innov", "innov", "innov", "innov", "innov", "low"],
        )
    )
    yml_order = [
        "protect_closed_fixed_crest0SLR",
        "protect_closed_fixed_crest03SLR",
        "protect_closed_fixed_crest1SLR",
    ]  # by name, 03 would sort before 0
    pos, spans = fcr.x_positions(d, order=yml_order)
    order = sorted(pos, key=pos.get)
    assert order == [
        "accommodate_raise_low",
        "accommodate_raise_innov",
        "protect_closed_fixed_crest0SLR",
        "protect_closed_fixed_crest03SLR",
        "protect_closed_fixed_crest1SLR",
        "retreat_dest_innov",
    ]
    assert list(spans) == ["low", "innov"]  # known has no strategies: no group
    assert pos["accommodate_raise_innov"] - pos["accommodate_raise_low"] == 1 + fcr.GAP


def test_dot_offsets_spread_only_equal_dots():
    step = fcr.DOT_STEP
    # 80 / 60 / 45 stand alone; 0.3 and 0 are practically equal and straddle the stem in SLR order
    got = fcr.dot_offsets([80, 60, 45, 0.3, 0])
    assert got == pytest.approx([0, 0, 0, -step / 2, step / 2])
    assert fcr.dot_offsets([100, 100, 100]) == pytest.approx([-step, 0, step])
