"""Smoke tests for the analysis-side profile helpers in analysis/_upstream_profile.py and _basin_inputs.py."""

from _upstream_profile import surface_mismatch
from src.river_profile import mainstem_profile
from synthetic import CHANNEL_DOWNSTREAM as DOWNSTREAM
from synthetic import CHANNEL_MANNING_N as N
from synthetic import CHANNEL_Q_M3S as Q_M3S
from synthetic import channel_node_table as _channel


def test_surface_mismatch_zero_at_design_discharge_and_negative_below_it():
    prof = mainstem_profile(_channel(), DOWNSTREAM, "a")
    sea = float(prof["level_m"].iloc[-1])
    out = surface_mismatch(
        prof, {"Q_mean": 0.3 * Q_M3S, "Q_bf": Q_M3S}, sea, N
    ).set_index("discharge")
    assert out.loc["Q_bf", "max_abs_m"] < 0.01
    assert out.loc["Q_bf", "share_within_tol"] == 1.0
    assert out.loc["Q_mean", "at_forcing_point_m"] < -0.1


def test_split_override_prefers_rule_11s_capped_shares(monkeypatch, tmp_path):
    import json

    import _basin_inputs

    monkeypatch.setattr(_basin_inputs, "site_path", lambda key: tmp_path)
    cfg = {"river_processing": {"split_override": {"9": {"8": 1.0}}}}
    assert _basin_inputs.split_override("1", cfg) == {"9": {"8": 1.0}}
    path = _basin_inputs.basin_paths("1")["split_override"]
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps({"5": {"6": 0.9, "7": 0.1}}))
    assert _basin_inputs.split_override("1", cfg) == {"5": {"6": 0.9, "7": 0.1}}
