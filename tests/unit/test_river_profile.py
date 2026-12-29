"""Smoke tests for src.river_profile: mainstem path and profile, forward levels, walled peak travel time."""

import numpy as np
import pandas as pd
import pytest
from src.gvf_solver import normal_depth
from src.river_profile import (
    G_MS2,
    forward_levels,
    mainstem_path,
    mainstem_profile,
    scaled_discharge,
    walled_travel_time,
)
from synthetic import CHANNEL_DOWNSTREAM as DOWNSTREAM
from synthetic import channel_node_table as _channel

SLOPE, WIDTH_M, Q_M3S, N = 1e-4, 200.0, 500.0, 0.03
SPACING_M, N_NODES = 500.0, 101


def _uniform_channel():
    """Uniform channel at normal depth to the sea at distance 0, upstream first."""
    x = np.arange(N_NODES)[::-1] * SPACING_M
    h_n = normal_depth(Q_M3S, WIDTH_M, N, SLOPE)
    return pd.DataFrame(
        {"dist_from_mouth_m": x, "bed_m": SLOPE * x - h_n, "width_m": WIDTH_M}
    ), h_n


def test_kinematic_time_matches_five_thirds_velocity_at_normal_depth():
    prof, h_n = _uniform_channel()
    t = walled_travel_time(
        prof, np.full(N_NODES, Q_M3S), 0.0, N, forcing_hr=6.0, froude_cap=0.95
    )
    u_n = Q_M3S / (WIDTH_M * h_n)
    length_m = prof["dist_from_mouth_m"].iloc[0]
    assert np.isclose(
        t["t_kinematic_hr"].iloc[-1], length_m / (5.0 / 3.0 * u_n) / 3600.0, rtol=0.02
    )
    assert np.isclose(
        t["t_gravity_hr"].iloc[-1],
        length_m / (u_n + np.sqrt(G_MS2 * h_n)) / 3600.0,
        rtol=0.02,
    )


def test_times_grow_downstream_and_gravity_is_the_fast_bound():
    prof, _ = _uniform_channel()
    t = walled_travel_time(
        prof, np.full(N_NODES, Q_M3S), 0.0, N, forcing_hr=6.0, froude_cap=0.95
    )
    assert t["t_kinematic_hr"].iloc[0] == 0.0
    assert np.all(np.diff(t["t_kinematic_hr"]) > 0)
    assert np.all(t["t_gravity_hr"].iloc[1:] < t["t_kinematic_hr"].iloc[1:])


def test_higher_sea_level_slows_the_kinematic_wave():
    prof, _ = _uniform_channel()
    calm = walled_travel_time(
        prof, np.full(N_NODES, Q_M3S), 0.0, N, forcing_hr=6.0, froude_cap=0.95
    )["t_kinematic_hr"].iloc[-1]
    raised = walled_travel_time(
        prof, np.full(N_NODES, Q_M3S), 3.0, N, forcing_hr=6.0, froude_cap=0.95
    )["t_kinematic_hr"].iloc[-1]
    assert raised > calm


def test_wave_time_takes_gravity_speed_only_where_friction_is_slower_than_the_forcing():
    prof, h_n = _uniform_channel()
    q = np.full(N_NODES, Q_M3S)
    u_n = Q_M3S / (WIDTH_M * h_n)
    r = G_MS2 * N**2 * u_n / h_n ** (4.0 / 3.0)
    for r_t, regime, speed in (
        (0.1, "inertial", "gravity"),
        (1.0, "transition", "kinematic"),
        (10.0, "frictional", "kinematic"),
    ):
        t = walled_travel_time(
            prof, q, 0.0, N, forcing_hr=r_t / r / 3600.0, froude_cap=0.95
        )
        assert set(t["regime"]) == {regime}
        np.testing.assert_allclose(t["friction_rT"], r_t, rtol=0.05)
        np.testing.assert_allclose(t["t_wave_hr"], t[f"t_{speed}_hr"])


def test_froude_cap_is_reported_where_it_holds_the_depth():
    prof, _ = _uniform_channel()
    q = np.full(N_NODES, Q_M3S)
    free = walled_travel_time(prof, q, 0.0, N, forcing_hr=6.0, froude_cap=0.95)
    tight = walled_travel_time(prof, q, 0.0, N, forcing_hr=6.0, froude_cap=1e-3)
    assert tight["froude_capped"].sum() > free["froude_capped"].sum()
    assert (tight["level_m"] >= free["level_m"] - 1e-9).all()


def test_mainstem_path_takes_largest_discharge_and_stops_at_network_end():
    assert mainstem_path(DOWNSTREAM, "a", {"a": 9, "b": 9, "c": 6, "side": 3}) == [
        "a",
        "b",
        "c",
    ]
    assert mainstem_path(DOWNSTREAM, "a", {"a": 9, "b": 9, "c": 3, "side": 6}) == [
        "a",
        "b",
        "side",
    ]


def test_mainstem_path_raises_on_cycle():
    with pytest.raises(ValueError, match="cycle"):
        mainstem_path({"a": ["b"], "b": ["a"]}, "a", {"a": 1, "b": 1})


def test_profile_runs_upstream_first_with_distance_from_mouth():
    prof = mainstem_profile(_channel(), DOWNSTREAM, "a")
    assert prof["reach_id"].iloc[0] == "a" and prof["reach_id"].iloc[-1] == "c"
    assert np.all(np.diff(prof["dist_from_mouth_m"]) < 0)
    np.testing.assert_allclose(prof["dist_from_mouth_m"], prof["dist_to_sea_m"])


def test_profile_follows_network_discharge_through_a_reach_without_nodes():
    # "b" owns no node (its junction nodes belong to its neighbours); the node
    # table alone would send the path down "side", which carries nothing.
    nodes = _channel()
    nodes = nodes.assign(reach_id=nodes["reach_id"].replace({"b": "c", "c": "side"}))
    downstream = {"a": ["b", "side"], "b": ["c"], "c": [], "side": []}
    nodes.loc[nodes["reach_id"] == "side", "q_m3s"] = 0.0
    nodes = pd.concat(
        [nodes, nodes[nodes["reach_id"] == "side"].assign(reach_id="c", q_m3s=Q_M3S)]
    )
    assert mainstem_profile(nodes, downstream, "a")["reach_id"].iloc[-1] == "side"
    prof = mainstem_profile(
        nodes,
        downstream,
        "a",
        reach_q={"a": Q_M3S, "b": Q_M3S, "c": Q_M3S, "side": 0.0},
    )
    assert prof["reach_id"].iloc[-1] == "c"


def test_profile_rejects_reach_without_nodes():
    with pytest.raises(ValueError, match="no nodes"):
        mainstem_profile(_channel(), DOWNSTREAM, "missing")


def test_scaled_discharge_keeps_bifurcation_shares():
    prof = mainstem_profile(_channel(split_at=10_000.0), DOWNSTREAM, "a")
    q = scaled_discharge(prof, 100.0)
    assert q[0] == pytest.approx(100.0)
    assert q[-1] == pytest.approx(60.0)


def test_forward_levels_at_normal_depth_sea_level_reproduce_uniform_flow():
    prof = mainstem_profile(_channel(), DOWNSTREAM, "a")
    eta = forward_levels(
        prof, Q_M3S, sea_level_m=float(prof["level_m"].iloc[-1]), manning_n=N
    )
    np.testing.assert_allclose(eta, prof["level_m"], atol=0.01)


def test_raised_sea_level_perturbation_is_positive_and_decays_upstream():
    prof = mainstem_profile(_channel(), DOWNSTREAM, "a")
    calm = forward_levels(prof, Q_M3S, float(prof["level_m"].iloc[-1]), N)
    surge = forward_levels(prof, Q_M3S, float(prof["level_m"].iloc[-1]) + 1.0, N)
    d = (surge - calm)[::-1]  # mouth first
    assert d[0] == pytest.approx(1.0, abs=1e-6)
    assert np.all(d > -1e-9) and np.all(np.diff(d) < 1e-9)
    assert d[-1] < 0.01
