"""Smoke tests for the network GVF (src.gvf_network) on synthetic inputs."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from src import gvf_network as g


def test_uniform_reach_settles_at_normal_depth():
    # Wide channel, R = depth: q = w h^(5/3) sqrt(s) / n.
    w, n, s, q = 100.0, 0.03, 1e-4, 200.0
    h_n = (q * n / (w * np.sqrt(s))) ** 0.6
    x = np.arange(0.0, 500_001.0, 1000.0)  # backwater decays over ~h / s = 30 km
    zb = -s * x
    eta = g.reach_levels(
        np.diff(x),
        zb,
        np.full(len(x) - 1, w),
        q,
        np.full(len(x) - 1, n),
        zb[-1] + 2 * h_n,
        0.95,
        50.0,
        0.01,
    )
    assert eta[0] - zb[0] == pytest.approx(h_n, rel=1e-3)
    assert np.all(np.diff(eta) <= 1e-9)  # levels fall downstream


def test_chain_resistance_is_the_sum_of_its_faces():
    length, k = np.array([100.0, 200.0, 50.0]), np.array([10.0, 20.0, 5.0])
    r = g.network_resistance(
        4,
        np.array([0, 1, 2]),
        np.array([1, 2, 3]),
        length,
        k,
        np.array([0]),
        np.array([3]),
    )
    assert r == pytest.approx(np.sum(length / k**2), rel=1e-6)


def test_parallel_faces_halve_the_resistance_of_one():
    r = g.network_resistance(
        2,
        np.array([0, 0]),
        np.array([1, 1]),
        np.array([100.0, 100.0]),
        np.array([10.0, 10.0]),
        np.array([0]),
        np.array([1]),
    )
    assert r == pytest.approx(0.25 * 100.0 / 10.0**2, rel=1e-6)


def _net():
    # 1 splits into 2 and 3; nodes 0-1-2 on 1, 2-3 on 2, 2-4 on 3.
    return SimpleNamespace(
        reach_ids=["1", "2", "3"],
        downstream={"1": ["2", "3"], "2": [], "3": []},
        reach_nodes={
            "1": np.array([0, 1, 2]),
            "2": np.array([2, 3]),
            "3": np.array([2, 4]),
        },
        n_nodes=5,
    )


def test_split_routing_reproduces_the_routed_discharge():
    net = _net()
    rq = {"1": 100.0, "2": 70.0, "3": 30.0}
    up, bif, shares, seed = g.topology(net, rq)
    assert bif == {"1": ["2", "3"]}
    assert shares["1"]["2"] == pytest.approx(0.7)
    assert g.accumulate(net, up, shares, seed) == pytest.approx(rq)


def test_bifurcation_without_discharge_is_still_water_not_a_split():
    net = _net()
    rq = {"1": 0.0, "2": 0.0, "3": 0.0}
    up, bif, shares, seed = g.topology(net, rq)
    assert bif == {}
    assert shares["1"] == {"2": 0.0, "3": 0.0}
    assert g.accumulate(net, up, shares, seed) == pytest.approx(rq)


def test_junction_node_keeps_the_widest_burned_width():
    w = g.conveyance_widths(_net(), np.full(5, 50.0), {"1": 120.0, "2": 80.0})
    assert w.tolist() == [120.0, 120.0, 120.0, 80.0, 50.0]


def test_level_stats_counts_the_share_below_the_buffer():
    s = g.level_stats(pd.Series([0.0, -0.1, 0.02, np.nan]), 0.05)
    assert s["n"] == 3
    assert s["share_below_buffer"] == pytest.approx(1 / 3)
    assert s["bias_m"] == pytest.approx(-0.08 / 3)


def _grid(shape, cell_m=10.0):
    from affine import Affine
    from src.protection_weir import GridArrays

    return GridArrays(
        "EPSG:32631",
        np.zeros(shape),
        np.ones(shape, bool),
        cell_m,
        Affine(cell_m, 0, 0, 0, cell_m, 0),
    )


def test_channel_level_reaches_nodes_only_through_water():
    # Two channel strips split by a land column; both nodes sit in the left strip.
    water = np.zeros((5, 12), bool)
    water[2, :5] = True
    water[2, 6:] = True
    bed = np.zeros(water.shape)
    bed[2, 4] = 3.0  # a pixel whose bed stands above the level never gets wet
    net = SimpleNamespace(node_x=np.array([5.0, 35.0]), node_y=np.array([25.0, 25.0]))
    out = g.channel_level_field(
        _grid(water.shape),
        water,
        bed,
        net,
        np.array([2.0, 1.0]),
        np.array([10.0, 10.0]),
    )
    assert out[2, 0] == 2.0 and out[2, 3] == 1.0
    assert np.isnan(out[2, 4]), "bed above the level stays dry"
    assert np.isnan(out[2, 6:]).all(), (
        "a strip no node reaches through water gets no level"
    )
    assert np.isnan(out[~water]).all()


def test_sea_end_level_is_the_inverse_distance_mean_of_the_nearest_points():
    px, py, pl = [0.0, 300.0, 1e5], [0.0, 0.0, 0.0], [3.6, 4.7, 9.0]
    levels = g.idw_levels([0.0, 100.0, 300.0], [0.0, 0.0, 0.0], px, py, pl, 2)
    assert levels[0] == pytest.approx(3.6, abs=0.01) and levels[2] == pytest.approx(
        4.7, abs=0.01
    )
    # 1/100 and 1/200 weights: twice as close, twice the weight
    assert levels[1] == pytest.approx((3.6 / 100 + 4.7 / 200) / (1 / 100 + 1 / 200))
    assert ((levels >= 3.6) & (levels <= 4.7)).all(), "only the 2 nearest points count"
    np.testing.assert_array_equal(
        g.idw_levels([0.0, 280.0], [0.0, 0.0], px, py, pl, 1), [3.6, 4.7]
    )
    with pytest.raises(ValueError, match="no points"):
        g.idw_levels([0.0], [0.0], [], [], [], 2)


def test_coastal_level_lies_between_station_levels():
    mask = np.ones((4, 4), bool)
    out = g.coastal_level_field(
        _grid(mask.shape), mask, [5.0, 35.0, 1e5], [5.0, 35.0, 1e5], [0.4, 0.8, 5.0], 2
    )
    assert abs(out[0, 0] - 0.4) < 0.02 and abs(out[3, 3] - 0.8) < 0.02
    assert ((out >= 0.4) & (out <= 0.8)).all(), "only the 2 nearest stations count"


def _strip_mesh(n_cells_long):
    # Two rows of 50 m cells along x, faces along and across, uniform conveyance.
    xs = 25.0 + 50.0 * np.arange(n_cells_long)
    cx, cy = (
        np.r_[xs, xs],
        np.r_[np.full(n_cells_long, -25.0), np.full(n_cells_long, 25.0)],
    )
    i = np.arange(n_cells_long)
    a = np.r_[i[:-1], i[:-1] + n_cells_long, i]
    b = np.r_[i[1:], i[1:] + n_cells_long, i + n_cells_long]
    mesh = object.__new__(g.MeshConveyance)
    mesh.cx, mesh.cy, mesh.a, mesh.b = cx, cy, a, b
    mesh.size = np.full(len(cx), 50.0)
    mesh.length = np.full(len(a), 50.0)
    mesh.water = None
    mesh.k_face = lambda f, z: np.full(len(f), 400.0)
    return mesh


def _straight_reach(x_end_m):
    from shapely.geometry import LineString

    x = np.arange(0.0, x_end_m + 1.0, 100.0)
    net = SimpleNamespace(
        reach_ids=["r"],
        reach_nodes={"r": np.arange(len(x))},
        reach_line={"r": LineString([(x[0], 0.0), (x[-1], 0.0)])},
        node_x=x,
        node_y=np.zeros(len(x)),
        downstream={"r": []},
    )
    n = len(x)
    level, bed, width = np.full(n, 3.0), np.zeros(n), np.full(n, 100.0)
    args = (level, bed, width, 0.03, {"r": x}, width, set())
    return net, args


def test_reach_past_the_mesh_edge_conveys_like_its_modelled_part():
    mesh = _strip_mesh(20)  # cells up to x = 1000 m
    net_cut, args_cut = _straight_reach(1000.0)
    net_long, args_long = _straight_reach(1500.0)
    f_cut, _, info_cut = mesh.reach_f(net_cut, "r", *args_cut)
    f_long, f_seg, info_long = mesh.reach_f(net_long, "r", *args_long)
    assert info_long["nodes_outside_mesh"] == 5 and "nodes_outside_mesh" not in info_cut
    assert info_long["use"] == info_cut["use"] and info_cut["use"].startswith("network")
    assert f_long == pytest.approx(f_cut)
    assert f_seg is None or len(f_seg) == len(net_long.node_x) - 1


def test_unconverged_passes_raise(monkeypatch):
    levels = iter([np.zeros(3), np.ones(3)] * g.MAX_PASSES)
    monkeypatch.setattr(g, "conveyance_widths", lambda net, width, burned: width)
    monkeypatch.setattr(
        g,
        "solve_pass",
        lambda *a, **k: SimpleNamespace(level_m=next(levels), sweeps=[], reach_q={}),
    )
    with pytest.raises(g.GvfNotConverged, match="not converged"):
        g.gvf_levels(None, None, np.ones(3), {}, 0.03, {}, {}, None, {}, 1.0, 1.0)


def test_converged_passes_return_the_last_pass(monkeypatch):
    levels = iter([np.zeros(3), np.full(3, 0.001)])
    monkeypatch.setattr(g, "conveyance_widths", lambda net, width, burned: width)
    monkeypatch.setattr(
        g,
        "solve_pass",
        lambda *a, **k: SimpleNamespace(level_m=next(levels), sweeps=[], reach_q={}),
    )
    result, passes = g.gvf_levels(
        None, None, np.ones(3), {}, 0.03, {}, {}, None, {}, 1.0, 1.0
    )
    assert len(passes) == 2 and result.level_m[0] == 0.001
