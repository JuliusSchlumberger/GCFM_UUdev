"""Tests for the river bed below rule 10's surface (src.river_bed)."""

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import LineString
from src.gvf_target import build_node_network
from src.river_bed import (
    estimate_river_bed,
    forward_deviation_summary,
    manning_depth,
    node_widths,
    period_median_discharge,
    values_at_points,
)
from src.river_network import build_downstream_adjacency
from src.water_surface import build_water_surface, surface_table

CRS = "EPSG:32631"
Q = 400.0
N = 0.03
NO_SWORD_NODES = pd.DataFrame(columns=["reach_id", "x", "y", "width"])


def _rivers(width2=150.0) -> gpd.GeoDataFrame:
    return gpd.GeoDataFrame(
        {
            "reach_id": ["1", "2"],
            "rch_id_dn": ["[2]", "[]"],
            "width": [120.0, width2],
            "obstr_type": [0, 0],
        },
        geometry=[
            LineString([(0.0, 0.0), (10000.0, 0.0)]),
            LineString([(10000.0, 0.0), (20000.0, 0.0)]),
        ],
        crs=CRS,
    )


def _surface(level_fn, rivers, water_surface_cfg, sample_nodes=None):
    def samples(lines):
        out = {}
        for r, line in lines.items():
            along = np.arange(0.0, line.length, 30.0)
            x0 = line.coords[0][0]
            out[r] = (along, level_fn(x0 + along))
        return out

    surface, _ = build_water_surface(
        rivers,
        samples,
        water_surface_cfg,
        sea_level_m=0.0,
        sample_nodes=sample_nodes,
        gebco_floor_m=-10.0,
    )
    return surface_table(surface, CRS)


def _run(
    rivers, level_fn, water_surface_cfg, bed_cfg, sample_nodes=None, reach_q_mean=None
):
    return estimate_river_bed(
        rivers,
        {"1": Q, "2": Q},
        _surface(level_fn, rivers, water_surface_cfg, sample_nodes),
        NO_SWORD_NODES,
        sea_level_m=0.0,
        gebco_shallow_m=-2.0,
        manning_n=N,
        surface_cfg=water_surface_cfg,
        cfg=bed_cfg,
        reach_q_mean=reach_q_mean,
    )


def test_reach_without_design_discharge_stops_the_bed(water_surface_cfg, bed_cfg):
    rivers = _rivers()
    with pytest.raises(ValueError, match="carry no design discharge"):
        estimate_river_bed(
            rivers,
            {"1": Q, "2": 0.0},
            _surface(lambda x: 1e-4 * (20000.0 - x), rivers, water_surface_cfg),
            NO_SWORD_NODES,
            sea_level_m=0.0,
            gebco_shallow_m=-2.0,
            manning_n=N,
            surface_cfg=water_surface_cfg,
            cfg=bed_cfg,
        )


def test_mean_discharge_level_lies_below_the_design_level_and_meets_the_sea(
    water_surface_cfg, bed_cfg
):
    rb = _run(
        _rivers(),
        lambda x: 1e-4 * (20000.0 - x),
        water_surface_cfg,
        bed_cfg,
        reach_q_mean={"1": Q / 4, "2": Q / 4},
    )
    river = ~rb.bathymetry
    assert np.all(rb.mean_level_m[river] <= rb.forward_level_m[river] + 1e-9)
    assert np.all(rb.mean_level_m >= rb.bed_m - 1e-9)
    assert np.mean(rb.forward_level_m[river] - rb.mean_level_m[river]) > 0.3
    assert rb.mean_level_m[rb.mouths].tolist() == pytest.approx([0.0])
    assert np.isnan(
        _run(
            _rivers(), lambda x: 1e-4 * (20000.0 - x), water_surface_cfg, bed_cfg
        ).mean_level_m
    ).all()


def test_manning_depth_carries_the_discharge_at_the_slope():
    w, s = 150.0, 1e-4
    h = float(manning_depth(Q, w, N, s))
    r = w * h / (w + 2.0 * h)
    assert w * h * r ** (2 / 3) * np.sqrt(s) / N == pytest.approx(Q, rel=1e-5)


def test_uniform_surface_gives_manning_depth_below_it_and_the_mouth_at_the_sea(
    water_surface_cfg, bed_cfg
):
    s = 1e-4
    # Plain Manning bed: no velocity head, and no mouth-depth cap on this 20 km river.
    cfg = dict(bed_cfg, velocity_head=False, mouth_depth_zone_m=0.0)
    rb = _run(_rivers(), lambda x: s * (20000.0 - x), water_surface_cfg, cfg)
    assert np.median(rb.slope) == pytest.approx(s, rel=0.05)
    assert np.allclose(
        rb.depth_m, manning_depth(Q, rb.width_m, N, rb.depth_slope), rtol=1e-9
    )
    assert np.allclose(rb.bed_m, rb.level_m - rb.depth_m)
    assert rb.level_m[rb.mouths].tolist() == [0.0]
    assert not rb.on_floor.any()


def test_forward_solve_on_the_bed_returns_the_surface_where_the_slope_steepens(
    water_surface_cfg, bed_cfg
):
    def level_fn(x):  # 1e-4 near the sea, 4e-4 upstream of x = 10 km
        return np.where(x < 10000.0, 1.0 + 4e-4 * (10000.0 - x), 1e-4 * (20000.0 - x))

    # The mouth-depth cap would raise the bed over the whole 20 km river.
    cfg = dict(bed_cfg, mouth_depth_zone_m=0.0)
    rb = _run(_rivers(), level_fn, water_surface_cfg, cfg)
    np.testing.assert_allclose(rb.forward_level_m, rb.level_m, atol=0.05)
    fwd = forward_deviation_summary(rb)
    assert -0.5 <= fwd["river_p5_m"] and fwd["river_p95_m"] <= 0.5
    assert abs(fwd["river_median_m"]) < 0.05


def test_velocity_head_term_vanishes_in_uniform_flow(water_surface_cfg, bed_cfg):
    def level_fn(x):
        return 1e-4 * (20000.0 - x)

    off, on = (
        _run(
            _rivers(120.0), level_fn, water_surface_cfg, dict(bed_cfg, velocity_head=v)
        )
        for v in (False, True)
    )
    # The smoothing leaves the surface slope uneven within ~4 km of the upstream end (20 km).
    uniform = (
        (off.dist_to_sea_m > 2000.0) & (off.dist_to_sea_m < 14000.0) & ~off.bathymetry
    )
    assert uniform.sum() >= 10
    np.testing.assert_allclose(on.depth_m[uniform], off.depth_m[uniform], rtol=1e-3)


def test_velocity_head_raises_friction_slope_where_depth_grows_downstream(
    water_surface_cfg, bed_cfg
):
    def level_fn(x):  # 4e-4 upstream of x = 10 km, 1e-4 below: depth grows downstream
        return np.where(x < 10000.0, 1.0 + 4e-4 * (10000.0 - x), 1e-4 * (20000.0 - x))

    from src.gvf_target import main_path_slope

    rivers = _rivers(120.0)
    off, on = (
        _run(rivers, level_fn, water_surface_cfg, dict(bed_cfg, velocity_head=v))
        for v in (False, True)
    )
    growing = (main_path_slope(on.net, on.depth_m, {"1": Q, "2": Q}) < -1e-5) & (
        ~on.bathymetry
    )
    assert growing.sum() >= 5
    # The velocity head is smoothed like the surface, so the term holds over the region, not node by node.
    assert np.mean(on.friction_slope[growing] > off.friction_slope[growing]) > 0.8
    assert on.depth_m[growing].mean() < off.depth_m[growing].mean()
    assert np.all(on.friction_slope >= bed_cfg["slope_floor"])


def test_velocity_head_depth_holds_at_a_short_head_reach(water_surface_cfg, bed_cfg):
    # A 70 m head reach above the test reaches, as at the Ebro inflow: node to
    # node, the velocity-head iteration collapses the depth there.
    head = gpd.GeoDataFrame(
        {"reach_id": ["0"], "rch_id_dn": ["[1]"], "width": [120.0], "obstr_type": [0]},
        geometry=[LineString([(-70.0, 0.0), (0.0, 0.0)])],
        crs=CRS,
    )
    rivers = pd.concat([head, _rivers(120.0)], ignore_index=True)

    def level_fn(x):
        return 1e-4 * (20000.0 - x)

    def run(cfg):
        return estimate_river_bed(
            rivers,
            {"0": Q, "1": Q, "2": Q},
            _surface(level_fn, rivers, water_surface_cfg),
            NO_SWORD_NODES,
            sea_level_m=0.0,
            gebco_shallow_m=-2.0,
            manning_n=N,
            surface_cfg=water_surface_cfg,
            cfg=cfg,
        )

    off, on = (run(dict(bed_cfg, velocity_head=v)) for v in (False, True))
    top = np.argsort(off.dist_to_sea_m)[-3:]
    np.testing.assert_allclose(on.depth_m[top], off.depth_m[top], rtol=0.02)


def test_flat_surface_keeps_its_level_and_the_depth_takes_the_floor(
    water_surface_cfg, bed_cfg
):
    rb = _run(_rivers(), lambda x: np.full_like(x, -0.4), water_surface_cfg, bed_cfg)
    assert np.allclose(rb.level_m, 0.0)  # held at the sea, not lifted by the floor
    assert rb.on_floor.all()
    assert np.allclose(
        rb.depth_m, manning_depth(Q, rb.width_m, N, bed_cfg["slope_floor"]), rtol=1e-9
    )


def test_gebco_bathymetry_kept_and_river_bed_blends_into_it(water_surface_cfg, bed_cfg):
    def sea_beyond_15km(x, y, w):
        x = np.asarray(x)
        return np.where(x > 15000.0, -6.0, np.nan), (x > 15000.0).astype(float)

    rb = _run(
        _rivers(width2=1500.0),
        lambda x: 1e-4 * (20000.0 - x),
        water_surface_cfg,
        bed_cfg,
        sea_beyond_15km,
    )
    assert rb.bathymetry.any()
    assert np.allclose(rb.bed_m[rb.bathymetry], -6.0)
    x = rb.net.node_x
    river_near = ~rb.bathymetry & (x > 15000.0 - bed_cfg["bathymetry_handover_m"])
    unblended = (rb.level_m - rb.depth_m)[river_near]
    lo, hi = np.minimum(unblended, -6.0), np.maximum(unblended, -6.0)
    assert (
        (rb.bed_m[river_near] >= lo - 1e-9) & (rb.bed_m[river_near] <= hi + 1e-9)
    ).all()


def test_node_widths_scaled_to_reach_width_and_smoothed_across_reach_ends(
    water_surface_cfg, bed_cfg
):
    rb = _run(_rivers(), lambda x: 1e-4 * (20000.0 - x), water_surface_cfg, bed_cfg)
    sword = pd.DataFrame(
        {
            "reach_id": ["1", "1", "1"],
            "x": [1000.0, 5000.0, 9000.0],
            "y": [0.0, 0.0, 0.0],
            "width": [60.0, 120.0, 240.0],
        }
    )
    owner = np.asarray(rb.net.owner)
    raw = node_widths(rb.net, {"1": 120.0, "2": 150.0}, sword, smoothing_m=0.0)
    assert raw[owner == "1"].min() == pytest.approx(60.0) and raw[
        owner == "1"
    ].max() == pytest.approx(240.0)
    assert np.allclose(raw[owner == "2"], 150.0)
    smooth = node_widths(rb.net, {"1": 120.0, "2": 150.0}, sword, smoothing_m=4000.0)
    order = np.argsort(rb.net.node_x)
    assert np.max(np.abs(np.diff(smooth[order]))) < np.max(np.abs(np.diff(raw[order])))


def test_forward_check_map_renders_from_the_depth_segments(
    tmp_path, water_surface_cfg, bed_cfg
):
    from shapely.geometry import box
    from src.plots import plot_river_depth_width
    from src.river_bed import depth_segments

    rb = _run(_rivers(), lambda x: np.full_like(x, -0.4), water_surface_cfg, bed_cfg)
    seg = depth_segments(rb, crs=CRS)
    assert np.isfinite(seg["forward_minus_surface_m"]).all()
    land = tmp_path / "land.gpkg"
    gpd.GeoDataFrame(geometry=[box(0, -2000, 20000, -500)], crs=CRS).to_file(land)
    out = tmp_path / "forward_check.png"
    plot_river_depth_width(
        seg,
        str(land),
        box(-500, -3000, 20500, 3000),
        str(out),
        "forward - surface (m)",
        "test",
        value_col="forward_minus_surface_m",
        value_range=(-3.0, 3.0),
        cmap_name="RdBu_r",
    )
    assert out.stat().st_size > 0


def test_values_at_points_follow_the_reach_line_even_when_reversed(network):
    rivers = network({"1": {"xy": [(10000, 0), (0, 0)]}})  # line drawn west, flow west
    net = build_node_network(rivers, build_downstream_adjacency(rivers), 500.0)
    per_node = np.empty(net.n_nodes)
    # chainage from the upstream end
    per_node[net.reach_nodes["1"]] = net.reach_chainage["1"]
    out = values_at_points(
        net, per_node, ["1", "1", "x"], np.array([9000.0, 2500.0, 0.0]), np.zeros(3)
    )
    assert out[0] == pytest.approx(1000.0) and out[1] == pytest.approx(7500.0)
    assert np.isnan(out[2])


def test_period_median_uses_only_days_from_period_start():
    import xarray as xr

    day = np.arange(19000, 20000)  # days since 1970-01-01
    q = np.where(day >= 19539, 300.0, 1000.0)[None, :].repeat(2, axis=0)
    q[1] *= 2.0
    ds = xr.Dataset({"discharge_daily": (("crossing", "day"), q)}, coords={"day": day})
    assert period_median_discharge(ds, "2023-07-01").tolist() == [300.0, 600.0]
    with pytest.raises(ValueError, match="period_start"):
        period_median_discharge(ds, "2030-01-01")


def test_sea_inversion_meets_the_surface_at_the_first_resolved_node(
    water_surface_cfg, bed_cfg
):
    def level_fn(x):  # resolved 4e-4 upstream of 10 km, flat 2e-5 to the sea
        return np.where(x < 10000.0, 0.2 + 4e-4 * (10000.0 - x), 2e-5 * (20000.0 - x))

    # Without the mouth-depth cap, which would overwrite the inverted bed of this 20 km river.
    plain = dict(bed_cfg, mouth_depth_zone_m=0.0)
    cfg = dict(plain, bed_method="manning_sea_inversion")
    rb = _run(_rivers(), level_fn, water_surface_cfg, cfg)
    manning = _run(_rivers(), level_fn, water_surface_cfg, plain)
    assert rb.inverted.any() and not rb.on_floor[rb.inverted].any()
    assert not rb.inverted[rb.slope > cfg["slope_resolved_min"]].any()
    # the zone's depth differs from the floored Manning depth there
    assert not np.allclose(rb.bed_m[rb.inverted], manning.bed_m[rb.inverted])
    first = np.flatnonzero(~rb.inverted & (rb.slope > cfg["slope_resolved_min"]))
    edge = first[np.argmin(rb.dist_to_sea_m[first])]
    assert abs(rb.forward_level_m[edge] - rb.level_m[edge]) < 0.05


def _bifurcation():
    from src.gvf_target import build_node_network

    rivers = gpd.GeoDataFrame(
        {"reach_id": ["1", "2", "3"]},
        geometry=[
            LineString([(0.0, 0.0), (1000.0, 0.0)]),
            LineString([(1000.0, 0.0), (2000.0, 0.0)]),
            LineString([(1000.0, 0.0), (1000.0, 1000.0)]),
        ],
        crs=CRS,
    )
    net = build_node_network(rivers, {"1": ["2", "3"], "2": [], "3": []}, 500.0)
    split = int(net.reach_nodes["1"][-1])
    return net, split, {"1": 100.0, "2": 70.0, "3": 30.0}


def test_junction_node_takes_the_largest_reach_discharge():
    from src.gvf_target import node_discharge

    net, split, reach_q = _bifurcation()
    q = node_discharge(net, reach_q)
    assert q[split] == 100.0
    assert q[int(net.reach_nodes["3"][-1])] == 30.0


def test_junction_bed_lies_between_its_main_path_neighbours():
    from src.river_bed import junction_depth

    net, split, reach_q = _bifurcation()
    level = np.full(net.n_nodes, 10.0)
    depth = np.full(net.n_nodes, 5.0)
    up, main_arm, side_arm = (
        int(net.reach_nodes["1"][-2]),
        int(net.reach_nodes["2"][1]),
        int(net.reach_nodes["3"][1]),
    )
    depth[[up, main_arm, side_arm]] = [6.0, 4.0, 1.0]
    depth[split] = 1.0  # side-arm depth: a hump at the split
    out = junction_depth(net, reach_q, level, depth)
    assert level[split] - out[split] == pytest.approx(0.5 * ((10 - 6.0) + (10 - 4.0)))
    np.testing.assert_array_equal(np.delete(out, split), np.delete(depth, split))


def test_width_smoothing_crosses_a_bifurcation_only_along_the_main_path():
    from src.gvf_target import main_path_edges

    net, split, reach_q = _bifurcation()
    side_first = int(net.reach_nodes["3"][1])
    kept = {(a, b) for a, b, _ in main_path_edges(net, reach_q)}
    assert (split, int(net.reach_nodes["2"][1])) in kept
    assert (split, side_first) not in kept
    sword = pd.DataFrame(columns=["reach_id", "x", "y", "width"])
    width = {"1": 300.0, "2": 300.0, "3": 30.0}
    smooth = node_widths(net, width, sword, 2000.0, 500.0, reach_q=reach_q)
    assert smooth[side_first] == pytest.approx(30.0)


def _mouth_chain():
    """Reach 1 bifurcates into 2 and 3; 2 runs on through 4 to a mouth, 3 is a mouth."""
    from src.gvf_target import build_node_network

    rivers = gpd.GeoDataFrame(
        {"reach_id": ["1", "2", "3", "4"]},
        geometry=[
            LineString([(0.0, 0.0), (1000.0, 0.0)]),
            LineString([(1000.0, 0.0), (2000.0, 0.0)]),
            LineString([(1000.0, 0.0), (1000.0, 1000.0)]),
            LineString([(2000.0, 0.0), (4000.0, 0.0)]),
        ],
        crs=CRS,
    )
    down = {"1": ["2", "3"], "2": ["4"], "3": [], "4": []}
    return build_node_network(rivers, down, 500.0)


def test_terminal_stretch_runs_from_the_last_junction_to_the_mouth():
    from src.river_bed import terminal_stretches

    assert terminal_stretches(_mouth_chain()) == {"3": ["3"], "4": ["2", "4"]}


def test_mouth_depth_never_exceeds_its_upstream_minimum_on_the_stretch():
    from src.river_bed import cap_mouth_depth

    net = _mouth_chain()
    level = np.zeros(net.n_nodes)
    nodes = list(dict.fromkeys(int(i) for r in ("2", "4") for i in net.reach_nodes[r]))
    bed = np.full(net.n_nodes, -10.0)
    bed[nodes] = -np.linspace(8.0, 20.0, len(nodes))  # deepens toward the mouth
    bed[nodes[1]] = -6.0  # a shallow node upstream sets the cap
    out = cap_mouth_depth(net, level, bed, 1e6, 0.0)
    assert np.all(-out[nodes[1:]] <= 6.0 + 1e-9)
    assert out[nodes[0]] == bed[nodes[0]]  # above the shallow node nothing changes
    assert np.all(out[net.reach_nodes["1"]] == bed[net.reach_nodes["1"]])
    assert np.all(cap_mouth_depth(net, level, bed, 1e6, 100.0) == bed)
    assert np.all(cap_mouth_depth(net, level, bed, 0.0, 0.0) == bed)
    # a zone short of the shallow node caps only from the zone's own start
    near = cap_mouth_depth(net, level, bed, 500.0, 0.0)
    assert np.all(near[nodes[:-2]] == bed[nodes[:-2]])
    assert -near[nodes[-1]] <= -bed[nodes[-2]] + 1e-9


def test_mouth_extension_bed_runs_linearly_into_the_sea_bed():
    from src.river_bed import blend_mouth_extensions

    net = _mouth_chain()
    nodes = np.asarray(net.reach_nodes["4"], int)
    chain = np.asarray(net.reach_chainage["4"], float)
    bed = np.full(net.n_nodes, -10.0)
    dem = np.full(net.n_nodes, np.nan)
    dem[nodes[-1]] = -4.0
    out = blend_mouth_extensions(net, bed, dem, {"4": 1000.0}, shallowest_m=-2.0)
    on_ext = chain > chain[-1] - 1000.0
    assert out[nodes[-1]] == -4.0
    assert np.all(np.diff(out[nodes[on_ext]]) > 0)  # shallowing steadily toward the sea
    assert np.all(out[nodes[~on_ext]] == -10.0)
    dem[nodes[-1]] = 1.0  # sea bed above GEBCO's clamp: the clamp
    assert blend_mouth_extensions(net, bed, dem, {"4": 1000.0}, -2.0)[nodes[-1]] == -2.0
