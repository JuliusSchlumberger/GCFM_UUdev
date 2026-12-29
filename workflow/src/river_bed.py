"""River bed below rule 10's water surface: Manning depth at a design discharge and the surface slope.

Entry point: :func:`estimate_river_bed` (rule modelled_depth_estimation, round 0).

Steady 1D energy gives the friction slope from the water-surface slope and the
change of velocity head, also in backwater, so the local depth follows from
Manning at that slope; the surface places the bed.

1. Surface and slope: rule 10's node table (src.water_surface), on the same
   node network: the smoothed FathomDEM level, mouths pinned at
   ``calm_sea_level_m``, and its slope along each node's largest-Q path.
2. Depth: Manning normal depth of a rectangular channel (the section of the
   GVF solver) at ``max(slope, slope_floor)``: normal depth diverges on a flat
   surface, so the floor bounds it there while the surface keeps its own
   slope. With ``velocity_head``, the slope is the friction slope
   S_surface - d(u^2/2g)/dx (:func:`velocity_head_depth`), floored the same
   way. Q is the GloFAS design discharge (mean or bankfull, rule 11) routed
   through the network, W the SWORD node width scaled so each reach's median
   matches the pipeline reach width (manual corrections included), as a
   running median and mean along the network (``width_smoothing_m``) that run
   across reach boundaries. Every node needs Q > 0 (rule 08 drops the arms that
   get none); a node without raises.
3. Bed = surface - h, the depth over the last ``mouth_depth_zone_m`` of each
   terminal stretch (last junction to mouth) held within
   ``mouth_depth_growth_max_m`` of its shallowest depth upstream in that zone, and over a mouth extension (rule 08: a mouth short of the open
   sea run on to it) blended linearly into the sea bed at its end. Wide sea-class water bodies (where the DEM is GEBCO
   bathymetry, not a water surface) keep the DEM bed unless it sits at GEBCO's
   shallow clamp; river beds within ``bathymetry_handover_m`` of such a node
   blend linearly into it.
   With ``bed_method: manning_sea_inversion``, each set of connected nodes
   whose slope is at or below ``slope_resolved_min`` and that reaches the sea
   takes h = c W^b instead: b fitted on the resolved nodes
   (src.gvf_solver.fit_width_depth), c such that the GVF level from the sea
   meets the surface at the resolved nodes next to the set (2 cm).
4. Check: a steady GVF solve on the bed from the surface at the network ends
   (src.gvf_solver.forward_network), at the design discharge, minus the
   surface. With the model grid given, the friction distance is the grid's
   cell path (src.gvf_target.grid_path_chainage), the path the burned channel
   takes in SFINCS, not the reach line. The depth uses the long-smoothed slope and the floor while the
   surface keeps the short smoothing, so the two differ by design: the
   deviation shows where the bed would carry the design discharge above or
   below the smoothed FathomDEM level. Logged for all river nodes and the
   largest-Q paths, and mapped by rule 11.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from shapely.geometry import LineString, Point
from shapely.ops import substring
from src.gvf_solver import fit_width_depth, forward_network, normal_depth
from src.gvf_target import (
    NODE_WATER_BODY,
    GvfNetwork,
    branch_nodes,
    build_node_network,
    grid_path_chainage,
    main_path_edges,
    main_path_neighbours,
    main_path_slope,
    main_reaches,
    node_discharge,
    orient_downstream,
    smooth_on_network,
)
from src.io import require_keys
from src.river_network import build_downstream_adjacency, normalize_reach_id

log = logging.getLogger(__name__)


CFG_KEYS = (
    "design_discharge",
    "slope_floor",
    "width_smoothing_m",
    "bathymetry_handover_m",
    "bathymetry_margin_m",
    "froude_cap",
    "gvf_max_step_m",
    "period_start",
    "bed_method",
    "slope_resolved_min",
    "inversion_width_exponent_fallback",
    "velocity_head",
    "mouth_depth_zone_m",
    "mouth_depth_growth_max_m",
)
BED_METHODS = ("manning", "manning_sea_inversion")
_ROW_CHUNK = 500


@dataclass
class RiverBed:
    """Per-node results on the node network (node order of ``net``)."""

    net: GvfNetwork
    fathom_level_m: np.ndarray
    dist_to_sea_m: np.ndarray
    slope: np.ndarray
    depth_slope: np.ndarray
    width_m: np.ndarray
    q_m3s: np.ndarray
    depth_m: np.ndarray
    level_m: np.ndarray
    bed_m: np.ndarray
    bathymetry: np.ndarray
    mouths: np.ndarray
    main_path: np.ndarray
    forward_level_m: np.ndarray
    mean_level_m: np.ndarray
    sea_level_m: float
    inverted: np.ndarray  # depth from the sea inversion, not Manning
    friction_slope: np.ndarray  # slope the Manning depth is computed at

    @property
    def informative(self) -> np.ndarray:
        """Mark nodes whose FathomDEM level is above the sea (below it shows the geoid, not a level)."""
        return np.isfinite(self.fathom_level_m) & (
            self.fathom_level_m > self.sea_level_m
        )

    @property
    def on_floor(self) -> np.ndarray:
        """Nodes whose depth uses the slope floor, not the surface slope."""
        return (self.depth_slope > self.slope) & ~self.inverted

    def node_table(self) -> pd.DataFrame:
        net = self.net
        return pd.DataFrame(
            {
                "node": np.arange(net.n_nodes),
                "reach_id": np.asarray(net.owner),
                "x": net.node_x,
                "y": net.node_y,
                "dist_to_sea_m": self.dist_to_sea_m,
                "fathom_level_m": self.fathom_level_m,
                "informative": self.informative,
                "slope": self.slope,
                "depth_slope": self.depth_slope,
                "friction_slope": self.friction_slope,
                "on_floor": self.on_floor,
                "inverted": self.inverted,
                "width_m": self.width_m,
                "q_m3s": self.q_m3s,
                "depth_m": self.depth_m,
                "level_m": self.level_m,
                "bed_m": self.bed_m,
                "bathymetry": self.bathymetry,
                "main_path": self.main_path,
                "forward_level_m": self.forward_level_m,
                "mean_level_m": self.mean_level_m,
            }
        )


def _edges(net: GvfNetwork):
    e = [(a, b, d) for a, b, d in net.node_edges() if d > 0]
    return (
        np.array([x[0] for x in e], int),
        np.array([x[1] for x in e], int),
        np.array([x[2] for x in e], float),
    )


def _neighbours(
    graph: csr_matrix, radius_m: float
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Per node, (node ids, network distance) within radius_m, both directions."""
    n = graph.shape[0]
    out = []
    for start in range(0, n, _ROW_CHUNK):
        dist = dijkstra(
            graph,
            directed=False,
            indices=np.arange(start, min(start + _ROW_CHUNK, n)),
            limit=radius_m,
        )
        for row in dist:
            j = np.flatnonzero(np.isfinite(row))
            out.append((j, row[j]))
    return out


def node_widths(
    net,
    reach_width: dict[str, float],
    sword_nodes: pd.DataFrame,
    smoothing_m: float,
    spacing_m: float = 500.0,
    reach_q: dict[str, float] | None = None,
) -> np.ndarray:
    """SWORD node width per node, scaled to the reach width, smoothed along the network.

    sword_nodes: columns reach_id, x, y (model CRS), width. Nodes of a reach
    without SWORD nodes take the reach width. A running median over
    ``smoothing_m`` drops single-node spikes, a running mean over the same
    length (src.gvf_target.smooth_on_network) spreads the steps the per-reach
    scaling leaves at reach boundaries; both run across reach boundaries. With
    ``reach_q``, they cross a bifurcation or confluence only along the largest-Q
    path (src.gvf_target.main_path_edges), so an arm keeps its own width
    instead of taking the main channel's over its first ``smoothing_m / 2``.
    """
    owner = np.asarray(net.owner)
    width = np.array([reach_width.get(o, np.nan) for o in owner], dtype=float)
    sn = sword_nodes[sword_nodes["width"] > 0].copy()
    sn["rid"] = sn["reach_id"].map(normalize_reach_id)
    for r, g in sn.groupby("rid"):
        order = np.array([i for i in net.reach_nodes.get(r, []) if owner[i] == r], int)
        if not order.size:
            continue
        _, idx = cKDTree(np.c_[g["x"], g["y"]]).query(
            np.c_[net.node_x[order], net.node_y[order]]
        )
        scale = (
            reach_width[r] / float(np.median(g["width"]))
            if reach_width.get(r, 0) > 0
            else 1.0
        )
        width[order] = g["width"].to_numpy(float)[idx] * scale
    if smoothing_m <= 0:
        return width
    edges = net.node_edges() if reach_q is None else main_path_edges(net, reach_q)
    a, b, d = (np.array(c) for c in zip(*[e for e in edges if e[2] > 0]))
    n = net.n_nodes
    graph = csr_matrix((np.r_[d, d], (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    median = np.array(
        [np.nanmedian(width[j]) for j, _ in _neighbours(graph, smoothing_m / 2.0)]
    )
    return smooth_on_network(median, edges, smoothing_m, spacing_m)


def junction_depth(
    net: GvfNetwork,
    reach_q: dict[str, float],
    level: np.ndarray,
    depth: np.ndarray,
) -> np.ndarray:
    """Return depth with each branch node's bed the mean of its largest-Q neighbours' beds.

    At a bifurcation or confluence the slope spans the main channel and the
    largest arm and the width is smoothed over all arms; a Manning depth from
    that mix stands metres above or below both neighbours. The mean of the beds
    of the nodes the slope is taken from (src.gvf_target.main_path_neighbours)
    lies between them. Branch nodes at a network end keep their depth.
    """
    best_up, best_dn = main_path_neighbours(net, reach_q)
    bed = level - depth
    out = depth.copy()
    for i in branch_nodes(net):
        if i in best_up and i in best_dn:
            out[i] = level[i] - 0.5 * (bed[best_up[i][1]] + bed[best_dn[i][1]])
    return out


def terminal_stretches(net: GvfNetwork) -> dict[str, list[str]]:
    """Return {mouth reach: reaches from the last junction above it down to it}.

    A mouth reach has no downstream reach; the stretch runs upstream while each
    reach has a single upstream reach that flows into it alone.
    """
    upstream: dict[str, list[str]] = {r: [] for r in net.reach_ids}
    for r in net.reach_ids:
        for d in net.downstream[r]:
            upstream[d].append(r)
    stretches = {}
    for mouth in net.reach_ids:
        if net.downstream[mouth]:
            continue
        chain = [mouth]
        while len(upstream[chain[-1]]) == 1:
            u = upstream[chain[-1]][0]
            if len(net.downstream[u]) != 1 or u in chain:
                break
            chain.append(u)
        stretches[mouth] = chain[::-1]
    return stretches


def cap_mouth_depth(
    net: GvfNetwork,
    level: np.ndarray,
    bed: np.ndarray,
    zone_m: float,
    growth_max_m: float,
) -> np.ndarray:
    """Return bed with the depth near each mouth no more than ``growth_max_m`` above its upstream minimum.

    Manning depth at a floored slope grows where SWORD narrows toward a mouth
    (Mississippi bird's foot: 21 -> 34 m over its last 15 km); a channel
    deepening into the sea's shallows then ends in a bar the GVF and SFINCS
    cannot carry the discharge over. Over the last ``zone_m`` of each terminal
    stretch (:func:`terminal_stretches`), walking downstream, depth =
    min(depth, running minimum from the zone's start + ``growth_max_m``).
    """
    out = bed.copy()
    if zone_m <= 0:
        return out
    for chain in terminal_stretches(net).values():
        nodes = np.array(
            list(dict.fromkeys(int(i) for r in chain for i in net.reach_nodes[r])), int
        )
        step = np.hypot(np.diff(net.node_x[nodes]), np.diff(net.node_y[nodes]))
        to_mouth = np.r_[np.cumsum(step[::-1])[::-1], 0.0]
        zone = nodes[to_mouth <= zone_m]
        depth = level[zone] - out[zone]
        capped = np.minimum(depth, np.minimum.accumulate(depth) + growth_max_m)
        out[zone] = level[zone] - capped
    return out


def blend_mouth_extensions(
    net: GvfNetwork,
    bed: np.ndarray,
    dem: np.ndarray,
    extension_m: dict[str, float],
    shallowest_m: float,
) -> np.ndarray:
    """Return bed running linearly, over each mouth extension, from its start to the sea bed at its end.

    extension_m: per reach, the length rule 08 added to reach the open sea
    (``mouth_extension_m``). The sea bed is the DEM at the last node (GEBCO),
    at most ``shallowest_m`` (GEBCO's shallow clamp), so the channel never ends
    above the sea floor it opens into.
    """
    out = bed.copy()
    for r, ext in extension_m.items():
        if not ext > 0 or r not in net.reach_nodes:
            continue
        nodes = np.asarray(net.reach_nodes[r], int)
        chain = np.asarray(net.reach_chainage[r], float)
        start = chain[-1] - ext
        on_ext = chain > start
        if on_ext.all() or not on_ext.any():
            continue
        i0 = int(np.flatnonzero(~on_ext)[-1])
        sea_bed = dem[nodes[-1]] if np.isfinite(dem[nodes[-1]]) else out[nodes[i0]]
        sea_bed = min(float(sea_bed), shallowest_m)
        frac = (chain[on_ext] - chain[i0]) / (chain[-1] - chain[i0])
        out[nodes[on_ext]] = (1.0 - frac) * out[nodes[i0]] + frac * sea_bed
    return out


def manning_depth(q, w, n_manning: float, s) -> np.ndarray:
    """Normal depth (m) of a rectangular channel, hydraulic radius w h / (w + 2 h)."""
    q, w, s = np.broadcast_arrays(
        np.maximum(np.asarray(q, float), 0.0),
        np.maximum(np.asarray(w, float), 1.0),
        np.asarray(s, float),
    )
    h = [
        normal_depth(a, b, n_manning, c)
        for a, b, c in zip(q.ravel(), w.ravel(), s.ravel())
    ]
    return np.asarray(h, float).reshape(q.shape)


def velocity_head_depth(
    net: GvfNetwork,
    reach_q: dict[str, float],
    width: np.ndarray,
    n_manning: float,
    surface_slope: np.ndarray,
    slope_floor: float,
    froude_cap: float,
    smoothing_m: float,
    spacing_m: float,
    tol_m: float = 1e-3,
    max_iter: int = 30,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Manning depth at the friction slope S_f = S_surface - d(u^2/2g)/dx; return (depth, S_f, iterations).

    Steady 1D energy, d(z + u^2/2g)/dx = -S_f with x downstream, u = Q / (W h)
    in a rectangular channel; at constant width d(u^2/2g)/dx = -Fr^2 dh/dx,
    the term the GVF solver keeps in its (1 - Fr^2) denominator. Fixed-point
    iteration from the Manning depth at the surface slope. The velocity head
    is smoothed over ``smoothing_m`` and differenced along the largest-Q path,
    as rule 10 takes the surface slope, so both terms of S_f span the same
    length; node to node, the iteration diverges on edges shorter than about
    0.3 h Fr^2 / S (Ebro inflow: 66 m edge, depth 4.5 -> 1.5 m). u capped at
    the ``froude_cap`` Froude number, S_f floored at ``slope_floor``.
    """
    q = node_discharge(net, reach_q)
    edges = net.node_edges()
    sf = np.maximum(surface_slope, slope_floor)
    depth = manning_depth(q, width, n_manning, sf)
    w = np.maximum(width, 1.0)
    for k in range(1, max_iter + 1):
        h = np.maximum(depth, 1e-3)
        u = np.minimum(q / (w * h), froude_cap * np.sqrt(9.81 * h))
        head = smooth_on_network(u**2 / (2 * 9.81), edges, smoothing_m, spacing_m)
        sf = np.maximum(
            surface_slope + main_path_slope(net, head, reach_q), slope_floor
        )
        new = manning_depth(q, width, n_manning, sf)
        change = float(np.max(np.abs(new - depth))) if new.size else 0.0
        depth = new
        if change <= tol_m:
            return depth, sf, k
    raise RuntimeError(
        f"velocity-head depth did not converge in {max_iter} iterations (last change {change:.3f} m)"
    )


def surface_on_network(net: GvfNetwork, surface_nodes: pd.DataFrame) -> pd.DataFrame:
    """Return rule 10's node table indexed by node id, checked against ``net``.

    Rule 10 and rule 11 build the network from the same reaches and spacing,
    so node ids match; a mismatch means rule 10 ran on another network.
    """
    t = surface_nodes.drop_duplicates("node_id").set_index("node_id").sort_index()
    if len(t) != net.n_nodes or not np.array_equal(
        t.index.to_numpy(), np.arange(net.n_nodes)
    ):
        raise ValueError(
            f"rule 10's node table has {len(t)} nodes, the network {net.n_nodes}: rerun rule 10"
        )
    off = np.hypot(
        t.geometry.x.to_numpy() - net.node_x, t.geometry.y.to_numpy() - net.node_y
    )
    if off.max() > 1.0:
        raise ValueError(
            f"rule 10's node table is off the network by up to {off.max():.1f} m: rerun rule 10"
        )
    return t


def _sea_zones(
    graph: csr_matrix,
    unresolved: np.ndarray,
    resolved: np.ndarray,
    mouths: np.ndarray,
    bathy: np.ndarray,
):
    """Yield (zone, boundary) masks: unresolved node sets that reach the sea, and the resolved nodes next to them."""
    from scipy.sparse.csgraph import connected_components

    idx = np.flatnonzero(unresolved)
    if not idx.size:
        return
    sub = graph[idx][:, idx]
    _, label = connected_components(sub, directed=False)
    touches_sea = set(mouths.tolist()) | set(
        graph[np.flatnonzero(bathy)].nonzero()[1].tolist()
    )
    for k in np.unique(label):
        members = idx[label == k]
        if not touches_sea & set(members.tolist()):
            continue
        zone = np.zeros(unresolved.size, dtype=bool)
        zone[members] = True
        boundary = np.zeros_like(zone)
        boundary[graph[members].nonzero()[1]] = True
        boundary &= resolved
        if boundary.any():
            yield zone, boundary


def _invert_zone(
    forward,
    bed: np.ndarray,
    level: np.ndarray,
    width: np.ndarray,
    depth: np.ndarray,
    zone: np.ndarray,
    boundary: np.ndarray,
    resolved: np.ndarray,
    b_fallback: float,
    tol_m: float = 0.02,
    max_iter: int = 40,
) -> tuple[np.ndarray, float, float, float]:
    # h = c W^b in the zone; c by bisection in log c until the GVF level from
    # the sea meets the surface at the zone's resolved boundary nodes.
    if resolved.sum() >= 3:
        c0, bexp = fit_width_depth(width[resolved], depth[resolved])
    else:
        bexp = b_fallback
        c0 = float(np.median(depth[zone] / width[zone] ** bexp))

    def trial(c: float) -> tuple[np.ndarray, float]:
        out = bed.copy()
        out[zone] = level[zone] - c * width[zone] ** bexp
        return out, float(np.median(forward(out)[boundary] - level[boundary]))

    lo, hi = np.log(c0 / 50.0), np.log(c0 * 50.0)
    bed_lo, f_lo = trial(np.exp(lo))
    bed_hi, f_hi = trial(np.exp(hi))
    if f_lo <= 0:
        return bed_lo, float(np.exp(lo)), bexp, f_lo
    if f_hi >= 0:
        return bed_hi, float(np.exp(hi)), bexp, f_hi
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        out, f = trial(np.exp(mid))
        if abs(f) <= tol_m:
            break
        lo, hi = (mid, hi) if f > 0 else (lo, mid)
    return out, float(np.exp(mid)), bexp, f


def estimate_river_bed(
    rivers_m: gpd.GeoDataFrame,
    reach_q: dict[str, float],
    surface_nodes: gpd.GeoDataFrame,
    sword_nodes: pd.DataFrame,
    sea_level_m: float,
    gebco_shallow_m: float,
    manning_n: float,
    surface_cfg: dict,
    cfg: dict,
    reach_q_mean: dict[str, float] | None = None,
    grid_def: dict | None = None,
) -> RiverBed:
    """Estimate the river bed on the node network.

    rivers_m: cleaned network in the model CRS with 'reach_id', 'rch_id_dn',
    'width'. surface_nodes: rule 10's node table (src.water_surface). sword_nodes:
    SWORD nodes in the model CRS. gebco_shallow_m: shallowest clamp of the
    GEBCO bathymetry (rule 06). reach_q_mean: the routed mean discharge; its
    steady level on the bed (``mean_level_m``, NaN without it) is the initial
    river level of rules 11 and 12a. grid_def: the model grid (src.grid,
    ``x0``, ``y0``, ``dx``); the GVF then integrates along its cell path,
    otherwise along the reach lines.
    """
    require_keys(cfg, CFG_KEYS, "river_processing.river_depth_modelling.bed")
    downstream = build_downstream_adjacency(rivers_m)
    rivers_o, _ = orient_downstream(rivers_m, downstream)
    spacing = float(surface_cfg["node_spacing_m"])
    net = build_node_network(rivers_o, downstream, spacing)
    t = surface_on_network(net, surface_nodes)
    level = t["level_m"].to_numpy(float)
    slope = t["slope"].to_numpy(float)
    node_class = t["node_class"].to_numpy(object)
    dem = t["dem_m"].to_numpy(float)
    mouths = np.flatnonzero(t["is_mouth"].to_numpy(bool))
    a, b, d = _edges(net)
    n = net.n_nodes

    upstream_graph = csr_matrix((d, (b, a)), shape=(n, n))
    dist_to_sea = dijkstra(upstream_graph, directed=True, indices=mouths, min_only=True)
    if not np.isfinite(dist_to_sea).all():
        ends = sorted(set(range(n)) - set(a.tolist()))
        dist_to_sea = np.where(
            np.isfinite(dist_to_sea),
            dist_to_sea,
            dijkstra(upstream_graph, directed=True, indices=ends, min_only=True),
        )

    floor = float(cfg["slope_floor"])
    depth_slope = np.maximum(slope, floor)
    reach_width = dict(
        zip(
            rivers_o["reach_id"].map(normalize_reach_id),
            pd.to_numeric(rivers_o["width"], errors="coerce").astype(float),
        )
    )
    width = node_widths(
        net,
        reach_width,
        sword_nodes,
        float(cfg["width_smoothing_m"]),
        spacing,
        reach_q={r: float(reach_q.get(r, 0.0)) for r in net.reach_ids},
    )
    q = node_discharge(net, reach_q)
    if cfg["velocity_head"]:
        depth, friction_slope, iterations = velocity_head_depth(
            net,
            {r: float(reach_q.get(r, 0.0)) for r in net.reach_ids},
            width,
            manning_n,
            slope,
            floor,
            float(cfg["froude_cap"]),
            float(
                surface_cfg["single_smoothing_m"]
                if surface_cfg["surface_fit"] == "single"
                else surface_cfg["slope_smoothing_m"]
            ),
            spacing,
        )
        log.info(
            f"River bed: velocity-head term in {iterations} iteration(s); friction / surface slope "
            f"p5/50/95 {np.round(np.percentile(friction_slope / depth_slope, [5, 50, 95]), 3).tolist()}"
        )
    else:
        friction_slope = depth_slope
        depth = manning_depth(q, width, manning_n, depth_slope)
    if not (q > 0).all():
        dry = sorted({net.owner[i] for i in np.flatnonzero(~(q > 0))})
        raise ValueError(
            f"River bed: reach(es) {dry} carry no design discharge; rule 08 drops arms "
            f"that get none (river_processing.minor_arm)"
        )

    bathy = (
        (node_class == NODE_WATER_BODY)
        & np.isfinite(dem)
        & (dem < gebco_shallow_m - float(cfg["bathymetry_margin_m"]))
    )
    handover = float(cfg["bathymetry_handover_m"])
    graph = csr_matrix((np.r_[d, d], (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    if bathy.any():
        dist_b, _pred, src = dijkstra(
            graph,
            directed=False,
            indices=np.flatnonzero(bathy),
            min_only=True,
            return_predecessors=True,
            limit=handover,
        )
        blend = ~bathy & np.isfinite(dist_b) & (src >= 0)
        w_blend = np.clip(dist_b[blend] / handover, 0.0, 1.0)

    def with_bathymetry(bed_river: np.ndarray) -> np.ndarray:
        if not bathy.any():
            return bed_river
        out = np.where(bathy, dem, bed_river)
        out[blend] = (1.0 - w_blend) * dem[src[blend]] + w_blend * bed_river[blend]
        return out

    reach_q_net = {r: float(reach_q.get(r, 0.0)) for r in net.reach_ids}
    main = np.zeros(n, dtype=bool)
    for r in main_reaches(net, reach_q_net):
        main[np.asarray(net.reach_nodes[r])] = True
    ends = {
        int(net.reach_nodes[r][-1]): float(level[net.reach_nodes[r][-1]])
        for r in net.reach_ids
        if not net.downstream[r]
    }
    gvf = {
        "froude_cap": float(cfg["froude_cap"]),
        "max_step_m": float(cfg["gvf_max_step_m"]),
        "chainage": None
        if grid_def is None
        else grid_path_chainage(
            net, float(grid_def["x0"]), float(grid_def["y0"]), float(grid_def["dx"])
        ),
    }
    if grid_def is not None:
        line_m = sum(net.reach_length.values())
        path_m = sum(float(c[-1]) for c in gvf["chainage"].values())
        log.info(
            f"River bed GVF: grid cell path {path_m / 1e3:.1f} km against {line_m / 1e3:.1f} km "
            f"of reach line (x{path_m / line_m:.2f})"
        )

    method = str(cfg["bed_method"])
    if method not in BED_METHODS:
        raise ValueError(
            f"river_depth_modelling.bed.bed_method must be one of {BED_METHODS}, got {method!r}"
        )
    depth = junction_depth(net, reach_q_net, level, depth)
    bed = level - depth
    inverted = np.zeros(n, dtype=bool)
    if method == "manning_sea_inversion":
        resolved = (slope > float(cfg["slope_resolved_min"])) & ~bathy
        for zone, boundary in _sea_zones(
            graph, ~resolved & ~bathy, resolved, mouths, bathy
        ):
            bed, c, bexp, mismatch = _invert_zone(
                lambda bed_river: forward_network(
                    net,
                    with_bathymetry(bed_river),
                    width,
                    reach_q_net,
                    manning_n,
                    ends,
                    **gvf,
                ),
                bed,
                level,
                width,
                depth,
                zone,
                boundary,
                resolved,
                float(cfg["inversion_width_exponent_fallback"]),
            )
            inverted |= zone
            log.info(
                f"River bed sea inversion: {int(zone.sum())} node(s) below {int(boundary.sum())} resolved "
                f"node(s), depth = {c:.3f} * width^{bexp:.2f}, level mismatch at the resolved node(s) "
                f"{mismatch:+.3f} m"
            )
    bed = cap_mouth_depth(
        net,
        level,
        bed,
        float(cfg["mouth_depth_zone_m"]),
        float(cfg["mouth_depth_growth_max_m"]),
    )
    if "mouth_extension_m" in rivers_o.columns:
        bed = blend_mouth_extensions(
            net,
            bed,
            dem,
            dict(
                zip(
                    rivers_o["reach_id"].map(normalize_reach_id),
                    pd.to_numeric(rivers_o["mouth_extension_m"], errors="coerce")
                    .fillna(0.0)
                    .astype(float),
                )
            ),
            gebco_shallow_m,
        )
    bed = with_bathymetry(bed)
    forward = forward_network(net, bed, width, reach_q_net, manning_n, ends, **gvf)
    mean_level = (
        forward_network(
            net,
            bed,
            width,
            {r: float(reach_q_mean.get(r, 0.0)) for r in net.reach_ids},
            manning_n,
            ends,
            **gvf,
        )
        if reach_q_mean is not None
        else np.full(n, np.nan)
    )

    result = RiverBed(
        net=net,
        fathom_level_m=t["level_raw_m"].to_numpy(float),
        dist_to_sea_m=dist_to_sea,
        slope=slope,
        depth_slope=depth_slope,
        width_m=width,
        q_m3s=q,
        depth_m=depth,
        level_m=level,
        bed_m=bed,
        bathymetry=bathy,
        mouths=mouths,
        main_path=main,
        forward_level_m=forward,
        mean_level_m=mean_level,
        sea_level_m=float(sea_level_m),
        inverted=inverted,
        friction_slope=friction_slope,
    )
    _log_summary(result)
    return result


DESIGN_DISCHARGE_VAR = {
    "mean": "mean_discharge_m3s",
    "bankfull": "bankfull_discharge_m3s",
}


def period_median_discharge(river_ds, period_start: str) -> np.ndarray:
    """Return per crossing the median daily discharge from ``period_start`` to the series end.

    river_ds: river_forcing.nc (``discharge_daily`` on ``day``, days since
    1970-01-01). With ``period_start`` the start of the SWOT record, this is
    the discharge the SWOT median surface corresponds to.
    """
    start_day = (pd.Timestamp(period_start) - pd.Timestamp("1970-01-01")).days
    in_period = river_ds["day"].values >= start_day
    if not in_period.any():
        raise ValueError(
            f"period_median: discharge_daily ends before period_start {period_start}"
        )
    q = river_ds["discharge_daily"].values[:, in_period].astype(float)
    return np.nanmedian(q, axis=1)


def estimate_river_bed_from_files(
    rivers: gpd.GeoDataFrame,
    river_forcing_path,
    water_surface_path,
    sword_paths,
    wgs84_bounds: tuple[float, float, float, float],
    crs,
    sea_level_m: float,
    gebco_min_depth_m: float,
    manning_n: float,
    surface_cfg: dict,
    cfg: dict,
    share_override: dict[str, dict[str, float]] | None = None,
    grid_def: dict | None = None,
    *,
    split_width_exponent: float,
) -> tuple[RiverBed, np.ndarray, dict[str, float], np.ndarray]:
    """Run :func:`estimate_river_bed` on a basin's rule 08-10 outputs (rule 11 round 0).

    rivers: rule 08's cleaned network (any CRS). The design discharge
    (``cfg['design_discharge']``: mean or bankfull GloFAS discharge at the seed
    crossings) and the mean discharge are routed through the network as the
    calibration discharge is. Returns the bed, the design discharge per reach of
    ``rivers``, its seeds and the mean discharge per reach.
    """
    import xarray as xr
    from pyproj import Transformer
    from src.river_forcing import seed_discharge_by_reach
    from src.river_network import accumulate_discharge, outflow_crossing_mask
    from src.sword import read_sword_nodes
    from src.water_surface import read_water_surface

    design = str(cfg["design_discharge"])
    if design not in (*DESIGN_DISCHARGE_VAR, "period_median"):
        raise ValueError(
            "river_depth_modelling.bed.design_discharge must be one of "
            f"{sorted(DESIGN_DISCHARGE_VAR) + ['period_median']}, got {design!r}"
        )
    with xr.open_dataset(river_forcing_path, decode_times=False) as rds:
        active = rds["has_glofas"].values.astype(bool) & ~outflow_crossing_mask(
            rds, rivers
        )
        seed_q = seed_discharge_by_reach(
            rds,
            period_median_discharge(rds, str(cfg["period_start"]))[active]
            if design == "period_median"
            else rds[DESIGN_DISCHARGE_VAR[design]].values[active],
            active,
        )
        seed_q_mean = seed_discharge_by_reach(
            rds, rds["mean_discharge_m3s"].values[active], active
        )
    adjacency = build_downstream_adjacency(rivers)
    reach_ids = rivers["reach_id"].map(normalize_reach_id)

    surface_nodes, _structures = read_water_surface(
        water_surface_path
    )  # structures are reported only
    if surface_nodes.crs != crs:
        raise ValueError(
            f"water surface CRS {surface_nodes.crs} differs from the model CRS {crs}"
        )
    sword = read_sword_nodes(sword_paths, wgs84_bounds, rivers["reach_id"])
    sx, sy = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(
        sword["x"].to_numpy(), sword["y"].to_numpy()
    )
    rivers_crs = rivers.to_crs(crs)
    sword_crs = sword.assign(x=sx, y=sy)
    q_design, q_mean = (
        np.asarray(
            accumulate_discharge(
                rivers,
                sq,
                adjacency,
                share_override=share_override,
                width_exponent=split_width_exponent,
            ),
            dtype=float,
        )
        for sq in (seed_q, seed_q_mean)
    )
    bed = estimate_river_bed(
        rivers_crs,
        dict(zip(reach_ids, q_design)),
        surface_nodes,
        sword_crs,
        sea_level_m=sea_level_m,
        gebco_shallow_m=sea_level_m - gebco_min_depth_m,
        manning_n=manning_n,
        surface_cfg=surface_cfg,
        cfg=cfg,
        reach_q_mean=dict(zip(reach_ids, q_mean)),
        grid_def=grid_def,
    )
    return (
        bed,
        np.asarray(q_design, dtype=float),
        seed_q,
        np.asarray(q_mean, dtype=float),
    )


def forward_deviation_summary(rb: RiverBed) -> dict[str, float]:
    """Forward level minus the surface on flowing, non-bathymetry nodes: all, and the largest-Q paths."""
    dev = rb.forward_level_m - rb.level_m
    river = (rb.q_m3s > 0) & ~rb.bathymetry
    out = {}
    for k, m in {"river": river, "main": river & rb.main_path}.items():
        d = dev[m]
        out[f"{k}_nodes"] = float(m.sum())
        for name, q in (("p5", 5), ("median", 50), ("p95", 95)):
            out[f"{k}_{name}_m"] = float(np.percentile(d, q)) if d.size else np.nan
    return out


def _log_summary(rb: RiverBed) -> None:
    fwd = forward_deviation_summary(rb)
    drift = (rb.level_m - rb.fathom_level_m)[rb.informative]
    log.info(
        f"River bed: {rb.net.n_nodes} nodes, {len(rb.mouths)} sea mouth(s); surface slope p5/50/95 "
        f"{np.round(np.percentile(rb.slope, [5, 50, 95]), 7).tolist()}; depth on the slope floor at "
        f"{rb.on_floor.mean():.0%} of nodes; depth p50/95/max "
        f"{np.round([np.median(rb.depth_m), np.percentile(rb.depth_m, 95), rb.depth_m.max()], 2).tolist()} m; "
        f"surface - FathomDEM on {int(rb.informative.sum())} informative node(s) median "
        f"{np.median(drift) if drift.size else np.nan:+.2f} m; {int(rb.bathymetry.sum())} GEBCO bathymetry node(s); "
        f"sea level {rb.sea_level_m:+.2f} m"
    )
    for k, name in (("river", "all river nodes"), ("main", "largest-Q paths")):
        log.info(
            f"River bed forward check (steady GVF on the bed at the design discharge minus the surface), "
            f"{name} ({fwd[f'{k}_nodes']:.0f}): p5/median/p95 {fwd[f'{k}_p5_m']:+.2f}/"
            f"{fwd[f'{k}_median_m']:+.2f}/{fwd[f'{k}_p95_m']:+.2f} m"
        )


def values_at_points(
    net: GvfNetwork, per_node: np.ndarray, reach_ids, x: np.ndarray, y: np.ndarray
) -> np.ndarray:
    """Interpolate a per-node quantity onto points along their own reach (NaN off the network)."""
    out = np.full(len(x), np.nan)
    norm = np.array([normalize_reach_id(r) for r in reach_ids], dtype=object)
    for r in set(norm):
        if r not in net.reach_line:
            continue
        idx = np.flatnonzero(norm == r)
        line = net.reach_line[r]
        ch = np.array([line.project(Point(float(x[i]), float(y[i]))) for i in idx])
        out[idx] = np.interp(
            ch, net.reach_chainage[r], per_node[np.asarray(net.reach_nodes[r])]
        )
    return out


def depth_segments(rb: RiverBed, crs=None) -> gpd.GeoDataFrame:
    """Return reach pieces between consecutive nodes with their depth, width and forward-check deviation."""
    net = rb.net
    depth = rb.level_m - rb.bed_m
    deviation = rb.forward_level_m - rb.level_m
    floor = rb.on_floor
    rows = []
    for r in net.reach_ids:
        line, ch, nodes = (
            net.reach_line[r],
            net.reach_chainage[r],
            np.asarray(net.reach_nodes[r]),
        )
        for k in range(len(ch) - 1):
            piece = substring(line, float(ch[k]), float(ch[k + 1]))
            if not isinstance(piece, LineString) or piece.length == 0:
                continue
            rows.append(
                {
                    "reach_id": r,
                    "depth": float(np.mean(depth[nodes[k : k + 2]])),
                    "width": float(np.mean(rb.width_m[nodes[k : k + 2]])),
                    "forward_minus_surface_m": float(
                        np.mean(deviation[nodes[k : k + 2]])
                    ),
                    "fallback": bool(floor[nodes[k]]),
                    "geometry": piece,
                }
            )
    return gpd.GeoDataFrame(rows, geometry="geometry", crs=crs)
