"""River network graph operations: adjacency, BFS connectivity, flow accumulation, depth."""

from __future__ import annotations

import logging
import re
from collections import deque
from collections.abc import Callable, Hashable, Iterable, Sequence

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.features import geometry_mask
from rasterio.windows import Window
from rasterio.windows import transform as window_transform
from scipy.interpolate import interp1d
from shapely.geometry import LineString, Point
from src.geometry import pick_utm_crs

log = logging.getLogger(__name__)


# Distance (m) from a reach end within which an own anchor makes a borrowed
# junction value redundant (src.river_burn.burn_river_channel).
_BOUNDARY_BLEND_EPS_M = 1.0


def _junction_value(
    reach_data: dict[str, tuple[object, np.ndarray, np.ndarray]],
    up_reach_id: str,
    dn_reach_id: str,
) -> float | None:
    """Mean of the upstream reach's last anchor and the downstream reach's first.

    Used on both sides of the junction so their profiles meet; adopting the
    other side's raw value would only move the step. reach_data maps reach_id
    to (line, along_sorted, value_sorted) of any quantity (river bed in
    src.river_burn.burn_river_channel).
    """
    up_entry = reach_data.get(up_reach_id)
    dn_entry = reach_data.get(dn_reach_id)
    if up_entry is None or dn_entry is None:
        return None
    _, up_along, up_vals = up_entry
    _, dn_along, dn_vals = dn_entry
    if len(up_along) == 0 or len(dn_along) == 0:
        return None
    up_val = float(up_vals[np.argmax(up_along)])
    dn_val = float(dn_vals[np.argmin(dn_along)])
    return (up_val + dn_val) / 2.0


def normalize_reach_id(x: object) -> str | None:
    """Normalize a SWORD reach_id value (int/float/str) to a canonical string, or None if NA.

    None, NaN, pd.NA, NaT and the strings "nan", "none", "<na>", "" (any case) are
    NA. Numeric values and numeric strings become str(int(float(x))), so "1e5" ->
    "100000"; anything else, including "inf", is returned stripped.
    """
    if pd.api.types.is_scalar(x) and pd.isna(x):
        return None
    s = str(x).strip()
    if s.lower() in ("nan", "none", "<na>", ""):
        return None
    try:
        return str(int(float(s)))
    except (ValueError, OverflowError):
        return s


def kahn_order(
    nodes: Sequence[Hashable], successors: Callable[[Hashable], Iterable[Hashable]]
) -> tuple[list, list]:
    """Return (nodes upstream-first, nodes on a directed cycle); cycle nodes end the order.

    FIFO Kahn: ties keep ``nodes`` order and successor order, so the result is
    deterministic. In-degree counts every edge, including repeated ones. A
    successor missing from ``nodes`` raises KeyError.
    """
    indeg = {n: 0 for n in nodes}
    for n in nodes:
        for d in successors(n):
            indeg[d] += 1
    queue = deque(n for n in nodes if indeg[n] == 0)
    order = []
    while queue:
        n = queue.popleft()
        order.append(n)
        for d in successors(n):
            indeg[d] -= 1
            if indeg[d] == 0:
                queue.append(d)
    on_cycle = [n for n in nodes if indeg[n] > 0]
    return order + on_cycle, on_cycle


def _as_linestring(geom):
    """Return a LineString; for a multi-part geometry, its longest part."""

    if hasattr(geom, "geoms"):
        parts = [g for g in geom.geoms if hasattr(g, "coords")]
        if not parts:
            return None
        return max(parts, key=lambda g: g.length)
    return geom


def collect_downstream_main_paths(
    rivers: gpd.GeoDataFrame,
    seed_reach_ids: set[str],
) -> set[str]:
    """Return all reach ids downstream of the seeds (seeds included), all branches."""
    adjacency = build_downstream_adjacency(rivers)

    visited: set[str] = set()
    queue: deque[str] = deque(seed_reach_ids)
    while queue:
        reach_id = queue.popleft()
        if reach_id in visited:
            continue
        visited.add(reach_id)
        for dn_id in adjacency.get(reach_id, []):
            if dn_id not in visited:
                queue.append(dn_id)

    log.info(
        f"collect_downstream_main_paths: {len(visited)} reachable reaches "
        f"from {len(seed_reach_ids)} seeds"
    )
    return visited


def build_downstream_adjacency(
    rivers: gpd.GeoDataFrame,
) -> dict[str, list[str]]:
    """Return {reach_id: downstream reach ids} parsed from 'rch_id_dn'.

    rch_id_dn is a list-repr string per SWORD v17c (e.g. "[id1, id2]"); a
    whitespace-separated string is also accepted. Ids not in `rivers` are
    dropped silently.
    """

    all_ids = {normalize_reach_id(x) for x in rivers["reach_id"]} - {None}
    adjacency: dict[str, list[str]] = {}
    for reach_id_raw, dn_raw in zip(rivers["reach_id"], rivers["rch_id_dn"]):
        reach_id = normalize_reach_id(reach_id_raw)
        if reach_id is None:
            continue
        dn_ids: list[str] = []
        if pd.notna(dn_raw):
            s = str(dn_raw).strip().strip("[]")
            if s:
                for token in re.split(r"[,\s]+", s):
                    normed = normalize_reach_id(token.strip())
                    if normed and normed in all_ids:
                        dn_ids.append(normed)
        adjacency[reach_id] = dn_ids
    return adjacency


def fix_tjunction_tails(
    rivers: gpd.GeoDataFrame,
    reach_id_col: str = "reach_id",
    snap_tolerance_m: float = 0.1,
    endpoint_tolerance_m: float = 2.0,
    max_search_radius_m: float = 500.0,
) -> gpd.GeoDataFrame:
    """Fix T-junctions where downstream reach B starts inside upstream reach A.

    A SWORD artifact: at bifurcations one branch B starts at 98-99% along A,
    leaving an orphan tail (typically 18-111 m) that fragments the merged-line
    connectivity of the network. Per T-junction: trim A at B's
    start and prepend the tail to C, the reach starting nearest A's true end
    (within max_search_radius_m, else the tail is dropped). Run on the raw
    network before filtering, as A, B and C may not all be reachable.

    Args:
        snap_tolerance_m: Max distance (m) for B's start to lie on A.
        endpoint_tolerance_m: Min distance (m) from A's ends for B's start to
            count as mid-reach.
    """
    from shapely.ops import substring as _substring

    metric_crs = pick_utm_crs(rivers) if rivers.crs.is_geographic else rivers.crs
    rivers_m = rivers.to_crs(metric_crs)

    reach_id_to_idx: dict[str, int] = {}
    reach_id_to_geom: dict[str, LineString] = {}
    for idx, row in rivers_m.iterrows():
        reach_id = normalize_reach_id(row.get(reach_id_col))
        if reach_id is None:
            continue
        geom = _as_linestring(row.geometry)
        if geom is not None and geom.length > 0:
            reach_id_to_idx[reach_id] = idx
            reach_id_to_geom[reach_id] = geom

    junctions: list[tuple[str, str, float]] = []  # (rid_a, rid_b, junction_along_m)
    for reach_id_b, geom_b in reach_id_to_geom.items():
        start_b = Point(geom_b.coords[0])
        for reach_id_a, geom_a in reach_id_to_geom.items():
            if reach_id_a == reach_id_b:
                continue
            if start_b.distance(geom_a) > snap_tolerance_m:
                continue
            if start_b.distance(Point(geom_a.coords[-1])) <= endpoint_tolerance_m:
                continue
            if start_b.distance(Point(geom_a.coords[0])) <= endpoint_tolerance_m:
                continue
            junctions.append((reach_id_a, reach_id_b, geom_a.project(start_b)))

    if not junctions:
        log.info("fix_tjunction_tails: no T-junctions found")
        return rivers

    log.info(f"fix_tjunction_tails: {len(junctions)} T-junction(s) found")

    new_geom_m: dict[str, LineString] = {}  # only modified reaches

    for reach_id_a, reach_id_b, junction_along in junctions:
        geom_a = new_geom_m.get(reach_id_a, reach_id_to_geom[reach_id_a])
        true_end_a = Point(geom_a.coords[-1])

        tail = _substring(geom_a, junction_along, geom_a.length)
        trimmed_a = _substring(geom_a, 0.0, junction_along)
        if (
            trimmed_a is None
            or trimmed_a.is_empty
            or trimmed_a.geom_type != "LineString"
        ):
            log.warning(f"fix_tjunction_tails: could not trim A={reach_id_a}; skipping")
            continue
        new_geom_m[reach_id_a] = trimmed_a

        best_reach_id_c, best_dist_c = None, float("inf")
        for reach_id_c, geom_c in reach_id_to_geom.items():
            if reach_id_c in (reach_id_a, reach_id_b):
                continue
            d = true_end_a.distance(Point(geom_c.coords[0]))
            if d < best_dist_c:
                best_dist_c, best_reach_id_c = d, reach_id_c

        if best_reach_id_c is None or best_dist_c > max_search_radius_m:
            log.warning(
                f"fix_tjunction_tails: no reach C found within {max_search_radius_m:.0f}m "
                f"of A={reach_id_a} endpoint (best={best_dist_c:.1f}m) — tail discarded"
            )
            continue

        geom_c = new_geom_m.get(best_reach_id_c, reach_id_to_geom[best_reach_id_c])
        tail_coords = list(tail.coords)
        c_coords = list(geom_c.coords)
        merged = tail_coords + (
            c_coords[1:] if tail_coords[-1] == c_coords[0] else c_coords
        )
        if len(merged) >= 2:
            new_geom_m[best_reach_id_c] = LineString(merged)

        log.info(
            f"  A={reach_id_a} trimmed at {junction_along:.1f}m; "
            f"tail ({tail.length:.1f}m) prepended to C={best_reach_id_c}"
        )

    if not new_geom_m:
        return rivers

    modified_gdf = gpd.GeoDataFrame(
        {"rid": list(new_geom_m.keys()), "geometry": list(new_geom_m.values())},
        crs=metric_crs,
    ).to_crs(rivers.crs)

    out = rivers.copy()
    for _, row in modified_gdf.iterrows():
        idx = reach_id_to_idx.get(row["rid"])
        if idx is not None:
            out.at[idx, "geometry"] = row["geometry"]

    return out


# SWORD v17c distance fields by the reach end they are reported at
# (v17c_variable_reference.md): moving a junction downstream shortens the
# arms at their upstream end and lengthens the parent at its downstream end.
_SWORD_DIST_AT_UPSTREAM_END_TO_OUTLET = (
    "dist_out",
    "hydro_dist_out",
    "dist_out_dijkstra",
    "pathlen_out",
)
_SWORD_DIST_AT_UPSTREAM_END_FROM_HEADWATER = ("hydro_dist_hw",)
_SWORD_DIST_AT_DOWNSTREAM_END_FROM_HEADWATER = ("pathlen_hw",)
_SWORD_NODATA = -9999.0


def _intersection_points(geom) -> list[Point]:
    if geom.is_empty:
        return []
    if hasattr(geom, "geoms"):
        return [p for g in geom.geoms for p in _intersection_points(g)]
    return [Point(c) for c in geom.coords]


def trim_overlapping_bifurcation_arms(
    rivers: gpd.GeoDataFrame,
    junction_tol_m: float = 1.0,
) -> gpd.GeoDataFrame:
    """Move each bifurcation junction to the last point where its arms intersect.

    SWORD arms often run together, or cross, for tens of metres below the
    parent's end. Where two arms intersect other than at the junction (and
    other than where both end, a loop closing), the intersection farthest from
    the junction becomes the parent's new downstream end: the parent is
    extended to it along the widest arm through it, those arms are cut to
    start there, and any other arm starts there too, joining its own line at
    the point nearest to it. reach_length and the SWORD distance fields follow
    the new ends;
    -9999 stays -9999.
    """
    from shapely.ops import substring

    metric_crs = pick_utm_crs(rivers) if rivers.crs.is_geographic else rivers.crs
    rivers_m = rivers.to_crs(metric_crs)
    rid = rivers_m["reach_id"].map(normalize_reach_id)
    idx_of = dict(zip(rid, rivers_m.index))
    geom = {
        r: g
        for r, g in zip(rid, rivers_m.geometry.map(_as_linestring))
        if r is not None and g is not None and g.length > 0
    }
    width = dict(zip(rid, pd.to_numeric(rivers_m["width"], errors="coerce")))
    adjacency = build_downstream_adjacency(rivers)

    out = rivers.copy()
    new_geom: dict[str, LineString] = {}
    deltas: dict[str, dict[str, float]] = {}
    for parent, arms in adjacency.items():
        arms = [a for a in arms if a in geom]
        if parent not in geom or len(arms) < 2:
            continue
        p_line = new_geom.get(parent, geom[parent])
        ends = [Point(p_line.coords[0]), Point(p_line.coords[-1])]
        junction = min(
            ends,
            key=lambda e: sum(e.distance(new_geom.get(a, geom[a])) for a in arms),
        )
        parent_ends_at_last = junction.equals(ends[1])

        away, reversed_arm = {}, {}
        for a in arms:
            line = new_geom.get(a, geom[a])
            rev = Point(line.coords[0]).distance(junction) > Point(
                line.coords[-1]
            ).distance(junction)
            away[a], reversed_arm[a] = (line.reverse() if rev else line), rev

        candidates = []
        for i, a in enumerate(arms):
            for c in arms[i + 1 :]:
                far_ends = (Point(away[a].coords[-1]), Point(away[c].coords[-1]))
                for p in _intersection_points(away[a].intersection(away[c])):
                    if p.distance(junction) <= junction_tol_m:
                        continue
                    if any(p.distance(e) <= junction_tol_m for e in far_ends):
                        continue
                    candidates.append(p)
        if not candidates:
            continue
        new_end = max(candidates, key=lambda p: p.distance(junction))
        passing = [a for a in arms if away[a].distance(new_end) <= junction_tol_m]

        main_arm = max(passing, key=lambda a: np.nan_to_num(width.get(a), nan=-1.0))
        along_main = away[main_arm].project(new_end)
        extension = substring(away[main_arm], 0.0, along_main)
        ext_coords = list(extension.coords)
        p_coords = list(p_line.coords)
        if parent_ends_at_last:
            merged = p_coords + ext_coords[1:]
        else:
            merged = ext_coords[::-1][:-1] + p_coords
        new_geom[parent] = LineString(merged)
        deltas.setdefault(parent, {"length": 0.0, "trim": 0.0, "ext": 0.0})
        deltas[parent]["length"] += extension.length

        for a in arms:
            deltas.setdefault(a, {"length": 0.0, "trim": 0.0, "ext": 0.0})
            deltas[a]["ext"] += extension.length
            if a in passing:
                along = away[a].project(new_end)
                line = substring(away[a], along, away[a].length)
                deltas[a]["trim"] += along
            else:
                along = away[a].project(new_end)
                rest = (
                    list(substring(away[a], along, away[a].length).coords)
                    if along > junction_tol_m
                    else list(away[a].coords)[1:]
                )
                line = LineString([new_end.coords[0], *rest])
                deltas[a]["trim"] += away[a].length - line.length
            new_geom[a] = line.reverse() if reversed_arm[a] else line
        extended = [a for a in arms if a not in passing]
        log.info(
            f"trim_overlapping_bifurcation_arms: {parent} junction moved "
            f"{extension.length:.0f} m along {main_arm}; arms {passing} trimmed"
            + (f", {extended} reconnected to it" if extended else "")
        )

    if not new_geom:
        log.info("trim_overlapping_bifurcation_arms: no overlapping arms found")
        return rivers

    moved = gpd.GeoSeries(
        list(new_geom.values()), index=list(new_geom.keys()), crs=metric_crs
    ).to_crs(rivers.crs)
    for r, g in moved.items():
        out.at[idx_of[r], "geometry"] = g

    def _shift(i, cols, amount):
        for col in cols:
            if col in out.columns and out.at[i, col] != _SWORD_NODATA:
                out.at[i, col] = out.at[i, col] + amount

    for r, d in deltas.items():
        i = idx_of[r]
        change = d["length"] - d["trim"]
        _shift(i, ("reach_length",), change)
        _shift(i, _SWORD_DIST_AT_UPSTREAM_END_TO_OUTLET, -d["trim"])
        _shift(i, _SWORD_DIST_AT_UPSTREAM_END_FROM_HEADWATER, d["ext"])
        _shift(
            i,
            _SWORD_DIST_AT_DOWNSTREAM_END_FROM_HEADWATER,
            d["length"] + d["ext"] - d["trim"],
        )
    return out


def outward_seed_reaches(
    rivers: gpd.GeoDataFrame, seed_ids, adjacency: dict[str, list[str]]
) -> set[str]:
    """Return seed reaches that have in-network upstream reaches (outflow crossings).

    A real inflow seed has no upstream reach in the network; one that does is
    fed by the delta and carries water out (basin 1248635: the Drecht
    crossing, from the Hollandsche IJssel north out of the domain).
    """
    ids = {normalize_reach_id(r) for r in rivers["reach_id"]} - {None}
    has_upstream = {
        d for u, dns in adjacency.items() if u in ids for d in dns if d in ids
    }
    return {normalize_reach_id(s) for s in seed_ids} & has_upstream


def outflow_crossing_mask(river_ds, rivers: gpd.GeoDataFrame) -> np.ndarray:
    """Return a mask over river_forcing.nc crossings whose seed flows out of the network.

    Uses rule 08's 'seed_flows_out'; such discharge must not be injected. All
    False when that column or 'inside_reach_id' is absent.
    """
    n = int(river_ds["has_glofas"].size)
    if "seed_flows_out" not in rivers.columns or "inside_reach_id" not in river_ds:
        return np.zeros(n, dtype=bool)
    flagged = {
        normalize_reach_id(r)
        for r, f in zip(rivers["reach_id"], rivers["seed_flows_out"])
        if bool(f)
    } - {None}
    return np.array(
        [normalize_reach_id(r) in flagged for r in river_ds["inside_reach_id"].values],
        dtype=bool,
    )


def canal_excluded_arms(
    rivers: gpd.GeoDataFrame,
    adjacency: dict[str, list[str]],
    force_exclude=(),
    force_include=(),
    auto: bool = True,
) -> set[str]:
    """Return bifurcation arms that are canals (rule 08 drops them, see reaches_fed_only_through).

    With ``auto``, an arm is excluded when it or any reach on its chain to the
    next junction is a SWORD canal (``lakeflag == 2``) and another arm is not;
    if every arm is a canal the width split is kept. Basin 1248635: the
    Maas-Waal Canal, the Lek -> Amsterdam-Rijnkanaal -> Vecht offtake, the
    Hollandsche IJssel -> Drecht branch.

    Locks (``obstr_type == 2``) are not used: SWORD also marks the weir-lock
    complexes on canalised rivers (Meuse at Grave and Lith, Nederrijn-Lek). An
    unflagged canal (1248635: Amsterdam-Rijnkanaal at Tiel, reach 23261000641)
    needs ``force_exclude``; ``force_exclude``/``force_include`` override the
    automatic choice wherever that reach is an arm.
    """
    ids = {normalize_reach_id(r) for r in rivers["reach_id"]} - {None}
    attrs = rivers.assign(
        _rid=[normalize_reach_id(r) for r in rivers["reach_id"]]
    ).set_index("_rid")
    lakeflag = (
        attrs["lakeflag"]
        if "lakeflag" in attrs.columns
        else pd.Series(0, index=attrs.index)
    )
    down = {u: [d for d in dns if d in ids] for u, dns in adjacency.items() if u in ids}
    n_up: dict[str, int] = {r: 0 for r in ids}
    for dns in down.values():
        for d in dns:
            n_up[d] += 1

    def _is_canal(r: str) -> bool:
        return int(lakeflag.get(r, 0)) == 2

    def _arm_is_canal(arm: str) -> bool:
        node, seen = arm, set()
        while node is not None and node not in seen:
            seen.add(node)
            if _is_canal(node):
                return True
            nxt = down.get(node, [])
            node = nxt[0] if len(nxt) == 1 and n_up.get(nxt[0], 0) == 1 else None
        return False

    forced_in = {normalize_reach_id(r) for r in force_include}
    forced_out = {normalize_reach_id(r) for r in force_exclude}
    excluded: set[str] = set()
    for u, dns in down.items():
        if len(dns) < 2:
            continue
        canal_arms = {a for a in dns if auto and _arm_is_canal(a)} - forced_in
        if canal_arms == set(dns):
            canal_arms = set()
        for arm in dns:
            if arm in forced_out or arm in canal_arms:
                excluded.add(arm)
    excluded |= {r for r in forced_out if r in ids}
    if excluded:
        log.info(f"Canal arms: {sorted(excluded)}")
    return excluded


def reaches_fed_only_through(
    adjacency: dict[str, list[str]], arms: set[str], seeds: set[str]
) -> set[str]:
    """Return the arms and every reach that gets water only through them.

    The walk stops at a reach with another upstream reach and at a seed reach
    (its own inflow).
    """
    up: dict[str, list[str]] = {}
    for u, dns in adjacency.items():
        for d in dns:
            up.setdefault(d, []).append(u)
    dropped: set[str] = set()
    frontier = sorted(arms)
    while frontier:
        r = frontier.pop()
        if r in dropped:
            continue
        if r not in arms and (
            r in seeds or any(u not in dropped for u in up.get(r, []))
        ):
            continue
        dropped.add(r)
        frontier.extend(adjacency.get(r, []))
    return dropped


def minor_arms(
    adjacency: dict[str, list[str]],
    reach_q: dict[str, float],
    max_discharge_m3s: float,
    parent_fraction: float,
) -> set[str]:
    """Return bifurcation arms carrying less than max_discharge_m3s below a large parent.

    A parent is large where max_discharge_m3s is below parent_fraction of its
    discharge; arms of smaller parents are never minor.
    """
    return {
        a
        for p, dns in sorted(adjacency.items())
        if len(dns) > 1
        and p in reach_q
        and max_discharge_m3s < parent_fraction * reach_q[p]
        for a in dns
        if a in reach_q and reach_q[a] < max_discharge_m3s
    }


def _up_down(rivers: gpd.GeoDataFrame) -> tuple[list[str], dict, dict]:
    reach_ids = [normalize_reach_id(r) for r in rivers["reach_id"]]
    ids = set(reach_ids)
    adjacency = build_downstream_adjacency(rivers)
    down = {r: [d for d in adjacency.get(r, []) if d in ids] for r in reach_ids}
    up: dict[str, list[str]] = {r: [] for r in reach_ids}
    for r, dns in down.items():
        for d in dns:
            up[d].append(r)
    return reach_ids, down, up


def network_stretches(rivers: gpd.GeoDataFrame) -> list[list[str]]:
    """Chains of reaches between junctions, network starts and network ends, upstream first.

    Every reach lies in exactly one stretch; a closed loop without a junction raises.
    """
    reach_ids, down, up = _up_down(rivers)
    out = []
    for r in reach_ids:
        if len(up[r]) == 1 and len(down[up[r][0]]) == 1:
            continue  # inside a chain; its head starts it
        c, chain = r, [r]
        while len(down[c]) == 1 and len(up[down[c][0]]) == 1:
            c = down[c][0]
            chain.append(c)
        out.append(chain)
    if sorted(r for ch in out for r in ch) != sorted(reach_ids):
        raise ValueError("network_stretches: a closed loop without a junction")
    return out


def widen_narrow_stretches(
    rivers: gpd.GeoDataFrame, narrow_width_m: float
) -> gpd.GeoDataFrame:
    """Give every stretch holding a reach narrower than narrow_width_m its length-weighted mean width.

    Smooths the per-reach width noise of short narrow reaches inside wider
    channels; the reach's own width is kept in ``width_reach_m``. Lengths are
    measured in the local UTM zone when rivers' CRS is geographic.
    """
    reach_ids = rivers["reach_id"].map(normalize_reach_id)
    width = dict(zip(reach_ids, rivers["width"].astype(float)))
    metric = (
        rivers if rivers.crs.is_projected else rivers.to_crs(rivers.estimate_utm_crs())
    )
    length = dict(zip(reach_ids, metric.geometry.length))
    new = dict(width)
    n_widened = 0
    for chain in network_stretches(rivers):
        if min(width[r] for r in chain) >= narrow_width_m:
            continue
        lengths = np.array([length[r] for r in chain])
        mean_w = float(
            np.sum(lengths * np.array([width[r] for r in chain])) / lengths.sum()
        )
        for r in chain:
            new[r] = mean_w
        n_widened += 1
    out = rivers.copy()
    out["width_reach_m"] = rivers["width"].astype(float)
    out["width"] = reach_ids.map(new).astype(float)
    log.info(
        f"widen_narrow_stretches: {n_widened} stretch(es) with a reach narrower than "
        f"{narrow_width_m:g} m set to their length-weighted width "
        f"({int((out['width'] != out['width_reach_m']).sum())} reach(es) changed)"
    )
    return out


def prune_narrow_branches(
    rivers: gpd.GeoDataFrame, min_width_m: float
) -> tuple[gpd.GeoDataFrame, dict[str, str]]:
    """Drop every stretch holding a reach narrower than min_width_m, then the dead ends.

    A dead end is a reach left without an outflow (and not a network end) or
    without an inflow (and not a seed, ``is_seed``); they go until none is
    left. Raises if a seed reach would go. Returns the kept reaches and
    {dropped reach id: "narrow" | "dead end"}.
    """
    reach_ids, down, up = _up_down(rivers)
    width = dict(zip(reach_ids, rivers["width"].astype(float)))
    stretch_of = {r: tuple(ch) for ch in network_stretches(rivers) for r in ch}
    drop = {r for n in reach_ids if width[n] < min_width_m for r in stretch_of[n]}
    ends = {r for r in reach_ids if not down[r]}
    seeds = {r for r, s in zip(reach_ids, rivers["is_seed"].astype(bool)) if s}
    dead: set[str] = set()
    while True:
        gone = drop | dead
        no_out = {
            r
            for r in reach_ids
            if r not in gone | ends and all(d in gone for d in down[r])
        }
        no_in = {
            r
            for r in reach_ids
            if r not in gone | seeds and all(u in gone for u in up[r])
        }
        if not no_out | no_in:
            break
        dead |= no_out | no_in
    gone = drop | dead
    if seeds & gone:
        raise ValueError(
            f"prune_narrow_branches: seed reach(es) {sorted(seeds & gone)} would be dropped; "
            f"lower river_processing.min_channel_width_m"
        )
    kept = rivers[~rivers["reach_id"].map(normalize_reach_id).isin(gone)].copy()
    reasons = {r: "narrow" for r in drop} | {r: "dead end" for r in dead - drop}
    log.info(
        f"prune_narrow_branches: {len(drop)} reach(es) on stretches narrower than "
        f"{min_width_m:g} m and {len(dead)} dead end(s) dropped; {len(kept)}/{len(rivers)} kept"
    )
    return kept, reasons


def cap_side_arm_shares(
    rivers: gpd.GeoDataFrame,
    depth_by_reach: dict[str, float],
    share_override: dict[str, dict[str, float]],
    width_exponent: float,
    tol_m: float,
) -> tuple[dict[str, dict[str, float]], list[dict]]:
    """Scale down the share of every side arm deeper than the reach it splits from.

    At a bifurcation the widest arm with a share is the main arm. A side arm's
    depth is the largest depth along its stretch down to the next junction;
    where it exceeds the parent's by more than tol_m, its share is multiplied by
    (h_parent / h_arm)**(5/3) (Manning: h ~ Q**0.6 at fixed width and slope)
    and the main arm takes the rest. Shares start from share_override, else from
    width**width_exponent, as accumulate_discharge routes them.
    Returns the updated override and one record per capped arm.
    """
    reach_ids, down, _up = _up_down(rivers)
    width = dict(zip(reach_ids, rivers["width"].astype(float)))
    stretch = {ch[0]: ch for ch in network_stretches(rivers)}

    def manning_depth(r: str) -> float:
        return float(depth_by_reach.get(r, np.nan))

    override = {p: dict(v) for p, v in share_override.items()}
    capped = []
    for p in reach_ids:
        arms = down[p]
        h_parent = manning_depth(p)
        if len(arms) < 2 or not np.isfinite(h_parent):
            continue
        if p in override:
            shares = {normalize_reach_id(a): float(v) for a, v in override[p].items()}
        else:
            weight = {a: width[a] ** width_exponent for a in arms}
            total = sum(weight.values())
            shares = {a: w / total for a, w in weight.items()}
        main_arm = max(arms, key=lambda a: (shares.get(a, 0.0) > 0, width[a]))
        changed = False
        for a in arms:
            if a == main_arm or shares.get(a, 0.0) <= 0:
                continue
            h_arm = max(
                (manning_depth(r) for r in stretch[a]),
                key=lambda h: h if np.isfinite(h) else -np.inf,
            )
            if np.isfinite(h_arm) and h_arm > h_parent + tol_m:
                capped.append(
                    {
                        "parent": p,
                        "arm": a,
                        "h_parent_m": round(float(h_parent), 2),
                        "h_arm_m": round(float(h_arm), 2),
                        "share": round(shares[a], 3),
                    }
                )
                shares[a] *= (h_parent / h_arm) ** (5 / 3)
                changed = True
        if changed:
            shares[main_arm] = 1.0 - sum(v for a, v in shares.items() if a != main_arm)
            override[p] = shares
    return override, capped


def accumulate_discharge(
    rivers: gpd.GeoDataFrame,
    seed_q: dict[str, float],
    adjacency: dict[str, list[str]],
    share_override: dict[str, dict[str, float]] | None = None,
    *,
    width_exponent: float,
) -> np.ndarray:
    """Return accumulated discharge (m3 s-1) per reach, width-split at bifurcations.

    One pass in topological order: summed at confluences, split by
    ``width ** width_exponent`` at bifurcations (equally if widths sum to zero). A seed adds its boundary
    discharge once on top of any in-network inflow. Width must be valid (run
    after remove_reaches_with_missing_width/normalize_channel_widths).
    Reaches on a directed cycle are logged and processed last, with only the
    inflow from outside the cycle. 0.0 for reaches not downstream of any seed.

    share_override: {bifurcating reach: {arm: share}} replaces the width shares
    there; it must name every arm, with shares summing to 1. Entries for
    reaches outside this network are skipped.
    """
    reach_ids = [normalize_reach_id(r) for r in rivers["reach_id"]]
    if len(reach_ids) == 0:
        log.warning(
            "accumulate_discharge: river network is empty; returning zero-length array"
        )
        return np.zeros(0)
    split_weight = rivers["width"].to_numpy(dtype=float) ** float(width_exponent)
    reach_to_idx = {r: i for i, r in enumerate(reach_ids) if r is not None}

    down: dict[int, list[int]] = {
        i: [reach_to_idx[d] for d in adjacency.get(reach_id, []) if d in reach_to_idx]
        for i, reach_id in enumerate(reach_ids)
    }
    override = _validated_share_override(share_override or {}, reach_to_idx, down)
    n_up = np.zeros(len(reach_ids), dtype=int)
    for dns in down.values():
        for d in dns:
            n_up[d] += 1

    q = np.zeros(len(reach_ids))
    for reach_id, val in seed_q.items():
        reach_id = normalize_reach_id(reach_id)
        if reach_id in reach_to_idx:
            q[reach_to_idx[reach_id]] += float(val)
    seeds_with_inflow = [
        reach_id
        for reach_id in seed_q
        if normalize_reach_id(reach_id) in reach_to_idx
        and n_up[reach_to_idx[normalize_reach_id(reach_id)]] > 0
    ]

    # A reach passes discharge on only once all upstream reaches have delivered.
    order, on_cycle = kahn_order(range(len(reach_ids)), down.__getitem__)
    if on_cycle:
        log.warning(
            f"accumulate_discharge: {len(on_cycle)} reach(es) on a directed cycle "
            f"(e.g. {[reach_ids[i] for i in on_cycle[:5]]}) -- processed last, with only "
            "the inflow from outside the cycle"
        )

    inflow = np.zeros(len(reach_ids))
    for i in order:
        dns = down[i]
        if not dns or q[i] <= 0:
            continue
        w_dn = split_weight[dns]
        total_w = w_dn.sum()
        shares = w_dn / total_w if total_w > 0 else np.full(len(dns), 1.0 / len(dns))
        if i in override:
            shares = override[i]
        for d, share in zip(dns, shares):
            q[d] += q[i] * share
            inflow[d] += q[i] * share

    for reach_id in seeds_with_inflow:
        idx = reach_to_idx[normalize_reach_id(reach_id)]
        log.warning(
            f"accumulate_discharge: seed reach {reach_id} also has upstream reaches in the "
            f"network -- its own boundary discharge {float(seed_q[reach_id]):.1f} m3/s is added "
            f"to {inflow[idx]:.1f} m3/s of in-network inflow (total {q[idx]:.1f} m3/s); "
            "check that the forcing at that crossing does not already include that flow"
        )
    log.info(
        f"Flow accumulation: {int((q > 0).sum())}/{len(reach_ids)} reach(es) with Q > 0, "
        f"{len([r for r in seed_q if normalize_reach_id(r) in reach_to_idx])} seed reach(es), "
        f"max Q = {q.max():.2f} m3 s-1"
    )
    return q


def _validated_share_override(
    share_override: dict[str, dict[str, float]],
    reach_to_idx: dict[str, int],
    down: dict[int, list[int]],
) -> dict[int, np.ndarray]:
    out = {}
    idx_to_reach = {i: r for r, i in reach_to_idx.items()}
    for parent, arm_shares in share_override.items():
        parent = normalize_reach_id(parent)
        if parent not in reach_to_idx:
            continue  # the override list covers every basin
        dns = down[reach_to_idx[parent]]
        arms = {normalize_reach_id(a): float(s) for a, s in arm_shares.items()}
        if len(dns) < 2 or set(arms) != {idx_to_reach[d] for d in dns}:
            raise ValueError(
                f"share_override: reach {parent} has downstream arms "
                f"{sorted(idx_to_reach[d] for d in dns)}, override names {sorted(arms)}"
            )
        shares = np.array([arms[idx_to_reach[d]] for d in dns])
        if (shares < 0).any() or not np.isclose(shares.sum(), 1.0, atol=1e-6):
            raise ValueError(
                f"share_override: shares at reach {parent} must be >= 0 and sum to 1, got {arms}"
            )
        out[reach_to_idx[parent]] = shares
    return out


def identify_delta_outflow_points(
    rivers: gpd.GeoDataFrame,
    delta_polygon,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """Flag reaches leaving the network across the delta outline as outflow points.

    A reach qualifies if it crosses the delta polygon's outline (not interior:
    that would flag nearly every delta reach) and is not a seed, a mouth or a
    bifurcation. It stays in the network, flagged 'is_delta_outflow'; its
    outline intersection points (one row per crossing, CRS of ``rivers``) are
    returned for an SFINCS river exit boundary (src.river_exit). Run after 'is_seed' is
    set. delta_polygon may be a geometry or GeoDataFrame in any CRS.

    Returns:
        (rivers with 'is_delta_outflow', outflow_points with 'reach_id').
    """
    if hasattr(delta_polygon, "crs"):
        if delta_polygon.crs is not None and delta_polygon.crs != rivers.crs:
            delta_polygon = delta_polygon.to_crs(rivers.crs)
        delta_geom = delta_polygon.geometry.union_all()
    else:
        delta_geom = delta_polygon
    delta_outline = delta_geom.boundary

    downstream_adj = build_downstream_adjacency(rivers)
    mouth_ids = {reach_id for reach_id, dns in downstream_adj.items() if not dns}

    rivers = rivers.copy()
    reach_ids = rivers["reach_id"].apply(normalize_reach_id)
    is_seed = (
        rivers["is_seed"].fillna(False).astype(bool)
        if "is_seed" in rivers.columns
        else False
    )
    crosses_outline = rivers.geometry.intersects(delta_outline)

    is_bifurcation = reach_ids.map(
        lambda reach_id: len(downstream_adj.get(reach_id, [])) > 1
    )
    qualifying_mask = (
        crosses_outline.to_numpy()
        & ~np.asarray(is_seed)
        & ~reach_ids.isin(mouth_ids)
        & ~is_bifurcation.to_numpy()
    )
    rivers["is_delta_outflow"] = qualifying_mask

    empty_points = gpd.GeoDataFrame(
        {"reach_id": pd.Series(dtype=str)}, geometry=[], crs=rivers.crs
    )
    if not qualifying_mask.any():
        log.info("identify_delta_outflow_points: no qualifying reach(es) found")
        return rivers, empty_points

    records = []
    for reach_id, geom in zip(
        reach_ids[qualifying_mask], rivers.geometry[qualifying_mask]
    ):
        crossing = geom.intersection(delta_outline)
        points = list(crossing.geoms) if hasattr(crossing, "geoms") else [crossing]
        for pt in points:
            if pt.is_empty:
                continue
            # A tangential intersection can be a LineString: use its centroid.
            pt = pt if isinstance(pt, Point) else pt.centroid
            records.append({"reach_id": reach_id, "geometry": pt})

    outflow_points = gpd.GeoDataFrame(records, crs=rivers.crs)
    log.info(
        f"identify_delta_outflow_points: {int(qualifying_mask.sum())} reach(es) "
        f"flagged 'is_delta_outflow' (cross delta outline, not seed, not "
        f"mouth, not a bifurcation) -> {len(outflow_points)} outflow point(s)"
    )
    return rivers, outflow_points


def remove_reaches_with_missing_width(
    rivers: gpd.GeoDataFrame,
    nodata_value: float = -9999.0,
) -> gpd.GeoDataFrame:
    """Fill or remove SWORD reaches with missing (nodata_value) 'width'/'max_width'.

    Run before fix_width_max_width_order (normalize_channel_widths), whose swap
    would otherwise move the sentinel into 'width'. One value missing: both
    columns take the other. Both missing: the reach is removed with its
    unbranched chain down to the next confluence and up to the next
    bifurcation, as a missing width usually marks a wider data gap (e.g.
    obscured imagery).
    """
    rivers = rivers.copy()
    width_m = rivers["width"].to_numpy(dtype=float)
    max_width = rivers["max_width"].to_numpy(dtype=float)
    width_missing = np.isclose(width_m, nodata_value)
    max_width_missing = np.isclose(max_width, nodata_value)

    only_width_missing = width_missing & ~max_width_missing
    only_max_missing = ~width_missing & max_width_missing
    rivers.loc[only_width_missing, "width"] = rivers.loc[
        only_width_missing, "max_width"
    ]
    rivers.loc[only_max_missing, "max_width"] = rivers.loc[only_max_missing, "width"]
    if only_width_missing.any() or only_max_missing.any():
        log.info(
            f"remove_reaches_with_missing_width: filled {int(only_width_missing.sum())} "
            f"width={nodata_value:g} and {int(only_max_missing.sum())} "
            f"max_width={nodata_value:g} reach(es) from the other (valid) column"
        )

    both_missing = width_missing & max_width_missing
    bad_ids = {
        normalize_reach_id(reach_id)
        for reach_id in rivers.loc[both_missing, "reach_id"]
        if normalize_reach_id(reach_id) is not None
    }
    if not bad_ids:
        return rivers

    downstream_adj = build_downstream_adjacency(rivers)
    upstream_adj: dict[str, list[str]] = {reach_id: [] for reach_id in downstream_adj}
    for reach_id, dns in downstream_adj.items():
        for dn in dns:
            upstream_adj.setdefault(dn, []).append(reach_id)

    to_remove: set[str] = set()
    for reach_id in bad_ids:
        to_remove.add(reach_id)
        cur = reach_id
        while len(downstream_adj.get(cur, [])) == 1:
            nxt = downstream_adj[cur][0]
            if len(upstream_adj.get(nxt, [])) != 1 or nxt in to_remove:
                break
            to_remove.add(nxt)
            cur = nxt
        cur = reach_id
        while len(upstream_adj.get(cur, [])) == 1:
            prev = upstream_adj[cur][0]
            if len(downstream_adj.get(prev, [])) != 1 or prev in to_remove:
                break
            to_remove.add(prev)
            cur = prev

    rivers = rivers[
        ~rivers["reach_id"].apply(normalize_reach_id).isin(to_remove)
    ].copy()
    log.warning(
        f"remove_reaches_with_missing_width: removed {len(to_remove)} reach(es) with no "
        f"width/max_width data at all ({len(bad_ids)} directly affected, "
        f"{len(to_remove) - len(bad_ids)} more in the same unbranched chain)"
    )
    return rivers


def enforce_mouth_width_monotonic(
    rivers: gpd.GeoDataFrame,
    width_column: str = "width",
) -> gpd.GeoDataFrame:
    """Raise each mouth's width to its widest upstream neighbour's where narrower.

    A narrower mouth is treated as a SWORD artifact (e.g. obscured by tidal
    flats). Mouths have no in-network downstream neighbour (as in
    analysis/check_upstream_boundary.py). 'max_width' is raised too if it would
    fall below the new width.
    """
    downstream_adj = build_downstream_adjacency(rivers)
    upstream_adj: dict[str, list[str]] = {reach_id: [] for reach_id in downstream_adj}
    for reach_id, dns in downstream_adj.items():
        for dn in dns:
            upstream_adj.setdefault(dn, []).append(reach_id)

    rivers = rivers.copy()
    reach_ids = rivers["reach_id"].apply(normalize_reach_id)
    width_by_reach_id = dict(zip(reach_ids, rivers[width_column]))

    mouth_ids = [reach_id for reach_id, dns in downstream_adj.items() if not dns]
    n_raised = 0
    for reach_id in mouth_ids:
        ups = upstream_adj.get(reach_id, [])
        upstream_width = max(
            (
                width_by_reach_id[u]
                for u in ups
                if u in width_by_reach_id and pd.notna(width_by_reach_id[u])
            ),
            default=None,
        )
        if upstream_width is None:
            continue
        mouth_mask = reach_ids == reach_id
        mouth_width = rivers.loc[mouth_mask, width_column].iloc[0]
        if pd.notna(mouth_width) and mouth_width < upstream_width:
            rivers.loc[mouth_mask, width_column] = upstream_width
            if "max_width" in rivers.columns:
                mw = rivers.loc[mouth_mask, "max_width"].iloc[0]
                if pd.isna(mw) or mw < upstream_width:
                    rivers.loc[mouth_mask, "max_width"] = upstream_width
            n_raised += 1

    if n_raised:
        log.info(
            f"enforce_mouth_width_monotonic: raised width for {n_raised} mouth "
            f"reach(es) to match their (wider) upstream neighbour"
        )
    return rivers


# SWORD v17c 'max_width' fill value, not a measurement: 2,343 reaches carry
# exactly 30 m (off SWORD's ~42 m width lattice), 2,164 with a real 'width'
# far above it (Waal: 389 m); swapping would make 30 m the channel width.
MAX_WIDTH_FILL_M = 30.0


def fix_width_max_width_order(
    rivers: gpd.GeoDataFrame, max_width_fill_m: float | None = MAX_WIDTH_FILL_M
) -> gpd.GeoDataFrame:
    """Swap 'width' (mean) and 'max_width' wherever max_width < width.

    A max_width equal to ``max_width_fill_m`` (SWORD's 30 m fill) never
    triggers the swap; ``None`` disables that check. NaN rows are unchanged.
    Adds 'width_source': "sword_width", "sword_max_width" (swapped in) or
    "sword_width, max_width fill ignored".
    """
    rivers = rivers.copy()
    if "width_source" not in rivers.columns:
        rivers["width_source"] = "sword_width"
    is_fill = (
        np.isclose(rivers["max_width"].astype(float), float(max_width_fill_m))
        if max_width_fill_m is not None
        else np.zeros(len(rivers), dtype=bool)
    )
    inverted = rivers["max_width"] < rivers["width"]
    fill_ignored = inverted & is_fill
    invalid = inverted & ~is_fill
    if fill_ignored.any():
        rivers.loc[fill_ignored, "width_source"] = "sword_width, max_width fill ignored"
        log.warning(
            f"max_width == {max_width_fill_m:g} m (SWORD fill value) below width on "
            f"{int(fill_ignored.sum())}/{len(rivers)} reach(es) -- width kept, not swapped"
        )
    n_invalid = int(invalid.sum())
    if n_invalid == 0:
        return rivers

    width_vals = rivers.loc[invalid, "width"].copy()
    rivers.loc[invalid, "width"] = rivers.loc[invalid, "max_width"]
    rivers.loc[invalid, "max_width"] = width_vals
    rivers.loc[invalid, "width_source"] = "sword_max_width"
    log.warning(
        f"width/max_width swapped for {n_invalid}/{len(rivers)} reach(es) (max_width < width)"
    )
    return rivers


def select_width_column(
    rivers: gpd.GeoDataFrame, width_column: str = "width"
) -> gpd.GeoDataFrame:
    """Overwrite 'width' with ``width_column`` ("width": no-op, or "max_width").

    Every consumer then reads one channel width from 'width' (discharge split,
    hydraulic depth, grid visibility, SFINCS rivwth). 'max_width' is kept.
    """
    if width_column not in ("width", "max_width"):
        raise ValueError(
            f"width_column must be 'width' or 'max_width', got {width_column!r}"
        )
    if width_column == "width":
        return rivers
    rivers = rivers.copy()
    rivers["width"] = rivers["max_width"]
    log.info(
        f"select_width_column: 'width' set to 'max_width' values for all {len(rivers)} reach(es)"
    )
    return rivers


SWOT_MEDIAN_WIDTH_COLUMN = "width_obs_p50"
WIDTH_SOURCES = ("sword", "swot_p50")


def apply_swot_median_width(rivers: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Overwrite 'width' with SWOT's median observed width where SWORD has one.

    Reaches without a positive SWOT median and manually corrected reaches
    (width_source "manual") keep their width. Marks replaced rows
    width_source = "swot_width_obs_p50".
    """
    if SWOT_MEDIAN_WIDTH_COLUMN not in rivers.columns:
        raise ValueError(
            f"width_source 'swot_p50' needs column {SWOT_MEDIAN_WIDTH_COLUMN!r} (SWORD v17c)"
        )
    rivers = rivers.copy()
    if "width_source" not in rivers.columns:
        rivers["width_source"] = "sword_width"
    swot = pd.to_numeric(rivers[SWOT_MEDIAN_WIDTH_COLUMN], errors="coerce")
    use = swot.gt(0) & rivers["width_source"].ne("manual")
    rivers.loc[use, "width"] = swot[use]
    rivers.loc[use, "width_source"] = "swot_width_obs_p50"
    log.info(
        f"SWOT median width on {int(use.sum())}/{len(rivers)} reach(es); "
        f"{int((~use).sum())} keep their SWORD or manual width"
    )
    return rivers


def normalize_channel_widths(
    rivers: gpd.GeoDataFrame,
    width_column: str = "width",
    max_width_fill_m: float | None = MAX_WIDTH_FILL_M,
    width_source: str = "sword",
) -> gpd.GeoDataFrame:
    """Apply fix_width_max_width_order, select_width_column, then the width source.

    Apply wherever river_network.gpkg is read raw (rules get_boundary_forcings,
    clean_river_network, analysis_preprocess); it is deterministic, so all agree.
    width_source "swot_p50" replaces the SWORD width with apply_swot_median_width.
    """
    if width_source not in WIDTH_SOURCES:
        raise ValueError(
            f"width_source must be one of {WIDTH_SOURCES}, got {width_source!r}"
        )
    rivers = fix_width_max_width_order(rivers, max_width_fill_m=max_width_fill_m)
    rivers = select_width_column(rivers, width_column=width_column)
    if width_source == "swot_p50":
        rivers = apply_swot_median_width(rivers)
    return rivers


def _sample_line_cells(
    line: LineString, transform, shape: tuple[int, int], step_m: float
) -> list[dict]:
    length = line.length
    n = 1 if length == 0 else max(2, int(np.ceil(length / step_m)) + 1)
    distances = np.linspace(0.0, length, n)
    nrows, ncols = shape

    cells: list[dict] = []
    last_rc = None
    for d in distances:
        pt = line.interpolate(d)
        row, col = rasterio.transform.rowcol(transform, pt.x, pt.y)
        if not (0 <= row < nrows and 0 <= col < ncols):
            continue
        rc = (row, col)
        if rc == last_rc:
            continue
        cells.append({"row": row, "col": col, "along_m": float(d), "point": pt})
        last_rc = rc
    return cells


def clamped_profile(along: np.ndarray, values: np.ndarray) -> Callable:
    """Return a linear interpolator of values over along, held constant beyond its ends.

    Clamped rather than extrapolated: a buffer around a line extends past the
    line's endpoints, where the local slope would overshoot.
    """
    if len(along) == 1:
        _const = values[0]

        def interp(x, _v=_const):
            return np.full(np.shape(x), _v, dtype=float)

        return interp
    return interp1d(
        along,
        values,
        kind="linear",
        bounds_error=False,
        fill_value=(values[0], values[-1]),
    )


def line_window_cells(
    footprint,
    line: LineString,
    transform,
    shape: tuple[int, int],
    cell_mask: np.ndarray | None = None,
    along_step_m: float | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Return (rows, cols, along_m) of grid cells in footprint, None if there are none.

    Cells are those footprint touches (all_touched=True), or, with cell_mask
    (boolean, `shape`), the set cells within footprint's bounding window.
    rows/cols index the full grid; along_m is the distance of each cell
    centre's projection from line's start (with ``along_step_m``: the chainage
    of the nearest point on the line densified at that step, within half a step
    of the projection and far faster on long lines). The window is built from
    the transformed bounds corners, so a positive-y-scale (SFINCS) transform works.
    """
    bminx, bminy, bmaxx, bmaxy = footprint.bounds
    corners = [(bminx, bminy), (bmaxx, bminy), (bminx, bmaxy), (bmaxx, bmaxy)]
    inv_transform = ~transform
    cols_c, rows_c = zip(*(inv_transform * c for c in corners))
    col_off = max(0, int(np.floor(min(cols_c))))
    row_off = max(0, int(np.floor(min(rows_c))))
    col_stop = min(shape[1], int(np.ceil(max(cols_c))))
    row_stop = min(shape[0], int(np.ceil(max(rows_c))))
    if col_stop <= col_off or row_stop <= row_off:
        return None
    window = Window(col_off, row_off, col_stop - col_off, row_stop - row_off)
    win_transform = window_transform(window, transform)
    if cell_mask is not None:
        inside = cell_mask[row_off:row_stop, col_off:col_stop]
    else:
        inside = geometry_mask(
            [footprint],
            out_shape=(row_stop - row_off, col_stop - col_off),
            transform=win_transform,
            invert=True,
            all_touched=True,
        )
    if not inside.any():
        return None

    rows_idx, cols_idx = np.where(inside)
    xs, ys = rasterio.transform.xy(win_transform, rows_idx, cols_idx)
    if along_step_m:
        from scipy.spatial import cKDTree

        chain = np.linspace(
            0.0, line.length, max(2, int(np.ceil(line.length / along_step_m)) + 1)
        )
        dense = shapely.get_coordinates(shapely.line_interpolate_point(line, chain))
        _, nearest = cKDTree(dense).query(
            np.column_stack([np.asarray(xs), np.asarray(ys)])
        )
        along = chain[nearest]
    else:
        along = shapely.line_locate_point(
            line, shapely.points(np.asarray(xs), np.asarray(ys))
        )
    return rows_idx + row_off, cols_idx + col_off, along


def trace_widest_path(rivers: gpd.GeoDataFrame, seed: str) -> list[str]:
    """Return reach ids from `seed` downstream, taking the widest arm at bifurcations.

    Width, not SWORD's main_path_id/is_mainstem_edge, which can be unreliable.
    """
    adjacency = build_downstream_adjacency(rivers)
    width_by_reach_id = {
        normalize_reach_id(reach_id): w
        for reach_id, w in zip(rivers["reach_id"], rivers["width"])
        if normalize_reach_id(reach_id) is not None
    }
    path = [seed]
    seen = {seed}
    current = seed
    while True:
        candidates = adjacency.get(current, [])
        if not candidates:
            break
        if len(candidates) == 1:
            nxt = candidates[0]
        else:
            nxt = max(candidates, key=lambda c: width_by_reach_id.get(c, -np.inf))
        if nxt in seen:
            break
        path.append(nxt)
        seen.add(nxt)
        current = nxt
    return path


def compute_seed_path_offsets(
    rivers: gpd.GeoDataFrame,
    path_reach_ids: list[str],
) -> dict[str, float]:
    """Return {reach_id: distance (m) from the path start to the reach's upstream end}.

    Sums geometric reach lengths (metric CRS) rather than 'dist_out', which
    jumps between adjacent reaches. Missing or degenerate reaches add zero.
    """
    metric_crs = pick_utm_crs(rivers) if rivers.crs.is_geographic else rivers.crs
    rivers_m = rivers.to_crs(metric_crs)
    length_by_reach_id: dict[str, float] = {}
    for row in rivers_m.itertuples(index=False):
        reach_id = normalize_reach_id(getattr(row, "reach_id"))
        if reach_id is None:
            continue
        line = _as_linestring(row.geometry)
        length_by_reach_id[reach_id] = line.length if line is not None else 0.0

    offsets: dict[str, float] = {}
    cumulative = 0.0
    for reach_id in path_reach_ids:
        offsets[reach_id] = cumulative
        cumulative += length_by_reach_id.get(reach_id, 0.0)
    return offsets
