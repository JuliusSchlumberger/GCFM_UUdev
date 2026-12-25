"""Helpers for rule modelled_depth_estimation's SFINCS crest calibration.

The river bed comes from src.river_bed; a confined SFINCS run on that channel
at the steady protection-level RP discharge sets the weir crests, a second
verifies them (see 11_depth_estimation_modelled.py).
"""

from __future__ import annotations

import logging
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import LineString
from src.geometry import pick_utm_crs
from src.gvf_target import orient_downstream
from src.river_forcing import interpolate_discharge_at_rp, seed_discharge_by_reach
from src.river_network import (
    build_downstream_adjacency,
    compute_seed_path_offsets,
    normalize_reach_id,
    trace_widest_path,
)

log = logging.getLogger(__name__)


def build_calibration_seed_discharge(
    river_ds,
    protection_rp_yr: float | None,
) -> dict[str, float]:
    """Return the steady calibration discharge per seed reach ({reach_id: m3/s}).

    Protection-level RP discharge (log-RP interpolated from
    discharge_rp_table), or bankfull discharge when protection_rp_yr is None.
    The 'bankfull_discharge_m3s' column passed to snap_crossings_to_reaches holds this
    calibration discharge, not literal bankfull.
    """
    active = river_ds["has_glofas"].values.astype(bool)
    bankfull_discharge_m3s = river_ds["bankfull_discharge_m3s"].values[active]

    if protection_rp_yr is not None and "discharge_rp_table" in river_ds:
        table = river_ds["discharge_rp_table"].values[active]
        rps_yr = river_ds["rp_yr"].values
        calibration_q = interpolate_discharge_at_rp(table, rps_yr, protection_rp_yr)
        log.info(
            f"Calibration discharge: protection level RP={protection_rp_yr:.1f} yr "
            f"(log-RP interpolated from discharge_rp_table)"
        )
    else:
        calibration_q = bankfull_discharge_m3s
        log.info(
            "Calibration discharge: bankfull_discharge_m3s (no protection level RP)"
        )

    return seed_discharge_by_reach(river_ds, calibration_q, active)


def compute_period_max_zs(zs: np.ndarray) -> np.ndarray:
    """Return per point the maximum water level over the whole run (zs: n_time x n_points).

    A persistent oscillation at a seed cell never meets a flatness tolerance,
    but the peak is what the crests are sized against.
    nanmax because SFINCS map output is NaN while a cell is dry (e.g. at t=0);
    NaN only for a point never wetted. Slice zs for a trailing-window peak.
    """
    return np.nanmax(zs, axis=0)


def gather_calibration_round_profile(
    calib_root: Path,
    rivers_utm: gpd.GeoDataFrame,
    seed: str,
    n_rounds: int,
) -> tuple[list[str], dict[int, pd.DataFrame]]:
    """Return per-round calibration state along one seed's widest path.

    Reads round{i}/calibration_state.csv under calib_root for i in
    0..n_rounds (dem_m, river_depth_m, weir_crest_m, zs_m). zs_m is the period-max
    water level, except in round 0: the river-bed level. weir_crest_m is NaN
    in round 0. rivers_utm may be in any CRS. The state's along_m runs along
    each reach line as stored; a line that runs upstream (none on rule 02's
    network) is flipped, so the path runs downstream throughout.

    Returns:
        (path_rids, {round_idx: rows on the path with 'along_path_m', sorted}).
    """
    path_reach_ids = trace_widest_path(rivers_utm, seed)
    offsets = compute_seed_path_offsets(rivers_utm, path_reach_ids)
    rivers_m = (
        rivers_utm.to_crs(pick_utm_crs(rivers_utm))
        if rivers_utm.crs.is_geographic
        else rivers_utm
    )
    _, flipped = orient_downstream(rivers_m, build_downstream_adjacency(rivers_m))
    # Same lengths as compute_seed_path_offsets.
    lengths = {
        normalize_reach_id(r): float(g.length)
        for r, g in zip(rivers_m["reach_id"], rivers_m.geometry)
    }

    profiles: dict[int, pd.DataFrame] = {}
    for round_idx in range(n_rounds + 1):
        csv_path = calib_root / f"round{round_idx}" / "calibration_state.csv"
        df = pd.read_csv(csv_path)
        df["reach_id"] = df["reach_id"].apply(normalize_reach_id)
        on_path = df[df["reach_id"].isin(path_reach_ids)].copy()
        along = on_path["along_m"].to_numpy(dtype=float)
        flip = on_path["reach_id"].isin(flipped).to_numpy()
        reach_len = on_path["reach_id"].map(lengths).to_numpy(dtype=float)
        along = np.where(flip, reach_len - along, along)
        on_path["along_path_m"] = on_path["reach_id"].map(offsets).to_numpy() + along
        profiles[round_idx] = on_path.sort_values("along_path_m").reset_index(drop=True)
    return path_reach_ids, profiles


# Arm sections whose summed discharge differs from the parent's by more than this share are
# flagged: a section then measures more or less than its own reach.
SPLIT_MASS_TOL = 0.05
# Positions tried along a section's reach, as fractions of its length, midpoint first.
_SECTION_FRACTIONS = (0.5, 0.4, 0.6, 0.3, 0.7, 0.2, 0.8)


def bifurcation_cross_sections(
    rivers: gpd.GeoDataFrame,
    seeds: list[str],
    margin_m: float,
    min_length_widths: float = 3.0,
) -> gpd.GeoDataFrame:
    """Return SFINCS cross-sections on the parent and arms of each seed-path bifurcation.

    Paths are the widest-arm paths from each seed (trace_widest_path). A line sits
    at its reach's midpoint, perpendicular, spanning the reach's SWORD width plus
    margin_m on each side (two finest mesh cells keep it inside the channel water).
    A reach shorter than min_length_widths parent widths hands its section to the
    next reach of a single path (downstream for an arm, upstream for the parent),
    which carries the same discharge. A line touching any other reach slides along
    its reach (0.4-0.6, then 0.3-0.7, 0.2-0.8 of its length); ValueError when no
    position is clear. rivers must be in a projected CRS. Columns: name
    (bif_<parent>_<arm>, bif_<parent>_in), role (arm or parent), parent_reach,
    arm_reach (the parent for its own line), section_reach, width_m, geometry.
    """
    adjacency = build_downstream_adjacency(rivers)
    upstream: dict[str, list[str]] = {}
    for r, dns in adjacency.items():
        for dn in dns:
            upstream.setdefault(dn, []).append(r)
    oriented, _ = orient_downstream(rivers, adjacency)
    line_of = dict(zip(oriented["reach_id"].map(normalize_reach_id), oriented.geometry))
    width_of = dict(
        zip(
            rivers["reach_id"].map(normalize_reach_id),
            pd.to_numeric(rivers["width"], errors="coerce"),
        )
    )

    def single(nxt: dict, r: str) -> str | None:
        follow = nxt.get(r, [])
        if len(follow) != 1:
            return None
        back = upstream if nxt is adjacency else adjacency
        return follow[0] if len(back.get(follow[0], [])) == 1 else None

    def section_reach(r: str, nxt: dict, min_length_m: float) -> str:
        seen = {r}
        while line_of.get(r) is not None and line_of[r].length < min_length_m:
            follow = single(nxt, r)
            if follow is None or follow in seen or line_of.get(follow) is None:
                break
            r = follow
            seen.add(r)
        return r

    def section(r: str) -> LineString:
        line = line_of[r]
        w = float(width_of.get(r, np.nan))
        half = (w if np.isfinite(w) else 0.0) / 2.0 + margin_m
        others = [
            g for k, g in line_of.items() if k != r and g is not None and not g.is_empty
        ]
        for frac in _SECTION_FRACTIONS:
            s = frac * line.length
            p = line.interpolate(max(s - 5.0, 0.0))
            q = line.interpolate(min(s + 5.0, line.length))
            c = line.interpolate(s)
            dx, dy = q.x - p.x, q.y - p.y
            norm = float(np.hypot(dx, dy)) or 1.0
            nx, ny = -dy / norm * half, dx / norm * half
            cand = LineString([(c.x - nx, c.y - ny), (c.x + nx, c.y + ny)])
            if not any(cand.intersects(g) for g in others):
                return cand
        raise ValueError(
            f"bifurcation_cross_sections: no position on reach {r} clear of the other reaches "
            f"(width {w:.0f} m + {margin_m:.0f} m per side)"
        )

    rows, seen = [], set()
    for seed in seeds:
        for parent in trace_widest_path(rivers, seed):
            arms = [a for a in adjacency.get(parent, []) if line_of.get(a) is not None]
            if len(arms) < 2 or parent in seen or line_of.get(parent) is None:
                continue
            seen.add(parent)
            pw = float(width_of.get(parent, np.nan))
            min_length_m = min_length_widths * (pw if np.isfinite(pw) else 0.0)
            for role, reach, nxt in [("parent", parent, upstream)] + [
                ("arm", a, adjacency) for a in arms
            ]:
                at = section_reach(reach, nxt, min_length_m)
                rows.append(
                    {
                        "name": f"bif_{parent}_{'in' if role == 'parent' else reach}",
                        "role": role,
                        "parent_reach": parent,
                        "arm_reach": reach,
                        "section_reach": at,
                        "width_m": float(width_of.get(at, np.nan)),
                        "geometry": section(at),
                    }
                )
    return gpd.GeoDataFrame(
        rows,
        columns=[
            "name",
            "role",
            "parent_reach",
            "arm_reach",
            "section_reach",
            "width_m",
            "geometry",
        ],
        crs=rivers.crs,
    )


def bifurcation_split_table(
    cross_sections: pd.DataFrame,
    q_sfincs_by_name: dict[str, float],
    q_routed_by_reach: dict[str, float],
) -> pd.DataFrame:
    """Compare the SFINCS discharge share of each bifurcation arm with the routed share.

    cross_sections: bifurcation_cross_sections's table. q_sfincs_by_name:
    discharge through each section (absolute, m3/s). q_routed_by_reach: the
    discharge accumulate_discharge gave each arm. One row per arm with
    q_sfincs_m3s, q_routed_m3s, share_sfincs, share_routed, abs_error (the same
    for both arms of a two-way split), q_parent_sfincs_m3s, mass_error (arms'
    summed SFINCS discharge over the parent's, minus 1) and reliable
    (|mass_error| <= SPLIT_MASS_TOL).
    """
    t = pd.DataFrame(cross_sections.drop(columns="geometry", errors="ignore")).copy()
    t["q_sfincs_m3s"] = t["name"].map(q_sfincs_by_name).astype(float)
    q_parent = t[t["role"] == "parent"].set_index("parent_reach")["q_sfincs_m3s"]
    t = t[t["role"] == "arm"].copy()
    t["q_routed_m3s"] = (
        t["arm_reach"].map(normalize_reach_id).map(q_routed_by_reach).astype(float)
    )
    by_parent = t.groupby("parent_reach")
    t["share_sfincs"] = t["q_sfincs_m3s"] / by_parent["q_sfincs_m3s"].transform("sum")
    t["share_routed"] = t["q_routed_m3s"] / by_parent["q_routed_m3s"].transform("sum")
    t["abs_error"] = (t["share_sfincs"] - t["share_routed"]).abs()
    t["q_parent_sfincs_m3s"] = t["parent_reach"].map(q_parent).astype(float)
    t["mass_error"] = (
        by_parent["q_sfincs_m3s"].transform("sum") / t["q_parent_sfincs_m3s"] - 1.0
    )
    t["reliable"] = t["mass_error"].abs() <= SPLIT_MASS_TOL
    return t.reset_index(drop=True)


def mouth_sections(
    surface_nodes: gpd.GeoDataFrame,
    upstream_m: float = 1000.0,
    margin_m: float = 150.0,
) -> gpd.GeoDataFrame:
    """Return a cross-section line at every river mouth, upstream_m up its reach.

    surface_nodes: rule 10's node table (src.water_surface.read_water_surface:
    reach_id, chainage_m, width_m, is_mouth, point geometry), in a projected
    CRS. Per mouth node, the node of the same reach nearest upstream_m upstream
    (at most the reach start) carries a line perpendicular to the reach,
    spanning its width plus margin_m on each side. Columns: name
    (mouth_<reach>), reach_id, node_id, width_m, x, y (the section centre,
    for an observation point), geometry.
    """
    rows = []
    for _, mouth in surface_nodes[surface_nodes["is_mouth"].astype(bool)].iterrows():
        reach = surface_nodes[
            surface_nodes["reach_id"] == mouth["reach_id"]
        ].sort_values("chainage_m")
        target = float(mouth["chainage_m"]) - upstream_m
        k = int(np.argmin(np.abs(reach["chainage_m"].to_numpy(float) - target)))
        node = reach.iloc[k]
        nb = reach.iloc[[max(k - 1, 0), min(k + 1, len(reach) - 1)]]
        dx = nb.geometry.x.iloc[1] - nb.geometry.x.iloc[0]
        dy = nb.geometry.y.iloc[1] - nb.geometry.y.iloc[0]
        norm = float(np.hypot(dx, dy)) or 1.0
        w = float(node["width_m"]) if np.isfinite(float(node["width_m"])) else 0.0
        half = w / 2.0 + margin_m
        nx, ny = -dy / norm * half, dx / norm * half
        px, py = node.geometry.x, node.geometry.y
        rows.append(
            {
                "name": f"mouth_{mouth['reach_id']}",
                "reach_id": mouth["reach_id"],
                "node_id": node["node_id"],
                "width_m": w,
                "x": px,
                "y": py,
                "geometry": LineString([(px - nx, py - ny), (px + nx, py + ny)]),
            }
        )
    return gpd.GeoDataFrame(
        rows,
        columns=["name", "reach_id", "node_id", "width_m", "x", "y", "geometry"],
        crs=surface_nodes.crs,
    )
