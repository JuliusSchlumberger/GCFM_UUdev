"""Prune, fix and route discharge through the river network; run by rule clean_river_network."""

from pathlib import Path

import geopandas as gpd
import pandas as pd
from src.domain import load_domain
from src.io import require_keys
from src.log import setup_logging
from src.open_sea import (
    extend_mouths_to_open_sea,
    open_sea_grid,
    open_sea_width_m,
    stop_at_open_sea,
)
from src.profiling import ScriptProfiler
from src.river_forcing import load_forcing_crossings, snap_crossings_to_reaches
from src.river_network import (
    _as_linestring,
    accumulate_discharge,
    build_downstream_adjacency,
    canal_excluded_arms,
    collect_downstream_main_paths,
    enforce_mouth_width_monotonic,
    fix_tjunction_tails,
    identify_delta_outflow_points,
    minor_arms,
    normalize_channel_widths,
    normalize_reach_id,
    outward_seed_reaches,
    prune_narrow_branches,
    reaches_fed_only_through,
    remove_reaches_with_missing_width,
    trim_overlapping_bifurcation_arms,
    widen_narrow_stretches,
)

log = setup_logging(snakemake.log[0])

profiler = ScriptProfiler(snakemake)
load_forcing_crossings = profiler.wrap(load_forcing_crossings)
snap_crossings_to_reaches = profiler.wrap(snap_crossings_to_reaches)
collect_downstream_main_paths = profiler.wrap(collect_downstream_main_paths)
build_downstream_adjacency = profiler.wrap(build_downstream_adjacency)
accumulate_discharge = profiler.wrap(accumulate_discharge)

# Domain

wgs84_bounds, domain_crs, domain_poly = load_domain(
    snakemake.input.spec_basins_meta, snakemake.input.domain_gpkg
)
log.info(f"Domain WGS84 bounds: {wgs84_bounds}, CRS: {domain_crs}")

# Inputs

rivers = gpd.read_file(snakemake.input.spec_river_network)
log.info(f"Loaded {len(rivers)} reaches")

# Reaches starting on another reach's interior leave a ~18-111 m dangling
# tail that fragments the merged-line connectivity used by burn_river_rect.
rivers = fix_tjunction_tails(rivers)

# Arms that run together or cross below the parent's end: the junction moves
# to their last intersection.
rivers = trim_overlapping_bifurcation_arms(rivers)

crossings = load_forcing_crossings(
    snakemake.input.river_forcing,
    discharge_variable=snakemake.params.discharge_variable,
)
log.info(f"Active GloFAS crossings: {len(crossings)}")

# Main-path downstream connectivity

seed_q = snap_crossings_to_reaches(crossings)
reachable = collect_downstream_main_paths(rivers, set(seed_q.keys()))
log.info(
    f"Main-path traversal: {len(reachable)} reachable reaches out of {len(rivers)}"
)

# Filter

rivers_clean = rivers[rivers["reach_id"].map(normalize_reach_id).isin(reachable)].copy()
rivers_clean["linked_to_source"] = True
rivers_clean["is_seed"] = (
    rivers_clean["reach_id"].map(normalize_reach_id).isin(set(seed_q.keys()))
)
log.info(f"Retained {len(rivers_clean)}/{len(rivers)} reaches")

# A seed reach fed from upstream reaches INSIDE the network is a branch SWORD
# routes out of the delta through the crossing (basin 1248635: Drecht): its
# crossing is an outflow, not an inflow. It loses its seed status and inflow
# here, which also lets identify_delta_outflow_points below register the
# crossing as a river exit; rules 11, 13a and 14 skip its discharge via
# 'seed_flows_out' (src.river_network.outflow_crossing_mask).
_outward = outward_seed_reaches(
    rivers_clean, seed_q.keys(), build_downstream_adjacency(rivers_clean)
)
rivers_clean["seed_flows_out"] = (
    rivers_clean["reach_id"].map(normalize_reach_id).isin(_outward)
)
if _outward:
    rivers_clean.loc[rivers_clean["seed_flows_out"], "is_seed"] = False
    seed_q = {k: v for k, v in seed_q.items() if normalize_reach_id(k) not in _outward}
    log.warning(
        f"Seed reach(es) fed from upstream reaches in the network, treated as outflow "
        f"(no inflow, river exit): {sorted(_outward)}"
    )

# Trim seed reaches to the delta polygon rule 07d uses for the discharge entry
# point: rule 02's bbox clip (envelope + domain.delta_buffer_m) leaves them
# extending outside, so a point at their midpoint can fall at or beyond the
# domain edge. Only the reach geometry changes; the entry point in
# river_forcing.nc is unaffected.
seed_mask = rivers_clean["is_seed"]
if seed_mask.any():
    domain_poly_native = (
        gpd.GeoSeries([domain_poly], crs="EPSG:4326").to_crs(rivers_clean.crs).iloc[0]
    )
    n_trimmed = 0
    for idx in rivers_clean.index[seed_mask]:
        geom = rivers_clean.at[idx, "geometry"]
        clipped = geom.intersection(domain_poly_native)
        if clipped.is_empty:
            log.warning(
                f"Seed reach {rivers_clean.at[idx, 'reach_id']}: intersection with domain polygon is empty, keeping original geometry"
            )
            continue
        clipped_line = _as_linestring(clipped)
        if clipped_line is None or clipped_line.length == 0:
            log.warning(
                f"Seed reach {rivers_clean.at[idx, 'reach_id']}: clipped geometry has no length, keeping original geometry"
            )
            continue
        if clipped_line.length < geom.length:
            n_trimmed += 1
            rivers_clean.at[idx, "geometry"] = clipped_line
    log.info(
        f"Seed reach(es) trimmed to domain polygon: {n_trimmed}/{int(seed_mask.sum())}"
    )

# Flow paths end where they enter wide open sea (estuaries, bays); the cut reach
# keeps a stub into it, the reaches beyond leave the network. Before the outflow
# points, so a cut reach counts as a mouth there.
_sea_cfg = dict(snakemake.params.open_sea_stop)
require_keys(
    _sea_cfg,
    ("enabled", "min_width_m", "persist_m", "stub_m", "cell_m", "step_m", "mouth_extension_max_m"),
    "river_processing.open_sea_stop",
)
_open_sea: dict[str, str] = {}
_open_sea_dropped = rivers_clean.iloc[0:0]
_extend_m = float(_sea_cfg["mouth_extension_max_m"])
if _sea_cfg["enabled"] or _extend_m > 0:
    _landuse, _sea, _sea_transform = open_sea_grid(
        snakemake.input.landuse_source, domain_crs, float(_sea_cfg["cell_m"])
    )
if _sea_cfg["enabled"]:
    _cut, _open_sea = stop_at_open_sea(
        rivers_clean.to_crs(domain_crs),
        open_sea_width_m(_sea, float(_sea_cfg["cell_m"])),
        _sea_transform,
        {normalize_reach_id(r) for r in seed_q},
        min_width_m=float(_sea_cfg["min_width_m"]),
        persist_m=float(_sea_cfg["persist_m"]),
        stub_m=float(_sea_cfg["stub_m"]),
        step_m=float(_sea_cfg["step_m"]),
    )
    _ids = rivers_clean["reach_id"].map(normalize_reach_id)
    _open_sea_dropped = rivers_clean[_ids.map(_open_sea.get) == "open sea"].copy()
    rivers_clean = rivers_clean[_ids.map(_open_sea.get) != "open sea"].copy()
    # Only the trimmed reaches take the reprojected geometry back; the others
    # keep their original coordinates.
    _cut = _cut.set_index(_cut["reach_id"].map(normalize_reach_id))
    _cut_geom = _cut.geometry.to_crs(rivers_clean.crs)
    for idx, r in zip(
        rivers_clean.index, rivers_clean["reach_id"].map(normalize_reach_id)
    ):
        if _open_sea.get(r) == "open sea, trimmed":
            rivers_clean.at[idx, "geometry"] = _cut_geom[r]
            rivers_clean.at[idx, "reach_length"] = _cut.at[r, "reach_length"]

# Mouths that stop short of the open sea (in a marsh or on tidal flats, where
# SWORD ends) run on to it, so the river meets the sea in the channel instead of
# through the shallows around its end.
rivers_clean["mouth_extension_m"] = 0.0
if _extend_m > 0:
    _ext, _extended = extend_mouths_to_open_sea(
        rivers_clean.to_crs(domain_crs), _landuse, _sea, _sea_transform, max_m=_extend_m
    )
    _ext_geom = _ext.geometry.to_crs(rivers_clean.crs)
    for idx, r in zip(rivers_clean.index, rivers_clean["reach_id"].map(normalize_reach_id)):
        if _extended.get(r) == "extended to open sea":
            rivers_clean.at[idx, "geometry"] = _ext_geom[idx]
            rivers_clean.at[idx, "reach_length"] = _ext.at[idx, "reach_length"]
            rivers_clean.at[idx, "mouth_extension_m"] = _ext.at[idx, "mouth_extension_m"]
    _open_sea |= _extended

# Delta-outline outflow points: a reach crossing the delta outline that is
# neither seed nor mouth is where flow leaves the network; it is flagged
# 'is_delta_outflow' and its crossing becomes an SFINCS water-level boundary
# held at a river exit rating level (src.river_exit).
delta_polygon = gpd.read_file(snakemake.input.delta_polygon)
rivers_clean, outflow_points = identify_delta_outflow_points(
    rivers_clean, delta_polygon
)
log.info(f"Delta-outline outflow points identified: {len(outflow_points)}")

# Width attributes. Missing SWORD width/max_width (-9999) must go before
# normalize_channel_widths, whose swap step would otherwise copy the sentinel
# into 'width'.
rivers_clean = remove_reaches_with_missing_width(rivers_clean)

# Some SWORD reaches have max_width < width. The resulting 'width' feeds
# discharge propagation, hydraulic depth and SFINCS rivwth.
rivers_clean = normalize_channel_widths(
    rivers_clean,
    max_width_fill_m=float(snakemake.params.max_width_fill_m),
    width_source=snakemake.params.width_source,
)

# Channels do not narrow just before the outlet; where SWORD says otherwise
# (e.g. a mouth obscured by tidal flats/vegetation), the mouth takes its
# widest upstream neighbour's width.
rivers_clean = enforce_mouth_width_monotonic(rivers_clean)

# Narrow reaches: a stretch between junctions holding a reach narrower than
# narrow_stretch_width_m takes its length-weighted mean width; stretches still
# narrower than min_channel_width_m go, with the dead ends they leave.
rivers_clean = widen_narrow_stretches(
    rivers_clean, float(snakemake.params.narrow_stretch_width_m)
)
_widened = rivers_clean
rivers_clean, _pruned = prune_narrow_branches(
    rivers_clean, float(snakemake.params.min_channel_width_m)
)

# Canal arms (SWORD lakeflag 2 on the arm's chain, or force_exclude) and every reach fed
# only through them leave the network: no rule burns, walls or routes them.
_canal_cfg = dict(snakemake.params.canal_routing)
require_keys(
    _canal_cfg,
    ("auto", "force_exclude", "force_include"),
    "river_processing.canal_routing",
)
_canal_fed = reaches_fed_only_through(
    build_downstream_adjacency(rivers_clean),
    canal_excluded_arms(
        rivers_clean,
        build_downstream_adjacency(rivers_clean),
        force_exclude=_canal_cfg["force_exclude"] or [],
        force_include=_canal_cfg["force_include"] or [],
        auto=bool(_canal_cfg["auto"]),
    ),
    {normalize_reach_id(r) for r in seed_q},
)
rivers_clean = rivers_clean[
    ~rivers_clean["reach_id"].map(normalize_reach_id).isin(_canal_fed)
].copy()
_pruned.update(dict.fromkeys(_canal_fed, "canal"))
log.info(f"Canal reaches dropped ({len(_canal_fed)}): {sorted(_canal_fed)}")

# Minor arms: an arm routed less than max_discharge_m3s where that is below
# parent_fraction of its parent's discharge, and every reach fed only through
# it, leave the network; repeated until none is left.
_minor_cfg = dict(snakemake.params.minor_arm)
require_keys(
    _minor_cfg, ("max_discharge_m3s", "parent_fraction"), "river_processing.minor_arm"
)
while True:
    _adj = build_downstream_adjacency(rivers_clean)
    _q = accumulate_discharge(
        rivers_clean,
        seed_q,
        _adj,
        share_override=dict(snakemake.params.split_override or {}),
        width_exponent=float(snakemake.params.split_width_exponent),
    )
    _ids = rivers_clean["reach_id"].map(normalize_reach_id)
    _arms = minor_arms(
        _adj,
        dict(zip(_ids, _q)),
        float(_minor_cfg["max_discharge_m3s"]),
        float(_minor_cfg["parent_fraction"]),
    )
    if not _arms:
        break
    _minor = reaches_fed_only_through(
        _adj, _arms, {normalize_reach_id(r) for r in seed_q}
    )
    rivers_clean = rivers_clean[~_ids.isin(_minor)].copy()
    _pruned.update(dict.fromkeys(_minor, "minor arm"))
    log.info(
        f"Minor arms {sorted(_arms)}: {len(_minor)} reach(es) dropped: {sorted(_minor)}"
    )
outflow_points = outflow_points[
    ~outflow_points["reach_id"].map(normalize_reach_id).isin(set(_pruned))
]
_edits = _widened[["reach_id", "width_reach_m", "width", "geometry"]].copy()
_edits["network_edit"] = [
    _pruned.get(normalize_reach_id(r))
    or _open_sea.get(normalize_reach_id(r))
    or ("widened" if w != w0 else "unchanged")
    for r, w, w0 in zip(_edits["reach_id"], _edits["width"], _edits["width_reach_m"])
]
_edits = pd.concat(
    [
        _edits,
        _open_sea_dropped[["reach_id", "geometry"]].assign(network_edit="open sea"),
    ],
    ignore_index=True,
)
Path(snakemake.output.network_edits).parent.mkdir(parents=True, exist_ok=True)
_edits.to_file(snakemake.output.network_edits, driver="GPKG")

# Discharge propagation: split by width**split_width_exponent at bifurcations, summed
# at confluences.
adjacency = build_downstream_adjacency(rivers_clean)
q_acc = accumulate_discharge(
    rivers_clean,
    seed_q,
    adjacency,
    share_override=dict(snakemake.params.split_override or {}),
    width_exponent=float(snakemake.params.split_width_exponent),
)
rivers_clean["bankfull_discharge_acc_m3s"] = q_acc
log.info(
    f"Discharge propagation: {(q_acc > 0).sum()} reaches with Q > 0, "
    f"max Q = {q_acc.max():.2f} m³ s⁻¹"
    if len(q_acc) > 0
    else "Discharge propagation: 0 reaches (empty network)"
)

# Write

Path(snakemake.output.clean_river_network).parent.mkdir(parents=True, exist_ok=True)
rivers_clean.to_file(snakemake.output.clean_river_network, driver="GPKG")
log.info(f"Written: {snakemake.output.clean_river_network}")

Path(snakemake.output.delta_outflow_points).parent.mkdir(parents=True, exist_ok=True)
outflow_points.to_file(snakemake.output.delta_outflow_points, driver="GPKG")
log.info(
    f"Written: {snakemake.output.delta_outflow_points} ({len(outflow_points)} point(s))"
)

profiler.stop()
log.info("Done")
