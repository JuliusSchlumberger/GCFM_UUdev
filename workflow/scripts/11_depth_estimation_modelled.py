"""Estimate the river bed (water-surface slope) and calibrate riverbank weir crests with SFINCS; run by rule modelled_depth_estimation.

Round 0 -- river bed = rule 10's water surface - Manning depth at the GloFAS design
discharge and the surface slope (src.river_bed); no SFINCS run.

Mesh -- after round 0, the quadtree mesh of every later run (src.mesh_build):
channels from the burned subgrid raster plus a bank buffer and a coast band
refined, the rest coarse, active cells and boundary codes from the regular
grid. The weirs are traced on it painted at its finest cell size
(src.mesh_paint); initial levels and river sources are set per mesh cell.

Rounds 1-2 -- runs (round 2 only with verify_crests) of one minimal, disposable SFINCS
model (the mesh, production subgrid setup) with the production weir
geometry (src.protection_weir.build_coastal_protection_weir: coast and river
banks in one water_like boundary). Initial level: river channels at the steady
level of the mean discharge on round 0's bed (as rule 12a's zsini), sea cells
at calm_sea_level_m. Forcing: every sea station ramped over ramp_hr
(half-cosine, src.river_forcing.cosine_ramp) from the calm level to its storm
tide at the FLOPROS coastal RP, then held to the run end, so the peak level
fills the bays and stands at the dike whenever the river peak arrives; every
crossing ramped over ramp_hr (half-cosine)
from its mean discharge to the discharge at the protection RP (bankfull as
fallback), then held to the run end. Run length (calibration_run): ramp_hr + first_hr,
then restarts of chunk_hr each while a centreline cell's rise still to come,
extrapolated from its last three steady_check.window_hr means, exceeds
steady_check.tol_m, at most max_days in all.

Round 1 -- confined, excavated. With no overbank relief the held discharge and
storm tide give the highest level reached, including coastal amplification
(shoaling, reflection off the dike), so per edge, no iteration:

    crest(edge) = ceil_cm( max(zsmax(water-side cell),
                                coastal_protection_crest_m) + freeboard_m )

zsmax: SFINCS's maximum over every computational timestep. ceil_cm: rounded
up to the next centimetre (src.surge.ceil_crest), the sfincs.weir precision,
so a crest is never below its zsmax. A never-wetted water side falls back to
coastal_protection_crest_m, so no edge is dropped.

GVF -- a steady 1D GVF (src.gvf_network) on round 0's bed at the calibration
discharge, each sea end at the held level of round 1's closest water-level
forcing point (the level SFINCS is forced with there, set whether or not round 1
runs), with each reach's friction
scaled to round 1's mesh conveyance and the bifurcation shares balanced
(round1/gvf_*.csv, gvf_summary.json). crest_source round1: compared with round 1
per node and per weir edge; the crests stay round 1's. crest_source gvf: round 1
is written but not run, and

    crest(edge) = ceil_cm( max(GVF level + gvf_crest_buffer_m,
                               coastal storm tide) + freeboard_m )

GVF level: of the nearest node in the water side's own channel-water component,
NaN where the cell bed is not below it. Coastal storm tide: inverse-distance
mean of the coastal_crest_stations nearest stations' storm tide at the FLOPROS
RP. Without verify_crests no SFINCS round runs.

Production subgrid table -- round 1's subgrid elevation with the pocket cells
beside the weir lowered to their crest (src.protection_weir.cap_pocket_cells),
as one overlay per mesh level on that level's subgrid pixels; pocket_cap_subgrid
holds the same on the regular subgrid pixels, for the flood-depth raster.
Round 2 runs on it and rule 12a copies it.

Round 2 -- verification with the production weir. Changes nothing; reports
every edge whose water side exceeds its crest.

period_max_water_level (rounds 1-2, per-cell diagnostics) is each cell's own
MAXIMUM simulated water level over the run
(src.river_depth_calibration.compute_period_max_zs, from the hourly zs
field each round writes to its own sfincs_map.nc), not a
windowed-flatness "converged"/stabilized value -- a persistent, non-damping
oscillation at a discharge-injection cell never satisfies a flatness/trend
tolerance no matter how long the run is extended. Sizing crests only needs
the worst-case (peak) forced water level, which the period maximum gives
directly, oscillation or not.

A centerline cell's water level is the MAX across its channel cross-section:
the shorter of its row and column channel_mask runs, extended one cell each
side to the land cell the weir sits on. Axis-aligned, not reach-normal. The
cells are those of the regular grid; each reads every mesh cell under it (the
cross-section) or the one with the lowest subgrid bed (the centreline).

Delta-outline outflow points get a water-level boundary (mask=2) at the GVF's level
there, from a rating curve through its levels at the mean and the calibration discharge
that follows each run's summed inflow (src.river_exit).

Elevation: the coarse dep is elevation_conditioned_sfincs_grid.tif, the same
raster rule 12a uses; the subgrid uses native elevation_conditioned.tif. Rounds
1-2 burn the channel once on the regular subgrid pixel grid; channel cells'
regular dep is its per-cell mean, and a mesh cell's elevation the mean of the
regular cells under it. Each mesh level's subgrid pixels are at most
subgrid.pixel_max_m (src.hydromt_sfincs_patch.patch_quadtree_subgrid).

Outputs: river_network_depth_estimated holds per-reach MEDIAN river_depth_m and
weir_crest_calibrated_m (summary only; production uses the per-edge weir file).
calib_root/round{i}/calibration_state.csv (not a declared output) holds the
per-cell state of each round; weir_crest is NaN in round 0 (estimated bed).
"""

import gc
import json
import os
import shutil
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
import yaml
from affine import Affine
from rasterio.windows import Window
from hydromt_sfincs import SfincsModel

from src.protection_weir import (
    GridArrays,
    build_coastal_protection_weir,
    cap_pocket_cells,
    floor_crests_above_face_zmin,
    ocean_linked_wetland_mask,
)
from src.domain import load_domain
from src.grid import create_model_grid, load_grid_def
from src.mesh_build import MeshLevels, MeshSpec, build_mesh
from src.gvf_network import (
    CREST_BUFFER_M,
    MeshConveyance,
    burned_reach_widths,
    channel_level_field,
    coastal_level_field,
    gvf_levels,
    idw_levels,
    level_stats,
    sfincs_node_levels,
    weir_edge_levels,
)
from src.gvf_target import grid_path_chainage
from src.mesh_model import (
    QTR_FILE,
    SUBGRID_FILE,
    LevelSubgrid,
    QuadtreeTwin,
    write_subgrid_sources,
)
from src.mesh_paint import PaintGrid
from src.sfincs_map import MapCells, fold_max_fields, max_over_time, model_mesh
from src.hydromt_sfincs_patch import (
    ReusableSubgrid,
    memory_status,
    patch_nearest_extrapolation,
    patch_quadtree_subgrid,
    patch_subgrid_write,
    pixels_per_side,
    raster_catalog_entry,
)
from src.landuse import LANDUSE_SEA_CODE
from src.io import site_setting
from src.log import setup_logging
from src.plots import (
    plot_crest_profiles,
    plot_max_inundation_map,
    plot_run_forcing,
)
from src.postprocessing import (
    compute_max_inundation,
    land_bed_level,
)
from src.raster import (
    FLOAT_NODATA,
    read_on_grid,
    write_float_raster,
)
from src.river_burn import (
    build_centerline_cells_regular,
    build_channel_mask_regular,
    channel_cells_on_mesh,
    burn_river_channel,
    constrain_to_coarse_channel_mask,
    mean_elevation_on_coarse_grid,
)
from src.river_depth_calibration import (
    bifurcation_cross_sections,
    bifurcation_split_table,
    build_calibration_seed_discharge,
    compute_period_max_zs,
    gather_calibration_round_profile,
)
from src.river_bed import (
    depth_segments,
    estimate_river_bed_from_files,
    values_at_points,
)
from src.river_network import (
    accumulate_discharge,
    build_downstream_adjacency,
    cap_side_arm_shares,
    normalize_reach_id,
    outflow_crossing_mask,
)
from src.sfincs_run import (
    create_active_mask,
    alpha_remedy,
    check_forcing_smoothness,
    level_reversal_m,
    place_discharge_points,
    read_face_zmin,
    remaining_rise_m,
    update_sfincs_inp,
    run_sfincs_subprocess,
    set_sea_and_outflow_boundaries,
    stop_failed_run,
    write_weir_file,
)
from src.river_exit import add_exit_levels, exit_cells, exit_rating
from src.river_forcing import cosine_ramp
from src.surge import (
    CREST_PRECISION_M,
    ceil_crest,
    read_calm_sea_level_m,
    storm_tide_at_rp_interpolated,
)
from src.water_surface import initial_levels_on_mesh

log = setup_logging(snakemake.log[0])
patch_subgrid_write()
patch_nearest_extrapolation()
subgrid_pixel_max_m = float(snakemake.params.subgrid_pixel_max_m)
# From the config, not params: the reserve changes no output, so it triggers no rerun.
patch_quadtree_subgrid(
    subgrid_pixel_max_m,
    n_workers=snakemake.threads,
    memory_reserve_gb=float(snakemake.config["sfincs"]["subgrid"]["memory_reserve_gb"]),
)
mesh_spec = MeshSpec.from_config(snakemake.params.mesh)

# paths & params
elevation_path = Path(snakemake.input.elevation_conditioned)
elevation_sfincs_grid_path = Path(snakemake.input.elevation_conditioned_sfincs_grid)
river_elevation_max_path = Path(snakemake.input.river_elevation_max)
river_network_path = Path(snakemake.input.clean_river_network)
river_forcing_path = Path(snakemake.input.river_forcing)
protection_levels_path = Path(snakemake.input.protection_levels)
# Grid-aligned land mask (rule grid_align_landuse) -- plot background only.
land_mask_path = Path(snakemake.input.land_mask_on_grid)
domain_gpkg_path = Path(snakemake.input.domain_gpkg)
# Already on the SFINCS grid (rule 09); read without reprojection.
landuse_on_grid_path = Path(snakemake.input.landuse_on_grid)
roughness_on_grid_path = Path(snakemake.input.roughness_on_grid)
# Native-resolution roughness (rule 09): subgrid table only, which needs
# sub-cell detail; the main-grid "manning" uses roughness_on_grid_path.
roughness_path = Path(snakemake.input.roughness)
surge_forcing_path = Path(snakemake.input.surge_forcing)
delta_outflow_points_path = Path(snakemake.input.delta_outflow_points)

basin_id = str(snakemake.wildcards.basin_id)  # plot titles
calib_root = Path(snakemake.params.calib_root)
# Not params: the SFINCS executable, the wall-clock timeout and plot settings do
# not change results, and as params a new value would rerun every SFINCS run.
sfincs_exe = Path(site_setting("sfincs_exe"))
timeout_s = int(snakemake.config["sfincs"]["simulation"]["timeout_s"])

bed_cfg = dict(snakemake.params.bed)
gebco_min_depth_m = float(snakemake.params.gebco_min_depth_m)
channel_manning_n = float(snakemake.params.channel_manning_n)
water_surface_cfg = dict(snakemake.params.water_surface)
steady_check_cfg = dict(snakemake.params.steady_check)
calibration_run_cfg = dict(snakemake.params.calibration_run)
verify_crests = bool(snakemake.params.verify_crests)
crest_source = str(snakemake.params.crest_source)
run_round1 = crest_source == "round1"
gvf_crest_buffer_m = float(snakemake.params.gvf_crest_buffer_m)
coastal_crest_stations = int(snakemake.params.coastal_crest_stations)
split_override = dict(snakemake.params.split_override or {})
split_width_exponent = float(snakemake.params.split_width_exponent)
side_arm_cap = dict(snakemake.params.side_arm_cap)
depth_scale = float(snakemake.params.depth_scale)
ramp_hr = float(snakemake.params.ramp_hr)
weir_crest_m = float(snakemake.params.weir_crest_m)
weir_par1 = float(snakemake.params.weir_par1)
# The only margin on the production weir, on top of round 1's water level.
weir_freeboard_m = float(snakemake.params.weir_freeboard_m)
# True: wetland/lagoon patches linked to the open sea stay seaward of the
# coastal dike in all three rounds.
unprotected_ocean_wetlands = bool(snakemake.params.unprotected_ocean_wetlands)
min_component_area_m2 = float(snakemake.params.min_component_area_m2)
pocket_cap = dict(snakemake.params.pocket_cap)
nr_subgrid_pixels = int(snakemake.params.nr_subgrid_pixels)
nr_levels = int(snakemake.params.nr_levels)
nrmax = int(snakemake.params.nrmax)
advection = int(snakemake.params.advection)
viscosity = int(snakemake.params.viscosity)
friction2d = int(snakemake.params.friction2d)
alpha = float(snakemake.params.alpha)
alpha_reversal_max_m = float(snakemake.params.alpha_reversal_max_m)
active_mask_enabled = snakemake.params.active_mask_enabled
active_mask_elevation_buffer_m = float(snakemake.params.active_mask_elevation_buffer_m)
outflow_buffer_m = float(snakemake.params.outflow_buffer_m)
water_level_buffer_m = float(snakemake.params.water_level_buffer_m)

calib_root.mkdir(parents=True, exist_ok=True)

# river network + calibration discharge
rivers = gpd.read_file(river_network_path)

protection_rp_yr = None
with open(protection_levels_path) as f:
    protection = json.load(f)
rp_yr = protection.get("river_protection_rp_yr")
if rp_yr is not None and np.isfinite(float(rp_yr)):
    protection_rp_yr = float(rp_yr)
# FLOPROS coastal RP for rounds 1-2's storm tide; None keeps the calm sea.
surge_protection_rp_yr = protection.get("surge_protection_rp_yr")
surge_protection_rp_yr = (
    float(surge_protection_rp_yr)
    if surge_protection_rp_yr is not None and np.isfinite(float(surge_protection_rp_yr))
    else None
)

with xr.open_dataset(river_forcing_path, decode_times=False) as river_ds:
    seed_q = build_calibration_seed_discharge(river_ds, protection_rp_yr)

# Rule 08's decision, reused: seeds that flow OUT of the network inject nothing.
if "seed_flows_out" in rivers.columns:
    _outward = {
        normalize_reach_id(r)
        for r, f in zip(rivers["reach_id"], rivers["seed_flows_out"])
        if bool(f)
    }
    seed_q = {k: v for k, v in seed_q.items() if normalize_reach_id(k) not in _outward}
adjacency = build_downstream_adjacency(rivers)

# Real, steady coastal baseline (calm sea level, MDT-corrected, no SLR) -- same
# value 14_build_sfincs.py/14_run_spinup.py use for their own initial/steady
# conditions -- applied uniformly to every round.
# coastal_protection_crest_m: the production coastal crest, the floor under
# every production weir edge's crest. Rounds 0 and 1 use weir_crest_m instead.
with xr.open_dataset(surge_forcing_path, decode_times=False) as _surge_ds:
    # Rounded to 1 cm, as production's zsini.
    calm_sea_level_m = read_calm_sea_level_m(_surge_ds)
    coastal_protection_crest_m = (
        float(_surge_ds["coastal_protection_crest_m"].values)
        if "coastal_protection_crest_m" in _surge_ds
        else 0.0
    )
log.info(
    f"Coastal boundary baseline read from surge_forcing.nc: {calm_sea_level_m:+.4f} m, "
    f"real coastal protection crest: {coastal_protection_crest_m:+.4f} m"
)

# minimal SFINCS model (regular grid)
resolution_m = float(snakemake.params.resolution_m)

delta_domain = gpd.read_file(domain_gpkg_path)

# Delta-outline outflow points (rule 08): where flow leaves the network without
# a coastal mouth, e.g. a distributary clipped by the domain. Without the river
# exit boundary (mask=2 at its rating level) the reach would be walled off and its
# confined level, and so its crest, would climb.
delta_outflow_gdf = gpd.read_file(delta_outflow_points_path)
delta_outflow_enabled = not delta_outflow_gdf.empty
log.info(f"Delta-outline outflow points: {len(delta_outflow_gdf)}")

# river_burned_subgrid and pocket_cap_subgrid are registered now although they
# are written later: the catalog needs the URI at model construction.
river_burned_subgrid_path = Path(snakemake.output.river_burned_subgrid)
pocket_cap_subgrid_path = Path(snakemake.output.pocket_cap_subgrid)
grid_def = load_grid_def(snakemake.input.sfincs_grid)
mesh_levels = MeshLevels.resolve(mesh_spec, float(grid_def["dx"]))
# Mesh level (1 = base) -> its pocket-cap overlay, on that level's subgrid pixels.
pocket_cap_level_paths = {
    lev: calib_root / "pocket_cap" / f"pocket_cap_lev{lev}.tif"
    for lev in range(1, max(mesh_levels.channel_level, mesh_levels.coast_level) + 2)
}
local_catalog_path = calib_root / "data_catalog_local.yml"
local_catalog = {
    "meta": {"root": str(elevation_path.parent)},
    "local_elevation_conditioned": raster_catalog_entry(elevation_path),
    "local_elevation_conditioned_sfincs_grid": raster_catalog_entry(
        elevation_sfincs_grid_path
    ),
    "local_roughness": raster_catalog_entry(roughness_on_grid_path),
    # Native resolution, subgrid table only.
    "local_roughness_native": raster_catalog_entry(roughness_path),
    **(
        {
            "local_delta_outflow_points": {
                "data_type": "GeoDataFrame",
                "uri": str(delta_outflow_points_path),
                "driver": "pyogrio",
            },
        }
        if delta_outflow_enabled
        else {}
    ),
    "local_river_burned_subgrid": raster_catalog_entry(river_burned_subgrid_path),
    "local_pocket_cap_subgrid": raster_catalog_entry(pocket_cap_subgrid_path),
    **{
        f"local_pocket_cap_subgrid_lev{lev}": raster_catalog_entry(path)
        for lev, path in pocket_cap_level_paths.items()
    },
}
with open(local_catalog_path, "w") as fh:
    yaml.dump(local_catalog, fh, sort_keys=False)

sf = SfincsModel(
    data_libs=[str(local_catalog_path)],
    root=str(calib_root),
    mode="w+",
    write_gis=False,
)
create_model_grid(sf, grid_def)
twin = QuadtreeTwin(sf)  # written as the mesh built after round 0
subgrid_builder = ReusableSubgrid(sf, twin)
sf.config.set("sbgfile", SUBGRID_FILE)
log.info(f"Calibration grid created from the shared grid definition: {resolution_m} m")

# tstop, dtmaxout and trstout follow from round 0's bed (calibration forcing,
# before round 1).
tref = datetime(2000, 1, 1)
sf.config.update(
    {
        "tref": tref,
        "tstart": tref,
        "dthisout": 3600,
        "dtmapout": 3600,
        "dtrstout": 0,
        "zsini": -9999.0,
        "advection": advection,
        "viscosity": viscosity,
        "friction2d": friction2d,
        "alpha": alpha,
    }
)

# round-0 elevation (un-excavated), mask, roughness
# Same coarse background raster as rule 12a.
sf.elevation.create(
    elevation_list=[{"elevation": "local_elevation_conditioned_sfincs_grid"}]
)
# Elevation ceiling on the active mask, as in rule 12a.
river_elevation_max_m = None
if active_mask_enabled:
    with open(river_elevation_max_path) as f:
        river_elevation_max_m = float(json.load(f)["river_elevation_max_m"])
create_active_mask(
    sf, delta_domain, river_elevation_max_m, active_mask_elevation_buffer_m
)

# Water-level boundary on open sea only (landuse_on_grid == 200), as rule 12a.
with rasterio.open(landuse_on_grid_path) as _lu_src_bnd:
    _landuse_bnd = _lu_src_bnd.read(1)
set_sea_and_outflow_boundaries(
    sf,
    _landuse_bnd,
    len(delta_outflow_gdf) if delta_outflow_enabled else 0,
    outflow_buffer_m,
)

sf.roughness.create(roughness_list=[{"manning": "local_roughness"}])

# shared, round-invariant pieces: grid arrays, channel_mask, landuse
# Coast and channel in one water_like boundary so the mouth is never sealed.
# GridArrays copies dep/mask at construction, so it stays valid after the
# excavation. channel_mask (weir corridor and excavation limit) matches what
# rule 12a computes.
rivers_utm = rivers.to_crs(sf.crs)
grid = GridArrays.from_regular(sf.grid.data["dep"], sf.grid.data["mask"], sf.crs)
channel_mask = build_channel_mask_regular(
    rivers_utm, "width", grid.shape, grid.transform
)
landuse_on_grid = read_on_grid(landuse_on_grid_path, grid.shape)
ocean_mask_grid = landuse_on_grid == LANDUSE_SEA_CODE

# Regular dep before the excavation: the mesh cells' elevation for the weir tracer.
if grid.transform.e <= 0:
    raise ValueError("rule 11 expects the regular grid's rows from y0 upward")
dep_unexcavated = np.where(grid.valid_mask, grid.bed_elevation_m, np.nan).astype(
    np.float32
)

# Written to file: compute_max_inundation/compute_flood_progression take a path.
# Not weir-aware (no protected_pocket_mask before round 1).
_round_ocean_mask_path = calib_root / "ocean_mask_on_grid.tif"
with rasterio.open(
    _round_ocean_mask_path,
    "w",
    driver="GTiff",
    dtype="float32",
    count=1,
    height=ocean_mask_grid.shape[0],
    width=ocean_mask_grid.shape[1],
    crs=grid.crs,
    transform=grid.transform,
    nodata=FLOAT_NODATA,
) as _dst:
    _dst.write(np.where(ocean_mask_grid, np.float32(1.0), np.float32(FLOAT_NODATA)), 1)

# Centerline calibration cells: every grid cell a reach's centerline crosses
# Per cell from sfincs_map.nc, not observation points: a sparse point can miss
# a sharp spike at the discharge-injection cell.
cell_gdf = build_centerline_cells_regular(rivers_utm, grid.shape, grid.transform)
if cell_gdf.empty:
    raise RuntimeError(
        "No centerline calibration cells could be identified -- empty river network?"
    )
dem_at_cell = grid.bed_elevation_m[
    cell_gdf["row"].to_numpy(), cell_gdf["col"].to_numpy()
]
log.info(
    f"Centerline calibration cells: {len(cell_gdf)} across "
    f"{cell_gdf['reach_id'].nunique()} reach(es)"
)


# Per-cell cross-section zs sampling
# A cell's zs is the MAX over its channel cross-section: the shorter of the
# channel_mask runs along its row and column (the shorter is across the
# channel). Not their union: for a reach along one grid axis the other run is
# the whole reach, giving every cell the same global maximum. Each run extends
# one cell past channel_mask to the land cell the weir sits on. Axis-aligned,
# so inexact where the channel runs near-diagonally.
def _channel_run_through(mask_1d: np.ndarray, idx: int) -> np.ndarray:
    # idx is kept even if mask_1d[idx] is False.
    if not mask_1d[idx]:
        left = right = idx
    else:
        left = idx
        while left > 0 and mask_1d[left - 1]:
            left -= 1
        right = idx
        while right < len(mask_1d) - 1 and mask_1d[right + 1]:
            right += 1
    left = max(0, left - 1)
    right = min(len(mask_1d) - 1, right + 1)
    return np.arange(left, right + 1)


_cell_rows = cell_gdf["row"].to_numpy()
_cell_cols = cell_gdf["col"].to_numpy()
cell_cross_section_rowcol: list[
    np.ndarray
] = []  # one (n_i, 2) row/col array per cell_gdf row
for _r, _c in zip(_cell_rows, _cell_cols):
    _row_run_cols = _channel_run_through(channel_mask[_r, :], _c)
    _col_run_rows = _channel_run_through(channel_mask[:, _c], _r)
    if len(_row_run_cols) <= len(_col_run_rows):
        _rc = np.column_stack([np.full(len(_row_run_cols), _r), _row_run_cols])
    else:
        _rc = np.column_stack([_col_run_rows, np.full(len(_col_run_rows), _c)])
    cell_cross_section_rowcol.append(_rc)

# Deduplicated: adjacent centerline cells share cross-section cells.
_all_cross_section_rc = np.concatenate(cell_cross_section_rowcol, axis=0)
_unique_rc, _cross_section_inverse = np.unique(
    _all_cross_section_rc, axis=0, return_inverse=True
)
cross_section_unique_rows = _unique_rc[:, 0]
cross_section_unique_cols = _unique_rc[:, 1]
# cross_section_group_idx[i]: indices into the unique cells for cell i.
_group_sizes = [len(a) for a in cell_cross_section_rowcol]
_group_bounds = np.cumsum([0] + _group_sizes)
cross_section_group_idx = [
    _cross_section_inverse[_group_bounds[i] : _group_bounds[i + 1]]
    for i in range(len(cell_gdf))
]
log.info(
    f"Cross-section zs sampling: {len(cell_gdf)} centerline cell(s) map onto "
    f"{len(cross_section_unique_rows)} unique grid cell(s) total "
    f"(median cross-section width: {int(np.median(_group_sizes))} cell(s))"
)

# Mesh cells of the sampled regular cells and the map's cell layout, resolved once
# from the first round; the mesh is round-invariant.
map_cells = None
centerline_cells = None
cross_section_cells = (
    None  # (mesh cells read, per unique regular cell its positions among them)
)

# One cell per reach (nearest its along_m midpoint) for the timeseries plot.
# Positional (cell_gdf has a RangeIndex), so also column indices into final_zs.
_reach_along_mid = cell_gdf.groupby("reach_id")["along_m"].transform(
    lambda s: s.max() / 2.0
)
_dist_to_mid = (cell_gdf["along_m"] - _reach_along_mid).abs()
representative_cell_pos = _dist_to_mid.groupby(cell_gdf["reach_id"]).idxmin().to_numpy()
representative_reach_ids = cell_gdf.loc[representative_cell_pos, "reach_id"].to_numpy()


def _resolve_map(round_root: Path) -> None:
    global map_cells
    if map_cells is None:
        with xr.open_dataset(round_root / "sfincs_map.nc") as ds:
            map_cells = MapCells(ds, model_mesh(round_root))


def _mesh_cells_under(
    rows: np.ndarray, cols: np.ndarray, what: str
) -> list[np.ndarray]:
    # The mesh cells covering each regular cell, read off the paint grid; none
    # for an inactive regular cell outside the mesh, which reads NaN.
    k = paint_px_per_regular_cell
    out = []
    for r, c in zip(rows, cols):
        cells = np.unique(paint.cell[r * k : (r + 1) * k, c * k : (c + 1) * k])
        out.append(cells[cells >= 0])
    n_off = sum(u.size == 0 for u in out)
    if n_off == len(out):
        raise ValueError(f"every {what} cell lies outside the SFINCS mesh")
    if n_off:
        log.info(
            f"{n_off} of {len(out)} {what} cell(s) outside the SFINCS mesh (inactive): NaN"
        )
    return out


def _read_map_zs_at_cells(run_dir: Path, cells: np.ndarray):
    # `with` releases the handle; otherwise the next round's write fails on
    # Windows ("Permission denied").
    with xr.open_dataset(run_dir / "sfincs_map.nc") as ds:
        zs = map_cells.read(ds, "zs", cells).values
        times_s = (ds["time"].values - ds["time"].values[0]) / np.timedelta64(1, "s")
    return zs, times_s


def _read_zs_and_resolve(round_root: Path):
    # A centreline cell reads the mesh cell under it with the lowest subgrid bed:
    # the channel, not a bank cell of a refined reach.
    global centerline_cells
    _resolve_map(round_root)
    if centerline_cells is None:
        with xr.open_dataset(round_root / SUBGRID_FILE) as table:
            z_zmin = np.asarray(table["z_zmin"].values).ravel()
        under = _mesh_cells_under(
            cell_gdf["row"].to_numpy(), cell_gdf["col"].to_numpy(), "centreline"
        )
        centerline_cells = np.array(
            [u[np.argmin(z_zmin[u])] if u.size else -1 for u in under]
        )
        log.info(
            f"Resolved {len(centerline_cells):,} centerline cell(s) to SFINCS mesh cells"
        )
    on = centerline_cells >= 0
    zs_on, times_s = _read_map_zs_at_cells(round_root, centerline_cells[on])
    zs = np.full((zs_on.shape[0], centerline_cells.size), np.nan, dtype=zs_on.dtype)
    zs[:, on] = zs_on
    return zs, times_s


def _read_cross_section_period_max_zs(round_root: Path) -> np.ndarray:
    global cross_section_cells
    _resolve_map(round_root)
    if cross_section_cells is None:
        under = _mesh_cells_under(
            cross_section_unique_rows, cross_section_unique_cols, "cross-section"
        )
        cells, inverse = np.unique(np.concatenate(under), return_inverse=True)
        bounds = np.cumsum([0] + [len(u) for u in under])
        cross_section_cells = (
            cells,
            [inverse[bounds[i] : bounds[i + 1]] for i in range(len(under))],
        )
        log.info(f"Cross-section zs sampling: {len(cells):,} mesh cell(s)")
    cells, positions = cross_section_cells
    zs, _times_s = _read_map_zs_at_cells(round_root, cells)
    per_mesh_cell = compute_period_max_zs(zs)
    per_unique_cell_period_max = np.array(
        [np.nanmax(per_mesh_cell[p]) if p.size else np.nan for p in positions]
    )
    return np.array(
        [np.nanmax(per_unique_cell_period_max[idx]) for idx in cross_section_group_idx],
        dtype=np.float32,
    )


def _read_period_max_zs_field(round_root: Path) -> np.ndarray:
    # zsmax on the weir grid (NaN never wetted/inactive): the maximum over every
    # computational timestep (dtmaxout = whole run), not the hourly output, since
    # a weir overtops between outputs (basin 2433835: hourly max up to ~0.1 m
    # below zsmax at 1% of wet cells).
    _resolve_map(round_root)
    with xr.open_dataset(round_root / "sfincs_map.nc") as ds:
        zsmax = np.asarray(max_over_time(map_cells.read(ds, "zsmax")), dtype=np.float32)
    return paint.paint(zsmax, np.float32(np.nan))


def _run_calibration_round(round_label: str, round_root: Path):
    """Write and run whatever elevation/weir the caller just set up on the
    (shared) `sf` object, into round_root (the caller has already pointed
    sf.root at this via sf.root.set()) -- run_hr, then continued from its
    restart by calibration_run.chunk_hr while a centreline cell still has more
    than steady_check.tol_m to rise, at most calibration_max_hr (_continue_round). Each round starts cold (no restart chained across
    rounds -- the geometry changed between rounds, so resuming a previous
    round's dynamic state would be physically invalid).

    No convergence check: the per-cell water level used for calibration is
    each cell's own maximum over the full run (compute_period_max_zs), not a
    windowed-flatness "stabilized" value -- a persistent, non-damping
    oscillation at a discharge-injection cell never satisfies a flatness
    tolerance no matter how long the run is extended; the peak is exactly
    what calibration needs, converged or not."""
    _write_calibration_round(round_root)
    log.info(f"Running SFINCS calibration ({round_label}, {run_hr:.0f} h)")
    run_sfincs_subprocess(
        sfincs_exe,
        round_root,
        timeout_s,
        log,
        label=f"SFINCS calibration ({round_label})",
        n_threads=snakemake.threads,
    )

    # zs (single intersected cell) is for the timeseries plot only.
    zs, times_s = _read_zs_and_resolve(round_root)
    period_max_zs = _read_cross_section_period_max_zs(round_root)
    end_hr, chunk = run_hr, 1
    while end_hr < calibration_max_hr and _cells_rising(zs, times_s).any():
        next_hr = min(end_hr + calibration_chunk_hr, calibration_max_hr)
        _continue_round(round_label, round_root, chunk, end_hr, next_hr)
        zs_more, times_more_s = _read_zs_and_resolve(round_root)
        if times_more_s[0] != 0.0:
            raise ValueError(
                f"[{round_label}] continued map does not start at its restart time"
            )
        # The continued map's first frame is the restart state, already the last frame.
        zs = np.vstack([zs, zs_more[1:]])
        times_s = np.concatenate([times_s, end_hr * 3600.0 + times_more_s[1:]])
        period_max_zs = np.fmax(
            period_max_zs, _read_cross_section_period_max_zs(round_root)
        )
        end_hr, chunk = next_hr, chunk + 1
    # Cross-sections outside the mesh have no level.
    n_nan = int(np.isnan(period_max_zs).sum())
    log.info(
        f"[{round_label}] Period max water level (cross-section): "
        f"min={np.nanmin(period_max_zs):.3f} m, max={np.nanmax(period_max_zs):.3f} m, "
        f"median={np.nanmedian(period_max_zs):.3f} m, {n_nan} of {period_max_zs.size} "
        f"without a level (over {end_hr:.0f} h, {chunk} run(s))"
    )
    return period_max_zs, zs, times_s, end_hr


def _free_globals(*names: str) -> None:
    for name in names:
        globals().pop(name, None)
    gc.collect()


def _continue_round(
    round_label: str, round_root: Path, chunk: int, t0_hr: float, t1_hr: float
) -> None:
    # Earlier parts keep their maps under the chunk's name (SFINCS cannot
    # recreate a netCDF file left in place on Windows); the new map's zsmax
    # and zvolmax are raised to the whole run's.
    t0, t1 = tref + timedelta(hours=t0_hr), tref + timedelta(hours=t1_hr)
    rst = round_root / f"sfincs.{t0.strftime('%Y%m%d.%H%M%S')}.rst"
    if not rst.exists():
        raise FileNotFoundError(
            f"[{round_label}] restart to continue from not found: {rst}"
        )
    gc.collect()
    xr.backends.file_manager.FILE_CACHE.clear()
    earlier_map = round_root / f"sfincs_map_chunk{chunk:02d}.nc"
    os.replace(round_root / "sfincs_map.nc", earlier_map)
    os.replace(
        round_root / "sfincs_his.nc", round_root / f"sfincs_his_chunk{chunk:02d}.nc"
    )
    update_sfincs_inp(
        round_root / "sfincs.inp",
        {
            "tstart": t0.strftime("%Y%m%d %H%M%S"),
            "tstop": t1.strftime("%Y%m%d %H%M%S"),
            "rstfile": rst.name,
            "trstout": int(t1_hr * 3600),
            "dtrstout": 0,
            "dtmaxout": int((t1_hr - t0_hr) * 3600),
        },
        drop=("inifile", "ncinifile"),
    )
    log.info(
        f"[{round_label}] not steady at {t0_hr:.0f} h: continued from its restart to {t1_hr:.0f} h"
    )
    run_sfincs_subprocess(
        sfincs_exe,
        round_root,
        timeout_s,
        log,
        label=f"SFINCS calibration ({round_label}, part {chunk + 1})",
        n_threads=snakemake.threads,
    )
    rst.unlink()
    fold_max_fields(round_root / "sfincs_map.nc", earlier_map)


# The river exits' rating (src.river_exit); set once the GVF ran.
exit_rating_table = None


def _write_calibration_round(round_root: Path) -> None:
    sf.config.set("rstfile", None)
    sf.config.update(
        {
            "tstart": tref,
            "tstop": tstop,
            "trstout": trstout_s,
            "dtrstout": 0,
            "dtmaxout": trstout_s,
            "zsini": -9999.0,
        }
    )
    sf.write()
    write_weir_file(sf)  # crests at 1 cm, not hydromt_sfincs' 0.1 m
    twin.write(round_root)
    if exit_rating_table is not None:
        add_exit_levels(round_root, exit_rating_table, round_root / QTR_FILE)
    check_forcing_smoothness(round_root, snakemake.config["sfincs"]["forcing_checks"])


wgs84_bounds, domain_crs, domain_poly = load_domain(
    snakemake.input.spec_basins_meta, domain_gpkg_path
)

N_ROUNDS_AFTER_0 = 2 if verify_crests else 1
ROUND_TITLES = [
    "round 0 (estimated river bed, no SFINCS run)",
    "round 1 (confined, excavated)",
    "round 2 (verification, real crests)",
]


def _start_round(round_idx: int) -> Path:
    # One directory per round: reusing filenames fails SFINCS's netCDF creation
    # on Windows ("Permission denied"/"NetCDF: Not a valid ID") once a previous
    # round's diagnostics read them.
    round_root = calib_root / f"round{round_idx}"
    round_root.mkdir(parents=True, exist_ok=True)
    sf.root.set(round_root)
    return round_root


def _create_subgrid(
    elevation_list: list[dict],
    round_label: str,
    regular_elevation_list: list[dict] | None = None,
    production: bool = False,
) -> None:
    # Each round's diagnostics read its own dep_subgrid.tif (regular subgrid
    # pixels, from regular_elevation_list); a round whose inputs equal the
    # previous round's (round 2) reuses that round's table. The channel's
    # channel_manning_n is already in roughness.tif (rule 09). Round 1's level
    # geotiffs feed the pocket cap (LevelSubgrid); manning_subgrid.tif is read
    # only from the production table's copy in the skeleton.
    roughness_list = [{"manning": "local_roughness_native"}]
    log.info(f"[{round_label}] memory before the subgrid: {memory_status()}")
    sources = [
        d["elevation"] for d in elevation_list + (regular_elevation_list or [])
    ] + [d["manning"] for d in roughness_list]
    built = subgrid_builder.create(
        sorted({Path(local_catalog[name]["uri"]) for name in sources}),
        elevation_list=elevation_list,
        regular_elevation_list=regular_elevation_list,
        roughness_list=roughness_list,
        river_list=[],
        nr_subgrid_pixels=nr_subgrid_pixels,
        nr_levels=nr_levels,
        write_dep_tif=True,
        write_man_tif=production,
        write_level_tifs=not production,
        nrmax=nrmax,
    )
    log.info(
        f"[{round_label}] Subgrid table {'created' if built else 'reused'}: pixels per level "
        f"{ {lev: f'{mesh_levels.cell_m(lev - 1) / pixels_per_side(mesh_levels.cell_m(lev - 1), subgrid_pixel_max_m):g} m' for lev in pocket_cap_level_paths} }"
    )


def _set_weir(
    weir_gdf: gpd.GeoDataFrame,
    weir_diagnostics: dict,
    round_label: str,
    description: str,
) -> None:
    if weir_diagnostics.get("applicable", True) and not weir_gdf.empty:
        sf.weirs.set(weir_gdf, merge=False)
        log.info(f"[{round_label}] Weir set: {len(weir_gdf)} segment(s), {description}")
    else:
        log.warning(
            f"[{round_label}] Coastal protection weir: not applicable -- this round is not confined"
        )


def _update_reach_columns(
    river_depth_m: np.ndarray, weir_crest: np.ndarray | None = None
) -> None:
    # Median, so a mouth reach's forced river_depth_m=0 last cell does not skew it.
    cell_state = cell_gdf[["reach_id"]].assign(river_depth_m=river_depth_m)
    if weir_crest is not None:
        cell_state = cell_state.assign(crest=weir_crest)
    reach_medians = cell_state.groupby("reach_id").median()
    rivers["river_depth_m"] = (
        rivers["reach_id"].astype(str).map(reach_medians["river_depth_m"])
    )
    if weir_crest is not None:
        rivers["weir_crest_calibrated_m"] = (
            rivers["reach_id"].astype(str).map(reach_medians["crest"])
        )
        rivers_utm["weir_crest_calibrated_m"] = (
            rivers_utm["reach_id"].astype(str).map(reach_medians["crest"])
        )


def _write_calibration_state(
    round_root: Path, river_depth_m: np.ndarray, weir_crest: np.ndarray, zs: np.ndarray
) -> None:
    cell_gdf.drop(columns="geometry").assign(
        dem_m=dem_at_cell,
        river_depth_m=river_depth_m,
        weir_crest_m=weir_crest,
        zs_m=zs,
    ).to_csv(round_root / "calibration_state.csv", index=False)


def _round_diagnostics(
    round_idx: int,
    round_root: Path,
    final_zs: np.ndarray,
    final_times_s: np.ndarray,
    weir_gdf: gpd.GeoDataFrame,
    crest_gap_crest_on_grid: np.ndarray | None = None,
) -> None:
    # Run before the next round's sf.write(). crest_gap_crest_on_grid: last
    # round only, with the production crests.
    round_label = ROUND_TITLES[round_idx]
    run = f"calib_r{round_idx}"
    out = snakemake.output

    plot_run_forcing(
        round_root,
        getattr(out, f"plot_forcing_r{round_idx}"),
        basin_id,
        run,
        span=(
            pd.Timestamp(tref),
            pd.Timestamp(tref + timedelta(hours=round_end_hr[round_idx])),
        ),
    )
    da_hmax, _da_dep = compute_max_inundation(
        round_root,
        land_bed_level(round_root, _round_ocean_mask_path),
        hmin=0.0,
    )
    if da_hmax is None:
        raise RuntimeError(
            f"[{round_label}] no zsmax in the SFINCS output of {round_root}"
        )
    plot_max_inundation_map(
        da_hmax,
        domain_poly,
        str(land_mask_path),
        str(river_network_path),
        str(getattr(out, f"plot_max_depth_r{round_idx}")),
        basin_id=basin_id,
        run_label=run,
    )
    # Water level at one centreline cell per reach, for the analysis figures.
    pd.DataFrame(
        final_zs[:, representative_cell_pos],
        columns=[f"reach {reach_id}" for reach_id in representative_reach_ids],
    ).assign(time_s=final_times_s).to_csv(
        getattr(out, f"water_level_r{round_idx}"), index=False
    )
    if round_idx == N_ROUNDS_AFTER_0:
        # Production crest on each edge's water-side cell; all-NaN when the weir
        # is not applicable (no ocean cells) or has no seaward edge.
        crest = (
            np.full(weir_grid.shape, np.nan, dtype=np.float32)
            if crest_gap_crest_on_grid is None
            else crest_gap_crest_on_grid
        )
        write_float_raster(out.crest_on_grid, crest, weir_grid.transform, weir_grid.crs)
    log.info(f"[{round_label}] Diagnostics written")


def _edge_crest_on_grid(weir_diagnostics: dict) -> np.ndarray | None:
    # Production crest on each edge's water-side cell, NaN elsewhere; None
    # when the weir is not applicable.
    edge_mask = weir_diagnostics.get("edge_water_side_mask")
    if edge_mask is None:
        return None
    return np.where(edge_mask, weir_diagnostics["crest_surface"], np.nan).astype(
        np.float32
    )


# round 0: river bed from the water-surface slope (no SFINCS run)
round_label = ROUND_TITLES[0]
round_root = _start_round(0)

# Design discharge for the depth (GloFAS mean or bankfull at the seed
# crossings), routed through the network exactly as q_calib is; rule 10's
# surface and slope set the level and the depth.
_cx, _cy = cell_gdf["x"].to_numpy(), cell_gdf["y"].to_numpy()


def _round0_bed(share_override: dict):
    bed, q_d, seeds, q_m = estimate_river_bed_from_files(
        rivers,
        river_forcing_path,
        snakemake.input.water_surface,
        snakemake.input.sword_regions,
        wgs84_bounds,
        sf.crs,
        sea_level_m=calm_sea_level_m,
        gebco_min_depth_m=gebco_min_depth_m,
        manning_n=channel_manning_n,
        surface_cfg=water_surface_cfg,
        cfg=bed_cfg,
        share_override=share_override,
        grid_def=grid_def,
        split_width_exponent=split_width_exponent,
    )
    # Bed and level at the centreline cells, by along-reach distance.
    bed_cell = values_at_points(bed.net, bed.bed_m, cell_gdf["reach_id"], _cx, _cy)
    zs_cell = values_at_points(bed.net, bed.level_m, cell_gdf["reach_id"], _cx, _cy)
    if depth_scale != 1.0:
        # Sensitivity runs only: scale the depth below the surface, not the surface.
        bed_cell = zs_cell - depth_scale * (zs_cell - bed_cell)
    return bed, q_d, seeds, q_m, bed_cell, zs_cell


# Side arms deeper than the reach they split from take too much discharge:
# their share is capped and the routing and bed redone (src.river_network.cap_side_arm_shares).
# Depth below rule 10's surface, the depth the bed was cut with: the DEM over
# water is not the surface (1416812 west arm 12210000035: 7.8 m below the DEM
# against its parent's 6.1 m, 9.2 m below the surface against 8.6 m).
for _it in range(int(side_arm_cap["max_iterations"]) + 1):
    river_bed, q_design, _seed_q, q_mean, rivbed_cell, round0_zs = _round0_bed(
        split_override
    )
    _depth = (
        pd.Series(np.maximum(round0_zs - rivbed_cell, 0.0))
        .groupby(cell_gdf["reach_id"].map(normalize_reach_id).to_numpy())
        .median()
    )
    split_override, _capped = cap_side_arm_shares(
        rivers,
        _depth.to_dict(),
        split_override,
        split_width_exponent,
        float(side_arm_cap["tol_m"]),
    )
    if not _capped:
        break
    log.info(f"[{round_label}] Side-arm cap, pass {_it + 1}: {_capped}")
else:
    raise RuntimeError(
        f"side arms still deeper than their parent after {side_arm_cap['max_iterations']} "
        "passes: raise river_depth_modelling.side_arm_cap.max_iterations or set river_processing.split_override"
    )
(round_root / "split_override.json").write_text(json.dumps(split_override, indent=1))
if depth_scale != 1.0:
    log.warning(f"[{round_label}] Bed depth scaled by depth_scale = {depth_scale:g}")
rivers["q_design_m3s"] = q_design
rivers["q_mean_m3s"] = q_mean
log.info(
    f"[{round_label}] Design discharge for the depth ({bed_cfg['design_discharge']}, GloFAS): seeds "
    f"{ {k: round(v) for k, v in _seed_q.items()} }, {int((q_design > 0).sum())}/{len(rivers)} reach(es) with Q > 0"
)
_missing = ~np.isfinite(rivbed_cell)
if _missing.any():
    log.warning(
        f"[{round_label}] {int(_missing.sum())} centreline cell(s) without an estimated bed -- left at the DEM"
    )
    rivbed_cell = np.where(_missing, dem_at_cell, rivbed_cell)
rivdph_current = np.maximum(dem_at_cell - rivbed_cell, 0.0)

# Calibration discharge, routed with the capped shares.
q_calib = accumulate_discharge(
    rivers,
    seed_q,
    adjacency,
    share_override=split_override,
    width_exponent=split_width_exponent,
)
rivers["q_calib"] = q_calib
log.info(
    f"Calibration discharge: {int((q_calib > 0).sum())}/{len(rivers)} reach(es) "
    f"with Q > 0, max Q = {q_calib.max():.1f} m3/s"
)
log.info(
    f"[{round_label}] Bed at {len(cell_gdf):,} centreline cell(s): depth below the conditioned DEM "
    f"median {np.nanmedian(rivdph_current):.2f} m, max {np.nanmax(rivdph_current):.2f} m"
)

# Node table (declared output) and its GeoPackage twin.
_bed_dir = Path(snakemake.output.river_bed_nodes).parent
_bed_dir.mkdir(parents=True, exist_ok=True)
_bed_table = river_bed.node_table()
_bed_table.to_csv(_bed_dir / f"{basin_id}_river_bed_nodes.csv", index=False)
gpd.GeoDataFrame(
    _bed_table,
    geometry=gpd.points_from_xy(_bed_table["x"], _bed_table["y"]),
    crs=sf.crs,
).to_file(_bed_dir / f"{basin_id}_river_bed_nodes.gpkg", driver="GPKG")
_per_reach = _bed_table.groupby("reach_id").agg(
    water_slope=("slope", "median"),
    water_level_m=("level_m", "median"),
    mean_flow_depth_m=("depth_m", "median"),
    depth_on_slope_floor=("on_floor", "mean"),
)
for _col in _per_reach.columns:
    rivers[_col] = rivers["reach_id"].map(normalize_reach_id).map(_per_reach[_col])
log.info(f"[{round_label}] River-bed diagnostics written to {_bed_dir}")

_update_reach_columns(rivdph_current)
# Round 0 is the estimated bed itself; its state carries that depth for the profiles.
_write_calibration_state(
    round_root,
    river_depth_m=rivdph_current,
    weir_crest=np.full(len(cell_gdf), np.nan),
    zs=round0_zs,
)

# River depth and forward check per node pair, and the model region, for the
# analysis figures of the network.
depth_segments(river_bed, crs=sf.crs).to_file(
    snakemake.output.depth_segments, driver="GPKG"
)
sf.region.to_crs(sf.crs).to_file(snakemake.output.model_region, driver="GPKG")

# excavation (shared by rounds 1 and 2)
# One anchor per centerline cell: rivbed = DEM_at_cell - river_depth_m.
zbed_anchors = cell_gdf.assign(rivbed=rivbed_cell)

# Burned on the subgrid's own pixel grid: hydromt resampling another grid leaks
# excavated sub-pixels past channel_mask, and SFINCS's subgrid zb is about the
# MINIMUM sub-pixel elevation, so a few leaked pixels deepen a whole cell.
# natural_dem_path floors the burn: anchor interpolation can overshoot.
# Rule 13 uses this raster unresampled.
subgrid_transform = grid.transform * Affine.scale(1.0 / nr_subgrid_pixels)
subgrid_shape = (grid.shape[0] * nr_subgrid_pixels, grid.shape[1] * nr_subgrid_pixels)
burned_arr_subgrid, transform_subgrid, terrain_subgrid, stats_subgrid = (
    burn_river_channel(
        rivers=rivers_utm,
        zbed_anchors=zbed_anchors,
        natural_dem_path=elevation_path,
        utm_crs=sf.crs,
        resolution_m=grid.cell_size_m / nr_subgrid_pixels,
        out_transform=subgrid_transform,
        out_shape=subgrid_shape,
    )
)
# A reach's buf_poly can rasterize edge pixels outside channel_mask.
burned_arr_subgrid = constrain_to_coarse_channel_mask(
    burned_arr_subgrid,
    transform_subgrid,
    sf.crs,
    channel_mask,
    grid.transform,
)


def _write_subgrid_raster(path: Path, arr: np.ndarray) -> None:
    # On the subgrid pixel grid, NaN as nodata: an overlay over the elevation
    # sources that follow it in a subgrid elevation_list.
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        dtype="float32",
        width=arr.shape[1],
        height=arr.shape[0],
        count=1,
        crs=sf.crs,
        transform=transform_subgrid,
        nodata=FLOAT_NODATA,
        compress="deflate",
        tiled=True,
    ) as dst:
        dst.write(np.where(np.isnan(arr), FLOAT_NODATA, arr).astype(np.float32), 1)


_write_subgrid_raster(river_burned_subgrid_path, burned_arr_subgrid)
log.info(
    f"Written: {river_burned_subgrid_path} ({stats_subgrid['n_reaches_burned']} reach(es) burned, "
    f"{int(np.isfinite(burned_arr_subgrid).sum()):,} subgrid pixel(s) @ "
    f"{grid.cell_size_m / nr_subgrid_pixels:g} m)"
)

# Main-grid dep of channel cells: per-cell MEAN of the burned subgrid, so a
# channel narrower than a cell lowers it in proportion to its area.
burned_arr_sfincs = mean_elevation_on_coarse_grid(
    burned_arr_subgrid,
    terrain_subgrid,
    nr_subgrid_pixels,
)
del terrain_subgrid
valid_burn = np.isfinite(burned_arr_sfincs)
sf.grid.data["dep"].values[valid_burn] = burned_arr_sfincs[valid_burn]
log.info(
    f"Excavated {int(valid_burn.sum()):,} cell(s) on the main grid "
    f"(per-cell mean of the subgrid burn)"
)
del burned_arr_subgrid

# The mesh of every later run (src.mesh_build): the burned channels plus a bank
# buffer and the coast band refined, active cells and boundary codes from the
# regular grid's mask.
mesh_info = build_mesh(
    twin.qt,
    grid_def,
    np.asarray(sf.grid.mask.values),
    landuse_on_grid,
    river_burned_subgrid_path,
    mesh_spec,
)[1]
mesh = twin.adopt_built_mesh()
with open(calib_root / "mesh_info.json", "w") as _f:
    json.dump(mesh_info, _f, indent=1)
log.info(
    f"Mesh: {mesh.n_cells:,} active cell(s), by size (m) {mesh_info['cell_sizes_m']}; "
    f"channel cells {mesh_info['channel_cell_m']:g} m, coast {mesh_info['coast_cell_m']:g} m, "
    f"base {mesh_info['base_cell_m']:g} m"
)

# The weirs are traced on the mesh painted at its finest cell size (src.mesh_paint),
# so every class boundary lies on a mesh face; per cell, channel = any of its
# pixels in channel_mask, land use = its most frequent class.
paint = PaintGrid(mesh)
paint_px_per_regular_cell = int(round(grid.cell_size_m / paint.dx))
if not np.isclose(paint_px_per_regular_cell * paint.dx, grid.cell_size_m):
    raise ValueError(
        f"finest mesh cell {paint.dx:g} m does not divide the regular cell {grid.cell_size_m:g} m"
    )


def _regular_cell_mean(values: np.ndarray) -> np.ndarray:
    # Per mesh cell, the mean of the finite regular cells under it (NaN if none).
    k = paint_px_per_regular_cell
    up = np.repeat(np.repeat(values.astype(np.float32), k, 0), k, 1)
    on_paint = np.full(paint.shape, np.nan, dtype=np.float32)
    h, w = min(up.shape[0], paint.shape[0]), min(up.shape[1], paint.shape[1])
    on_paint[:h, :w] = up[:h, :w]
    finite = np.isfinite(on_paint)
    count = paint.per_cell(finite.astype(np.float32), "mean")
    total = paint.per_cell(np.where(finite, on_paint, 0.0), "mean")
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(count > 0, total / count, np.nan).astype(np.float32)


weir_grid = paint.grid_arrays(sf.crs, _regular_cell_mean(dep_unexcavated))
weir_channel_cells = channel_cells_on_mesh(rivers_utm, "width", paint)
weir_channel_mask = paint.paint(weir_channel_cells, False)
# A river exit holds the corridor the weir encloses; a held cell behind the weir would
# flood the land beside it, and every corridor face towards those cells carries the weir.
_exit_xy = delta_outflow_gdf.to_crs(sf.crs).geometry
_exit_bank = exit_cells(
    mesh.x,
    mesh.y,
    mesh.mask,
    np.c_[_exit_xy.x, _exit_xy.y],
    outflow_buffer_m + np.asarray(mesh.size) * np.sqrt(0.5),
) & ~np.asarray(weir_channel_cells, bool)
twin.close_boundary_cells(np.flatnonzero(_exit_bank))
mesh_info["cells_exit_bank_closed"] = int(_exit_bank.sum())
with open(calib_root / "mesh_info.json", "w") as _f:
    json.dump(mesh_info, _f, indent=1)
if _exit_bank.any():
    log.info(
        f"River exits: {int(_exit_bank.sum())} water-level cell(s) outside the weir corridor closed"
    )
weir_landuse = paint.paint(paint.sample_raster(landuse_on_grid_path, "mode"), 0).astype(
    landuse_on_grid.dtype
)
# The tracer counts the smallest kept component in paint pixels.
min_component_px = int(round(min_component_area_m2 / paint.dx**2))
# Excavated, for readers of sfincs.nc (SFINCS itself uses the subgrid table).
twin.set_cell_elevation(
    _regular_cell_mean(np.where(grid.valid_mask, sf.grid.data["dep"].values, np.nan))
)

# Confinement weir (round 1): all-NaN water_side_crest_on_grid puts
# every edge at weir_crest_m. channel_mask_gap_free=True: the mask is
# all_touched, so close_gaps() is skipped and the weir hugs the corridor; the
# production weir uses the same flag, so all rounds share one geometry.
confinement_weir_gdf, confinement_weir_diagnostics = build_coastal_protection_weir(
    weir_grid,
    weir_landuse,
    weir_channel_mask,
    weir_crest_m,
    min_component_px,
    weir_par1,
    water_side_crest_on_grid=np.full(weir_grid.shape, np.nan, dtype=np.float32),
    channel_mask_gap_free=True,
    unprotected_ocean_wetlands=unprotected_ocean_wetlands,
)
confinement_weir_gdf = paint.to_faces(confinement_weir_gdf, uniform=("elevation",))

# Dike position with unprotected_ocean_wetlands off vs on, for the analysis
# figure. The other setting is traced only for that, never simulated or exported.
log.info(
    f"Tracing the weir with unprotected_ocean_wetlands={not unprotected_ocean_wetlands} "
    f"(diagnostic only, not simulated)"
)
_alt_weir_gdf, _ = build_coastal_protection_weir(
    weir_grid,
    weir_landuse,
    weir_channel_mask,
    weir_crest_m,
    min_component_px,
    weir_par1,
    water_side_crest_on_grid=np.full(weir_grid.shape, np.nan, dtype=np.float32),
    channel_mask_gap_free=True,
    unprotected_ocean_wetlands=not unprotected_ocean_wetlands,
)
_alt_weir_gdf = paint.to_faces(_alt_weir_gdf, uniform=("elevation",))
_weir_off, _weir_on = (
    (_alt_weir_gdf, confinement_weir_gdf)
    if unprotected_ocean_wetlands
    else (confinement_weir_gdf, _alt_weir_gdf)
)
_weir_off.to_file(snakemake.output.dike_wetlands_off, driver="GPKG")
_weir_on.to_file(snakemake.output.dike_wetlands_on, driver="GPKG")
write_float_raster(
    snakemake.output.ocean_wetland_mask,
    ocean_linked_wetland_mask(
        weir_landuse, weir_landuse == LANDUSE_SEA_CODE, weir_grid
    ).astype(np.float32),
    weir_grid.transform,
    weir_grid.crs,
)

_set_weir(
    confinement_weir_gdf,
    confinement_weir_diagnostics,
    ROUND_TITLES[1],
    f"uniform confinement crest={weir_crest_m:.0f} m",
)

excavated_subgrid_elevation_list = [
    {"elevation": "local_river_burned_subgrid"},
    {"elevation": "local_elevation_conditioned"},
]

# calibration forcing for rounds 1 and 2: rivers ramped over ramp_hr, then held
# Sea: each station's storm tide at the FLOPROS coastal RP (linear in RP
# between COAST-RP's tabulated RPs, MDT-corrected, rounded to 1 cm), ramped in
# and held, set up below once the run length is known. The coast amplifies the boundary level (shoaling, reflection off the
# dike, bays): basin 2433835 reaches ~0.8 m at the dike under a 0.4 m boundary,
# so coastal crests come from the simulated level at the dike. River and surge
# both at protection RP is conservative near the mouth.
with xr.open_dataset(surge_forcing_path, decode_times=False) as _sds:
    _surge_stations = gpd.GeoDataFrame(
        {"index": range(_sds.sizes["station"])},
        geometry=gpd.points_from_xy(_sds["longitude"].values, _sds["latitude"].values),
        crs="EPSG:4326",
    )
    coastal_design_peaks = (
        np.asarray(
            storm_tide_at_rp_interpolated(_sds, surge_protection_rp_yr), dtype=float
        )
        if surge_protection_rp_yr is not None
        else np.full(_sds.sizes["station"], calm_sea_level_m)
    )

# Initial condition: river channel cells at the steady level of the mean
# discharge on round 0's bed, not dry: a dry channel fills with a transient
# wave that the run maximum would add to the riverbank crests, as it would for
# dry coastal cells. The sea starts calm, as its boundary does.
_mean_level_nodes = gpd.GeoDataFrame(
    {"level_m": river_bed.mean_level_m},
    geometry=gpd.points_from_xy(river_bed.net.node_x, river_bed.net.node_y),
    crs=sf.crs,
)
# On the paint grid, then per mesh cell: sea cells start AT calm_sea_level_m, not
# bone-dry (a coastal cell starting dry fills with a transient spike above its
# settled level, which the run maximum would add to its crest); sea cells
# outside the main ocean component below that level start dry, as in rule 12a.
_sea_cells = paint.sample_raster(landuse_on_grid_path, "mode") == LANDUSE_SEA_CODE
twin.zsini, _n_fix_zsini, _n_river_zsini = initial_levels_on_mesh(
    paint,
    twin.cell_elevation(),
    paint.paint(_sea_cells, False),
    calm_sea_level_m,
    _mean_level_nodes[np.isfinite(_mean_level_nodes["level_m"])],
    weir_channel_mask,
)
if _n_fix_zsini > 0:
    log.info(
        f"zsini connectivity fix: {_n_fix_zsini} isolated wet sea pixel(s) set to the bed"
    )
log.info(
    f"Initial conditions: {int(np.isfinite(twin.zsini).sum()):,} wet mesh cell(s) "
    f"({_n_river_zsini:,} river channel pixel(s) at the mean-discharge level); "
    f"sea at {calm_sea_level_m:+.2f} m; land dry"
)

# Rivers: each crossing from its reach's mean discharge (the flow that holds
# zsini's river level) to its calibration discharge.
reach_q = dict(zip(rivers["reach_id"].astype(str), q_calib))
reach_q_start = dict(zip(rivers["reach_id"].astype(str), rivers["q_mean_m3s"]))
with xr.open_dataset(river_forcing_path, decode_times=False) as river_ds:
    # Crossings on a seed that flows out of the network inject nothing.
    active = river_ds["has_glofas"].values.astype(bool) & ~outflow_crossing_mask(
        river_ds, rivers
    )
    inside_ids = (
        river_ds["inside_reach_id"].values[active]
        if "inside_reach_id" in river_ds
        else []
    )
    cross_lons = river_ds["longitude"].values[active]
    cross_lats = river_ds["latitude"].values[active]

crossing_q = [reach_q.get(str(reach_id), np.nan) for reach_id in inside_ids]
crossing_q_start = [reach_q_start.get(str(reach_id), np.nan) for reach_id in inside_ids]
crossings_gdf = gpd.GeoDataFrame(
    {"index": range(len(crossing_q))},
    geometry=gpd.points_from_xy(cross_lons, cross_lats),
    crs="EPSG:4326",
)
valid = np.isfinite(crossing_q)
crossings_gdf = crossings_gdf[valid].reset_index(drop=True)
crossing_q = np.asarray(crossing_q)[valid]
crossing_q_start = np.asarray(crossing_q_start, dtype=float)[valid]
inside_ids_valid = (
    np.asarray(inside_ids)[valid] if len(inside_ids) else [None] * len(crossing_q)
)

if crossings_gdf.empty:
    raise RuntimeError(
        "No discharge crossings resolved to a calibration discharge -- cannot calibrate"
    )

# Run length: no estimate of the travel or settling time (steep rivers settle
# within hours, rivers under backwater only after days: 3279946 about 180 h),
# a short first run continued until steady (_run_calibration_round).
calibration_first_hr = float(calibration_run_cfg["first_hr"])
calibration_chunk_hr = float(calibration_run_cfg["chunk_hr"])
calibration_max_hr = float(np.floor(float(calibration_run_cfg["max_days"]) * 24.0))
_window_hr = float(steady_check_cfg["window_hr"])
if calibration_first_hr < 3.0 * _window_hr:
    raise ValueError(
        f"calibration_run.first_hr ({calibration_first_hr:g} h) must be at least 3 x steady_check.window_hr "
        f"({3.0 * _window_hr:g} h): the steady check extrapolates from the last three window means"
    )
if calibration_chunk_hr <= 0.0:
    raise ValueError(
        f"calibration_run.chunk_hr must be positive, got {calibration_chunk_hr:g}"
    )
run_hr = float(np.ceil(ramp_hr + calibration_first_hr))
if run_hr > calibration_max_hr:
    raise ValueError(
        f"ramp_hr + calibration_run.first_hr ({run_hr:g} h) exceeds calibration_run.max_days "
        f"({calibration_max_hr:g} h)"
    )
log.info(
    f"Calibration run: {ramp_hr:g} h ramp + {calibration_first_hr:g} h, then {calibration_chunk_hr:g} h "
    f"restarts until steady, at most {calibration_max_hr:g} h"
)

tstop = tref + timedelta(hours=run_hr)
trstout_s = int(run_hr * 3600)
# The forcing spans the longest allowed run: a round not steady at run_hr
# continues from its restart (_continue_round).
forcing_stop = tref + timedelta(hours=calibration_max_hr)
sf.config.update({"tstop": forcing_stop, "dtmaxout": trstout_s, "trstout": trstout_s})
round_end_hr: dict[int, float] = {}

calib_times = pd.date_range(tref, forcing_stop, periods=int(calibration_max_hr) + 1)
_ramp_frac = cosine_ramp(
    np.linspace(0.0, calibration_max_hr, len(calib_times)), 0.0, ramp_hr
)[:, None]
_start_q = np.where(np.isfinite(crossing_q_start), crossing_q_start, 0.0)
dis_values = _start_q[None, :] + (crossing_q[None, :] - _start_q[None, :]) * _ramp_frac
dis_df = pd.DataFrame(
    dis_values, index=calib_times, columns=crossings_gdf["index"].to_numpy()
)

# Snap to the crossing reach's centerline cell: an unsnapped point can land in
# a floodplain cell without conveyance (basin 4267691: 369 m water level in
# round 0). Own reach first, else nearest cell of any reach.
crossings_filt = place_discharge_points(
    sf,
    crossings_gdf,
    dis_df,
    cell_gdf,
    inside_ids_valid,
    resolution_m,
    rivers_utm,
    mesh_water=(mesh, weir_channel_cells | _sea_cells),
)
dis_df = dis_df[crossings_filt["index"].to_numpy()]
log.info(
    f"Discharge forcing: {len(crossings_filt)} source point(s), cosine-ramped from the mean discharge to the "
    f"calibration discharge over {ramp_hr:g} h, held for the remaining {run_hr - ramp_hr:.0f} h"
)

# For round 2's crest gap map.
crossings_utm = crossings_filt.to_crs(grid.crs)
crossings_utm.to_file(snakemake.output.discharge_points, driver="GPKG")

sf.water_level.create_boundary_points_from_mask(bnd_dist=5000.0)
if surge_protection_rp_yr is not None:
    # Held at the peak rather than the event's storm-tide wave: a wave touches
    # its peak for about an hour at the boundary, too short to fill bays and
    # lagoons to it, and would have to be timed against the river peak.
    # Ramped from the calm level, where the sea starts, with the rivers'
    # half-cosine, so no front is sent in; hourly samples, so the ramp's end
    # reaches the peak exactly.
    _surge_time_hr = np.arange(0.0, calibration_max_hr + 1e-9, 1.0)
    _blend = cosine_ramp(_surge_time_hr, 0.0, ramp_hr)
    _sea = np.round(
        calm_sea_level_m
        + _blend[None, :] * (coastal_design_peaks[:, None] - calm_sea_level_m),
        2,
    )
    sf.water_level.create(
        timeseries=pd.DataFrame(
            _sea.T,
            index=pd.DatetimeIndex(
                [tref + timedelta(hours=float(h)) for h in _surge_time_hr]
            ),
            columns=range(len(_surge_stations)),
        ),
        locations=_surge_stations,
        buffer=water_level_buffer_m,
        merge=False,
    )
    log.info(
        f"Rounds 1-2 coastal forcing: RP {surge_protection_rp_yr:.1f} storm tide at "
        f"{len(_surge_stations)} station(s), {coastal_design_peaks.min():+.2f}..{coastal_design_peaks.max():+.2f} m, "
        f"half-cosine ramped from {calm_sea_level_m:+.2f} m over {ramp_hr:g} h, then held to {run_hr:.0f} h"
    )
else:
    sf.water_level.create_timeseries(shape="constant", offset=calm_sea_level_m)
    log.warning(
        f"No coastal protection RP -- rounds 1-2 keep the steady calm-sea boundary at {calm_sea_level_m:+.4f} m"
    )
# The GVF's sea ends take the held level of the closest of these forcing points; set before
# round 1 whether or not it runs, so crest_source gvf uses the same points.
sea_forcing_points = sf.water_level.gdf.to_crs(sf.crs)
sea_forcing_level_m = sf.water_level.data["bzs"].isel(time=-1).to_numpy()
if sea_forcing_level_m.shape != (len(sea_forcing_points),):
    raise RuntimeError(
        f"water-level forcing: {len(sea_forcing_points)} point(s) but bzs levels of shape {sea_forcing_level_m.shape}"
    )


def _window_means(
    zs: np.ndarray, times_s: np.ndarray
) -> tuple[np.ndarray, np.ndarray, int]:
    # Trailing means over window_hr: steep reaches carry hourly noise of up to
    # metres around a settled mean, which single snapshots would flag.
    dt_s = float(np.median(np.diff(times_s)))
    k = max(1, int(round(float(steady_check_cfg["window_hr"]) * 3600.0 / dt_s)))
    csum = np.cumsum(np.vstack([np.zeros((1, zs.shape[1])), zs]), axis=0)
    return (csum[k:] - csum[:-k]) / k, times_s[k - 1 :], k


def _rise_still_to_come(
    round_label: str, zs: np.ndarray, times_s: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    # A slowly shrinking rise passes a test on the last window alone while the
    # levels still have several times that to go (3279946: x0.73 per 12 h).
    zs_mean, times_mean_s, k = _window_means(zs, times_s)
    if zs_mean.shape[0] <= 2 * k:
        raise ValueError(
            f"[{round_label}] steady_check needs a run longer than 3 x window_hr "
            f"({3 * float(steady_check_cfg['window_hr']):g} h)"
        )
    last_means = zs_mean[[-1 - 2 * k, -1 - k, -1]]
    remaining = remaining_rise_m(last_means, float(steady_check_cfg["ratio_max"]))
    return zs_mean, times_mean_s, last_means, remaining


def _cells_rising(zs: np.ndarray, times_s: np.ndarray) -> np.ndarray:
    _zs_mean, _t, _last, remaining = _rise_still_to_come("calibration", zs, times_s)
    return np.isfinite(remaining) & (remaining > float(steady_check_cfg["tol_m"]))


def _steady_check(
    round_label: str, final_zs: np.ndarray, final_times_s: np.ndarray, end_hr: float
) -> None:
    window_hr = float(steady_check_cfg["window_hr"])
    tol_m = float(steady_check_cfg["tol_m"])
    ratio_max = float(steady_check_cfg["ratio_max"])
    zs_mean, times_mean_s, last_means, remaining = _rise_still_to_come(
        round_label, final_zs, final_times_s
    )
    rise = last_means[2] - last_means[1]
    rising = np.isfinite(remaining) & (remaining > tol_m)
    msg = (
        f"[{round_label}] {int(rising.sum())}/{remaining.size} centreline cell(s) still to rise more than "
        f"{tol_m:g} m after the run end, extrapolated from the last three {window_hr:g} h means "
        f"(max {np.nanmax(remaining):+.2f} m; last {window_hr:g} h rose up to {np.nanmax(rise):+.2f} m)"
    )
    # Per cell, the last time its mean level was further than tol_m from the
    # end mean: how long the run actually took to settle (0 if never off).
    off = np.abs(zs_mean - zs_mean[-1]) > tol_m
    last_off = np.where(
        off.any(axis=0),
        times_mean_s[off.shape[0] - 1 - np.argmax(off[::-1], axis=0)] / 3600.0,
        0.0,
    )
    pd.DataFrame(
        {
            "t_steady_p95_hr": [float(np.nanpercentile(last_off, 95))],
            "t_steady_max_hr": [float(np.nanmax(last_off))],
            "run_hr": [end_hr],
            "window_hr": [window_hr],
            "tol_m": [tol_m],
            "ratio_max": [ratio_max],
            "cells": [remaining.size],
            "cells_rising": [int(rising.sum())],
            "share_rising": [float(rising.mean())],
            "last_rise_max_m": [float(np.nanmax(rise))],
            "remaining_rise_p95_m": [float(np.nanpercentile(remaining, 95))],
            "remaining_rise_max_m": [float(np.nanmax(remaining))],
        }
    ).to_csv(round_root / "steady_check.csv", index=False)
    if not rising.any():
        log.info(msg)
    elif steady_check_cfg.get("fail", False):
        raise RuntimeError(
            msg + " -- not steady at the run end (steady_check.fail: true)"
        )
    else:
        log.warning(
            msg
            + f" -- not steady at the run end ({end_hr:.0f} h): raise calibration_run.max_days"
        )


# round 1: confined, excavated
# sf.weirs still holds round 0's confinement weir -- unchanged here.
round_label = ROUND_TITLES[1]
round_root = _start_round(1)
# Arrays nothing below reads (functions included): the subgrid passes need the memory.
_free_globals(
    "dep_unexcavated", "ocean_mask_grid", "channel_mask", "round0_zs", "valid_burn",
    "river_ds", "_sea_cells", "_exit_bank", "_alt_weir_gdf", "_weir_off", "_weir_on",
)
_create_subgrid(excavated_subgrid_elevation_list, round_label)
# Discharge through each arm and the parent of the seeds' bifurcations (sfincs_his.nc),
# against the share accumulate_discharge routed q_calib with; lines reach two finest
# mesh cells beyond the channel width.
_bif_crs = bifurcation_cross_sections(
    rivers_utm,
    sorted(
        {
            normalize_reach_id(r)
            for r, s in zip(rivers["reach_id"], rivers["is_seed"])
            if bool(s)
        }
        - {None}
    ),
    margin_m=2.0 * float(np.min(mesh.size)),
)
if not _bif_crs.empty:
    sf.cross_sections.set(_bif_crs[["name", "geometry"]], merge=False)
    _bif_crs.to_file(calib_root / "cross_sections.gpkg", driver="GPKG")
log.info(f"[{round_label}] {len(_bif_crs)} bifurcation cross-section(s) set")


# 1D GVF (src.gvf_network): round 0's bed, the calibration discharge and each sea end at its
# closest round-1 forcing point's held level, with round 1's mesh conveyance (written here, before
# round 1 runs). Its levels at each delta outflow point set the river exit's rating curve.
# crest_source round1: compared with round 1's levels below and with its crests; gvf: sets the
# river crests.
_write_calibration_round(round_root)
_net = river_bed.net
_exit_points = delta_outflow_gdf.to_crs(sf.crs).geometry
_exit_cells = exit_cells(
    mesh.x,
    mesh.y,
    mesh.mask,
    np.c_[_exit_points.x, _exit_points.y],
    outflow_buffer_m + np.asarray(mesh.size) * np.sqrt(0.5),
)
_gvf_mesh = MeshConveyance(
    round_root / QTR_FILE,
    round_root / SUBGRID_FILE,
    paint.per_cell(~confinement_weir_diagnostics["land_mask"], "majority"),
    exit_cells=_exit_cells,
)
_gvf_q = {normalize_reach_id(r): float(q) for r, q in zip(rivers["reach_id"], q_calib)}
_mouths = sorted({int(m) for m in river_bed.mouths})
_mouth_level_m = dict(
    zip(
        _mouths,
        idw_levels(
            np.asarray(_net.node_x)[_mouths],
            np.asarray(_net.node_y)[_mouths],
            sea_forcing_points.geometry.x,
            sea_forcing_points.geometry.y,
            sea_forcing_level_m,
            1,
        ).tolist(),
    )
)
log.info(
    "GVF sea ends at the closest water-level forcing point's held level: "
    + ", ".join(f"node {n} {lvl:+.2f} m" for n, lvl in _mouth_level_m.items())
)
_gvf_ends = {}
for _r in _net.reach_ids:
    if not _net.downstream[_r]:
        _n = int(_net.reach_nodes[_r][-1])
        _gvf_ends[_n] = (
            _mouth_level_m[_n] if _n in _mouth_level_m else float(river_bed.level_m[_n])
        )
gvf_round1, _gvf_passes = gvf_levels(
    _net,
    river_bed.bed_m,
    river_bed.width_m,
    {r: _gvf_q.get(r, 0.0) for r in _net.reach_ids},
    channel_manning_n,
    _gvf_ends,
    grid_path_chainage(
        _net, float(grid_def["x0"]), float(grid_def["y0"]), float(grid_def["dx"])
    ),
    _gvf_mesh,
    burned_reach_widths(
        rivers_utm.assign(reach_id=rivers_utm["reach_id"].map(normalize_reach_id)),
        river_burned_subgrid_path,
    ),
    froude_cap=float(bed_cfg["froude_cap"]),
    max_step_m=float(bed_cfg["gvf_max_step_m"]),
)
exit_rating_table = exit_rating(
    _net,
    river_bed.bed_m,
    river_bed.mean_level_m,
    gvf_round1.level_m,
    float(dis_df.iloc[0].sum()),
    float(dis_df.iloc[-1].sum()),
    delta_outflow_gdf["reach_id"].map(normalize_reach_id),
    _exit_points,
    mesh.x,
    mesh.y,
    _exit_cells,
)
exit_rating_table.to_csv(snakemake.output.river_exit_rating, index=False)
add_exit_levels(round_root, exit_rating_table, round_root / QTR_FILE)
for _row in exit_rating_table.itertuples():
    log.info(
        f"River exit (mask 2) on reach {_row.reach_id}, node {_row.node}: GVF {_row.level_mean_m:+.2f} m at "
        f"{_row.q_in_mean_m3s:.0f} m3/s inflow, {_row.level_design_m:+.2f} m at {_row.q_in_design_m3s:.0f} m3/s, "
        f"bed {_row.bed_m:+.2f} m"
    )

# A failed SFINCS run raises; instability shows in the levels SFINCS writes
# (swings, non-finite values) and stops the rule.
if run_round1:
    period_max_zs_1, final_zs, final_times_s, round_end_hr[1] = _run_calibration_round(
        round_label, round_root
    )
    reversal = level_reversal_m(final_zs)
    worst = int(np.argmax(np.nan_to_num(reversal, nan=-1.0)))
    cells_over = int((reversal > alpha_reversal_max_m).sum())
    swing_msg = (
        f"[{round_label}] alpha {alpha:g}: largest hourly level swing on the river centreline "
        f"{reversal[worst]:.2f} m (reach {cell_gdf['reach_id'].iloc[worst]}, "
        f"{cell_gdf['along_m'].iloc[worst]:.0f} m along), {cells_over}/{reversal.size} "
        f"cell(s) above {alpha_reversal_max_m:g} m"
    )
    if cells_over:
        stop_failed_run(
            round_root, f"UNSTABLE: {swing_msg}.", alpha_remedy(basin_id, alpha)
        )
    log.info(f"{swing_msg}: stable")
    _steady_check(round_label, final_zs, final_times_s, round_end_hr[1])
else:
    _write_calibration_round(round_root)
    # A previous run's output would sit next to this unrun round 1 as if current.
    for _name in (
        "sfincs_map.nc",
        "sfincs_his.nc",
        "steady_check.csv",
        "bifurcation_split.csv",
        "gvf_weir_edges.csv",
    ):
        (round_root / _name).unlink(missing_ok=True)
    for _stale in [
        *round_root.glob("sfincs_*_chunk*.nc"),
        *round_root.glob("sfincs.*.rst"),
    ]:
        _stale.unlink()
    log.info(f"[{round_label}] written, not run (crest_source: gvf)")

gvf_nodes = pd.DataFrame(
    {
        "reach_id": _net.owner,
        "x": _net.node_x,
        "y": _net.node_y,
        "width_m": river_bed.width_m,
        "gvf_level_m": gvf_round1.level_m,
        "gvf_level_routed_m": gvf_round1.level_routed_m,
        "n_eff": gvf_round1.n_eff,
    }
)
if run_round1:
    gvf_nodes = gvf_nodes.join(
        sfincs_node_levels(_net, river_bed.width_m, round_root / "sfincs_map.nc")
    )
gvf_nodes.index.name = "node"
gvf_nodes.to_csv(round_root / "gvf_nodes.csv", float_format="%.4f")
_gvf_passes.to_csv(round_root / "gvf_passes.csv", index=False, float_format="%.4f")
gvf_round1.reach_f.to_csv(
    round_root / "gvf_reach_f.csv", index=False, float_format="%.4f"
)
gvf_round1.sea_links.to_csv(
    round_root / "gvf_sea_links.csv", index=False, float_format="%.4g"
)
gvf_summary = {"passes": int(len(_gvf_passes)), "crest_source": crest_source}
if run_round1:
    gvf_summary["nodes_vs_zsmax"] = level_stats(
        gvf_nodes["gvf_level_m"] - gvf_nodes["zsmax_m"], CREST_BUFFER_M
    )
    gvf_summary["nodes_vs_zs_end"] = level_stats(
        gvf_nodes["gvf_level_m"] - gvf_nodes["zs_end_m"], CREST_BUFFER_M
    )
    log.info(
        f"[{round_label}] GVF beside round 1 ({len(_gvf_passes)} pass(es)), GVF - SFINCS per node: "
        f"{json.dumps(gvf_summary, default=float)}"
    )


def _bifurcation_split(round_label: str, round_root: Path) -> None:
    if _bif_crs.empty:
        return
    with xr.open_dataset(round_root / "sfincs_his.nc", decode_times=False) as his:
        q_end = np.abs(np.asarray(his["crosssection_discharge"].values, float)[-1])
        names = [
            str(n).strip()
            for n in np.asarray(his["crosssection_name"].values).astype(str)
        ]
    split = bifurcation_split_table(
        _bif_crs,
        dict(zip(names, q_end)),
        dict(zip(rivers["reach_id"].map(normalize_reach_id), q_calib)),
    )
    split.to_csv(round_root / "bifurcation_split.csv", index=False, float_format="%.4g")
    for parent, arms in split.groupby("parent_reach", sort=True):
        reliable = bool(arms["reliable"].all())
        (log.info if reliable else log.warning)(
            f"[{round_label}] Bifurcation {parent}: SFINCS / routed share "
            + ", ".join(
                f"{a} {s:.2f}/{r:.2f}"
                for a, s, r in zip(
                    arms["arm_reach"], arms["share_sfincs"], arms["share_routed"]
                )
            )
            + f"; arms' SFINCS sum vs parent {arms['mass_error'].iloc[0]:+.1%}"
            + ("" if reliable else " -- shares unreliable")
        )


if run_round1:
    _bifurcation_split(round_label, round_root)
    water_side_level = _read_period_max_zs_field(round_root)
    crest_floor_m = coastal_protection_crest_m
else:
    # Rivers: the GVF level of the node the water side reaches through channel water. Sea and
    # estuary: at least the storm tide at the FLOPROS RP, inverse-distance from the nearest stations.
    _ocean = weir_landuse == LANDUSE_SEA_CODE
    _channel_water = (
        ~confinement_weir_diagnostics["land_mask"] & weir_grid.valid_mask & ~_ocean
    )
    with xr.open_dataset(round_root / SUBGRID_FILE) as _sg:
        _cell_zmin = paint.paint(np.asarray(_sg["z_zmin"].values, float), np.nan)
    _river_level = channel_level_field(
        weir_grid,
        _channel_water,
        _cell_zmin,
        _net,
        gvf_round1.level_m,
        river_bed.width_m,
    )
    _stations_utm = _surge_stations.to_crs(sf.crs)
    _coastal_level = coastal_level_field(
        weir_grid,
        weir_grid.valid_mask,
        _stations_utm.geometry.x,
        _stations_utm.geometry.y,
        coastal_design_peaks,
        coastal_crest_stations,
    )
    # One level per mesh cell, so every pixel edge of a coarse face gets the same crest.
    water_side_level = paint.paint(
        paint.per_cell(
            np.fmax(_river_level + gvf_crest_buffer_m, _coastal_level), "max"
        ),
        np.nan,
    )
    # The station levels already floor every water side; this floor only fills edges off the grid.
    crest_floor_m = float(np.min(coastal_design_peaks))
    log.info(
        f"[{round_label}] crest_source gvf: {int(np.isfinite(_river_level).sum()):,} of "
        f"{int(_channel_water.sum()):,} channel-water pixel(s) take a GVF level "
        f"(+{gvf_crest_buffer_m:g} m); coastal storm tide from the {coastal_crest_stations} nearest "
        f"station(s), {np.nanmin(_coastal_level):+.2f}..{np.nanmax(_coastal_level):+.2f} m"
    )

# Production weir, exported as-is; round 2 verifies exactly this weir.
weir_gdf, final_weir_diagnostics = build_coastal_protection_weir(
    weir_grid,
    weir_landuse,
    weir_channel_mask,
    crest_floor_m,
    min_component_px,
    weir_par1,
    water_side_crest_on_grid=water_side_level,
    freeboard_m=weir_freeboard_m,
    channel_mask_gap_free=True,
    unprotected_ocean_wetlands=unprotected_ocean_wetlands,
)
weir_gdf = paint.to_faces(weir_gdf, uniform=("elevation",))
if run_round1:
    # The crest each edge would get from the GVF level instead of round 1's, by the same rule.
    _edges = weir_edge_levels(
        weir_gdf, _net, gvf_round1.level_m, river_bed.width_m, _gvf_mesh
    )
    _edges["crest_round1_m"] = weir_gdf["elevation"].to_numpy(float)
    _edges["crest_gvf_m"] = ceil_crest(
        np.maximum(_edges["gvf_level_m"], coastal_protection_crest_m) + weir_freeboard_m
    )
    _edges.to_csv(round_root / "gvf_weir_edges.csv", float_format="%.4f")
    gvf_summary["weir_edges_crest"] = level_stats(
        _edges["crest_gvf_m"] - _edges["crest_round1_m"], CREST_BUFFER_M
    )
    gvf_summary["weir_edges_total"] = int(len(_edges))
    log.info(
        f"[{round_label}] GVF crest - round-1 crest on {gvf_summary['weir_edges_crest'].get('n', 0)}"
        f"/{len(_edges)} river weir edge(s): {json.dumps(gvf_summary['weir_edges_crest'], default=float)}"
    )
(round_root / "gvf_summary.json").write_text(
    json.dumps(gvf_summary, indent=1, default=float)
)
# SFINCS drops a weir face whose crest is not above the face's subgrid
# minimum (uv_zmin); floor every crest there so all runs keep round 1's dike.
# The production table below only lowers pixels, so every face stays below
# its floored crest in round 2 and rule 12a too.
if final_weir_diagnostics.get("applicable", True) and not weir_gdf.empty:
    _u_zmin, _v_zmin = paint.paint_faces(
        read_face_zmin(round_root / "sfincs_subgrid.nc", paint.mesh)
    )
    weir_gdf, _floored_surface, _n_raised = floor_crests_above_face_zmin(
        weir_gdf,
        _u_zmin,
        _v_zmin,
        final_weir_diagnostics["edge_water_side_mask"],
        weir_grid.transform,
    )
    final_weir_diagnostics["crest_surface"] = np.where(
        np.isfinite(_floored_surface),
        _floored_surface,
        final_weir_diagnostics["crest_surface"],
    )
    log.info(
        f"[{round_label}] {_n_raised} of {len(weir_gdf)} weir edge crest(s) raised to the face's subgrid "
        f"minimum (uv_zmin) + {CREST_PRECISION_M * 100:g} cm, so SFINCS keeps every weir face"
    )

# Production subgrid table: round 1's subgrid elevation with the pocket cells
# beside the weir lowered to their crest, so SFINCS's explicit weir flux cannot
# overshoot their small wet area. Round 2 runs on it; rule 12a copies it. Each
# cell reads its own level's pixels (src.mesh_model.LevelSubgrid); the overlays
# go per level, read nearest so they land on exactly those pixels.
_level_subgrid = LevelSubgrid(
    round_root / "subgrid",
    mesh,
    lambda xs, ys: twin.subgrid_elevation(
        xs,
        ys,
        elevation_list=excavated_subgrid_elevation_list,
        nr_subgrid_pixels=nr_subgrid_pixels,
    ),
)
try:
    pocket_overlays, pocket_cap_m = cap_pocket_cells(
        weir_gdf,
        _level_subgrid.block,
        paint,
        float(pocket_cap["max_wet_fraction"]),
        tuple(float(d) for d in pocket_cap["overtopping_m"]),
        float(pocket_cap["below_crest_m"]),
    )
finally:
    _level_subgrid.close()
pocket_cells = np.isfinite(pocket_cap_m)
log.info(
    f"Pocket cap: {_level_subgrid.n_filled} weir cell block(s) completed past the level geotiffs"
)


def _sparse_raster(path: Path, shape: tuple[int, int], transform: Affine):
    # NaN everywhere but the blocks written into it.
    path.parent.mkdir(parents=True, exist_ok=True)
    return rasterio.open(
        path,
        "w+",
        driver="GTiff",
        dtype="float32",
        width=shape[1],
        height=shape[0],
        count=1,
        crs=sf.crs,
        transform=transform,
        nodata=np.nan,
        compress="deflate",
        tiled=True,
        blockxsize=256,
        blockysize=256,
        sparse_ok=True,
        BIGTIFF="IF_SAFER",
    )


for _lev, _path in pocket_cap_level_paths.items():
    _cell_m = mesh_levels.cell_m(_lev - 1)
    _n_px = pixels_per_side(_cell_m, subgrid_pixel_max_m)
    _shape = (mesh.nmax * 2 ** (_lev - 1) * _n_px, mesh.mmax * 2 ** (_lev - 1) * _n_px)
    with _sparse_raster(
        _path,
        _shape,
        Affine(_cell_m / _n_px, 0.0, mesh.x0, 0.0, _cell_m / _n_px, mesh.y0),
    ) as _dst:
        for _i, _block in pocket_overlays.items():
            if int(mesh.level[_i]) != _lev:
                continue
            if _block.shape != (_n_px, _n_px):
                raise ValueError(
                    f"pocket cell {_i}: block {_block.shape}, level {_lev} has {_n_px} px per side"
                )
            _dst.write(
                _block,
                1,
                window=Window(
                    (int(mesh.m[_i]) - 1) * _n_px,
                    (int(mesh.n[_i]) - 1) * _n_px,
                    _n_px,
                    _n_px,
                ),
            )

# The same cap on the regular subgrid pixels of round 1's dep_subgrid.tif, for
# the flood-depth raster.
with (
    rasterio.open(round_root / "subgrid" / "dep_subgrid.tif") as _src,
    _sparse_raster(pocket_cap_subgrid_path, _src.shape, _src.transform) as _dst,
):
    _t = _src.transform
    for _i in np.flatnonzero(pocket_cells):
        _half = 0.5 * float(mesh.size[_i])
        _c0 = int(np.floor((mesh.x[_i] - _half - _t.c) / _t.a))
        _r0 = int(np.floor((mesh.y[_i] - _half - _t.f) / _t.e))
        _w = int(np.ceil(2 * _half / _t.a)) + 1
        _win = Window(_c0, _r0, _w, _w).intersection(
            Window(0, 0, _src.width, _src.height)
        )
        _z = _src.read(1, window=_win)
        _xs = _t.c + (_win.col_off + np.arange(_win.width) + 0.5) * _t.a
        _ys = _t.f + (_win.row_off + np.arange(_win.height) + 0.5) * _t.e
        _inside = (np.abs(_xs[None, :] - mesh.x[_i]) < _half) & (
            np.abs(_ys[:, None] - mesh.y[_i]) < _half
        )
        _lowered = _inside & np.isfinite(_z) & (_z > pocket_cap_m[_i])
        if _lowered.any():
            _old = _dst.read(1, window=_win)
            _dst.write(
                np.where(_lowered, pocket_cap_m[_i], _old).astype(np.float32),
                1,
                window=_win,
            )
log.info(
    f"Pocket cells lowered to crest - {pocket_cap['below_crest_m']:g} m: {int(pocket_cells.sum()):,} cell(s), "
    f"{sum(int(np.isfinite(b).sum()) for b in pocket_overlays.values()):,} subgrid pixel(s). "
    f"Written: {pocket_cap_subgrid_path} and {len(pocket_cap_level_paths)} per-level overlay(s)"
)
production_subgrid_elevation_list = [
    *(
        {"elevation": f"local_pocket_cap_subgrid_lev{lev}", "reproj_method": "nearest"}
        for lev in pocket_cap_level_paths
    ),
    *excavated_subgrid_elevation_list,
]
production_regular_elevation_list = [
    {"elevation": "local_pocket_cap_subgrid"},
    *excavated_subgrid_elevation_list,
]
# Crest-setting fields on the paint grid that nothing below reads (functions
# included), and the diagnostics' keys the rounds and outputs below do not use.
_free_globals(
    "confinement_weir_diagnostics", "weir_channel_mask", "water_side_level", "_ocean",
    "_channel_water", "_sg", "_cell_zmin", "_river_level", "_coastal_level", "_u_zmin",
    "_v_zmin", "_floored_surface", "_level_subgrid", "_edges", "gvf_nodes", "_gvf_mesh",
    "pocket_overlays", "pocket_cells", "pocket_cap_m", "_z", "_old", "_lowered",
    "_inside", "_xs", "_ys", "_block", "_src",
)
# Real open sea on this rule's grid, no reprojection
# Mostly a GRID-RESOLUTION MISALIGNMENT fix, not an isolated-pocket one --
# the weir is traced on landuse_on_grid (rule grid_align_landuse, 09b:
# native landuse.tif resampled by mode onto the much coarser
# SFINCS regular grid, ONCE, upstream), so the protected side disagrees with
# native landuse.tif along the whole coast where coarse cell edges cut the
# coastline (basin 2433835 has one connected sea component at native
# resolution: a coastline-wide fringe, not discrete pockets).
# The single sea/land classification for rule 12a's zsini (uncorrected, fringe
# cells would start wet behind the weir) and for flood diagnostics
# (src.postprocessing sea_mask_path), which reproject it onto subgrid- or
# cell-resolution grids; that is alignment-safe only from a grid-aligned source.
_protected_pocket_mask = final_weir_diagnostics.get(
    "protected_pocket_mask", np.zeros(weir_landuse.shape, dtype=bool)
)
_sea_cells_on_grid = (weir_landuse == LANDUSE_SEA_CODE) & ~_protected_pocket_mask
_sea_cells_arr = np.where(_sea_cells_on_grid, np.float32(1.0), np.float32(FLOAT_NODATA))
_sea_cells_profile = {
    "driver": "GTiff",
    "height": _sea_cells_arr.shape[0],
    "width": _sea_cells_arr.shape[1],
    "count": 1,
    "dtype": "float32",
    "crs": weir_grid.crs,
    "transform": weir_grid.transform,
    "nodata": FLOAT_NODATA,
}
Path(snakemake.output.zsini_sea_cells).parent.mkdir(parents=True, exist_ok=True)
with rasterio.open(snakemake.output.zsini_sea_cells, "w", **_sea_cells_profile) as _dst:
    _dst.write(_sea_cells_arr, 1)
log.info(
    f"zsini sea cells (this rule's own grid, no reprojection): "
    f"{int(_sea_cells_on_grid.sum()):,} real open-sea cell(s). "
    f"Written: {snakemake.output.zsini_sea_cells}"
)

# Each edge's production crest, kept sparse: the rounds and outputs below need only
# the edge water-side cells, and the paint-grid fields go before the production table.
_edge_crest_full = _edge_crest_on_grid(final_weir_diagnostics)
_edge_cells = (
    None
    if _edge_crest_full is None
    else np.flatnonzero(final_weir_diagnostics["edge_water_side_mask"])
)
_edge_crest_values = None if _edge_crest_full is None else _edge_crest_full.ravel()[_edge_cells]
final_weir_diagnostics = {"applicable": final_weir_diagnostics.get("applicable", True)}
# The weir grid's frame is all that is read below; paint is rebuilt for round 2.
weir_grid = SimpleNamespace(
    shape=weir_grid.shape, transform=weir_grid.transform, crs=weir_grid.crs
)
_free_globals(
    "_edge_crest_full", "weir_landuse", "paint", "_protected_pocket_mask",
    "_sea_cells_on_grid", "_sea_cells_arr",
)


def _edge_crest_dense() -> np.ndarray | None:
    if _edge_cells is None:
        return None
    crest = np.full(weir_grid.shape, np.nan, dtype=np.float32)
    crest.flat[_edge_cells] = _edge_crest_values
    return crest


def _edge_mask_dense() -> np.ndarray:
    mask = np.zeros(weir_grid.shape, dtype=bool)
    mask.flat[_edge_cells] = True
    return mask


production_root = calib_root / "production"
production_root.mkdir(parents=True, exist_ok=True)
sf.root.set(production_root)
_create_subgrid(
    production_subgrid_elevation_list,
    "production table",
    production_regular_elevation_list,
    production=True,
)
twin.write_table(production_root)
twin.write_grid(production_root)  # identifies the mesh the table belongs to (rule 12a)
# Adaptation measures rebuild the table from these sources (rule 17b).
write_subgrid_sources(
    production_root,
    local_catalog,
    production_subgrid_elevation_list,
    production_regular_elevation_list,
    [{"manning": "local_roughness_native"}],
)
sf.root.set(round_root)

if not run_round1:
    period_max_zs_1 = values_at_points(
        _net, gvf_round1.level_m, cell_gdf["reach_id"], _cx, _cy
    )
# Per-centerline-cell summary of the same rule; reporting only.
weir_crest_cell = ceil_crest(
    np.fmax(
        period_max_zs_1 + (0.0 if run_round1 else gvf_crest_buffer_m),
        coastal_protection_crest_m,
    )
    + weir_freeboard_m
)
log.info(
    f"[{round_label}] Crest (centerline summary): min={np.nanmin(weir_crest_cell):.3f} m, "
    f"max={np.nanmax(weir_crest_cell):.3f} m, median={np.nanmedian(weir_crest_cell):.3f} m "
    f"(+{weir_freeboard_m:.2f} m freeboard)"
)
_update_reach_columns(rivdph_current, weir_crest_cell)
_write_calibration_state(
    round_root,
    river_depth_m=rivdph_current,
    weir_crest=weir_crest_cell,
    zs=period_max_zs_1,
)
if verify_crests:
    if run_round1:
        _round_diagnostics(1, round_root, final_zs, final_times_s, confinement_weir_gdf)
elif not run_round1:
    _crest_on_grid = _edge_crest_dense()
    write_float_raster(
        snakemake.output.crest_on_grid,
        np.full(weir_grid.shape, np.nan, dtype=np.float32)
        if _crest_on_grid is None
        else _crest_on_grid,
        weir_grid.transform,
        weir_grid.crs,
    )
    shutil.rmtree(calib_root / "round2", ignore_errors=True)
    log.info(f"[{ROUND_TITLES[2]}] skipped (verify_crests: false): no SFINCS round run")
else:
    # Round 1 is the last round: its crest gap map shows the production crests
    # against round 1's own water level.
    _round_diagnostics(
        1,
        round_root,
        final_zs,
        final_times_s,
        weir_gdf,
        crest_gap_crest_on_grid=_edge_crest_dense(),
    )
    # A previous run's round 2 would sit next to this round 1 as if current.
    shutil.rmtree(calib_root / "round2", ignore_errors=True)
    log.info(f"[{ROUND_TITLES[2]}] skipped (verify_crests: false)")

# round 2: verification with the real production weir
if verify_crests:
    round_label = ROUND_TITLES[2]
    round_root = _start_round(2)
    paint = PaintGrid(mesh)
    _set_weir(
        weir_gdf,
        final_weir_diagnostics,
        round_label,
        "production crests (per edge, from round 1)",
    )
    _create_subgrid(
        production_subgrid_elevation_list,
        round_label,
        production_regular_elevation_list,
        production=True,
    )
    period_max_zs_2, final_zs, final_times_s, round_end_hr[2] = _run_calibration_round(
        round_label, round_root
    )
    _steady_check(round_label, final_zs, final_times_s, round_end_hr[2])

    edge_crest_on_grid = _edge_crest_dense()
    if edge_crest_on_grid is not None:
        zs_field_2 = _read_period_max_zs_field(round_root)
        _edge_mask = _edge_mask_dense()
        # NaN (never-wetted) water side compares False -- nothing to overtop there.
        _exceedance = zs_field_2[_edge_mask] - edge_crest_on_grid[_edge_mask]
        _n_overtopped = int((_exceedance > CREST_PRECISION_M).sum())
        if _n_overtopped:
            log.warning(
                f"[{round_label}] {_n_overtopped} of {int(_edge_mask.sum()):,} edge water-side cell(s) exceed "
                f"their own crest by > {CREST_PRECISION_M * 100:g} cm "
                f"(max exceedance {np.nanmax(_exceedance):.3f} m) -- see the crest gap map; "
                f"crests are NOT adjusted (verification only)"
            )
        else:
            log.info(
                f"[{round_label}] Verified: no edge water-side cell exceeds its own crest by > {CREST_PRECISION_M * 100:g} cm "
                f"({int(_edge_mask.sum()):,} cell(s) checked)"
            )
    _write_calibration_state(
        round_root,
        river_depth_m=rivdph_current,
        weir_crest=weir_crest_cell,
        zs=period_max_zs_2,
    )
    _round_diagnostics(
        2,
        round_root,
        final_zs,
        final_times_s,
        weir_gdf,
        crest_gap_crest_on_grid=edge_crest_on_grid,
    )

# canonical production outputs: burned river channel + weir
with rasterio.open(
    snakemake.output.river_burned_dem_sfincs_grid,
    "w",
    driver="GTiff",
    dtype="float32",
    width=burned_arr_sfincs.shape[1],
    height=burned_arr_sfincs.shape[0],
    count=1,
    crs=sf.crs,
    transform=grid.transform,
    nodata=FLOAT_NODATA,
    compress="deflate",
) as dst:
    dst.write(
        np.where(np.isnan(burned_arr_sfincs), FLOAT_NODATA, burned_arr_sfincs).astype(
            np.float32
        ),
        1,
    )
log.info(
    f"Written: {snakemake.output.river_burned_dem_sfincs_grid} "
    f"({int(np.isfinite(burned_arr_sfincs).sum()):,} channel cell(s))"
)

Path(snakemake.output.coastal_protection_weir).parent.mkdir(parents=True, exist_ok=True)
weir_gdf.to_file(snakemake.output.coastal_protection_weir, driver="GPKG")
log.info(
    f"Written: {snakemake.output.coastal_protection_weir} ({len(weir_gdf)} segment(s))"
)

# seed-to-mouth profiles: DEM, bed and crest of the last round, from each
# round's calibration_state.csv. The per-round table goes next to the bed nodes.
_profile_dir = Path(snakemake.output.river_bed_nodes).parent.parent
seed_ids = sorted(
    {
        normalize_reach_id(reach_id)
        for reach_id, s in zip(rivers["reach_id"], rivers["is_seed"])
        if bool(s) is True
    }
    - {None}
)
if not seed_ids:
    log.warning("No is_seed reach found -- the crest profile figure has no panel")
_crest_profiles = {}
for _seed in seed_ids:
    _path_reach_ids, _profiles_by_round = gather_calibration_round_profile(
        calib_root, rivers_utm, _seed, N_ROUNDS_AFTER_0
    )
    _crest_profiles[_seed] = _profiles_by_round[N_ROUNDS_AFTER_0]
    pd.concat(
        [df.assign(round=i) for i, df in _profiles_by_round.items()], ignore_index=True
    ).to_csv(_profile_dir / f"round_profiles_seed{_seed}.csv", index=False)
    log.info(
        f"Seed {_seed}: profile written (path of {len(_path_reach_ids)} reach(es))"
    )
plot_crest_profiles(basin_id, _crest_profiles, snakemake.output.plot_crest_profile)

n_missing = rivers["river_depth_m"].isna().sum()
if n_missing:
    log.warning(
        f"{n_missing} reach(es) missing a calibrated depth (no centerline cell?) -- left as NaN"
    )

Path(snakemake.output.depth_estimated_river_network).parent.mkdir(
    parents=True, exist_ok=True
)
rivers.to_file(snakemake.output.depth_estimated_river_network, driver="GPKG")
log.info(f"Written: {snakemake.output.depth_estimated_river_network}")

# Run length and round titles, for the analysis figures.
with open(snakemake.output.calibration_rounds, "w") as _f:
    json.dump(
        {"run_hr": run_hr, "n_rounds": N_ROUNDS_AFTER_0, "titles": ROUND_TITLES},
        _f,
        indent=2,
    )
log.info("Done")
