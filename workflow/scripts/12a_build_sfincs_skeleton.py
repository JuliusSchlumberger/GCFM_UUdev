"""Build the scenario-independent SFINCS skeleton of a basin.

Run by rule build_sfincs_skeleton, once per basin: grid, elevation, masks
(active, water-level boundary on the sea and the river exits), coastal protection weir,
roughness, subgrid table, observation points and the default zsini.tif.

The skeleton sfincs.inp has no forcing and no tref/tstart/tstop, so it is not
runnable; build_sfincs and run_spinup reference its geometry files by relative
path. The mesh, its cell elevation and the subgrid table are rule 11's
production ones. The regular grid (resampled once upstream, nothing is
reprojected here) is the raster frame for the masks, observation points and
figures. zsini is set per mesh cell on the mesh painted at its finest cell
size: zsini_sea_cells_on_grid.tif at calm_sea_level_m, river channel pixels at
rule 11's steady mean-discharge level on the bed, land dry.
"""

import json
import logging
from pathlib import Path

import rasterio
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
import yaml
from shapely.geometry import Polygon
from hydromt_sfincs import SfincsModel

from src.check_valves import check_valve_lines, polyline_faces
from src.grid import create_model_grid, load_grid_def
from src.mesh_model import QTR_FILE, QuadtreeTwin, copy_subgrid_table, mesh_grid_data
from src.mesh_paint import PaintGrid
from src.hydromt_sfincs_patch import (
    patch_nearest_extrapolation,
    patch_subgrid_write,
    raster_catalog_entry,
)
from src.landuse import LANDUSE_SEA_CODE
from src.protection_weir import ocean_linked_wetland_mask
from src.log import setup_logging
from src.sfincs_run import (
    create_active_mask,
    set_sea_and_outflow_boundaries,
    write_weir_file,
)
from src.plots import plot_initial_water_level, plot_skeleton_maps
from src.raster import FLOAT_NODATA, read_on_grid
from src.river_burn import channel_cells_on_mesh
from src.observation_points import (
    downstream_reaches,
    nearest_node_distance,
    river_points,
    sea_points,
)
from src.river_network import (
    build_downstream_adjacency,
    normalize_reach_id,
    outflow_crossing_mask,
)
from src.surge import read_calm_sea_level_m
from src.river_depth_calibration import mouth_sections
from src.water_surface import initial_levels_on_mesh, read_water_surface

plt.ioff()

# ── logging ──
setup_logging(snakemake.log[0], verbose=True)
log = logging.getLogger(__name__)
patch_subgrid_write()
patch_nearest_extrapolation()
for _name in ("hydromt", "hydromt_sfincs"):
    _l = logging.getLogger(_name)
    _l.setLevel(logging.INFO)
    _l.handlers = []
    _l.addHandler(logging.FileHandler(snakemake.log[0]))

# ── paths & params ──
domain_path = Path(snakemake.input.domain_gpkg)
# Native-resolution conditioned (post-monotonicity) elevation.
roughness_on_grid_path = Path(snakemake.input.roughness_on_grid)
landuse_on_grid_path = Path(snakemake.input.landuse_on_grid)
# Plot background only.
land_mask_path = Path(snakemake.input.land_mask_on_grid)
river_network_path = Path(snakemake.input.river_network)
delta_outflow_points_path = Path(snakemake.input.delta_outflow_points)
# The only sea/land classification zsini is built from (rule modelled_depth_estimation).
zsini_sea_cells_path = Path(snakemake.input.zsini_sea_cells)
surge_forcing_path = Path(snakemake.input.surge_forcing)
river_forcing_path = Path(snakemake.input.river_forcing)
river_burned_dem_sfincs_grid_path = Path(snakemake.input.river_burned_dem_sfincs_grid)
elevation_conditioned_sfincs_grid_path = Path(
    snakemake.input.elevation_conditioned_sfincs_grid
)
river_elevation_max_path = Path(snakemake.input.river_elevation_max)
coastal_protection_weir_path = Path(snakemake.input.coastal_protection_weir)
calibration_root = Path(snakemake.input.calibration_subgrid[0]).parent
inputs_dir = Path(snakemake.params.inputs_dir)
skeleton_root = Path(snakemake.params.skeleton_root)
resolution_m = snakemake.params.resolution_m
advection = int(snakemake.params.advection)
viscosity = int(snakemake.params.viscosity)
friction2d = int(snakemake.params.friction2d)
alpha = float(snakemake.params.alpha)
active_mask_enabled = snakemake.params.active_mask_enabled
active_mask_elevation_buffer_m = float(snakemake.params.active_mask_elevation_buffer_m)
outflow_buffer_m = snakemake.params.outflow_buffer_m
obs_spacing_m = float(snakemake.params.obs_spacing_m)
max_downstream_hops = int(snakemake.params.max_downstream_hops)
mouth_upstream_m = float(snakemake.params.mouth_upstream_m)
mouth_section_margin_m = float(snakemake.params.mouth_section_margin_m)

skeleton_root.mkdir(parents=True, exist_ok=True)

# ── baseline water level from surge forcing ──
# calm_sea_level_m (mean vertical correction, rounded to 1 cm) and
# coastal_protection_crest_m (FLOPROS coastal standard) are basin-level, not
# derived from any design RP.
with xr.open_dataset(surge_forcing_path, decode_times=False) as _ds:
    calm_sea_level_m = read_calm_sea_level_m(_ds)
    coastal_protection_crest_m = (
        float(_ds["coastal_protection_crest_m"].values)
        if "coastal_protection_crest_m" in _ds
        else 0.0
    )
log.info(
    f"Surge boundary baseline read from surge_forcing.nc: {calm_sea_level_m:+.2f} m (rounded to 1 cm)"
)

_zsini_out = Path(snakemake.output.zsini)

# ── delta-outline outflow points ──
delta_outflow_gdf = gpd.read_file(delta_outflow_points_path)
delta_outflow_enabled = not delta_outflow_gdf.empty
log.info(f"Delta-outline outflow points: {len(delta_outflow_gdf)}")

# ── data catalog ──
local_catalog_path = skeleton_root / "data_catalog_local.yml"
local_catalog = {
    "meta": {"root": str(inputs_dir)},
    "local_river_burned_sfincs_grid": raster_catalog_entry(
        river_burned_dem_sfincs_grid_path
    ),
    "local_elevation_conditioned_sfincs_grid": raster_catalog_entry(
        elevation_conditioned_sfincs_grid_path
    ),
    # On the model grid; regular-grid "manning" field only, never subgrid.
    "local_roughness": raster_catalog_entry(roughness_on_grid_path),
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
}
with open(local_catalog_path, "w") as fh:
    yaml.dump(local_catalog, fh, sort_keys=False)
log.info(f"Data catalog written: {local_catalog_path}")

# First source wins, later sources fill gaps: the burned channel (rule
# modelled_depth_estimation) over the conditioned DEM. Main "dep": per-cell mean
# of the burned subgrid pixels over rule 10's grid-resolution DEM, the frame's
# elevation for the masks and observation points.
elevation_list_main = [
    {"elevation": "local_river_burned_sfincs_grid"},
    {"elevation": "local_elevation_conditioned_sfincs_grid"},
]

# ── domain boundary ──
delta_domain = gpd.read_file(domain_path)
log.info(f"Domain boundary: {len(delta_domain)} feature(s), CRS={delta_domain.crs}")

# ── initialise model ──
sf = SfincsModel(
    data_libs=[str(local_catalog_path)],
    root=str(skeleton_root),
    mode="w+",
    write_gis=True,
)
log.info("SfincsModel initialised")

# ── 1. Grid ──
create_model_grid(sf, load_grid_def(snakemake.input.sfincs_grid))
log.info(f"Grid created from the shared grid definition: {resolution_m} m")
twin = QuadtreeTwin(sf)
mesh = twin.adopt_mesh_file(calibration_root / QTR_FILE)
log.info(f"Mesh and cell elevation from rule 11: {mesh.n_cells:,} active cell(s)")

# ── 2. Elevation ──
elevation_component = sf.elevation
elevation_component.create(
    elevation_list=elevation_list_main,
)
log.info(f"Elevation set from {[e['elevation'] for e in elevation_list_main]}")

# ── 3. Mask: active cells ──
river_elevation_max_m = None
if active_mask_enabled:
    with open(river_elevation_max_path) as f:
        river_elevation_max_m = float(json.load(f)["river_elevation_max_m"])
create_active_mask(
    sf, delta_domain, river_elevation_max_m, active_mask_elevation_buffer_m
)

# ── 4. Mask: water-level boundary (open sea only, as in rule 11) and outflow ──
with rasterio.open(landuse_on_grid_path) as _lu_src_bnd:
    _landuse_bnd = _lu_src_bnd.read(1)
set_sea_and_outflow_boundaries(
    sf,
    _landuse_bnd,
    len(delta_outflow_gdf) if delta_outflow_enabled else 0,
    outflow_buffer_m,
)

# ── 4c. Coastal protection weir ──
rivers = gpd.read_file(river_network_path)

_domain_wgs84 = delta_domain.to_crs("EPSG:4326")
_domain_union = _domain_wgs84.geometry.union_all()
_domain_poly_4326 = (
    _domain_union if isinstance(_domain_union, Polygon) else _domain_union.convex_hull
)

rivers_utm = rivers.to_crs(sf.crs)
# The weir map is drawn on the mesh painted at its finest cell size, as rule 11 traces it.
paint = PaintGrid(twin.mesh())
weir_grid = paint.grid_arrays(sf.crs, twin.cell_elevation())
weir_gdf = gpd.read_file(coastal_protection_weir_path)
if not weir_gdf.empty:
    sf.weirs.set(weir_gdf, merge=False)
    log.info(
        f"Coastal protection weir imported directly from rule 11: {len(weir_gdf)} segment(s)"
    )
else:
    log.info(
        "Coastal protection weir: rule 11's own file has no segments -- sf.weirs left empty"
    )
channel_cells = channel_cells_on_mesh(rivers_utm, "width", paint)
channel_pixels = paint.paint(channel_cells, False)
weir_landuse = paint.paint(paint.sample_raster(landuse_on_grid_path, "mode"), 0)
weir_diagnostics = {
    "ocean_mask": weir_landuse == LANDUSE_SEA_CODE,
    "river_channel_mask": channel_pixels,
    "weir_lines": list(weir_gdf.geometry),
    "crest_elevation_m": coastal_protection_crest_m,
}

Path(snakemake.output.weir_gpkg).parent.mkdir(parents=True, exist_ok=True)
# An empty weir keeps rule 11's schema and CRS, so the GeoPackage stays valid.
weir_gdf.to_file(snakemake.output.weir_gpkg, driver="GPKG")
log.info(
    f"Weir GeoPackage written: {snakemake.output.weir_gpkg} ({len(weir_gdf)} segment(s))"
)

from src.plots import plot_coastal_protection_weir

plot_coastal_protection_weir(
    weir_grid,
    weir_diagnostics,
    _domain_poly_4326,
    str(land_mask_path),
    str(river_network_path),
    str(snakemake.output.plot_coastal_protection_weir),
    basin_id=skeleton_root.parent.name,
    weir_gdf=weir_gdf,
)

# ── 5. Initial conditions (default; river_only skips the inifile) ──
# Sea pixels from rule 11's sea classification on the same paint grid; sea
# pockets not connected to the open ocean (shallow links dried by a negative
# calm_sea_level_m, or inland lagoons) start dry at the bed. River channel
# pixels start at rule 11's steady mean-discharge level on the bed, the level
# the spin-up's mean river flow holds. The node table is in the model CRS
# (rule 11 shares this grid definition).
_sea_pixels = read_on_grid(zsini_sea_cells_path, paint.shape, paint.transform) == np.float32(1.0)
_bed_nodes = pd.read_csv(
    snakemake.input.river_bed_nodes, usecols=["x", "y", "mean_level_m"]
)
_bed_nodes = _bed_nodes[np.isfinite(_bed_nodes["mean_level_m"])]
twin.zsini, _n_dried, _n_river = initial_levels_on_mesh(
    paint,
    twin.cell_elevation(),
    _sea_pixels,
    calm_sea_level_m,
    gpd.GeoDataFrame(
        {"level_m": _bed_nodes["mean_level_m"].to_numpy()},
        geometry=gpd.points_from_xy(_bed_nodes["x"], _bed_nodes["y"]),
        crs=sf.crs,
    ),
    channel_pixels,
)
log.info(
    f"Initial conditions: sea = {calm_sea_level_m:+.4f} m ({_n_dried:,} isolated sea pixel(s) "
    f"dry), {_n_river:,} river channel pixel(s) at the mean-discharge level, land dry -- "
    f"{int(np.isfinite(twin.zsini).sum()):,} wet mesh cell(s)"
)

# zsini.tif: the per-cell level on the paint grid, for figures.
_ini_paint = paint.paint(twin.zsini, np.float32(np.nan))
with rasterio.open(
    _zsini_out,
    "w",
    driver="GTiff",
    dtype="float32",
    count=1,
    height=paint.shape[0],
    width=paint.shape[1],
    transform=paint.transform,
    crs=sf.crs,
    nodata=np.float32(FLOAT_NODATA),
    compress="deflate",
) as _dst:
    _dst.write(np.where(np.isnan(_ini_paint), np.float32(FLOAT_NODATA), _ini_paint), 1)
log.info(f"zsini written: {_zsini_out}")

# ── 6. Roughness ──
roughness_component = sf.roughness
roughness_component.create(
    roughness_list=[{"manning": "local_roughness"}],
)
log.info("Manning roughness set from 'local_roughness'")

# ── 7. Subgrid table: rule 11's production table, copied after the write ──
sf.config.set("sbgfile", "sfincs_subgrid.nc")
# Spin-up, event and adaptation runs inherit these from the skeleton's sfincs.inp.
sf.config.set("advection", advection)
sf.config.set("viscosity", viscosity)
sf.config.set("friction2d", friction2d)
sf.config.set("alpha", alpha)
log.info(f"alpha {alpha:g} (sfincs.alpha, or the basin's sfincs.alpha_overrides)")


# ── 8. Observation points ──
# A point at every active inflow, one per obs_spacing_m along every reach
# downstream of them (on rule 11's river-bed nodes), at and 1 km above every
# river mouth (with a cross-section), and one per obs_spacing_m along each
# mouth's fastest wet path to the water-level boundary (src.observation_points);
# independent of any design RP. The table is written next to the skeleton, in
# sfincs.obs order.
river_ds = xr.open_dataset(river_forcing_path, decode_times=False)
active = river_ds.has_glofas.values.astype(bool) & ~outflow_crossing_mask(river_ds, rivers)
bed_nodes = pd.read_csv(snakemake.input.river_bed_nodes)
seeds = [normalize_reach_id(r) for r in river_ds["inside_reach_id"].values[active]]
reaches = downstream_reaches(build_downstream_adjacency(rivers), seeds, max_downstream_hops)

inflow_xy = (
    gpd.GeoSeries(
        gpd.points_from_xy(river_ds.longitude.values[active], river_ds.latitude.values[active]),
        crs="EPSG:4326",
    )
    .to_crs(sf.crs)
)
inflows = pd.DataFrame(
    {
        "kind": "inflow",
        "reach_id": seeds,
        "x": inflow_xy.x.to_numpy(),
        "y": inflow_xy.y.to_numpy(),
        "dist_from_mouth_m": [nearest_node_distance(bed_nodes, p.x, p.y) for p in inflow_xy],
    }
)

# Mouth points and cross-sections: level and discharge where river and surge
# peaks meet (analysis/peak_lag.py, by obs_index).
surface_nodes, _ = read_water_surface(snakemake.input.water_surface)
surface_nodes = surface_nodes.to_crs(sf.crs)
mouths = mouth_sections(surface_nodes, mouth_upstream_m, mouth_section_margin_m)
mouth_nodes = surface_nodes[surface_nodes["is_mouth"].astype(bool)]
mouth_points = pd.DataFrame(
    {
        "kind": "mouth",
        "reach_id": list(mouths["reach_id"].map(str)) + list(mouth_nodes["reach_id"].map(str)),
        "x": list(mouths["x"]) + list(mouth_nodes.geometry.x),
        "y": list(mouths["y"]) + list(mouth_nodes.geometry.y),
        "dist_from_mouth_m": [mouth_upstream_m] * len(mouths) + [0.0] * len(mouth_nodes),
    }
)

sea = sea_points(
    sf.grid.data["dep"].values.astype(float),
    sf.grid.data["mask"].values,
    sf.grid.data["dep"].raster.transform,
    calm_sea_level_m,
    [(str(m["reach_id"]), m.geometry.x, m.geometry.y) for _, m in mouth_nodes.iterrows()],
    obs_spacing_m,
)
obs_table = pd.concat(
    [inflows, river_points(bed_nodes, reaches, obs_spacing_m), mouth_points, sea],
    ignore_index=True,
)
# The mouth cross-section points are the first len(mouths) "mouth" rows.
mouths["obs_index"] = np.flatnonzero(obs_table["kind"].to_numpy() == "mouth")[: len(mouths)]
obs_gdf = gpd.GeoDataFrame(
    obs_table.assign(obs_id=np.arange(1, len(obs_table) + 1)),
    geometry=gpd.points_from_xy(obs_table["x"], obs_table["y"]),
    crs=sf.crs,
)
obs_gdf.to_file(snakemake.output.obs_points, driver="GPKG")
if len(mouths):
    sf.cross_sections.set(mouths[["name", "geometry"]], merge=False)
mouths.to_file(snakemake.output.mouths, driver="GPKG")
log.info(
    f"Observation points every {obs_spacing_m:g} m: "
    f"{obs_table['kind'].value_counts().to_dict()} over {len(reaches)} reach(es) downstream of "
    f"{len(seeds)} inflow(s); {len(mouths)} mouth cross-section(s) {mouth_upstream_m:g} m upstream"
)
if obs_gdf.empty:
    raise RuntimeError("No observation points placed: no active inflow, river-bed node or mouth")
# Named points: SFINCS 2.3.0 stops (forrtl 66) when it has to name more than 999 points itself.
sf.observation_points.create(
    locations=obs_gdf[["obs_id", "geometry"]].assign(name=[f"obs{i}" for i in obs_gdf["obs_id"]]),
    merge=False,
)

# ── 6. Check valves on the weir ──
# Water side as rule 11 traces the weir: sea (plus the sea-linked wetlands it leaves seaward)
# or river channel; land the rest. A face with land or water on both sides gets no valve.
check_valves = dict(snakemake.params.check_valves)
if check_valves["enabled"] and not weir_gdf.empty:
    _sea_px = weir_landuse == LANDUSE_SEA_CODE
    if snakemake.params.unprotected_ocean_wetlands:
        _sea_px = _sea_px | ocean_linked_wetland_mask(weir_landuse, _sea_px, weir_grid)
    _water = paint.per_cell(_sea_px, "majority") | channel_cells
    _mesh = twin.mesh()
    _faces = list(
        dict.fromkeys(f for line in weir_gdf.geometry for f in polyline_faces(list(line.coords), _mesh))
    )
    valves_gdf, _no_valve = check_valve_lines(
        _faces, _water, _mesh, float(check_valves["coefficient"]), sf.crs
    )
    if len(valves_gdf):
        sf.drainage_structures.set(valves_gdf, merge=False)
        sf.config.set("drnfile", "sfincs.drn")
    log.info(
        f"Check valves (c {float(check_valves['coefficient']):g} m^2.5/s): {len(valves_gdf):,} of "
        f"{len(_faces):,} weir face(s); {_no_valve:,} without a land and a water cell"
    )

# ── write ──
# No forcing component was created, so sf.write() writes none.
sf.write()
write_weir_file(sf)  # crests at 1 cm, not hydromt_sfincs' 0.1 m
twin.write(skeleton_root, table=False)
log.info(f"Skeleton written to {skeleton_root}")

if not copy_subgrid_table(calibration_root, skeleton_root):
    raise RuntimeError(
        f"the skeleton's mesh differs from rule 11's ({calibration_root}): "
        "its production subgrid table does not fit"
    )

weir_path = Path(snakemake.output.sfincs_weir)
if not weir_path.exists():
    weir_path.touch()
    log.info("sfincs.weir placeholder written (no weir set)")

# ── diagnostic plots ──
# Elevation (with the observation points), mask (with the grid outline), roughness.
plot_skeleton_maps(
    mesh_grid_data(skeleton_root),
    mesh,
    obs_gdf,
    _domain_poly_4326,
    str(land_mask_path),
    snakemake.output.plot_elevation,
    snakemake.output.plot_mask,
    snakemake.output.plot_roughness,
    basin_id=skeleton_root.parent.name,
)


plot_initial_water_level(
    _zsini_out,
    _domain_poly_4326,
    str(land_mask_path),
    snakemake.output.plot_zsini,
    calm_sea_level_m,
    basin_id=skeleton_root.parent.name,
    active_mask=paint.cell >= 0,
)
