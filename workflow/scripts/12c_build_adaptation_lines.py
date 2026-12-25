"""Build a basin's adaptation measure lines from its skeleton's baseline weir.

Run by rule build_adaptation_lines (12c), once per basin; the method is in
src.adaptation_lines. Fails after writing the outputs if a mouth closure does
not seal its river.
"""

import dataclasses
import json
from datetime import datetime
from pathlib import Path

import geopandas as gpd
import rasterio
from hydromt_sfincs import SfincsModel
from shapely.geometry import LineString
from src.adaptation_lines import (
    build_adaptation_lines,
    build_info,
    measure_line_layers,
    plot_adaptation_lines,
    require_sealed,
)
from src.grid import load_grid_def
from src.log import setup_logging
from src.mesh_paint import PaintGrid
from src.sfincs_map import model_mesh

# Sends the logging to the rile's log file 
log = setup_logging(snakemake.log[0])
basin_id = snakemake.wildcards.basin_id
skeleton_root = Path(snakemake.params.skeleton_root)

# The lines are traced on the skeleton mesh painted at its finest cell size, as
# rule 11 traces the weir: land use per cell = its most frequent class.
mesh = model_mesh(skeleton_root)
paint = PaintGrid(mesh)
landuse_path = snakemake.input.landuse_on_grid
with rasterio.open(landuse_path) as src:
    crs = src.crs
landuse = paint.paint(paint.sample_raster(landuse_path, "mode"), 0)
transform = paint.transform
# The tracer counts the smallest kept component in paint pixels.
min_component_px = int(round(float(snakemake.params.min_component_area_m2) / paint.dx**2))

# The baseline weir as the model holds it (one segment per mesh face), split
# into paint-pixel edges for the tracer; c[:2] drops the Z value.
sf = SfincsModel(root=str(skeleton_root), mode="r")
sf.weirs.read()
weir = gpd.GeoDataFrame(
    geometry=[LineString([c[:2] for c in g.coords]) for g in sf.weirs.data.geometry],
    crs=sf.crs,
).to_crs(crs)
weir = paint.to_pixel_edges(weir)

# Load rivers 
rivers = gpd.read_file(snakemake.input.river_network).to_crs(crs)

# This passes everything from above to the function 
lines = build_adaptation_lines(
    weir,
    landuse,
    paint.paint(mesh.active, False),
    transform,
    rivers,
    min_component_cells=min_component_px,
    unprotected_ocean_wetlands=bool(snakemake.params.unprotected_ocean_wetlands),
    closure=dict(snakemake.params.closure),
)

# Back to one segment per mesh face. A closure traced on paint pixels can cross
# coarser cells (its ends reach into land); it goes round them along their faces.
lines = dataclasses.replace(
    lines,
    weir=paint.to_faces(lines.weir, uniform=("kind",)),
    closure=paint.route_along_faces(lines.closure),
)
paint.to_faces(lines.closure)

# Writes the output 
for name, gdf in measure_line_layers(lines).items():
    gdf.to_file(snakemake.output[name], driver="GeoJSON")
    log.info(f"Written: {snakemake.output[name]} ({len(gdf)} feature(s))")
gpkg = snakemake.output.gpkg
lines.weir.to_file(gpkg, layer="baseline_weir_labelled", driver="GPKG")
if not lines.closure.empty:
    lines.closure.to_file(gpkg, layer="closure", driver="GPKG")
if not lines.pump.empty:
    lines.pump.to_file(gpkg, layer="pump", driver="GPKG")
plot_adaptation_lines(snakemake.output.plot, lines, transform, basin_id)

info = build_info(
    lines,
    basin_id,
    built=datetime.now().isoformat(timespec="seconds"),
    source_weir=str(snakemake.input.sfincs_weir),
    grid_def=load_grid_def(snakemake.input.sfincs_grid),
)
Path(snakemake.output.build_info).write_text(json.dumps(info, indent=2))
log.info(f"Written: {snakemake.output.plot}, {snakemake.output.build_info}")
require_sealed(lines.report)
