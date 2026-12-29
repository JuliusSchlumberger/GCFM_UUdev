# Methods

How the pipeline builds, runs and adapts a SFINCS compound flood model for one
delta. One `basin_id` (the `BasinID2` of the delta polygons of Edmonds et al.,
2020) is one delta and one model. Rule numbers match the files in
`workflow/rules/` and `workflow/scripts/`; config keys are in
`config/config.yml`. Dataset sources and versions: [data.md](data.md).

## Pipeline stages

Rules are numbered in the order they run. Rules 01-11 are basin-level and shared
by all scenarios. Rules 12-16 split into a basin-level part (skeleton, spin-up)
and a per-scenario part (forcing, event run, metrics). Rules 17-18 run per
scenario and strategy. Rules 19-20 draw the diagnostic figures and the run
report. Diagnostics that feed no rule are stand-alone scripts in
`analysis/` (river-network map, stand-alone upstream-boundary check, bifurcation options).

**01 `determine_model_domain`.** Extracts the basin's delta polygon from the
delta-polygon dataset, picks the UTM CRS, buffers the polygon by
`domain.delta_buffer_m` for the clipping box. Rule 04 fits the axis-aligned
model grid to the polygon (`src/grid.py:build_grid_def`).

**02 `get_river_network`.** Clips SWORD to the domain and applies the manual
widths. It runs before the land use because the network is the barrier of the
open-sea fill.

**03 `get_protection_levels`.** Finds the delta's FLOPROS protection standards;
see [Protection levels](#protection-levels).

**04 `build_sfincs_grid`.** Subdivides the grid frame at the basin resolution
and writes `{basin_id}_sfincs_grid.json`, the one grid every later rule uses; see
[Grid](#grid).

**05 `prepare_landuse`.** Writes the basin land-use raster in pipeline codes
(source classes, 200 = open sea, 255 = nodata), WGS84 at the source resolution,
and its land (land use ≠ 200) as polygons, the background of figures made before
the model grid exists. `landuse.source` selects Copernicus LC100 (100 m) or ESA
WorldCover (10 m). See [Land use and the sea](#land-use-and-the-sea).

**06 `get_elevation`.** Merges FathomDEM and GEBCO into `elevation_merged.tif` in
the model datum, and writes the land use on the same grid (`landuse.tif`, mode),
whose sea class blanks FathomDEM over water; see
[Datums](#datums-and-vertical-references) and [Terrain merge](#terrain-merge).

**07a-c `select_surge_stations`, `extract_gtsm_series`, `storm_tide_hydrographs`.**
Select the COAST-RP stations that force the sea boundary, extract their hourly
GTSM water level and surge from the station subset (built once for all basins by
`tools/subset_gtsm_stations.py` after `select_surge_stations` has run), and derive per-station average tide and per-RP surge
shapes (enabled by `boundary_forcings.surge.hydrograph.enabled`).

**07d `get_boundary_forcings`.** Writes `surge_forcing.nc` and `river_forcing.nc`:
storm-tide return levels, calm-sea levels, the coastal protection crest and SLR
fingerprints per station; return-period tables, bankfull and mean discharge per
river crossing. See [Forcing](#forcing).

**08 `clean_river_network`.** Keeps the network reachable downstream of the rule
07d crossings, fixes widths and routes bankfull discharge through it; see
[River network](#river-network).

**09 `grid_align_landuse`.** The land surface with the river channel (each
cleaned reach buffered by `width/2`, `src.river_burn.channel_polygons`):
`landuse_channels.tif` on the elevation grid, every non-sea channel pixel set to
water (`landuse.water_code`, 80), so built-up or crop pixels under the river
count neither as exposed nor as dry land; `roughness.tif` on the elevation grid
subdivided to about the land-use pixel size, area-averaged from the land-use
source rather than taken from the dominant class
(`landuse.roughness_aggregation`: `area_mean` or `conveyance`, the harmonic
mean), every channel pixel and every inland-water pixel (`landuse.water_code`:
wide reaches, side arms, lakes) at `river_processing.channel_manning_n`, the n
the river bed is fitted with (rule 11), the open sea at the lookup's 0.02; and
land use (mode) and Manning's n
(area-averaged, same channel n) on the model grid, the only grid-level land-use
and roughness fields downstream, with the grid-aligned land mask.

**10 `river_surface`.** Builds the river water surface and its slope from
FathomDEM and conditions the DEM to it (`src.water_surface`, settings under
`river_processing.water_surface`). FathomDEM's channels carry a flattened water
surface: flat per water body, dropping in steps, with stray peaks (bridges,
bars, bank pixels) and dips. On the node network (see *Network* under
*Depth*), which rule 11 rebuilds with the same node ids:

- *Node median* of the water pixels (land use = `landuse.water_code`, 80)
  along the centreline within `median_half_window_m` (1000) of each node, the
  window running on into the neighbouring reaches; islands, bars and banks the
  centreline crosses are skipped, so their nodes take the level of the water
  around them (gaps are filled from neighbouring nodes), and a short lock or
  bridge reach is outvoted by the river around it.
- *Node class* from the DEM and `landuse_channels.tif` over a disc of the
  channel width: `water_body` (wider than `water_body.min_width_m`, 1000 m,
  and mostly sea class or at the GEBCO floor), `fixed_bed` (mostly sea class),
  else `invert` (river).
- *Sea pin.* A network end is a sea mouth unless it is a delta outflow, and
  only if its last node is not a river node or its FathomDEM level is within
  `mouth_level_tol_m` (0.5 m) of `calm_sea_level_m`; no mouth fails the rule.
  The mouths are set to `calm_sea_level_m` and every node median below it is
  raised to it: FathomDEM flattens open water to 0 m on the EGM2008 geoid and
  the lower rivers join that level, while the model's sea is the geoid plus
  the MDT, so where the MDT is high the flattened lower river sits up to about
  1 m below it (3279946), and no steady river level lies below its sea.
- *Fit*: non-increasing downstream by a length-weighted isotonic regression on
  the whole node graph (Hildreth's dual coordinate ascent, in node-disjoint
  edge batches, so loops and junctions are solved together); smoothed over
  `smoothing_m` (5000), ends mirrored so a slope runs through; non-increasing
  again. The mouths are held fixed throughout, so the mouth level survives.
  Structures detected where the reach level drops (see *Structures*) and
  rises of more than `step_threshold_m` are reported and smoothed across:
  weirs and locks open in floods, and a mean-flow level drop kept as a step
  would become a step in the flood bed.
- *Slope*: the same fit smoothed over `slope_smoothing_m` (40000) instead;
  its fall per metre at each node along its largest-Q path (routed bankfull
  discharge of rule 08, `bankfull_discharge_acc_m3s`): the central difference
  inside a reach, and at a junction the edges of the largest-Q up- and
  downstream reaches, so a small arm does not set the slope of the main
  channel. Not floored. FathomDEM's surface on low-gradient rivers is a
  staircase of flat treads; over a few km its slope is near zero on the treads
  and steep at the risers, which puts the depth on the slope floor and the bed
  in steps. The level keeps the short smoothing: a long one rides metres above
  a concave profile (2209166: p90 4.5 m at 20 km, 11 m at 40 km), and the bed
  would rise with it.
- *SWOT check*: per reach with a reliable positive SWOT `slope_obs_p50`, the
  reach-mean slope of the slope surface over SWOT's, logged per reach and
  summarised (median, share within a factor 2), written to the node table and
  the figure title. It is not used in the surface.

*Smoothing lengths and the SWOT check, nine test basins*
(`analysis/check_river_bed.py`; level at 5 km throughout; slope at 5 km vs 40 km):

| basin | SWOT reaches | slope / SWOT median | within ×2 | nodes on the slope floor | bed steps > 1 m |
|---|---|---|---|---|---|
| 2433835 Ebro | 3 | 1.23 → 1.44 | 67 → 67 % | 54 → 29 % | 3 → 0 |
| 1248635 Rhine-Meuse | 24 | 0.01 → 0.25 | 4 → 21 % | 77 → 66 % | 244 → 147 |
| 1416812 | 12 | 0.68 → 0.92 | 50 → 75 % | 49 → 25 % | 63 → 20 |
| 1475442 | 5 | 0.85 → 0.93 | 60 → 80 % | 11 → 0 % | 6 → 0 |
| 2209166 | 3 | 0.83 → 1.15 | 100 → 100 % | 0 → 0 % | 36 → 34 |
| 2444235 | 2 | 2.55 → 1.69 | 0 → 0 % | 25 → 0 % | 4 → 0 |
| 3279946 | 24 | 0.41 → 1.59 | 25 → 58 % | 48 → 25 % | 441 → 59 |
| 4267691 Mississippi | 49 | 0.19 → 0.88 | 20 → 41 % | 77 → 52 % | 694 → 358 |
| 620947 | 1 | 0 → 0 | 0 % | 100 → 100 % | 0 → 0 |

At 5 km the slope on the low-gradient deltas is mostly too small against SWOT
(Rhine-Meuse, Mississippi, 3279946: median ratio 0.01–0.4), because it is near
zero on FathomDEM's flat treads; 40 km brings the median ratio to 0.9–1.6 and
halves the floor share and the bed steps. Where FathomDEM is flat at sea level
over the whole delta (620947, most of Rhine-Meuse), no smoothing length gives
a slope, and the depth stays on the floor. Smoothing the level itself over
20 or 40 km gives the same slopes, but the level then departs from FathomDEM
(p90 |level − FathomDEM|: 2209166 2.5 → 4.5 → 11 m, Ebro 0.5 → 1.5 → 2.1 m at
5 / 20 / 40 km), hence the two lengths. A 60 km slope lowers the floor share
further on some basins (Ebro 29 → 11 %) with no fewer bed steps, and is as
long as the whole modelled river on small deltas.

Every land pixel of each channel buffer (`width/2`) is set to the surface
(lower wins where buffers overlap); sea pixels keep their GEBCO bed. Writes the
node table (`river_water_surface.gpkg`, layer `nodes`: level, node median,
slope, node class, DEM, width, mouth flag, SWOT slope and ratio per reach;
layer `structures`: the detected structures), the conditioned DEM at native
resolution and on the model grid, and `river_elevation_max.json` (highest
surface level), which caps the active cells at
`river_elevation_max_m + sfincs.grid.active_mask.elevation_buffer_m`. The
figure `figures/analysis/10_river_surface.png` shows, per seed along its widest arm, the
FathomDEM water pixels, node medians, the surface, structure junctions by SWORD
obstruction type, and the SWOT check of the path.

**11 `modelled_depth_estimation`.** Sets river depth, burns the channel and
sets the coastal and riverbank weir crests: river crests from the 1D GVF level
by default (`crest_source: gvf`), from a disposable SFINCS run with
`crest_source: round1`; see
[River depth and crest calibration](#river-depth-and-crest-calibration).
Also writes `zsini_sea_cells_on_grid.tif`: land-use sea minus pockets protected
by the weir, the sea mask of the initial condition, flood metrics and
adaptation.

**12a `build_sfincs_skeleton`.** Builds the scenario-independent model once per
basin: grid, elevation, masks, weir, roughness, subgrid table, observation
points and the default initial water level. Nothing is reprojected here: every
input is already on the model grid. Not runnable on its own (no forcing, no
times). Observation points (`src.observation_points`): one at every active
inflow, one per `observation_points.spacing_m` (1 km) along every reach
downstream of them through every bifurcation arm (on rule 11's 500 m river-bed
nodes), one at each river mouth and one `mouth_upstream_m` above it (with a
cross-section, for the peak lag), and one per `spacing_m` along each mouth's
fastest wet path to the water-level boundary (the path rule 12d times the surge
on), ending on the boundary. `{basin}_obs_points.gpkg` lists them in
`sfincs.obs` order with their kind (inflow, river, mouth, sea), reach and
distance from the mouth; the water-level figures of the spin-up (13b) and of
each event run (rule 15, with `analysis`) draw the river and the sea points in
two panels, coloured by that distance.
Check valves (`sfincs.check_valves`, `src.check_valves`): every weir face between a
land and a water cell gets a SFINCS drainage structure of type 3 from its land to its
water cell, `Q = c √(z_land − z_water)` with `c` = 100 m^2.5 s⁻¹ per face, flowing
only towards the water. Without them, water that overtops the weir drains back only
over the crest, so everything below the crest stays on the land after the event.
Water cells are those rule 11 traces the weir against: the sea (land use 200, plus
the sea-linked wetlands with `unprotected_ocean_wetlands`) and the river channel.
The valves sit in the skeleton's `sfincs.drn`, so the spin-up, every event and every
adaptation run have them (rule 17b's pumps are added to them); rule 11's calibration
rounds and the weirs adaptation measures add have none. On the Ebro all 4,598 weir faces get one,
each pointing the way the wet and dry cells at the end of the spin-up point.

**12b `land_bed_level`.** Once per basin: the skeleton's subgrid bed level on
the grid flood depths are computed on, masked to NaN on open sea (the corrected
`zsini_sea_cells_on_grid.tif`). Spin-up, sanity checks, event runs, flood
metrics and attribution read it, so its non-null pixels are the land domain of
every flood statistic; `adapt_apply_pre` writes the same file for each adapted
skeleton.

**12d `event_timing`.** Per scenario, at its own sea level: the peak travel
times from the main inflow and from the sea boundary to the main mouth
(`src.event_timing`), written to `runs/{scenario}/event_timing.csv`. Rule 14
reads them for the compound lag and the event-run end; see
[Forcing](#forcing).

**13a `run_spinup`, 13b `sanity_checks`.** One spin-up per basin and `slr_m`
of the requested scenarios; see [Spin-up](#spin-up). Rule 13b reports the share
of land pixels wetted during each spin-up and animates it.

**14 `build_sfincs`.** Per scenario: loads the skeleton, writes only the
water-level and discharge forcing, and hand-writes `sfincs.inp` with relative
references to the skeleton files (HydroMT's config writer makes references
outside the model root absolute). It runs after the spin-up, whose restart file
the event starts from.

**15 `run_event`.** Runs the scenario's `sfincs.inp` and writes the
inundation-ratio map; with `analysis: true` also an animation and
`flood_timeseries.csv` (about 12 min per run). The flood volume
there is the volume present at each map output (every `dtmapout`), so its maximum
is the peak volume at that sampling; summing each pixel's maximum depth would
overstate it.

**16 `compute_flood_metrics`.** Downscales the maximum water level to the subgrid
bed (`downscale_floodmap`) as `max_flood_depth.tif`, masks the sea, and writes
`flood_metrics.csv`: domain, land and urban areas, flooded area and share
(depth > `metrics.hmin`), urban exposure (land use `metrics.urban_landuse_code`),
mean and maximum depth, volume.

**12c, 17a-18** adaptation; see [Adaptation](#adaptation).

**19 analysis figures** (`analysis: true`). `analysis_preprocess`,
`analysis_calibration` and `analysis_run_event` draw diagnostic figures from
outputs and diagnostic files the production rules already wrote, so switching
`analysis` on or off reruns no production rule; with `verify_crests: true`,
`analysis_crest_check` also runs `analysis/check_crest_calibration.py` on round
2. Figures go to `<results_dir>/{basin_id}/figures/analysis/`.

**20 `upstream_boundary_check`, `run_report`.** Per basin, inputs of `build` and
`all`: the upstream-boundary verdicts (`analysis/upstream_boundary.py`), and a
report that collects them with the checks rules 11-16 wrote (stability, flood
metrics, forcing smoothness) and the warnings in the basin's logs, in
`<results_dir>/{basin_id}/run_report/`. The Snakefile's `onsuccess` prints it.

**Diagnostics (`analysis/`).** `plot_river_network.py` maps the clipped network.
`check_upstream_boundary.py` checks that river forcing points lie beyond the
sea's influence on the river level: steady GVF levels on the round-0 bed over
the whole network (`src.gvf_solver.forward_network`) at mean and bankfull
discharge, with the sea mouths at the nearest station's calm level and at
SWL_ext: per station the highest storm tide plus SLR × fingerprint over every
scenario in `scenarios.yml` with a surge RP and the stress case
(`testing.upstream_boundary_check.stress_surge_rp_yr`, `stress_slr_m`; RP100 +
1 m). Along each forcing point's main stem, the sea's influence ends
where the rise of the river level falls below `max(level_tol_m,
amplitude_threshold_fraction × A0)`; at mean discharge the forcing point
passes if its rise there is below the same threshold and it lies `margin_km`
beyond that end. Steady SFINCS runs of built models at mean discharge, with the sea calm
and at SWL_ext, compared with GVF along the main arms: in three basins
(low gradient with small and with 4 m surge, one steep) SFINCS put the
influence end within 2.9 km of the GVF estimate, with no amplification along
the channels, which sets `margin_km` 5. Bankfull discharge moves the end
seaward on the steep river (−40 %) and by 1–2 % on the low-gradient ones.
The 10 m above MSL rule (`high_gradient_elevation_m`) is reported for
comparison only: on a low-gradient river with a 4 m surge the 10 m contour
lay only 0.5 km beyond the influence end.
`check_bifurcation_options.py` compares
bifurcation discharge splits with and without the manual SWORD widths.

## Datums and vertical references

Every elevation and water level is in the model datum ("XGM2019e" in labels): the
shape of the XGM2019e geoid, on the level surface of the EGM2008 grid, tide free.
XGM2019e (Zingerle et al. 2020) combines GOCO06s, the geoid the MDT counts from, at
long wavelengths with terrestrial and altimetric gravity at short ones, where
GOCO06s alone (degree 300) misses decimetres that the filtered MDT does not hold.

| quantity | source frame | to the model datum |
|---|---|---|
| FathomDEM | EGM2008 | add `N_EGM2008 − N_XGM2019e` (`src.vertical_datum.geoid_offset_grid`, below) |
| MDT (CNES-CLS22) | GOCO06s on the TOPEX/Poseidon level surface, mean tide | add `Δ(φ)` (below) |
| GEBCO | local mean sea level | add the converted MDT: `H = H_MSL + MDT` |
| COAST-RP storm-tide levels | local mean sea level | `storm_tide_at_rp_m = storm_tide_at_rp_raw_m + mdt`, `mdt` converted |

The MDT is CNES-CLS22 (HYBRID-CNES-CLS2022), the mean sea surface above the
geoid. It is used twice: on GEBCO in rule 06 and on the COAST-RP levels in rule
07. It is NaN over land: rule 06 loads it with a `datum_correction.mdt_load_margin_deg`
(5°) margin and extrapolates it over land by inverse-distance fill before
resampling, so nearshore GEBCO pixels are not lost; rule 07d takes the nearest
valid cell within ±`datum_correction.fallback_search_deg` (3°) of each station.
The MDT is never applied to the DEM.

**Geoid offset.** Both models are read from their ICGEM files to XGM2019e's degree
(2190), rescaled to one GM and radius, and made tide free (XGM2019e is zero tide: its
C20 gets `4.17·10⁻⁹`, Rapp 1989); degrees 0 and 1 are dropped, so the offset changes
the geoid's shape only and keeps EGM2008's level surface and tide system. It is
synthesised with Bruns' formula and Somigliana normal gravity on the WGS84 ellipsoid,
at geodetic cell centres of 0.05° (below the 0.082° half wavelength of degree 2190),
over the domain's lon/lat box plus one cell, and resampled onto the DEM grid. The
method follows the GFM_Matrix pipeline.

**Conventions of the MDT** (`src.vertical_datum`, applied in `src.surge.load_mdt`).
A gravity model fixes the shape of a geoid, not its absolute height. Two
conventions remain, and the MDT and the DEM differ in both:

| | MDT (CNES-CLS22) | DEM after the geoid offset |
|---|---|---|
| level surface (m² s⁻²) | 62 636 858.57, the potential of the ellipsoid named in the file (`crs`: 6 378 136.3 m, 1/298.257) | 62 636 855.69, the EGM2008 grid's (zero-degree term −0.410 m on WGS84) |
| permanent tide | mean tide | tide free |

The geoid offset leaves EGM2008's level surface and tide-free system, so the MDT
goes from mean tide to tide free, `(1 + k) = 1.3` times the permanent tide. To the
MDT is added the height of its reference surface above the model datum,

`Δ(φ) = −(W_MDT − W_DEM) / g − 1.3 × 0.1985 P2(sin φ) = −0.294 − 0.258 P2(sin φ) m`,
`P2 = 3/2 sin²φ − 1/2`, `g = 9.7976 m s⁻²`

(Bruns' formula; Hughes & Bingham 2008, §2.1 and §6.2): −0.165 m at the equator,
−0.294 m at 35.3°, −0.552 m at the poles. It is negative everywhere, so the MDT as
released puts the sea too high. The tide system of the MDT is stated neither in
the file nor in its paper (Jousset et al. 2026). `Δ` belongs to this geoid offset:
one that kept the target's zero-tide system would need `−0.294 − 0.1985 P2` instead.

`calm_sea_level_m` is the mean MDT over a basin's selected stations: mean sea
level in the model frame, without SLR. It is the sea level of the initial
condition, of the round-0 calibration boundary and of the start of the spin-up;
each station's own calm level (`station_calm_sea_level_m`, its MDT) is where the
event lead-in starts. Coastal water levels are rounded to the nearest centimetre
(`src.surge.round_level`).

## Terrain merge

FathomDEM (30 m) stores int32 centimetres in lowercase 1° tiles
`{ns}{lat:02d}{ew}{lon:03d}.tif` (e.g. `n00e010.tif`); rule 06 divides by 100.
Steps (`06_get_elevation.py`):

1. FathomDEM to the UTM working grid, coverage-weighted.
2. FathomDEM set to NaN on sea cells (land use 200): a terrestrial DEM reports
   spurious shallow elevation over water, so GEBCO fills sea, creeks, estuaries
   and lagoons.
3. Datum corrections as above.
4. GEBCO clamped to at most `terrain.gebco_max_depth_m` (10 m) below local MSL,
   because the deepest active cell sets SFINCS's CFL time step for the whole
   domain; and, on sea cells only, to at least `terrain.gebco_min_depth_m` (2 m)
   below it, which is also the depth of every sea-connected creek GEBCO cannot
   resolve. Local MSL is the MDT surface.
5. FathomDEM where valid, GEBCO elsewhere, blended linearly over
   `terrain.coast_blend_m` (300 m) seaward of the coast in open water only
   (water at least twice the blend width); FathomDEM pixels never change. GEBCO
   tiles merge with target-aligned pixels, so the clipping box does not shift
   the data.
6. Remaining interior gaps filled from data within 100 px; outside the domain is
   NaN.

## Land use and the sea

Land use 200 is the single sea/land criterion: sea mask, land masks, the weir's
ocean side, the initial condition and the water-level boundary all derive from
it. ESA WorldCover has no sea class (sea, lagoons, rivers and lakes are all 80),
so rule 05 derives 200 (`src/landuse.py`): WorldCover water that reaches the
domain border, with the basin's own river network as a barrier (width
`max(channel width / 2 × river_barrier_width_factor, river_barrier_min_width_m)`,
channel width as in rule 08,
minus LC100 sea) so the sea stops at the mouths; only water bodies holding an
LC100 open-sea pixel qualify; WorldCover nodata where LC100 says sea is added.
LC100 is therefore needed in both modes. The sea morphology runs on a coarsened
working grid (at most 60 M pixels) and is applied back to the fine water mask,
streaming rows in blocks of 20 M pixels.

## Grid

| setting | value |
|---|---|
| cell size `dx` | `sfincs.grid.resolution_m` (100 m) for every basin; `resolution_overrides_m` per basin (none set); the mesh cells are this frame cell times powers of two |
| mesh | quadtree on the `dx` frame (`sfincs.grid.mesh`, `src.mesh_build`); target sizes 400 m away from channels and coast (`base_cell_m`), 100 m within 200 m of the coastline (`coast_cell_m`, `coast_band_half_width_m`), 50 m over the burned channels and 25 m beyond their banks (`channel_cell_m`, `channel_bank_buffer_m`); each level is `dx` times a power of two |
| subgrid pixel | `dx / sfincs.subgrid.nr_subgrid_pixels` (10 m at the defaults); channels narrower than a cell live in the subgrid tables |
| orientation | axis-aligned (north-up), `rotation` 0 |
| extent | the delta polygon's bounds floored/ceiled to multiples of `dx`, so every cell the polygon touches exists and the active mask (`all_touched`) can include it |

`{basin_id}_sfincs_grid.json` (rule 04) holds `x0, y0, dx, dy, mmax, nmax,
rotation, epsg` and the affine transform in SfincsModel orientation:
`translation(x0, y0) × scale(dx, dy)` with `dy` positive, so row 0 is on the
south side, row = SFINCS `n`, column = `m`. Models are created with `src.grid.create_model_grid`, which
raises if the SfincsModel transform differs from the JSON.

On the south-up model grid rioxarray's `rio.bounds` and `rio.reproject` can
crop or raise; use HydroMT's `.raster.*`.

SfincsModels are created with `mode="w+"`, never `r+`; an existing model is
opened read-only (`"r"`) and redirected to a new root with
`sf.root.set(<root>, mode="w+")`.

## River network

The network is SWORD v17c (`river_network`: one GeoPackage per region, layer
`reaches`), read by `src.sword.read_sword_reaches`, which maps the published
topology (`rch_id_dn_1..4`, `rch_id_up_1..4`) to the `rch_id_dn`/`rch_id_up`
list strings used downstream, and reverses every reach line that runs upstream
(SWORD v17c draws all reaches of the current basins from mouth to source), so
every rule reads lines that run downstream. Rule 02 then overwrites `width` on the reaches in
`config/sword_width_corrections.csv` (from satellite-image inspection; the rule
stops if a reach's SWORD width no longer matches the expected value) and marks
them `width_source = manual`. `analysis/check_bifurcation_options.py` runs the network
without and with these widths. Reach ids are normalised with `str(int(float(x)))`
(`src.river_network.normalize_reach_id`) before any dict or set operation;
`rch_id_dn` is a list string split on commas and whitespace.

Rule 08, in order: fix T-junction tails; walk downstream from the rule 07d
crossings; turn seeds fed from inside the network into outflows; trim seeds to
the domain; end every flow path where it enters wide open sea; write the delta-outline outflow points (reaches crossing the delta
outline that are no seed, mouth or bifurcation, later SFINCS water-level
boundaries held at a river exit level, mask 2); drop reaches without any width; swap `width`/`max_width`
where `max_width < width` (the 30 m `max_width` fill value is never swapped in);
with `river_processing.width_qa.width_source: swot_p50`, replace `width` by
SWOT's median observed width (`width_obs_p50`) wherever SWORD v17c has one and
the width is not manual (`src.river_network.apply_swot_median_width`; rules 05,
07d and 19a use the same width); raise mouth widths to their widest upstream neighbour; accumulate
`bankfull_discharge_m3s` into `bankfull_discharge_acc_m3s`. At a bifurcation
discharge splits in proportion to arm width only (equally if all widths are
zero). A canal arm (SWORD lakeflag 2 on the arm's chain to the next junction,
plus `river_processing.canal_routing.force_exclude`; not where every arm is a
canal) and every reach fed only through it leave the network
(`network_edit: canal`, `src.river_network.reaches_fed_only_through`): they are
neither burned, walled nor routed. Then a minor arm, routed less than
`river_processing.minor_arm.max_discharge_m3s` (100 m³/s) below a parent where
that is under `parent_fraction` (10 %) of the parent's discharge (parent above
1,000 m³/s), leaves with the reaches fed only through it
(`network_edit: minor arm`, `src.river_network.minor_arms`), repeated until none
is left; every kept reach carries discharge.

Open sea (`river_processing.open_sea_stop`, `src.open_sea`): SWORD carries
reaches on through estuaries, bays and dammed-off lakes that the land-use sea
class (200, rule 05) already makes sea, and there neither the Manning bed nor
the side-arm cap of rule 11 applies (1248635: the Oosterschelde arms). The
land-use source is resampled by mode to a 100 m grid; sea 8-connected to the
grid edge gets a local width of twice the distance to the nearest other cell.
Sampled every 50 m downstream, a flow path ends at the first point from which
it runs 1 km through sea at least `min_width_m` (2 km) wide; the reach keeps
200 m beyond it, as SWORD's mouth reaches run past the coastline (150-250 m in
six basins), and the reaches no seed reaches any more leave the network
(`network_edit: open sea`, the cut reach `open sea, trimmed`). Narrower sea does
not cut: in 1416812 the sea class runs up a tidal channel up to about 1 km wide
for 40 km, and a 1 km threshold would already drop one of its three
bifurcations. Of six basins, the cut changes 1248635 (14 reaches, 133 km of 795
km) and 3279946 (one reach at a mouth, 3 km).

Mouths short of the open sea (`open_sea_stop.mouth_extension_max_m`,
`src.open_sea.extend_mouths_to_open_sea`): a reach with no downstream reach
whose last vertex lies off that open sea (in a marsh or on tidal flats, where
SWORD stops) runs on to the nearest open-sea cell of the same 100 m grid, along
the least-cost 8-connected cell path (cost per metre: water 80/200 1, wetland
90/95 3, other land 10), at most 20 km long; it keeps its width and discharge
(`mouth_extension_m`, `network_edit: extended to open sea`). A mouth with no
such path keeps its line (`off open sea`, warned). In the nine basins: 0.1-0.4
km at the three 4267691 bird's-foot passes, one 1.7 km and one 0.1 km mouth in
1248635, 0.1 km in 620947, 2444235 and 3279946; 1248635's 23270200161 has no
path.

## River depth and crest calibration

Rule 11 is the only source of river depth and weir crests. Round 0 sets the
river bed from the water-surface slope (no SFINCS run); one disposable SFINCS model (production grid
and subgrid set-up, production weir geometry) is then built and run up to twice
(round 1 only with `crest_source: round1`, round 2 only with `verify_crests: true`):

| round | weir | channel | sea boundary | purpose |
|---|---|---|---|---|
| 0 | -- | estimated bed | -- | river bed (no SFINCS run) |
| 1 | every edge at `weir_crest_m` (1000 m) | burned bed | storm tide at the FLOPROS coastal RP, ramped in and held | crest per weir edge; written but not run with `crest_source: gvf` |
| 2 | production crests | as round 1 | as round 1 | verification: reports overtopped edges, changes nothing; runs only with `verify_crests: true` |

Both SFINCS rounds ramp the sea and the rivers to their design levels and hold
them:

- sea: every station from the calm level to its storm tide at the FLOPROS
  coastal return period over `ramp_hr`, with the rivers' half-cosine weight,
  then held to the run end; the sea starts calm. The held level fills bays and
  lagoons and stands at the dike whenever the river peak arrives; the event
  runs' storm-tide wave touches its peak for about an hour at the boundary. The arrival time of the river at the
  mouth is checked on the river-only event run (`analysis/travel_time.py`,
  docs/river_depth_gvf.md);
- rivers: each crossing from its reach's mean discharge (the flow that holds the
  initial river level, below) to the discharge at the FLOPROS riverine return
  period (`river_protection_rp_yr`, log-RP interpolated from the discharge
  table; bankfull when absent), over `ramp_hr` (6 h) with the half-cosine weight
  `0.5 (1 − cos πs)` used for every river forcing (`src.river_forcing.cosine_ramp`),
  then held to the run end.

The run lasts `ramp_hr + calibration_run.first_hr` (6 + 36 h) and then continues
from its restart (water levels and fluxes) in parts of `chunk_hr` (48 h) while a
centreline cell's rise still to come exceeds `steady_check.tol_m` (5 cm), at most
`calibration_run.max_days` (30 d) in all; a round still not steady there warns,
or fails with `steady_check.fail`. No travel or settling time is estimated: steep
rivers settle within hours (2209166: steady in the first 12 h, against a
diffusive settling time L²/D of 51 h), rivers under a storm-tide backwater only
after days (3279946: about 180 h, against an L²/D of 75 h), and no single scale
predicts both. The rise still to come is extrapolated from the cell's last three
`window_hr` (12 h) means, so `first_hr` is at least 36 h: with the last two rises
d1, d2 and ratio r = d2/d1, capped at `ratio_max` (0.9), the rest is d2 r/(1 − r)
(`src.sfincs_run.remaining_rise_m`). On 3279946 the rise shrank by a factor 0.73
per 12 h, so a cell rising 5 cm over the last window still had about 14 cm to go.
The forcing, held after the ramp, spans `max_days`. Earlier parts keep their
maps as `sfincs_map_chunkNN.nc`; `sfincs_map.nc` holds the last part, with
`zsmax` over the whole run (`src.sfincs_map.fold_max_fields`). The spin-up (rule
13a) runs the same way in `spinup.chunk_hr` parts with its own `spinup.max_days`.

**Time-step factor and stability.** Every run of a basin uses one
`sfincs.alpha`: 0.5, or the basin's entry in `sfincs.alpha_overrides`. Rule 11 sets it for calibration and rule 12a writes it
into the skeleton, which the spin-up, event and adaptation runs inherit. An
override is the remedy only where the cause of an instability cannot be fixed.

Round 1 of rule 11, the spin-up (rule 13a), every event run (rule 15) and every
adaptation `pre` run check the cells along the river network
(`src.sfincs_run.level_reversal_m`, `river_network_stability`). Unstable means
a cell's hourly level goes back and forth, up-down-up or down-up-down over
three consecutive hours, with each of the three steps larger than
`alpha_reversal_max_m` (1 m), or its level turns non-finite. A steady rise,
such as the flood front filling the channel (up to 1.3 m/h on 3279946), and a
single dip or overshoot that recovers (the start-up of 3279946's round 1 near
the inflow: 2.2 m up, 1.0 m down, 0.5 m up) count less than the threshold, and
flooding outside the river network is not looked at. The Ebro production
spin-up and event runs swing at most 0.01 m; its event runs with check valves
of c = 1000 swing 1.8-2.0 m at 100-133 cells. An
unstable run stops its rule with the swing, the worst cell and the remedy
(`src.sfincs_run.stop_failed_run`); its map is kept as
`sfincs_map.unstable.nc`, since Snakemake deletes a failed job's outputs. A
failed SFINCS run stops the rule with its own error. A stable run writes the
check to `stability.csv` and the columns `max_swing_m` and `alpha` of
`flood_metrics.csv`.

**Forcing smoothness.** Before SFINCS starts, rules 11, 13a and 15 check the
run's discharge and water-level forcing, interpolated hourly as SFINCS reads it
(`src.sfincs_run.check_forcing_smoothness`, `sfincs.forcing_checks`) and log a
warning on a failure: the forcing is smooth by construction (half-cosine ramps
and blends), so a warning points at the generator. Discharge: the largest hour-to-hour change of the slope over the
largest hourly change stays at or below 0.6; a step or the corner of a straight
ramp gives 1, a 6 h half-cosine ramp 0.46, the design events at most 0.16.
Water level: no hourly step above 0.05 m may exceed 3 times both neighbouring
steps and the point's median hourly step. Tides turn sharply at low water (kink
ratios up to 1 in the GTSM series), so water levels are checked for jumps only;
their turns reach 1.8, while a 0.3 m step on the Ebro's 2 cm/h tide reaches
about 15. The median keeps a double low water on a large tide (1248635: 6-8 cm
in an hour between two nearly flat hours, median steps 0.2-0.6 m) from
counting.

Round 2 reports some overtopped edges even though its inputs equal round 1's
except the crests: lowering the crests from 1000 m changes SFINCS's solution by
a few cm even where no water reaches them, and a few unstable cells (levels
swinging metres per hour) amplify it. 2433835: with every crest 1 m above any
water, levels still differ by up to 0.09 m; round 2 overtops 200 of 2,020 edges,
mostly by a few cm. Accepted as minor; crests are not raised for it.

**Depth** (`src/river_bed.py`, settings under `river_depth_modelling.bed`). Steady 1D
energy gives the friction slope as the water-surface slope minus the change of
velocity head, S_f = S_surface − d(u²/2g)/dx, also in backwater, so the local
depth follows from Manning at S_f; rule 10's surface places the bed. The channel the bed is
burned into carries `river_processing.channel_manning_n` (0.03) in
`roughness.tif` and `roughness_on_grid.tif` (rule 09), the n the depth is
computed with.

- *Network.* Nodes every `water_surface.node_spacing_m` (500) along each reach,
  reach lines oriented downstream, junction ends shared (`src.gvf_target`);
  rules 10 and 11 build it identically, and rule 11 checks rule 10's node ids
  and positions against it. Structures are open: no level step at weirs or
  locks, which open in floods.
- *Discharge.* GloFAS discharge at the seed crossings, accumulated through the
  network like the calibration discharge (summed at confluences, width split at
  bifurcations): `bankfull_discharge_m3s` with
  `design_discharge: bankfull` (default), `mean_discharge_m3s` with `mean`. The
  depth hangs below the mean-flow level, so `bankfull` treats that level as the
  bankfull stage: the bed sits lower by `h_bankfull − h_mean` than with `mean`.
- *Level and slope*: rule 10's surface and slope at every node.
- *Depth*, at every node: Manning normal depth of a rectangular channel
  (hydraulic radius `W h / (W + 2h)`, the section of the GVF solver) at
  `max(S_f, slope_floor)` (1e-5 m/m). Normal depth diverges on a flat
  surface, so the floor bounds the depth there while the surface keeps its own
  slope. With `velocity_head: true` (default) S_f comes from a fixed-point
  iteration from the depth at the surface slope (1 mm tolerance; u capped at
  `froude_cap`); this is the term the GVF solver keeps in its (1 − Fr²)
  denominator, so the bed is the inverse of the forward solve up to the
  smoothing. The velocity head is smoothed over the slope's smoothing length
  and differenced along the largest-Q path, as the surface slope is; node to
  node, the iteration diverges on short edges. Ebro: S_f up to 12 % (median
  2 %) above the surface slope, most where the channel deepens towards the
  floored reach; bed median +0.01 m, p95 +0.19 m against the surface slope
  alone. With `false`,
  S_f is the surface slope. W is the nearest SWORD node width, scaled so each reach's median
  matches the pipeline reach width (manual corrections included), as a running
  median and then mean over `width_smoothing_m` (5 km) of network, across reach
  boundaries but through a bifurcation or confluence only along the largest-Q
  path, so an arm keeps its own width; raw node widths give ±5 m bed jumps
  (4267691: 172 steps > 3 m), and the per-reach scaling alone steps the width
  at reach ends. A node without
  discharge stops the run (rule 08 leaves none). A node shared
  by reaches takes the discharge of the largest-Q one, as it takes that path's
  slope.
- *Branch nodes* (three or more reaches meet: bifurcations, confluences): the
  bed is the mean of the beds of the two nodes the slope is taken from, the
  next node up- and downstream along the largest-Q path. The slope there spans
  the main channel and the largest arm and the width is smoothed over all arms,
  so a Manning depth of its own can stand metres above or below both
  neighbours (3279946: up to 6.6 m).
- *Mouth depth*: over the last `mouth_depth_zone_m` (20 km) of each terminal
  stretch (the unbranched reaches from the last junction down to a mouth),
  walking downstream, the depth stays within `mouth_depth_growth_max_m` (0 m)
  of its smallest value so far (`src.river_bed.cap_mouth_depth`). Manning
  depth at the floored slope grows where SWORD narrows toward a mouth
  (4267691's bird's foot: 21 to 34 m over 15 km), and a channel deepening into
  the shallow sea ends in a bar the GVF and SFINCS cannot pass the discharge
  over. Over a mouth extension the bed then runs linearly from its start to
  the DEM (GEBCO) at its end, at most GEBCO's shallow clamp
  (`src.river_bed.blend_mouth_extensions`).
- *Bed* = surface − depth. Where the DEM is GEBCO bathymetry rather than a
  FathomDEM water surface, i.e. at `water_body` nodes whose DEM is below
  GEBCO's shallow clamp (`calm_sea_level_m − gebco_min_depth_m`; a bed at the
  clamp means GEBCO was too shallow and would form a sill), the bed is the
  DEM; river beds within `bathymetry_handover_m` (5 km) of such a node blend
  linearly into it.
- *Forward check*: a steady GVF solve on the bed over the whole network at the
  design discharge, from the surface at the network ends
  (`src.gvf_solver.forward_network`), minus the surface. The friction
  distance is the model grid's 4-connected cell path along each reach line
  (`src.gvf_target.grid_path_chainage`), the path the burned channel takes in
  SFINCS: up to √2 longer than the line on a diagonal, more on a meander (Ebro
  ×1.27). The same solve at mean discharge is the initial river level of
  rules 11 and 12a. The depth uses the
  40 km slope and the floor while the surface keeps the 5 km smoothing, so they
  differ by design: positive where the bed carries the design discharge above
  the smoothed FathomDEM level (FathomDEM's flat, sea-level lower rivers; the
  floor), negative where below. Logged for all river nodes and the largest-Q
  paths (p5/median/p95, share within 0.5 and 1 m) and mapped in
  `figures/analysis/11_calib_river_forward_check.png` (fixed −3 to 3 m).
- The bed at each model centreline cell (`src.river_bed.values_at_points`) is
  the absolute bed elevation (model datum) used as burn anchor. Per-node results,
  with the forward level, are written to
  `visuals/11_calibration/river_bed/<basin>_river_bed_nodes.*`.

**Burn.** Each reach is burned independently from its own bed anchors
(`src.river_burn.burn_river_channel`); junction anchors take the mean of the
neighbouring reaches, extrapolation is clamped, and seed reaches get a flat end
cap. The burn is done once, on the subgrid pixel grid, clipped to the coarse
channel mask, as `river_burned_subgrid.tif`; the main-grid `dep` of channel cells
is the per-cell mean of those pixels (`river_burned_dem_sfincs_grid.tif`).
Rounds 1-2 and the production skeleton read the same file, and the skeleton
raises if it is not on its own subgrid pixel grid. Each crossing's discharge
is split evenly over the cells of a channel-normal cross-section of the reach's
full `width`: the one nearest the crossing (along the reach, within 2 km) that
lies wholly in active cells. One cell taking a large river whole piles water up
in it (Rhine at RP 1000: 43 m above the downstream level).

**Crest.** Per weir edge, with `crest_source: gvf` (the default; round 1 is
written but not run):
`crest = ceil_cm(max(GVF(water side) + gvf_crest_buffer_m, coastal storm tide) + freeboard_m)`,
with `freeboard_m` 0 and `gvf_crest_buffer_m` 0.05 m, rounded up to the next
centimetre (`src.surge.ceil_crest`). With `crest_source: round1`:
`crest = ceil_cm(max(zsmax_round1(water side), coastal_protection_crest_m) + freeboard_m)`;
round 1 has no overbank relief, so its maximum level holds the calibration
discharge and storm tide including coastal amplification, and an edge whose
water side never wets takes the coastal crest. With `crest_source: gvf` the water side takes the 1D GVF level (`src.gvf_network`) of the nearest node in its own
channel-water component, none where its cell bed is not below that level. The GVF ends each
sea mouth at the held level of round 1's closest water-level forcing point (`sfincs.bnd`),
so it starts from the boundary SFINCS is forced with; round 1's forcing is set whether or
not round 1 runs. The GVF runs before round 1, in passes that each take the mesh conveyance
and sea links at the previous pass's levels, until no node moves more than 5 mm; after 12
passes without that, rule 11 stops with an error and no SFINCS run starts on that basin
(the workflow profile sets `keep-going`, so other basins go on). At each delta outflow point (a reach
leaving the domain inland) SFINCS gets a water-level boundary (mask 2) on the mesh-edge
cells inside the weir corridor only, so the weir seals it off from the land beside it
(cells outside are closed in rule 11), held at a rating
level (`src.river_exit`): `level = bed + d_mean · (Q_in / Q_in,mean)^b`, with `Q_in` the
run's summed river inflow (`sfincs.dis`), `d_mean` the GVF depth at the exit node at the
mean inflow and `b` set so the curve passes the GVF level at the calibration inflow too.
The rating (`{basin_id}_river_exit_rating.csv`) is applied to round 1, spin-up, events and
adaptation runs: each exit is written as two `sfincs.bnd` points 1 m apart so no exit cell
blends with a sea point (checked), and `sfincs_river_exit.csv` in the run directory lists
their columns. Sea-level readers (`src.river_exit.sea_bnd_indices`, `max_sea_level_m`)
skip them, and the GVF treats exit cells as outflow, not sea ends. A downstream river
boundary (mask 5) is not used: SFINCS's wiggle suppression locks the river sources after
the start-up surge and the mask-5 boundary amplifies the resulting oscillation until the
run fails. The rating lags no flood wave, keeps the GVF's split at the exit's junction
and extrapolates above the calibration inflow. The coastal storm
tide is the inverse-distance (1/d) mean of the `coastal_crest_stations` nearest stations'
storm tide at the FLOPROS coastal RP, without coastal amplification. `sfincs.weir` is rewritten at
1 cm (`src.sfincs_run.write_weir_file`) because hydromt-sfincs writes 0.1 m.
Crests are calibrated at present-day sea level. SFINCS keeps a weir face only if
its crest is above the face's subgrid minimum level (`uv_zmin`); a lower face
opens as plain subgrid flow, so later runs would not have round 1's dike
(2433835: 372 of 3,266 faces, round 2 up to 0.19 m off). Every crest is
therefore at least `uv_zmin` + 1 cm of its face in round 1's subgrid table; the
bank holds water to that level anyway
(`src.protection_weir.floor_crests_above_face_zmin`). Round 2 then reproduces
round 1. Overtopping is reported above 1 cm, the crest precision.

**Pocket cells.** SFINCS sets the weir discharge from the previous time step's
levels, without relaxation. A cell beside the weir with little wet area just
above the crest therefore overshoots every step once overtopped, when
dt · Σ dQ/dz / wet area > 2. The overshoot does not depend on alpha alone: a smaller
time step only moves it to a deeper overtopping. On the Ebro such cells on the
gorge sides, with a few subgrid pixels at river level and the rest on the slope,
swung 0.3-0.85 m per step at alpha 0.25 and set off the instability at 0.5.
Rule 11 lowers them once, after the crests are set
(`src.protection_weir.cap_pocket_cells`, `river_depth_modelling.pocket_cap`):
- **Which cells:** cells on either side of a weir edge of which some, but less
  than `max_wet_fraction` (0.3) of the cell's area, lies below crest + d for
  some d in `overtopping_m` (0.02-0.5 m).
- **What changes:** their subgrid pixels above crest − `below_crest_m` (0) are
  lowered to that level. The crest is the lowest of the cell's weir edges.
  Pixels below it are kept.
- **Where it is used:** the lowered pixels are written as
  `{basin}_pocket_cap_subgrid.tif`, the first subgrid elevation source of the
  production table (`depth_crest_calibration/production/`). Round 2 runs on that
  table and rule 12a copies it.
- **Floored crests stay valid:** pixels are only lowered, so every face stays
  below its floored crest.

On the Ebro 6 h probe (565 cells) alpha 0.5 then runs at its full time step
(4.7 s, against 2.4 s at 0.25) with no oscillating cell. Peak levels stay within
1 cm of the uncapped alpha 0.25 run in 90 % of cells. The capped pockets hold overtopping water over
their full cell area, which delays the overtopping front across the delta
floodplain by about 9 min.

**Weir geometry** (`src.protection_weir.build_coastal_protection_weir`). One
continuous line along the coast and both river banks, built on the model grid
edges between land and water-like cells (sea plus channel). Land or water
patches smaller than `min_component_area_m2` (300,000 m², 30 frame cells of 100 m) are found with 8-connectivity
and dissolved into the other class, so no ring is drawn around them and no gap
is left in the larger feature. With `unprotected_ocean_wetlands: true`, wetland
classes 80/90/95 touching the open sea stay seaward of the dike. Weir discharge
uses `weir_par1` (Cd 0.6).

## Forcing

**River (rule 07d).** Crossings are the network reaches cutting the domain
outline; each is moved to where it enters the domain and must flow into the
network. Each takes the GloFAS v4.0 cell (`dis24`, daily, 0.05°) containing
its point, if that cell's mean discharge is at least
`glofas_min_mean_discharge_m3s` (10); a cell within `glofas_check_radius_km`
(10 km) with `glofas_check_ratio` (1.5) times that mean logs a warning. Two
crossings in the same cell stop the rule. Extreme-value analysis
(`src/extreme_values.py`) needs at least `min_days` (9131, about 25 years):

- bankfull discharge: annual maxima, GEV, at `bankfull_rp_yr` (1.5);
- return-period table: peaks over threshold with a GPD fit (L-moments),
  threshold searched for 1-5 peaks per year, evaluated at 212 standard return
  periods (1, 1.5, 2, every 5 years to 1000, every 1000 years to 10000);
- `preview_rp_yr` (100) is a diagnostic; it and the bankfull value must be finite
  for the crossing to be forced (`has_glofas`). Any other fit failure stops the
  rule.

*GloFAS is used uncorrected, not bias-corrected against GRDC gauges.* The
gauge match: the 15 inflows of the 8 basins with river forcing against 6,503
GRDC stations (four GRDC exports); a gauge matches when it lies outside the
domain, its drainage area is within ±30 % of the inflow's SWORD `facc`, and its
record holds at least 10 complete years in 1979–2025. Reasons:

- Few inflows have a gauge. One inflow has one at the inflow (Ebro, Tortosa,
  4.7 km, 39 overlap years); two more have one on the same river 21–41 km away
  (Rhine at Rees, Meuse at Venlo); 12 have no usable gauge within 50 km (the
  Red River gauge at Alexandria lies 1 km away but its record ends in 1983),
  five of them none with a plausible drainage area within 150 km. A correction would apply
  to a few inflows of a few basins, and correcting one inflow but not the
  others changes their ratio in every basin event (rule 14 scales all inflows
  by the main inflow's factor).
- Where a gauge matches, GloFAS shows no mean bias. GloFAS/gauge mean
  discharge on their common days (90 % year-block bootstrap interval): Ebro
  0.97 (0.93–1.02, 1979–2021), Rhine 1.02 at Rees and 1.04 at Lobith, Meuse
  1.02 at Lith and 1.08 at Venlo. GloFAS v4 is itself calibrated against about
  2,000 gauges (KGE'). Comparing record means from different periods suggests
  a bias that is not there: Ebro 289 m³/s (GloFAS, 1979–2026) against 421 m³/s
  (Tortosa, 1913–2021, largely before the reservoirs).
- Matching by distance picks the wrong river: the nearest gauge to the Meuse
  inflow (27,647 km²) is the Niers at Goch (1,203 km², 8 m³/s), 14 km away. Any
  use needs an area check, which in turn rejects most nearby gauges.
- Daily quantile mapping is unstable in the tail: beyond the overlap's range it
  extrapolates with the slope of the two largest overlap values, so the
  100-year discharge depends on a few days of record.

Flood quantiles of GloFAS and the gauges are not compared.
`analysis/inspect_grdc_correlation.py` plots GloFAS against the nearest GRDC
gauge of each inflow (`<results_dir>/{basin_id}/figures/analysis/`). Rule 07d
can quantile-map GloFAS to a gauge (`boundary_forcings.river.bias_correction`);
it is off (`enabled: false`).

**River (rule 14).** A scenario's return period is looked up in the table by
log-RP interpolation. `event_hydrograph.source: glofas_event` uses the real
GloFAS flood of the main inflow whose peak is nearest that level, scaled to it
(above the record: the mean of the `n_largest` events, each scaled); other
inflows carry their own discharge on the same dates times the same factor.
`cosine` uses a synthetic wave of `period_hr` on the mean discharge. The daily
means are joined by a monotone cubic (PCHIP), so the slope is continuous and the
peak keeps its value and hour. The event starts at `Q_start`: the main inflow's
discharge at the riverine protection return period (rule 03, the discharge rule 11
calibrates the dikes for) when the peak exceeds it, since below it nothing leaves
the diked river; otherwise `start_fraction` (0.5) of the way from the mean to the
peak (`src.event_timing.event_start_discharge`). From the restart the discharge
holds the spin-up mean, then blends into the flood with a half-cosine weight over
`max(min_ramp_hr, π/2 × (Q_start − mean) / (max_rise_per_hr × peak))`, ending at
the last upward crossing of `Q_start` within `max_rising_days` before the peak
(`event_window`, `ramp_from_mean`), so the blend's steepest rise is
`max_rise_per_hr × peak` per hour; every inflow shares the weight and keeps its
own mean. On the 100-year events the ramp lasts 62 h (Ebro, `Q_start` 3,247 of a
3,739 m3/s peak, reached 17 h before it) and 53 h (Chao Phraya, 7,222 of 8,673,
57 h). After the river part ends the hydrograph carries on as it is. Scenarios
with a `Mean` river hold the mean discharge throughout; in `coastal_only` the
discharge points stay with zero flow.

**Surge.** Rule 07a picks 6-10 COAST-RP stations (deduplicated within 1 km,
search radii 10-1000 km). Return levels are exact table lookups at the
tabulated return periods; each station forces the nearest water-level boundary
cell within `water_level_buffer_m`, and SFINCS interpolates between them. With
hydrographs enabled the event is the average tide plus a surge shape peaking on
tidal high water, shapes taken from historic GTSM events near each return level
(HGRAPHER, Dullaart et al., 2023; GTSMv3 hourly reanalysis 1950-2024) over
±`max_window_hr` (240 h), long enough that the slow tails of multi-day surges
are not cut. Outside the shapes the average tide
repeats with its own period (the lag of its highest autocorrelation in 11-26 h).
The event is the hydrograph cut at its window start (below). From the restart
the boundary ramps (half-cosine, `hydrograph.ramp_hr`) from the spin-up's calm
level to the cut hydrograph's first value. When a compound run waits for the
river, the sea instead blends into the average tide after the restart, and the
surge ramps in over the `ramp_hr` before its window start. In `river_only` the
sea boundary is flat at `-(gebco_max_depth_m + 0.5)` m.

**Peak travel times (rule `event_timing`).** Per scenario
(`runs/{scenario}/event_timing.csv`), from the main inflow (largest bankfull
discharge) to the mouth of its mainstem, with the scenario's sea at the mouth:
the mean over the surge stations of the storm-tide peak level at its
`surge_rp_yr`, else of the calm level, both plus its `slr_m` × fingerprint
(`src.event_timing.scenario_sea_level_m`):
- river: the walled travel time (`src.river_profile.walled_travel_time`) at
  the routed bankfull discharge, with the whole discharge in the channel along
  the mainstem (the larger-discharge arm at each bifurcation) on rule 11's bed.
  Per node the wave speed follows the regime, from the linearised friction rate
  `r = g n² u / h^(4/3)` against the rise time `T = travel_wave_ramp_hr` (6 h):
  where `r·T` is below `wave_regime_rT[0]` (0.3) friction acts slower than the
  forcing changes, and the change travels as a gravity wave, `u + √(gh)` (wide,
  deep, slow reaches: 1248635's Meuse water bodies, 10 m deep at 0.015 m/s,
  `r·T` ≈ 0.15); elsewhere it takes the kinematic speed `5/3·u`, which is also
  the slower one in the transition up to `wave_regime_rT[1]` (3) (1248635 Waal,
  `r·T` ≈ 12). The kinematic speed alone gave 516 h on 1248635's 80 km Meuse
  path, the regime speed 51 h. Above bankfull the extra flow spills
  onto the floodplain and the peak travels at the bankfull channel speed; the
  estimate matched the SFINCS mouth-discharge plateau on the Ebro and Chao
  Phraya (`docs/river_depth_gvf.md`). A higher sea slows the wave over the
  drowned lower reach: Ebro 15.1 h (sea −0.05 m) to 16.3 h (0.76 m), Chao
  Phraya 53.1 h (1.20 m) to 61.0 h (4.20 m);
- surge: `sqrt(g h)` along the fastest wet path from the water-level boundary
  to that mouth, at the same sea level.

**Event timeline (rule 14, `src.sfincs_run.event_timeline`).** The run starts at
the restart and has two parts:
- river event: the ramp from the mean to `Q_start` and the flood from its
  crossing of `Q_start` to its peak (`src.event_timing.event_window`);
- surge event: the blend from the calm sea (`hydrograph.ramp_hr`), then from
  where the storm-tide envelope (tidal high water plus the surge, above the
  MDT-only calm level) first rises above the coastal protection level at any
  station, at least `window_hr` (60 h) before the peak
  (`src.surge.surge_event_window`).

Both end by the same rule (`sfincs.boundary_setup.event_end`): 24 h
(`after_protection_hr`) past the hour from which the driver stays below its
protection standard, at least 48 h and at most 240 h after the peak, then the
travel time to the main mouth. River times count at the inflow (peak and fall
below the protection discharge), surge times at the sea boundary; the travel
time then carries the end to the main mouth, so the tail means the same on a
large domain (Chao Phraya, 53-61 h river travel) as on a small one (Ebro,
15-16 h). The standard is the coastal protection level for
the envelope and the protection discharge for the main inflow (`Q_start` when
the basin has no protection level). An event that never reaches it, such as a
100-year river on 1248635 (1000-year protection), ends after the minimum; a
driver still above it at 240 h, such as the river on 1416812 (2-year
protection), is cut there. SLR raises the calm level, not the envelope, so it
does not lengthen the event. The 24 h leave time for overtopped water to spread;
the flood metrics are maxima over time, and on the Ebro compound run 95 % of the
cells peak within 2 h of the surge peak (`analysis/check_event_timing.py`, TODO
B41). Tidal high water alone stays below the protection level on every
basin checked (1248635: 2.3 m against 4.23 m), so the tide cannot hold a surge
event open. Hours after the peak, before the travel time:

| basin | surge RP100 | surge RP500 | river RP100 | river RP500 |
|---|---|---|---|---|
| 1248635 | 48 | 48 | 48 | 48 |
| 1416812 | 48 | 48 | 240 | 240 |
| 2433835 (Ebro) | 48 | 48 | 63 | 115 |
| 2444235 | 48 | 48 | 48 | 49 |
| 4267691 | 48 | 55 | 84 | 163 |

With both, the river peaks `compound.lag_hr` after the surge peak (negative:
before); `auto` sets it to surge minus river travel time, so both peaks reach the
main mouth together. The part that needs more time before its peak starts at the
restart, the other waits in mean conditions (mean discharge, the average tide),
and the run ends when the later part ends. The timeline is set in rule
14, so a new lag or window reruns the event runs only, not the crest
calibration.

**No tide-gauge bias correction.** The surge forcing is not corrected against
GESLA v4.1 tide-gauge records. Reasons, on the nine basins:

- **Coverage.** Within 50 km of the domain, outside it, only three basins
  (Rhine–Meuse, Mississippi, Ebro) have an open-coast gauge with ≥ 10 complete
  years. Most nearby gauges are marsh, river or estuary stations inside the
  domain. A correction could therefore only be a per-basin option.
- **Screening.** After deduplication, step detection on the monthly
  gauge − GTSM difference and a hourly cross-correlation lag test, only the
  Rhine–Meuse kept usable gauges (Scheveningen, Cadzand, Brouwersdam,
  Noordwijk; 21-54 yr) keeps usable gauges. The Gulf of Mexico gauges lag GTSM by 41-90 min (they
  sit in passes and bays), Tarragona by 47 min (42 km from its GTSM station,
  r = 0.77), and two Sabine-area records share a 9-11 cm datum step.
- **Datums.** Gauge datums (chart, station, harbour) are not tied to the
  model datum used here, so only variability, not absolute level, can be
  compared.
- **Circularity.** COAST-RP is itself derived from GTSM, so correcting GTSM
  against a few gauges would not make the return levels consistent across
  basins.

`analysis/inspect_gesla_gauges.py` reproduces the coverage counts and the
screening per gauge (`figures/analysis/`, per basin and cross-basin).

**Sea-level rise.** Rule 07 stores only a dimensionless fingerprint per station:
local over global-mean AR6 regional sea-level change (Garner et al., 2021, Zenodo
DOI 10.5281/zenodo.5914710; values in mm; `ssp245`, medium confidence, 2100,
median; 1.0 when no AR6 location lies within 3°). Rules 13a and 14 add
`fingerprint × slr_m` to every station level: the spin-up of that `slr_m`
holds it, and its events start from there. `surge_forcing.nc` never contains
SLR, so a new `slr_m` reruns only that scenario and, if no requested scenario
had it yet, adds its spin-up.

## Spin-up

Rule 13a runs once per basin and `slr_m` of the requested scenarios
(`spin_up/slr_<slr_m>/`), with each crossing's constant mean discharge and the
sea ramped over `boundary_ramp_hr` from `calm_sea_level_m` to each station's
calm level plus `slr_m` × fingerprint: the levels the events of that `slr_m`
start from, so there is no jump at the restart. It runs in chunks of
`sfincs.spinup.chunk_hr` (48 h), each restarting from the last, until rule 11's
steady test passes on the river-network cells: no cell's
`steady_check.window_hr` (12 h) mean level differs by more than `tol_m` (5 cm)
from the window before (`src.sfincs_run.river_network_steady`). A spin-up still
not steady after `max_days` (14), or unstable, stops rule 13a. The
steady test passes after 13 h (2433835) and 87 h
(3279946). The restart at the end (`sfincs.spinup.rst`) and the spin-up length
(`stability.csv` `spinup_hr`) set the event's start: rule 14 places the event
there, whatever the forcing files' own lead-in (`boundary_forcings.lead_days`).
`storevel` is 0 in the spin-up; `sfincs_map.nc` is the last chunk's map, the
earlier chunks' are kept as `sfincs_map_chunkNN.nc`, and the observation series
(`sfincs_his.nc`) cover all chunks.

The initial water level (`zsini`) is `calm_sea_level_m` on the sea cells of
`zsini_sea_cells_on_grid.tif`, the steady GVF level of the routed mean discharge
on rule 11's bed on the river channel cells (`mean_level_m` of the river-bed node
table, network ends at rule 10's surface), and dry on land; sea cells outside the
largest connected sea body that lie below that level start dry at bed level
(`src.raster.dry_isolated_sea_cells`). Rule 11's calibration rounds start from
the same river level, with the sea at the calm level.

## Protection levels

Rule 03 (`src/protection_levels.py`) takes the dominant WRI Aqueduct
`geogunit_107` unit (largest pixel count) inside the delta polygon, read in a
window, and its FLOPROS (Scussolini et al., 2016) design return periods. About
74% of units have a riverine value and about 25% a coastal one; each hazard falls
back to the other hazard, then to `flopros_range.default_rp_yr` (2), and is capped
at `max_rp_yr` (1000). Outputs: `river_protection_rp_yr` and
`surge_protection_rp_yr` (with `*_raw_yr` and `*_source`).

The coastal value sets `coastal_protection_crest_m` (station-mean COAST-RP level
at that return period plus the mean MDT), the floor of every weir crest, and the
round 1-2 storm tide of the calibration. The riverine value sets the calibration
discharge. Protection is represented only by the calibrated weirs; forcing is
never reduced by it.

## Adaptation

Strategies (`config/adaptation_strategies.yml`) combine measures
(`config/measures.yml`: `offshore_barrier`, `pumps`, `lagoon_storage`,
`nbs_land_reclamation`, `water_retention`, `river_levee`, `coastal_levee`,
`urban_raising`, `retreat`).
Families (`advance`, `grey_protect_open`, `NbS_protect_open`, `protect_closed`,
`accommodate`, `retreat`) are written at scale 1 and expanded over `scales`
(0.4, 0.9, 1.0) into `<family>_04`, `_09`, `_1`; only parameters flagged
`scale: true` are multiplied, then checked against their bounds. A parameter is a
number, a `{coastal, river, compound}` map picked by the scenario's `event`, a
run-time value (`max_coastal_water_level`, `max_river_water_level`,
`max_discharge`), `current_protection` (never scaled) or `{fixed: x}`. Every
strategy and event combination is validated when the DAG is built.

A measure's `locations` is a geometry under `<adaptation_data_root>`, or `auto/<name>`:
a line that rule 12c `build_adaptation_lines` derives per basin from the
skeleton's baseline weir (`src.adaptation_lines`), so it follows the grid's cell
edges. Each weir segment is labelled by the water it faces: coast (open sea,
plus sea-linked wetlands when `unprotected_ocean_wetlands`), river (channel), or
for a segment between two land cells the water around the small merged island
it faces. Every SWORD outlet
reach gets a closure: the shortest straight crossing within 60° of perpendicular
to the river at the outlet reach's upstream end that reaches protected land on
both sides, snapped to cell edges. Sea cells the closures cut off from the open
sea form the estuary; coast segments facing it become estuary banks. The pump
line runs along the river centreline from 200 m upstream of the closure to the
outlet reach's seaward end (inland to sea). Outputs: `coastal_protection_weir_PC`
(coast + closures, `protect_closed`), `coastal_protection_weir_PO` (coast,
`grey_protect_open`), `river_protection_weir_PO` (river and estuary banks) and
`pump_river_mouth`. The rule fails when the river behind a closure is still
connected to the open sea.

| method | rule | approach |
|---|---|---|
| `pre` | 17b | edits a copy of the skeleton (weirs, drainage structures, subgrid), reuses the spin-up restart of the scenario's `slr_m` and reruns SFINCS (rules `adapt_build_forcing_pre`, `adapt_run_event_pre`, `adapt_flood_metrics_pre`) |
| `post` | 17c | chains each measure on the baseline `max_flood_depth.tif` without SFINCS |

`lagoon_storage` (advance) only acts in `post`; in `pre` the offshore barrier's
weir encloses the lagoon itself. The lagoon is the coastline (`locations`) x
`width` (coast-to-barrier distance) x `depth`, and it takes river water the
pumps cannot discharge and coastal water overtopping the barrier alike: listed
after `offshore_barrier` and `pumps`, it removes its volume as a uniform layer
from the class 1-3 flooding they leave.

`water_retention` in `pre` lets river water in through its `inlet`: the
existing levee segments within `inlet_snap_distance` (100 m) of the inlet trace
are lowered by `inlet_sill_below_crest`. `pre` flood metrics cover the baseline
land only (the skeleton's `land_bed_level.nc`), and a `water_retention` zone is
left out: land `nbs_land_reclamation` reclaims from the sea and water stored in
the zone count as neither flooded nor land area. The flood map itself keeps them.

Rule 17a classifies the baseline flood map by dominant source: 1 river,
2 coastal, 3 compound, from the river and coastal counterpart scenarios, and
4 embanked water, overriding the others: every pixel wet in rule 11's last
crest calibration round, i.e. the channel and foreshore up to the dikes at the
design discharge and coastal storm tide (present-day sea level).
`baseline_excess_volume.json` is the flood volume of classes 1 and 3, the water
beyond what the dikes hold, which sizes water-retention measures. Rule 18 gathers every baseline, `pre` and `post`
`flood_metrics.csv` of a basin into `runs/metrics_comparison.csv`.

## References

Full citations and versions of the datasets: [data.md](data.md).

- Dullaart et al. (2023): HGRAPHER storm-tide hydrographs.
- Edmonds, D.A., Caldwell, R.L., Brondizio, E.S. et al. Coastal flooding will
  disproportionately impact people on river deltas. Nat Commun 11, 4741 (2020).
  https://doi.org/10.1038/s41467-020-18531-4
- Garner et al. (2021), IPCC AR6 Sea Level Projections, Zenodo DOI
  10.5281/zenodo.5914710.
- Hughes, C.W., Bingham, R.J. (2008). An oceanographer's guide to GOCE and the
  geoid. Ocean Science 4, 15–29.
- Jousset et al. (2026), MDT CNES-CLS22. Earth System Science Data 18, 2285–2303.
- Kvas et al. (2021), GOCO06s — A satellite-only gravity field model. Earth
  System Science Data 13(1), 99–118.
- Pavlis et al. (2012), The development and evaluation of the EGM2008. J.
  Geophys. Res. 117, B04406.
- Rapp, R.H. (1989). The treatment of permanent tidal effects in the analysis of
  satellite altimeter data for sea surface topography. Manuscr. Geod. 14, 368–372.
- Scussolini, P., Aerts, J.C.J.H., Jongman, B., Bouwer, L.M., Winsemius, H.C., de
  Moel, H., Ward, P.J. (2016). FLOPROS: an evolving global database of flood
  protection standards. Natural Hazards and Earth System Sciences, 16, 1049-1061.
- Zingerle, P., Pail, R., Gruber, T., Oikonomidou, X. (2020). The combined global
  gravity field model XGM2019e. J. Geod. 94, 66.
