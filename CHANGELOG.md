# Changelog

Newest changes first. See `docs/methods.md` for the current description of how
the pipeline works; this file only describes *what changed and why*.

# 2026-12-30: unit tests pruned, regrouped and run on the production river-bed settings (- JS)

> **⚠ KIARA, PLEASE REVIEW:** adaptation code is unchanged. Its tests lost seven `validate_measure_params` cases in `test_adaptation_method_post_smoke.py` that were copies of those in `test_adaptation_method_pre_smoke.py`, and the `read_weir_file` test moved from `test_adaptation_scaling_smoke.py` to `test_sfincs_run_smoke.py`.

- **Why:** the suite had grown to 641 tests with duplicates, tests of code only the tests called, helpers copied between files and tests filed under the wrong module. Pipeline results do not change: DAG dry runs for 2433835 `compound_100_0SLR` give 15 (preprocess), 24 (build) and 17 (preprocess with `analysis=True`) jobs as before.
- **Count:** default run 641 -> 608 tests, plus 17 quick-look renders that now carry the `quicklook` marker and run only with `pytest -m quicklook` (they write PNGs into `.baseline/figures/` on every run). Run time: 159 s on an idle machine against 228 s before, but repeat runs under load took up to 280 s, so the gain is not established; the time is set by the subgrid-table builds in `test_mesh_build.py` and `test_mesh_model.py`.
- **Code only tests used, removed with its tests:** `always_keep` of `snap_points_into_region`; the `max_width_fill_m` argument of `fix_width_max_width_order` and `normalize_channel_widths` (the SWORD fill value is the constant `MAX_WIDTH_FILL_M`); `variable="level"` of `compute_flood_progression` and `animate_flood_progression` (depth only; the animation colour scale is unchanged); `channel_mask` of `burn_river_channel` and `cell_mask` of `line_window_cells`; `check_valves.weir_faces` and `weir_polylines`; `EVAResult.pot_n_peaks` and `n_valid_days`.
- **Redundant tests removed or merged** (same assertions elsewhere, or one parametrised test in place of several): discharge accumulation (chain length, width exponent, rejoin), EVA config keys and active flags, flood time series, `read_geometry`, `values_at_points`, SWOT width swap, written quadtree grid (three tests in one), frame mask, git hash fallbacks, river burn footprint, GloFAS containing cell, boundary verdict, surge preview and lead-in. The decorrelation test now checks a property (white noise gives lag 1, an AR(1) series a longer lag below the maximum) where it only checked the bounds.
- **River-bed tests on the production settings:** the shared `bed_cfg` fixture has `velocity_head: true`, `mouth_depth_zone_m: 20000` and `slope_floor: 1e-5` as in `config/config.yml` (was false, 0, 2e-5). Four tests of a single mechanism need the others off and now say so: the plain Manning depth test switches off velocity head and the mouth-depth cap, the forward-solve and sea-inversion tests switch off the mouth-depth cap (the 20 km test river lies wholly inside the 20 km mouth zone), and the three velocity-head tests set it off and on explicitly. No expected value changed; `slope_floor` moved no test.
- **Shared helpers:** `tests/unit/synthetic.py` holds the reach-table builder (was three copies), a GeoTIFF writer (was twelve), the refined quadtree (built once per session, was eleven times) and the straight-channel node table; `test_mesh_build.py` restores the upstream subgrid builder through one context manager.
- **Files:** `src.river_profile` tests moved from `test_upstream_profile.py` to `test_river_profile.py`; `test_alpha_check.py` merged into `test_run_stability.py`; restart read/write tests moved to `test_sfincs_restart_smoke.py`; the refined-mesh pocket-cap test to `test_pocket_cap.py`; the `forward_network` mouth test to `test_gvf.py`; `setup_logging` to a new `test_log.py`; `test_network_qa.py` renamed `test_river_network.py`. Every test module has a one-line docstring that matches its content.

# 2026-12-30: unused outputs, the run-length schematic and inline TODOs removed (- JS)

> **⚠ KIARA, PLEASE REVIEW:** the comment "TODO: this copies to all paths, see if i can change" in `workflow/scripts/17b_adapt_pre.py` (step 3b) is now TODO X73: every strategy without a land-use-writing measure gets a copy of the raw land use as `retreat_landuse.tif` (and of the sea mask as `sea_mask.tif`) only so `adapt_flood_metrics_pre` finds a file; the proposal is that the readers fall back to the raw files. No code change in the adaptation module.

No pipeline result changes (TODO X72).

- **`src.river_profile.walled_travel_time`:** drops the columns `t_kinematic_hr` and `t_gravity_hr`, read only by tests; `t_wave_hr` (the estimate rules 12d and `analysis/travel_time.py` read) picks the same speed per node. Parity on 15 synthetic profiles covering all three regimes: every remaining column bit-identical. `friction_rT` and `regime` stay: `regime` is the only use of `wave_regime_rT`'s upper bound. The tests check the kinematic and gravity times through `t_wave_hr` at a frictional and an inertial forcing time.
- **`src.water_surface.WaterSurface.rising_edges`:** removed (read only by a test); rising junctions are still logged as warnings, which the test now checks.
- **`analysis/coast_event_length.py`** and its test deleted: a schematic with no user.
- **Inline TODOs:** the 07c note on the peak lag between a basin's stations is TODO B94; the 07d GRDC coverage note is a plain comment (bias correction is off); the 17b note is TODO X73.

# 2026-12-30: wave-travel check ends at the sea; docs match the GVF crests and the mesh (- JS)

- **Wave-travel target (TODO X71):** `analysis/check_event_timing.py` timed the river wave to any water-level boundary cell (mask 2), and on a basin with a river exit (1248635) the exit cells are mask 2 too, so the path could end at the exit instead of the sea. It now ends at the sea cells only: new `src.river_exit.sea_boundary_cells`, the mask-2 cells whose nearest `sfincs.bnd` point is not a river exit (`sfincs_river_exit.csv`), as SFINCS assigns them. Basins without an exit are unchanged. Synthetic channel with the exit nearer the start: path 0.2 km to the exit before, 0.8 km to the sea now. Not rerun on 1248635: no finished event run on disk during the rebuild; `wave_travel_hr` and `lag_material` there can only grow.
- **Docs (TODO X70), no code or result change:** `docs/methods.md` lists rules 12d `event_timing`, 19 (analysis figures, `analysis_crest_check`) and 20 (`upstream_boundary_check`, `run_report`); rule 11 and the crest formula lead with `crest_source: gvf`, the default, and give round 1 as the `crest_source: round1` alternative; the grid table describes the quadtree mesh sizes; the GRDC and GESLA sections state the method and its evidence instead of recounting an evaluation. `docs/river_depth_gvf.md`: the dikes come from the GVF (sections 1 and 4, with the GVF pass rule), the advection evidence is marked as from a 100 m regular grid, and the `Open` list is removed: the bifurcation 44306300275 fix is done (width correction, TODO B37 in earlier entries), held vs hydrograph sea is TODO B36, and the Chao Phraya plateau check joins TODO B41.

# 2026-12-29: surge and river events end on the protection standard (- JS)

- **Event end (TODO B84):** a surge event ran each limb until the storm-tide envelope (tidal high water + surge) fell below 0.5 x the coastal protection level; on 1248635 and 1416812 tidal high water alone (1.4-2.3 m, 1.5-1.9 m) exceeds half the protection level (4.23, 2.81 m), so both limbs ran to the 240 h cap and their coast and compound runs simulated 487 h. A river event ended when the main inflow first fell below Q_start, at most 100 h (`river_fall_max_hr`) after the peak. Both drivers now end by one rule, `sfincs.boundary_setup.event_end`: `after_protection_hr` (24 h) past the hour from which the driver stays below its protection standard (storm-tide envelope against the coastal protection level; main inflow against the protection discharge, Q_start without one), at least `min_after_peak_hr` (48 h), at most `max_after_peak_hr` (240 h), then the travel time to the mouth as before. River times count at the inflow, so the travel time carries the end to the mouth on large and small domains alike. 24 h rather than a longer tail because the flood metrics are maxima over time and 95 % of the Ebro compound run's cells peak within 2 h of the surge peak (TODO B41 checks it on more deltas). A surge event starts where the envelope first rises above the protection level, at least `window_hr` (60 h) before the peak; the river start is unchanged. `protection_fraction` and `river_fall_max_hr` are removed from `config/config.yml` (go-ahead given); rule 14 gets `event_end` as a parameter, so every event run rebuilds.
- **Hours after the peak** (before travel time; rebuilt forcing, computed with rule 14's functions), old -> new. Surge RP100 / RP500: 1248635 240 -> 48 / 240 -> 48 (and 240 -> 60 h before the peak: coast run 536 -> 164 h after tref at a 48 h restart); 1416812 the same; 2433835 91 -> 48 / 100 -> 48; 2444235 62 -> 48 / 69 -> 48; 4267691 60 -> 48 / 62 -> 55. River RP100 / RP500: 1248635 100 -> 48 / 100 -> 48 (peaks below its 1000-year protection discharge, so the minimum); 1416812 100 -> 240 / 100 -> 240 (2-year protection discharge, still exceeded at the cap); 2433835 39 -> 63 / 91 -> 115; 2444235 22 -> 48 / 25 -> 49; 4267691 60 -> 84 / 139 -> 163. The storm tide above the protection level and the inflow above the protection discharge are single humps on all five, so "stays below" equals "first below" there. Surge runs get shorter everywhere, 1248635 and 1416812 coast runs by about 70 %; river runs get longer on 2433835 and 4267691 (the tail) and on 1416812 (the cap), shorter on 1248635. 1475442, 2209166, 3279946 and 620947 had no rebuilt forcing on disk. Flood metrics before and after: not run.
- **Also:** `docs/methods.md` (event timeline) and the config comments describe it. TODO B41 now covers checking the 24 h tail with long runs.

# 2026-12-29: water-level jump check against the tide's own rate (- JS)

No model result changes; only the forcing warnings of rules 11, 13a, 15 and the run report.

- **Jump check (TODO B93):** `src.sfincs_run.water_level_jumps` compared each hourly step with its two neighbours only, so a short flat stretch of a large tide read as a jump: 1248635's double low water (-0.055/-0.077 m between ~0.01 m steps) and the 6 h restart ramp from the calm sea when the tide moves against it (+0.05-0.09 m). A step now counts when it exceeds 3 x the larger of its neighbours and the point's median hourly step. The event forcing is written at 1 h (the surge forcing's time axis), so evaluating at the bzsfile's own resolution, as the TODO row proposed, would change nothing. Rebuilt event forcing, 25 restart phases x tide-only and 100-year coast runs to 420 h: flags 1248635 170 -> 4 (all at the series' last step, a steep flood-tide rise with one neighbour, ratio 3.0), 1416812 60 -> 0, 4267691 8 -> 0, 2433835 0 -> 0; the 3279946 tide sampled at all 6 hourly offsets 3 -> 0 (series-start flags only). A 0.3 m step on a 2 cm/h sea still counts (ratio ~15). Config comment and `docs/methods.md` updated; no key changed.

# 2026-12-29: dead code, stale comments and docs removed (- JS)

> **⚠ KIARA, PLEASE REVIEW:** (1) rule `adapt_build_forcing_pre` (17b) now declares the input `river_exit_rating` (`{basin_id}_river_exit_rating.csv`, rule 11): `14_build_sfincs.py`, which the rule reuses, reads it to write the river-exit boundary levels, and stopped with an AttributeError without it. Not run: the `adapt` dry run on 2433835 `advance_1` stops earlier on the missing `coastline_for_lagoon.geojson`. (2) `adaptation_method_post.dispatch_rules` loses its unused `catalog_path` argument (rule 17c passed `None`), and `apply_offshore_barrier` / `apply_coastal_levee` are annotated `-> dict`, as they return. (3) Docstrings there name `apply_urban_raising` as a reader of the flood map and land use, and `elevation` instead of `height`. (4) `analysis/check_adaptation_scaling.py` and `analysis/hmin_sensitivity.py` look for the auto lines in `<adaptation_data_root>/<basin_id>/auto`, where rule 12c writes them. The commented-out `apply_dike_ring` and `apply_storm_surge_barrier` stay.

No pipeline result changes. Checks: pytest 640 passed (653 before; the 13 fewer belong to deleted code); code health OK, 120 files; ruff 658; dry runs for 2433835 `compound_100_0SLR` list 15 (`preprocess`), 24 (`build`) and 17 (`preprocess`, `analysis=True`) jobs, as before; parsed values of `scenarios.yml`, `adaptation_strategies.yml`, `data_catalogue.yml` and `valve_test_case.yml` are unchanged.

- **Removed scripts and docs:** `analysis/dike_drainage.py` with its tests (the check-valve test case keeps what it used: configuration names and styles, `sfincs.inp` read/write, in `analysis/_valve_models.py`), `analysis/flood_depth_maps.py`, `analysis/slope_floor.py`, `analysis/run_lengths.py`, `tools/list_stale_figures.py` and `docs/river_depth_review_summary.md`: referenced nowhere, or describing a set-up that no longer exists.
- **Removed code:** `gvf_target.node_slope`, the bed-slot members of `GvfNetwork` (`reach_slots`, `n_slots`, `slot_node`, `slot_reach`), `io.general_path` and its wrapper in `00_common.smk`, `analysis/_basin_inputs.read_json`, two figures in `analysis/domain_figures.py` that were drawn and never saved, unused imports and the `slr_m` fallbacks in `00_common.smk` (the key is required), unused variables in scripts 02, 07d, 11 and 17b. Code that only tests used, with those tests: `water_surface.raise_wet_cells_to`, `Mesh.cut_inactive`, `_upstream_profile.sample_sfincs_at_nodes`, the `protection_rp_yr` argument of `extreme_values.analyse_cell` (`EVAResult.q_protection`); `Mesh.face_segments` and `gvf_solver.froude` move into the tests that use them as helpers.
- **`analysis/check_event_timing.py` reads the mesh output:** it expected a regular grid (`corner_x`, a 3-D `zsmax`) and skipped every quadtree run. Shares and percentiles now count mesh cells; the wave path, the late compartments and the maps use the mesh painted at its finest cell size, and the smallest compartment is 0.1 km2 (was 10 cells of 100 m). On the Ebro `compound_100_0SLR` run: 23,633 rising cells, p95 of the peak time 2 h after the surge peak, wave travel 2.5 h against tau95 9.5 h, 10 late compartments (15.8 km2). Default scenario `compound_100_0SLR`.
- **Crest check as a rule:** with `verify_crests: true` and `analysis: true`, rule `analysis_crest_check` (19) runs `analysis/check_crest_calibration.py` on round 2 and writes `figures/analysis/90_check_crest_calibration_margin.png` (dry run: 18 jobs for `preprocess`). The script stops with a message when round 2 does not exist, compares with round 1 only when round 1 ran, and tests the crests on the 0.01 m grid they are rounded to. Not run: no round-2 output is on disk.
- **Analysis scripts:** no script names a scenario that does not exist (`check_surge_boundary` and `plot_overtopping_volume` default to `coast_100_0SLR`, `depth_sensitivity` to the three 100-year 0SLR scenarios; `water_level_animation` takes basin, scenario and strategy as arguments; `plot_surge_vs_dike_crest` takes `--slr-m`). `check_river_bed`'s copies of `load_config`, `git_hash` and `raster_at`, and `peak_lag`'s `DEFAULT_BASINS`, are replaced by the ones in `_basin_inputs`. The scripts no longer add `workflow/` to `sys.path` themselves (`_common` does); the tests get `workflow/`, `analysis/` and the repo root from `conftest.py`.
- **Comments and docstrings:** corrected rule numbers and names that pointed at rules or files that do not exist (`protection_weir.py`, `raster.py`, `protection_levels.py`, `river_burn.py`, scripts 06, 07a, 11, 14, 15, rule file 07d), the `read_ind` docstring (one flat index, not rows and columns), `MIN_EVENTS` to `min_events`, references to `risk_metrics.csv`, and TODO ids that are no longer in `TODO.md`. Comments in `config/config.yml`, `scenarios.yml`, `adaptation_strategies.yml` and `data_catalogue.yml`: truncated sentences, scenario and file names that do not exist, the `verify_crests` and upstream-boundary descriptions.
- **Docs:** README, CONTRIBUTING, `docs/install.md`, `docs/running.md`, `docs/methods.md` and `docs/river_depth_gvf.md` match the code on: four site settings (with `adaptation_data_root`, which holds the measure files), rule 11 running SFINCS only with `crest_source: round1` or `verify_crests: true`, `adapt` needing one of those for the attribution mask, the target and figure-prefix tables, analysis scripts taking the basin id as an argument, analysis outputs under `<results_dir>/{basin_id}/figures/analysis/`, and the sign of the compound lag. Test counts are no longer quoted. The remaining docs pass is TODO X70.
- **Housekeeping:** `.gitignore`, `pyproject.toml` and `.pre-commit-config.yaml` drop entries for paths that do not exist; stale `__pycache__` folders deleted. TODO X69 (review `.baseline/` and the baseline table), X71 and X72 added.

# 2026-12-29: no step at the joins of the average tide (- JS)

- **Average tide (TODO X58):** `src.storm_tide_hydrograph.average_tide_signal` averages 24 h 50 min cycles from each daily anchor (higher high or lower low water) and tiles the mean cycle; the anchor does not recur exactly 24 h 50 min later, so the cycle's end missed its start and every join carried a step, once per 24.8 h. The last 2 h of the mean cycle now blend (half-cosine) into the mean tide over the 2 h before the next anchor. Steps at the joins: 3279946 -0.15 m in 10 min (neighbouring steps 0.01 m) at all 8 stations, now in line with its neighbours (-0.046 vs 0.045 m); kink ratio at the joins 4267691 ~100 -> 2-8, 620947 35-159 -> 3-8, 2433835 23-62 -> 2-4. High water and the surge shapes are unchanged on 1248635, 1416812, 2433835, 4267691 and 620947; only the 2 h before each join change (8 % of the signal), by at most the old step. Takes effect when rule 07c reruns (`--forcerun storm_tide_hydrographs`): `src` changes trigger no rerun; rules 11 (calibration sea) and 14 (event boundary) read the tide.
- **Forcing smoothness (TODO B87):** the listed one-hour steps in the event sea level (3279946 river 356->357 h and coast 322->323 h, 4267691 river 334->335 h) are the X58 joins. The remaining 1248635 flags are not forcing defects: a double low water (102->103 h, points 3 and 10) and the 6 h restart ramp from the calm sea when the tide moves against it (48->49 h); the event forcing is written hourly, so SFINCS reads these steps as checked, but at 5-9 cm in an hour they are small against the tide's median hourly step there (0.2-0.6 m); the jump check no longer flags them (entry "water-level jump check against the tide's own rate"). A step from a flat level now prints as such instead of "1000000.0 x its neighbours".

# 2026-12-29: compressed mesh and forcing netCDF (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b copies and reads the skeleton's `sfincs.nc`; it is now zlib-compressed (values identical), so adapted model copies shrink with it.

- **`sfincs.nc` (TODO B72):** `QuadtreeTwin.write_grid` rewrites hydromt's uncompressed quadtree file zlib-compressed (new `src.io.compress_netcdf`, read undecoded so dtypes, fill values, attributes and values stay as written). 1248635 production: 92.2 → 7.2 MB per copy (round 1, production, skeleton, each adapted model). SFINCS v2.5.0 reads it with bit-identical zs, zsmax, zvolmax, vmax, zb and obs-point series (12 h Ebro river run, compressed against original grid).
- **Forcing files:** rules 07c and 07d write the hydrographs, `surge_forcing.nc`, `river_forcing.nc` and the GloFAS clip zlib-compressed (1248635: 2.6 → 0.3 and 0.7 → 0.4 MB); values, dtypes and attributes identical. Both rules rerun once under the code trigger.
- **One compression setting:** `src.io.NETCDF_ZLIB_LEVEL` and `zlib_encoding` replace `SUBGRID_ZLIB_LEVEL` for the subgrid table as well.
- **TODO:** B39 dropped: `event_timeline` already gives coast-only runs their own length (Ebro coast/river/compound 167/137/190 h); only the 07d forcing file stays long. B41, B72-B75 rewritten with the measured sizes, readers and options for smaller output and shorter runs.

# 2026-12-29: SWOT surface source removed (- JS)

- **Rule 10 (TODO B48):** the water surface is fitted to the FathomDEM medians only. `river_processing.water_surface.surface_source`, `swot_min_obs` and `swot_max_mad_m` are gone from the config, along with `src.water_surface.swot_node_levels`, `src.sword.read_swot_node_levels` and rule 10's SWOT inputs (`sword_regions`, `geoid_offset`, `domain_bbox`, `domain_gpkg`). The node table drops `level_source_m` and `level_source`: with one source they equal `level_raw_m` and `fathom`. Why: the SWOT surfaces were rejected as a bed basis (pass-to-pass spread 1.1-1.4 m; Chao Phraya peak Froude number 0.41-0.75 against 0.22), so they should not stay an option. Parity: the rebuilt surface table of basin 1248635 equals the old one in every remaining column (1,489 rows). Rule 10 reruns once because its input set changed.
- **Analysis:** `surface_options.py` keeps the FathomDEM surface (bankfull, period median, sea inversion); its summary drops the surface-minus-SWOT columns and the profile figure the SWOT node dots. `gvf_setup.py`'s bed alternatives shrink from A-J to A (production), B (period median) and C (sea inversion). SWOT node levels stay as an observation reference in `surface_stages.py` and on the long profile; the rule-10 SWOT slope check and the `swot_p50` widths are unchanged. `docs/river_depth_gvf.md` follows; `docs/river_depth_review_summary.md` keeps the full comparison as the review record.
- **TODO B92 dropped:** `boule` stays pinned in both environment files; `pyshtools` (the XGM2019e datum) requires it.

# 2026-12-29: Mississippi GVF converges: own-level sea links, mouths to the open sea, mouth depth cap, lock canals out (- JS)

- **Sea links (TODO B81 cause):** `src.gvf_network.solve_pass` took each sea link's resistance at the end level of the previous pass; at the 4267691 bird's foot (ends 11-12 km of shallow GEBCO sea from the open boundary) that flipped between a dry link (head 165 m) and a near-free one (0.01 m), and the passes swung 20.6 m. New `sea_link_at_own_level` solves the head at the level it lifts the end to, `dh = r(z_end + dh) q|q|`, bisected to 0.1 mm (doubling from 1 m up to 100 m for a link dry at its end level), with q the previous pass's balanced discharge. Of the other deltas only 1248635 (heads <= 6.3 cm), 1416812 (36 cm) and 3279946 (3.6 cm) have sea links; the rest are unaffected by this part.
- **Mouths to the open sea (rule 08):** new `src.open_sea.extend_mouths_to_open_sea`: a mouth reach whose last vertex is off the open sea (land use 200 connected to the edge, 100 m grid) runs on along the least-cost 8-connected cell path to the nearest open-sea cell (cost per metre: water 80/200 1, wetland 90/95 3, other land 10), at most `open_sea_stop.mouth_extension_max_m` (20 km, new key); it keeps its width and discharge and gets `mouth_extension_m`; a mouth with no path keeps its line and is warned about. `open_sea_width_m` now takes the open-sea mask from the new `open_sea_grid`. Survey on the all_modea networks: 4267691 three bird's-foot passes +0.1-0.4 km, 1248635 +1.7 km and +0.1 km (23270200161: no path within 20 km), 620947, 2444235, 3279946 +0.1 km each; Ebro, 2209166, 1475442, 1416812 none.
- **Mouth depth cap (round-0 bed):** new `src.river_bed.cap_mouth_depth`: over the last `mouth_depth_zone_m` (20 km, new key) of each terminal stretch (last junction to mouth), depth stays within `mouth_depth_growth_max_m` (0 m, new key) of its running minimum from the zone start. Manning depth at the floored slope grew toward the bird's foot as SWORD narrows (74100900045: 21 -> 34 m over 15 km). Over a mouth extension the bed runs linearly into the DEM at its end, at most GEBCO's shallow clamp (`blend_mouth_extensions`). Offline on the all_modea round-0 beds (GEBCO and handover nodes held out, as in the pipeline), largest bed rise: 4267691 13.8 m (153 of 3,066 nodes), 1416812 3.7 m, 1248635 1.9 m, 2209166 1.7 m, Ebro 1.7 m (42 of 123 nodes), 1475442 1.6 m, 3279946 1.3 m, 620947 0.07 m, 2444235 none.
- **Lock canals (config):** `canal_routing.force_exclude` adds 74300400575 (Port Allen lock route) and 74300400565 (Plaquemine lock route), arms leaving the Mississippi into the Atchafalaya basin that SWORD does not flag as canals (lakeflag 0); with the 15 reaches fed only through them, 17 reaches and 168 km leave the network, and the ~1,080 m³/s they took stays in the main stem. Their split swapped 87 m³/s pass after pass (largest level change 0.14 m at passes 5 and 6 on the 30 m wide 74300400565).
- **Pass tolerance and limit:** `PASS_TOL_M` 3 -> 5 mm, `MAX_PASSES` 8 -> 12. With everything above, the Mississippi passes fall 2.08, 0.68, 0.30, 0.10 m, 59, 21, 15, 10 mm, then sit at 3.3-3.4 mm (passes 10-12, a two-pass cycle on the bird's foot), so they stop at pass 10. Damping the passes (grid factors at the mean of the last two levels) reached 1.8 mm at pass 11 but was not kept.
- **Effect:** 4267691 gets past rule 11 again (it stopped there with GvfNotConverged). Every basin reruns from rule 08 (config params) with the depth cap moving round-0 beds near the mouths as listed; GVF crests in converged deltas may move by up to the 5 mm tolerance.
- **Checks:** Mississippi GVF on the dumped rule-11 inputs (depth cap applied, the 17 reaches removed and the discharge rerouted; the extension of 0.1-0.4 km not applied): converged at pass 10 under 5 mm (12-pass run: 3.3, 3.3, 3.4 mm at passes 10-12; 564 s). Without the canal removal the same inputs gave 15 mm at pass 8 and 10.5 mm at pass 12; without the cap and canal removal 17 mm at pass 8. New tests: mouth extension follows water to the nearest sea cell and stays off when on sea or beyond the cap; terminal stretches; depth cap holds the upstream minimum within the zone only; extension bed runs into the sea bed and stops at the clamp. pytest 651 passed; code health OK (124 files); ruff on the changed files: 28 F821 `snakemake` only; dry runs preprocess 15, build 24 (baseline). Quick-looks (scratch): bed profiles before/after the cap for 4267691, 1248635 and 2209166; map of the canal arms and what they feed.

# 2026-12-29: check valves on every weir face of the production model (- JS)

> **⚠ KIARA, PLEASE REVIEW:** adapted models inherit the skeleton's check valves (`sfincs.drn`): rule 17b reads them with the skeleton and adds a strategy's pumps to them (`merge=True`), and copies them unchanged otherwise. Weirs that measures add (levees, barriers, the water-retention ring) get no valves. The baseline every strategy is compared with drains overtopped water back through the valves, so post-event extent, volume and duration change for baseline and adapted runs alike.

- **Valves (TODO B45):** rule 12a writes a SFINCS check valve (drainage type 3, `Q = c √(z_land − z_water)`, land to water only) on every weir face between a land and a water cell into the skeleton's `sfincs.drn` (new `src.check_valves`; config `sfincs.check_valves: {enabled: true, coefficient: 100}` m^2.5/s per face). Water cells are those rule 11 traces the weir against: the sea (land use 200, plus the sea-linked wetlands with `unprotected_ocean_wetlands`) and the river channel. Spin-up, events and adaptation runs copy it (`write_sfincs_inp` copies `drnfile`). Why: without valves, overtopped water drains back only over the crest, so water below the crest stayed on the protected land after the event (Ebro, `analysis/dike_drainage.py`: 89 % (river) and 96 % (compound) of the peak water still on the land at the run end).
- **Valve variants on SFINCS v2.5.0 (TODO B61):** `analysis/dike_drainage.py run` on a copy of the Ebro all_modea runs (16 variants, all stable, largest swing 0.039 m at c 1000, against 1.84 m on v2.3.0). Valves c 100 against weirs only: water left on protected land at the run end 65.5 → 54.1 % of its peak (river), 92.6 → 80.3 % (compound), 89.7 → 82.0 % (coast); protected land flooded at the end 1.12 → 0.96, 22.3 → 20.9, 3.55 → 3.16 km2; peak flooded area unchanged within 0.4 km2; c 20, 100 and 1000 alike (river: 0.960, 0.957, 0.924 km2). The baseline copies reproduce the pipeline's flooded area and volume exactly. `report` needs the `--extended` recession runs, not rerun.
- **Shared code:** the weir-face and valve-file helpers move from `analysis/dike_drainage.py` to `src.check_valves` (`weir_polylines`, `polyline_faces`, `weir_faces`, `write_valve_file`, new `valve_pairs`, `check_valve_lines`); the analysis imports them.
- **Checks:** rule 12a rerun on a copy of the Ebro all_modea run: 4,598 of 4,598 weir faces get a valve; against the analysis's classification (wet and dry cells at the end of the production spin-up) all 4,486 faces it gives a valve point the same way, none reversed, and 112 more faces (wet or dry on both sides at the spin-up end) get one here. The 11-column `sfincs.drn` hydromt writes runs on SFINCS v2.5.0 as the analysis's 6-column file does: tank test against the analytic solution, largest error 0.2 mm both. New tests: land-to-water direction, same-side and inactive faces skipped. pytest 652 passed; code health OK (124 files); ruff on the changed files 49 → 51 (2 more F821 `snakemake` in rule 12a); dry runs preprocess 15, build 24 (baseline).

# 2026-12-29: model datum on the XGM2019e geoid, synthesised at geodetic latitudes (- JS)

- **Geoid offset (TODO B47):** rule 06 adds `N_EGM2008 − N_XGM2019e` to FathomDEM instead of `N_EGM2008 − N_GOCO06s`. New `src.vertical_datum.geoid_offset_grid`, after the GFM_Matrix pipeline: both ICGEM models to degree 2190, one GM and radius, both tide free (XGM2019e's zero-tide C20 + 4.17e-9), degrees 0-1 dropped, Bruns' formula with Somigliana gravity on the WGS84 ellipsoid at geodetic cell centres, 0.05° cells over the domain's lon/lat box plus one cell. `src.raster.compute_geoid_offset_arr` (pyshtools `geoid()`, GOCO06s degree 300, a global grid read at geocentric latitudes as geodetic) is removed. Why: GOCO06s alone misses decimetres of short-wavelength geoid that the filtered MDT does not hold (GFM_Matrix, 80,126 coastal points: scatter 0.351 m with GOCO06s, 0.145 m with XGM2019e), and the old grid was shifted by up to 0.19° north-south.
- **MDT conventions:** the model datum is now tide free, so `mdt_convention_shift` takes the MDT from mean tide to tide free: `Δ = −0.294 − 0.258 P2(sin φ)` m instead of `−0.294 − 0.1985 P2`. Land minus sea is the same as with a zero-tide target; only the absolute frame moves.
- **Data:** new catalogue entry `xgm2019e` (`ICGM/XGM2019e_2159.gfc`, CC-BY-4.0, Zingerle et al. 2020); `goco06s` removed (no reader left). docs/data.md regenerated. CI installs pyshtools (the new tests call it).
- **Labels and docs:** "GOCO06s" → "XGM2019e" wherever it names the model datum (figure axis labels and captions in `src.plots` and 7 `analysis/` scripts, rule 06/07d/10/19a comments and log lines, 3 comments in config/config.yml); docs/methods.md "Datums" describes the new offset and shift.
- **Effect** (offset grids over each domain's box, against the old grid; "land − sea" adds the MDT shift change; not yet rerun): Ebro (2433835) DEM +0.19 m mean (−0.07..+0.38), land − sea +0.20 m, so less coastal flooding expected; 1475442 +0.17 m; 3279946 +0.03 m; 4267691 0.00 m (−0.43..+0.38); 1248635 −0.02 m; 2444235 −0.03 m; 1416812 −0.02 m (−0.59..+0.58); 620947 −0.08 m; 2209166 −0.08 m (−0.54..+0.38). The MDT shift changes by −0.008 (Ebro) to +0.024 m (3279946). Every basin reruns from rule 06 (code trigger).
- **Checks:** new tests check the synthesis against a closed-form C20 field at geocentric latitude and the C22 phase at cell centres (pytest 645 passed); the old GOCO06s grid read at geocentric instead of geodetic latitude moves from −0.121 to −0.051 m mean difference to the new method (sd 0.097 → 0.056 m), the rest being the old 0.3° grid and pyshtools' Taylor term; XGM2019e's C20 made tide free lies 1.8e-10 from EGM2008's; on the Ebro grid the offset resamples onto the 30 m DEM grid without NaN (32 s per basin, mostly reading the two files); code health OK; ruff on the changed files 87 before and after; dry runs preprocess 15, build 24 (baseline).

# 2026-12-29: surface-options profile lines meet at reach junctions (- JS)

- **X62:** `analysis/surface_options.py` drew each reach of the profile figure from the nodes it owns, and a junction node belongs to one reach only, so every junction left a gap of one node step (Ebro: 0.49 km at 58.1-58.4, 47.5-48.0, 35.6-36.1, 18.6-19.1 and 16.3-16.8 km). `profile_table` now lists each reach with its own end nodes (`net.reach_nodes`), so a junction node appears once per reach and the lines meet; `profile_data.csv` gains those rows. Distances to the sea were already continuous across junctions. New test: two reaches share their junction node.

# 2026-12-29: unconverged GVF stops the basin before any SFINCS run; run-length schematic; TODO triage (- JS)

- **GVF convergence (TODO B81):** `src.gvf_network.gvf_levels` raises `GvfNotConverged` when 8 passes leave a node moving more than 3 mm, after a warning in rule 11's log with the last change and the largest arm level difference. Rule 11 then fails on that basin, so neither round 1 (with `crest_source: round1`) nor any spin-up, event or adaptation run starts there. Before, rule 11 took the last pass as crests without a warning (4267691: 8 passes, the last still moving a node 20.6 m). The check sits in `src`, so finished basins do not rerun under the code trigger.
- **keep-going:** the workflow profile (`workflow/profiles/default/config.yaml`) sets `keep-going: true`, so a failed job stops only what depends on it and other basins go on; Snakemake exits non-zero at the end and names the failed jobs. `--no-keep-going` restores stop-on-first-failure. docs/running.md and docs/methods.md say so.
- **Run report:** new row "GVF passes" (INFO) with the pass count, the last pass's largest level change and the largest arm level difference, from `round1/gvf_passes.csv`.
- **Run-length schematic (TODO B46):** panel (c) of `analysis/run_lengths.py` draws the sea boundary from `src.surge.build_design_surge_matrix` on the short synthetic surge of `analysis/coast_event_length.py`, with the window from `surge_event_window`. The tide now ramps in from the restart and the surge over `ramp_hr` before the window start, and the limbs are labelled "before"/"after (>= window_hr)" instead of two fixed `window_hr` limbs and one blend into tide plus surge.
- **TODO.md:** B81 and B46 done; B62 dropped (3279946 in all_modea: narrowest reach 15.2 m, deepest node 33.1 m; the 2-6 m wide reaches are pruned in rule 08); S2 dropped; B83 flagged for Kiara.
- **Effect:** no model output changes. Rule 20 reruns once (script changed).
- **Checks:** pytest 642 passed (3 new: unconverged passes raise, converged passes return, GVF pass row); code health OK (123 files); ruff on the 6 changed Python files 5 before and after (F821); dry runs on Ebro with the profile: preprocess 15, build 24 (baseline). Panel (c) rendered and inspected.

# 2026-12-29: unstable flags removed, logs under results_dir, analysis mouths at round 1's sea levels (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rules 17b/17c (adaptation pre and post): `flood_metrics.csv` loses the columns `unstable` and `spinup_unstable`, so `metrics_comparison.csv` (rule 18) does too. The post inundation-ratio figure no longer gets a red "Check stability" banner. Adaptation logs move to `<results_dir>/{basin_id}/logs/runs/{scenario}/adaptation/`.

- **Unstable flags (TODO X64):** an unstable or unsettled spin-up, event or adaptation run stops its rule, so the flags, banners and footnotes for unstable runs could never fire.
  - Removed: `src.sfincs_run.stability_note`, `src.plots.stamp_unstable`, `src.figure_style.{run_stability_path, unstable_flood_maps, unstable_metric_rows, flag_unstable, warning_footnote}`, and the `unstable_note` argument of `plot_run_forcing` and `plot_max_inundation_map`.
  - Their uses are gone from rules 16 and 17c and from `analysis/{flood_map_attribution, pre_post_floodmap, pre_post_heatmap, pre_post_response_figures, redraw_pipeline_figures}.py`.
  - `stability_metrics` returns `max_swing_m` and `alpha` only, so `flood_metrics.csv` loses `unstable` and `spinup_unstable`. Nothing ever wrote `spinup_unstable` to stability.csv.
  - `stability.csv` keeps its `unstable` column: rules 13a and 15 stop on it.
- **Logs (TODO B85):** every rule logs to `<results_dir>/{basin_id}/logs/` (same layout below it as the repo's `logs/{basin_id}/` before), and the analysis-suite rules to `<results_dir>/logs/analysis_suite/`. A run on another `results_dir` no longer overwrites the logs of the first. The run report reads the basin's logs from there (new rule-20 param `logs_root`); docs/running.md says where. The repo's `logs/` stays as it is and is no longer written.
- **gvf_gap.py dropped (TODO B91):** it read round 1's `sfincs_map.nc`, which round 1 writes only under `crest_source: round1`, so on current runs it had nothing to read. The GVF vs round 1 comparison stays in rule 11 under `crest_source: round1`: `round1/gvf_nodes.csv` (GVF level beside SFINCS `zsmax_m` and `zs_end_m` per node), `gvf_summary.json` and `gvf_weir_edges.csv`. Only the per-reach gap table and scatter of the script go. `_basin_inputs.map_cells`, used by it alone, is removed; docs/river_depth_gvf.md cites `gvf_nodes.csv` for the gap numbers.
- **Analysis mouth levels (TODO B80):** `analysis/surface_options.py` now gives each sea mouth rule 11's GVF sea level: the held level of the closest round-1 sea forcing point, from round 1's `sfincs.bnd`/`sfincs.bzs` without the river exits (`_basin_inputs.mouth_sea_levels_m`, replacing `calibration_sea_level_m`). Before, every mouth got the highest station storm tide. On 1248635 the 6 mouths get 4.71, 4.71, 3.77, 3.77, 3.77, 3.62 m, identical to rule 11's "GVF sea ends" log line; before, all 6 had 4.76 m, so the levels drop by 0.05 to 1.14 m. The figure was not redrawn.
- **Effect:** no model output changes. Rules 16, 17b and 17c write two fewer metrics columns once they rerun. Changed log paths alone do not rerun a job.
- **Checks:** pytest 639 passed (two tests of the removed banner and spin-up flag dropped, one test of the metrics columns added); code health OK (124 files); ruff on the 17 changed Python files 195 → 192 (fewer F821 `snakemake`); dry runs on Ebro: preprocess 15, build 24 (baseline), analysis_suite 38.

# 2026-12-29: TODO triage; map frames past the UTM zone edge, report and log fixes (- JS)

- **TODO.md:** 18 rows removed. Done or superseded: B22 (shapely warning absent from all 9 latest rule-07a logs), B26, B32, B32b, B33, B35, B40, B42, B51, B63, B64, B65. Fixed here: B29, B57, B76, B86, B89. B59 merged into B87; B86's GVF split and pass-count reporting moved to B81.
- **Maps (B89):** `src.figure_style.map_projection(crs, frame_bounds)` widens the cartopy projection's bounds to the map frame. `ccrs.epsg` bounds a UTM projection by its zone (6°) and clips everything outside it, so the 4267691 flood maps lost the bird's-foot delta east of 90° W, and the latitude labels were drawn along the zone edge inside the frame. Both map callers in `src.plots` (model maps, network-edit map) pass their frame. Checked: a point at 89.2° W, 29.2° N lies outside the old projection's domain and inside the new one. Basins inside one zone draw the same maps as before.
- **Run report (B86):** the rows "bifurcation split" and "round 1 steady" appear only when rule 11 runs SFINCS round 1 (`crest_source: round1`). With `crest_source: gvf` they said "no bifurcation on the seeds' paths" and "steady_check.csv not written" in every report.
- **Stale unstable map (B57):** `run_sfincs_subprocess` deletes a `sfincs_map.unstable.nc` from an earlier failed run before SFINCS starts.
- **Rule 11 log (B76):** the round summary "Period max water level (cross-section)" ignores cross-sections outside the mesh (it printed nan) and says how many have no level.
- **Comment (B29):** rule 14 says that stations keep their own coordinates and SFINCS interpolates each boundary cell from its two nearest stations.
- **Effect:** no model output changes. Rule 20 reruns once under the params trigger.
- **Checks:** pytest 640 passed; code health OK (124 files); ruff on the 6 changed Python files 136 before and after; dry-run Ebro build 24 jobs.

# 2026-12-26: coast band of the mesh narrowed from 500 to 200 m (- JS)

- **Change:** `sfincs.mesh.coast_band_half_width_m` in `config/config.yml` 500 -> 200: the 100 m coast cells reach 200 m either side of the sea's edge.
- **Why:** on 4267691 (Mississippi) the 100 m coast cells were 906,621 of 1,861,917 active cells; its fragmented marsh coastline puts a wide band over a large area, and the subgrid build of those cells ran the machine out of memory.
- **Effect** (coast band area from each basin's land use on the 100 m grid, the whole grid taken as active, 500 -> 200 m): 1475442 321 -> 173 km2, 1248635 618 -> 286 km2, 1416812 1,627 -> 852 km2, 4267691 8,171 -> 4,788 km2 (-41 %, about 340,000 fewer 100 m cells). Cell counts per basin follow from the next rule-11 run (`mesh_info.json`).
- **Checks:** `snakemake -n all`: 231 jobs (213 before): rule 11 and its downstream now also rerun in 1248635, whose run was current until the mesh parameter changed.

# 2026-12-26: rule 11 frees its dead grid arrays before the subgrid passes (- JS)

- **Why:** on 4267691 the throttled subgrid passes mostly found only 2.3-2.6 GB free, so rule 11 itself held most of the memory: the crest-setting fields on the 50 m paint grid (60 M px here; the weir diagnostics, water-side levels, cell and face zmin, pocket overlays) stayed alive through the production pass although nothing read them again.
- **Change:**
  - `_free_globals` drops 11 dead 100 m grid arrays before round 1's subgrid and 27 dead paint-grid and crest-setting objects before the production table. An AST check confirms no freed name is read later, functions included.
  - Before the production table, rule 11 writes the zsini sea-cells raster (moved from the end of the rule), keeps each edge's production crest as edge-cell indices and float32 values instead of the float64 `crest_surface` field, reduces `weir_grid` to its shape, transform and CRS, and drops `weir_landuse`, `paint` and the rest of `final_weir_diagnostics`. Round 2 (`verify_crests`) rebuilds `paint` from the mesh.
  - `PaintGrid.cell` is int32 when the mesh has fewer than 2^31 cells (240 MB less on 4267691); the face lookup widens to int64, as its keys reach n_cells^2.
  - Each subgrid pass logs this process's memory and the free memory first (`memory_status`).
- **Effect:** none on results: the crest-on-grid and crest-gap rasters take the same float32 values the full field gave, and int32 and int64 paint grids paint identical faces and cell values (new test). Memory freed on 4267691 not yet measured: the next run's log lines give it.
- **Checks:** new test (int32 and int64 cell index paint identical faces and per-cell values); sparse edge crests rebuild the dense crest, mask and exceedance exactly (synthetic check); pytest 640 passed; code health OK, 124 files; ruff 664 (unchanged). Rule 11 not run.

# 2026-12-26: threaded subgrid blocks start only when free memory allows (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b (adaptation subgrid rebuild) now passes `memory_reserve_gb` to `patch_quadtree_subgrid`; its tables are unchanged, a large basin builds them with fewer threads at once.

- **Why:** rule 11 on 4267691 (1.86 M active cells, 10 m subgrid of 46,850 x 31,440 px) ran out of memory in the production table pass after 3 h 20 min: 12 block threads and 12 fill processes on a 15.4 GB machine.
- **Change:** `_run_blocks` and `map_on_block_threads` (`src/hydromt_sfincs_patch.py`) run a pass's first blocks alone to measure one block's peak memory (largest rise of the process tree's resident memory, x1.5, at least 256 MB), then start a block only while free memory holds that peak on top of what the running blocks still need, with `sfincs.subgrid.memory_reserve_gb` (2 GB, new key in `config/config.yml`) left free. Rules 11 and 17b read it from the config, not as a param, so it triggers no rerun. Free memory is the smaller of free physical memory and, on Windows, the free commit charge (RAM + page file): the second 4267691 run, throttled on physical memory alone (mostly 1 to 5 of 12 threads), still failed a 32 MiB allocation in the geotiff tiles with 3.8 GB physical but the commit charge used up. Each pass that held blocks back logs how often, the most threads used at once, the peak, the free memory at its start and the process's committed memory. `psutil` added to the CI package list.
- **Effect:** none on results: blocks write disjoint cells, only their start times change (threaded and serial tables stay identical in the parity test). Large basins run fewer blocks at once.
- **Checks:** new tests (one block at a time when memory is short, all threads when ample, tile order kept); threaded-vs-serial table parity test passes; pytest 639 passed; code health OK, 124 files; config parsed (`memory_reserve_gb: 2.0`); ruff 664 (+2 F821 `snakemake` on the new config reads in rules 11 and 17b); `snakemake -n all` 213 jobs, unchanged; Ebro preprocess DAG 15.

# 2026-12-26: river weir crests from the GVF by default (- JS)

- **Change:** `river_processing.river_depth_modelling.crest_source` in `config/config.yml` set from `round1` to `gvf`: rule 11 sets the river crests from the 1D GVF level plus `gvf_crest_buffer_m`; round 1 is built but not run.
- **Why:** the GVF now matches round 1 on 1248635 within 0.033 m MAE (entry of 2026-12-25), and skipping the round-1 SFINCS run shortens rule 11 in every basin.
- **Checks:** `snakemake -n all` over every basin: 213 jobs, rule 11 in 8 basins.

# 2026-12-26: the upstream-boundary check uses one threshold and reports one row per forcing point (- JS)

- **Why:** the sea's influence ended where the rise fell below max(`level_tol_m`, `amplitude_threshold_fraction` x mouth rise), but the forcing point failed if its own rise reached `level_tol_m` alone. With a large surge a forcing point could lie well beyond the influence end and still fail (1248635 Meuse, SFINCS coast_100_0SLR: influence ends 138.5 km, 29.4 km below the forcing point, rise there 0.12 m against a 0.18 m threshold). The run report also printed one row per forcing point and case with the margin as its value, `-inf` whenever the influence reached the forcing point.
- **Change:** `boundary_verdict` takes the threshold that ended the influence; `level_tol_m` is now only its floor. `analysis/upstream_boundary.py` writes `threshold_m` to its report CSV. The run report shows one row per forcing point, value and limit of its worst case (largest rise / threshold), and one indented line per case with the rise, the threshold, the mouth rise and where the influence ends in words.
- **Effect** (1248635, recomputed into scratch from the finished run): the Meuse SFINCS coast case passes; the other 15 reach-case verdicts are unchanged (the two coastal inflows at 6 and 9 km and the Rhine at 158 km fail in every case, rise 0.5-5.8 m against 0.18-0.29 m). 3279946's stress case (TODO B60, Tha Chin 0.055 m) passes: its thresholds are at least 0.170 m.
- **Docs:** `docs/methods.md`, `figs/upstream_boundary_benchmark/README.md`, `analysis/check_upstream_boundary.py` docstring.
- **Checks:** new tests (a rise below the influence threshold passes the level criterion; one report row per forcing point with its worst case; multi-line notes indented); pytest 636 passed; code health OK, 124 files; ruff 662 (unchanged).

# 2026-12-25: the GVF's grid factor of a reach cut by the mesh edge comes from its modelled part (- JS)

- **Why:** the river exit reach 23270200181 (1248635, IJssel) runs 16 nodes past the mesh edge. Its last node had no mesh cells, so the network resistance had no sink and `MeshConveyance.reach_f` fell back to a single-cell Dijkstra path through a two-cell-wide channel: f = 0.82 where the mesh conveys more (now f = 1.19, `network (wide)`). The GVF then sent 2052 m3/s down the IJssel against SFINCS's 2461 m3/s and sat 0.23 m above SFINCS at the Arnhem split, an offset carried up the whole Nederrijn-Lek.
- **Change:** `reach_f` trims a reach to the span of nodes that have corridor cells and computes its resistance over that span (`nodes_outside_mesh` in `gvf_reach_f.csv`); segments outside keep the reach's f.
- **Effect** (1248635 rule 11, round 1 at 42 h vs the GVF, 1,326 network nodes inside the model; before -> after): SFINCS - GVF MAE 0.086 -> 0.033 m, bias -0.074 -> -0.020 m, max 0.25 -> 0.17 m; IJssel exit path MAE 0.18 -> 0.006 m; within 20 km of the exit 0.18 -> 0.009 m; beyond 40 km 0.071 -> 0.040 m. The largest remaining differences, +0.17 m, are at the Haringvliet sea end (23250700075), where the GVF holds the closest forcing point's level. GVF crest - round-1 crest on 20,402 river weir edges: MAE 0.086 -> 0.045 m, bias +0.035 -> -0.021 m. The exit's design level rises from +12.12 to +12.16 m. Only that reach was trimmed; the other 71 changed factors moved by at most 0.3 % with the levels they are evaluated at. No other basin of the parity set has a reach past the mesh edge.
- **Checks:** new test (a reach running past the mesh edge gets the factor of the same reach cut at the edge); pytest 634 passed; code health OK, 124 files; ruff 662; preprocess and build DAGs 15 and 24 jobs (unchanged).

# 2026-12-25: delta outflow points become a water-level boundary at a river exit rating level (- JS)

> **⚠ KIARA, PLEASE REVIEW:** `adaptation_scaling.max_coastal_water_level` and the three max-coastal-level reads in `adaptation_method_post` now take the maximum over the open-sea columns of `sfincs.bzs` only (`src.river_exit.max_sea_level_m`); before, a river exit column would have counted as sea. Adaptation runs copy the baseline's `sfincs.bnd`/`.bzs`, so they inherit the exit columns and `sfincs_river_exit.csv`. The unused `SfincsModel` reads in `adaptation_method_post` are removed. Only basins with delta outflow points (of the parity set, 1248635) change.

- **Why:** a reach leaving the domain inland (rule 08's delta outflow points) was a free outflow (mask 3), which drains the arm towards its bed. On 1248635 the IJssel arm 23270200181 sat at -1.06 m at the mesh edge against the GVF's +12.07 m and took 68 % of the water at its split (GVF 35 %).
- **Rejected alternatives** (1248635, 3 h restarts and 42 h cold starts, wiggle suppression on): SFINCS's downstream river boundary (mask 5, `sfincs.bdr`, inland level minus slope x distance) runs away. After the start-up surge, wiggle suppression locks the Rhine source cells and the mask-5 level, which follows the inland level, swings by about ±3 m and amplifies the inflow through the boundary's running-mean term until round 1 reaches 59 m. A fixed exit level also blows up (83 m) and cannot follow the discharge. A closed exit with a sink scaled with the inflow ponds the arm at +13.6 m and keeps rising. Switching wiggle suppression off stabilises the fixed level but not mask 5, and stays off the table.
- **Boundary** (`src.river_exit`): the mesh-edge cells within `outflow_buffer_m` of the exit that lie in the weir corridor get mask 2; rule 11 closes the others (`QuadtreeTwin.close_boundary_cells`, `cells_exit_bank_closed` in `mesh_info.json`; on 1248635, 7 channel cells kept at bed -1.3 m, 6 closed), so every face from a held cell to the land carries the weir. A held level behind the weir floods the land (in the river RP100 event, 6 such cells at bed +5.2..+10.3 m flooded the land east of the IJssel 1-3 m deep). The exit cells are held at `bed + d_mean (Q_in / Q_in,mean)^b`, with `Q_in` the run's summed inflow from `sfincs.dis`; the curve passes the GVF exit level at the mean inflow (`river_bed.mean_level_m`, also the zsini level) and at the calibration inflow. Rule 11 writes the rating (`{basin}_river_exit_rating.csv`, replaces `{basin}_river_boundary.gpkg`) and applies it to rounds 1-2; rules 13a and 14 apply it to the spin-up and event runs. Each exit is two `sfincs.bnd` points 1 m apart, so SFINCS's two-point blend never mixes an exit with a sea point (checked; a lone sea point gets a twin). `sfincs_river_exit.csv` lists the exit columns.
- **Sea readers skip the exits:** `read_boundary_forcing`, adaptation max coastal level, and the analysis scripts check_event_timing, check_surge_boundary, dike_drainage, domain_figures, lag_plateau, peak_lag, plot_overtopping_volume, surge_reach and travel_time (`read_sea_bzs`, `read_sea_bnd`, `sea_bnd_indices`, `max_sea_level_m`). The GVF treats exit cells as outflow, not sea ends (`MeshConveyance(exit_cells=)`). `event_timing` is unchanged: it times the surge at the nearest mask-2 cell, and the RM exit lies 130 km from the mouth.
- **Effect** (1248635 rule 11, round 1, cold 42 h, steady by 27 h; with the grid-factor fix above): IJssel exit level +7.86 m at 2776 m3/s inflow, +12.16 m at 23503 m3/s (bed -1.29 m). SFINCS - GVF on the 1,326 in-model nodes: MAE 0.033 m, IJssel exit path 0.006 m (a free outflow, against the GVF before the grid-factor fix: 0.42 m, max 7.2 m; IJssel exit path 2.6 m). Splits at the reliable bifurcations within 4 % of the GVF's. A 2 h discharge ramp stays stable. Limitations: the rating has no lag behind the inflow, keeps the GVF's split at the exit's junction and extrapolates above the calibration inflow. Basins without outflow points do not change.
- **Docs:** `docs/methods.md` (crests; river network), `docs/river_depth_gvf.md` (arms that leave the domain inland); comments in rules 08 and 11 and `src.river_network`.
- **Checks:** new tests (rating through both GVF levels and rising with inflow; exit node, cell and radius; levels follow the inflow and stay out of the sea maximum; the isolation check trips; lone sea point twin; no exit leaves the forcing untouched; sea readers; closed boundary cells are written as plain active cells); pytest 634 passed; code health OK, 124 files; ruff 662 (+1 F821 `snakemake` each in rules 11, 13a, 14 scripts, -1 in 12a); preprocess and build DAGs 15 and 24 jobs (unchanged).

# 2026-12-25: bifurcation cross-sections mid-reach, with a mass check against the parent (- JS)

- **Why:** rule 11 placed each arm's cross-section 500 m from the junction (at most a third of the arm), spanning the SWORD width plus 150 m. On 1248635 the lines at the three Rhine bifurcations sat on the junction and crossed the merged channel or both arms: at 23261000201 the two arms summed to 26,922 m3/s against 17,417 m3/s entering the model.
- **Rule 11** (`src.river_depth_calibration.bifurcation_cross_sections`): every arm and the parent get a line at their reach's midpoint, spanning the SWORD width plus two finest mesh cells per side (`margin_m`, 100 m on 1248635); a reach shorter than three parent widths hands its line to the next reach of a single path. A line touching another reach slides to 0.4-0.6, 0.3-0.7, then 0.2-0.8 of its reach; no clear position raises. `bifurcation_split.csv` gains `q_parent_sfincs_m3s`, `mass_error` (arms' sum over the parent, minus 1) and `reliable` (|mass_error| <= 5 %, `SPLIT_MASS_TOL`); the log and the run report (rule 20) name the mass error and mark unreliable splits. `cross_sections.gpkg` gains the parent lines and `role`, `section_reach` columns.
- **Effect** (1248635, round 1 restarted from its 42 h state for 1 h with the new lines): arms match the parent to 0.0 % at 23250801001, 23250900015 and 23261000201 (SFINCS 0.581 / 0.419 there, routed 0.766 / 0.234); 23261000111 (+5.9 %) and 23261001751 (-7.1 %) are marked unreliable: 678 m3/s enters reach 23261001751 between the sections and leaves below it outside the network. SFINCS levels and crests do not change.
- **Docs:** `docs/river_depth_gvf.md` (bifurcations).
- **Checks:** new tests for mid-reach placement, the hand-over of a short arm, sliding past a nearby reach, the failure without a clear position, the mass check and the run-report note; pytest 626 passed; code health OK, 123 files; ruff 659 (unchanged).

# 2026-12-25: the GVF's sea mouths start from round 1's water-level forcing (- JS)

- **Why:** rule 11's GVF ended every sea mouth at the highest station storm tide, while round 1 forces SFINCS with each station's own storm tide. On 1248635 every mouth started at +4.76 m against forcing levels of +3.46..+4.76 m, and the GVF carried that offset up the network: GVF minus round-1 max level was +0.9 m median from 10 to 100 km inland (bias +0.99 m over 1327 nodes).
- **Rule 11:** the forcing points and their held levels are taken from the round-1 model once its water-level forcing is set; that happens before round 1 whether or not it runs, so `crest_source: gvf` uses the same points. Each mouth takes the held level of its closest forcing point. New `src.gvf_network.idw_levels` (n nearest points, 1/d; the mouths use n = 1); `coastal_level_field` now calls it (bit-identical on random grids at 1, 2, 3 and 10 stations). `calib_sea_level_m` is gone.
- **Effect** (1248635, GVF beside round 1 rerun outside the rule without the weir water mask; that harness reproduces rule 11's stored levels within 8 cm): mouths 85 / 299 / 1153 / 1191 / 1214 / 1371 move from +4.76 m to +4.71 / +4.71 / +3.77 / +3.77 / +3.77 / +3.62 m (round 1's end-of-run SFINCS levels there: +4.67 / +4.65 / +3.94 / +3.75 / +3.78 / +3.56 m). GVF minus round-1 end level, median: 0-25 km from the sea +0.95..+0.98 -> +0.04 m, 25-100 km +0.94..+1.05 -> +0.19..+0.20 m, beyond 100 km +0.93 -> +0.81 m (the sea no longer reaches there). Against round-1 max level over all nodes: bias +0.95 -> +0.35 m, MAE 0.99 -> 0.43 m. With `crest_source: gvf` river crests change with the GVF; with `crest_source: round1` only the GVF diagnostics change.
- **Docs:** `docs/methods.md` (crest). TODO B77 closed; B80 added: `analysis/gvf_gap.py` and `analysis/surface_options.py` still use the single highest level.
- **Checks:** `test_sea_end_level_is_the_inverse_distance_mean_of_the_nearest_points`; GVF tests 10 passed; code health OK, 123 files; ruff 659 (unchanged).

# 2026-12-25: regular dep and manning subgrid geotiffs written on threads (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b's subgrid measures write `dep_subgrid.tif` through the same writer, now on rule 17b's threads; the files are unchanged.

- **Why:** after the subgrid table's "Time elapsed", rule 11 sat on one core for about 4.6 min per round on 1248635 (50 tiles of 2048 px, 5.5 s each), writing the regular `dep_subgrid.tif` that flood maps, rule 12b and rule 17b read.
- **Change:** `QuadtreeTwin._regular_tif_on_mesh` computes the tiles with `src.hydromt_sfincs_patch.map_on_block_threads` (the `n_workers` of `patch_quadtree_subgrid`, GDAL fill in its worker processes, at most two tiles per thread ahead of the writer) and writes them in order from one thread. The elevation and roughness sources are parsed once per file, not once per tile.
- **Effect:** 2433835, regular files against the production files on disk: pixel-identical at 1 and 4 workers. Time per file 37 s (dep) and 40 s (manning) on one thread, 14-16 s on 4; Ebro has only 6 tiles, so the gain on 1248635's 50 tiles with all cores has not been measured.
- **Checks:** `test_threaded_blocks_build_the_serial_table_and_tifs` also compares `dep_subgrid.tif` and `manning_subgrid.tif` written in 35 tiles on 4 threads against a serial write. pytest 620 passed; code health OK, 123 files; ruff 659 (unchanged).

# 2026-12-25: the river network ends where it enters wide open sea (- JS)

- **Why:** RM (1248635) rule 11 stopped with "side arms still deeper than their parent after 8 passes". At reach 23250700075, in the Oosterschelde, the arm 23250700065 stayed 4.2 m deep against its parent's 0.56 m while the cap cut its share from 0.164 to about 0: its bed blends into GEBCO bathymetry, so its depth does not follow its discharge. SWORD carries the network on through estuaries and dammed-off lakes that the land-use sea class (200) already makes sea.
- **Rule 08** (`src.open_sea`, new): the land-use source is resampled by mode to a 100 m grid; sea connected to the grid edge gets a local width of twice the distance to the shore. A flow path ends at the first point from which it runs 1 km through sea at least 2 km wide; the reach keeps 200 m beyond it (SWORD's mouth reaches run 150-250 m past the coastline in six basins), and reaches no seed reaches any more leave the network. New input `landuse_source` (rule 05, which needs only rule 02), new config block `river_processing.open_sea_stop` (`enabled`, `min_width_m`, `persist_m`, `stub_m`, `cell_m`, `step_m`). `river_network_edits.gpkg` marks the reaches `open sea` and `open sea, trimmed`.
- **Width threshold:** without one, the cut removes 62 % of 1416812's network: its sea class runs about 40 km up a tidal channel, up to 1 km wide. Measured on six basins (removed km at a 1 km persistence): no threshold 171 / 129 / 35 / 6 / 2 / 0 km for 1248635 / 1416812 / 4267691 / 3279946 / 1475442 / 2433835; 1 km wide 142 / 34 / 0 / 4 / 0 / 0; 2 km wide 133 / 0 / 0 / 3 / 0 / 0. At 1 km, 1416812 would lose one of its 3 bifurcations.
- **Effect** (rule 08 run on copies of each basin's inputs, cut off against on): 1248635 126 -> 112 reaches, 795 -> 662 km, 13 -> 12 bifurcations, 6 -> 7 mouths; 23250700075 ends 200 m into the Oosterschelde, and 23250700065 and 23250700295 are gone. 3279946 loses one mouth reach (85 -> 84 reaches, 2.6 km trimmed off the reach above). 1416812, 2433835, 1475442 and 4267691 are identical, geometry and attributes. Peak routed discharge is unchanged in all six. Rule 11 has not yet been rerun on RM.
- **Docs:** `docs/methods.md` (rule 08).
- **Checks:** new `tests/unit/test_open_sea.py` (5 tests: a reach into a wide bay ends 200 m inside it and the reach beyond goes, a narrow channel is kept unless the threshold is below its width, trimmed lines keep their vertex direction, the width map ignores inland sea class and keeps the open sea wide at the grid edge). pytest 620 passed; code health OK (123 files); ruff 659 (+2 F821 `snakemake` in rule 08); preprocess dry run 15 jobs, as the baseline.

# 2026-12-24: event runs on 4 threads each; subgrid blocks on threads, GDAL fill in worker processes (- JS)

> **⚠ KIARA, PLEASE REVIEW:** `adapt_run_event_pre` now takes 4 threads instead of the whole `--cores` budget, so several adaptation runs go side by side (give `--cores` in multiples of 4). `adapt_apply_pre` (rule 17b) takes the whole budget instead of 1 thread: it gates the strategy's event runs, and its subgrid rebuild now runs its blocks on the rule's threads with the GDAL fill in worker processes. Tables are bit-identical; no values change.

- **Why:** the RM (1248635) event runs took ~5.2 h each at 8 threads, one scenario after another. SFINCS hardly scales past 6 threads, and the subgrid table builder (rules 11, 17b) ran on one core. hydromt-sfincs builds its tables serially up to its latest release (2.0.1, 2026-12-22; `main` has no parallel option either), and SFINCS only reads them.
- **SFINCS threads, measured** (3 h simulated from rule 11's round-1 restart, 640k cells; laptop CPU, 2 performance + 10 efficiency cores): simulation 86.8 / 64.3 / 56.2 / 54.2 / 52.2 s at 2 / 4 / 6 / 8 / 14 threads; only the momentum step scales (69.8 -> 34.0 s). Concurrent: 2 x 4 threads 101 s per run, 2 x 6 85.7 s, 3 x 4 134 s; three scenarios side by side at 4 threads 135 s against 163 s one after another at 8 (-17 %; ~13 h instead of 15.6 h for RM's three 20-day events).
- **Config** (`resources.threads`): `run_event` and `adapt_run_event_pre` `all` -> 4. `modelled_depth_estimation` and `run_spinup` stay `all`: every event run of a basin waits for them, and one run on the whole budget is still slightly faster. `adapt_apply_pre` 1 -> `all` for the same reason. Comment: give `--cores` in multiples of 4. Build dry run (2433835, `--cores 12`): 24 jobs, as the baseline.
- **Subgrid code:** `src.hydromt_sfincs_patch.patch_quadtree_subgrid(pixel_max_m, n_workers=1)` turns each level's two block loops (cells, then uv points) into jobs on a thread pool. The blocks write disjoint cells and uv points, and a uv pass reads only zmin of levels whose cell pass is done. The numba block kernels are recompiled with `nogil=True` from the same Python code, and the geotiff block writes share a lock. The uv-point search arrays are computed once per level before the pass. A `progress_bar` argument now raises. Rules 11 and 17b pass `snakemake.threads`. rasterio holds the GIL through `fillnodata` (GDAL IDW; 4 threads ran it at 1.03x serial, against 2.4-2.8x for reproject, the distance transform and `np.where`), so during a threaded pass the new `fill_nodata` sends that call to a `ProcessPoolExecutor` of as many spawn workers, kept for the process lifetime. `__main__.__file__` and `__spec__` are hidden while the workers start, so they do not re-run a Snakemake `script:` (a plain spawn pool re-ran a top-level script once per worker); the executor never respawns, so a crashed worker raises.
- **Subgrid effect** (1248635 production table, sources in the disk cache, same table built in one process): 8 workers 228-260 s with fill processes against 412-488 s threads only (three runs); 4 workers 324 against 478 s. One thread 453 s (old code 432 s), and 1,058 s in a run where the laptop's cores were slower (CPU time 451 against 1,044 s), so compare within a run. The table is bit-identical at 1, 4, 8 and 14 workers, with and without fill processes, and to rule 11's table (all 11 variables). Cold-cache runs were much slower (1,137 s on 1 thread), so disk speed matters as much. Where a build spends its time (1 thread): 231 s merging and reprojecting the sources, 119 s gap filling (GDAL IDW 88 s), 104 s numba uv tables; without `patch_nearest_extrapolation` 1,672 s (scipy nearest-neighbour fill 1,188 s).
- **Threads and rasterio:** with threads and small blocks, rasterio's `NotGeoreferencedWarning` for its in-memory warp destination can appear. Its local warning filter (`warnings.catch_warnings`) is not thread-safe; the transform is set right after, and the tables stay identical.
- **Docs:** `docs/running.md` ("SFINCS threads and run time", threads paragraph), `docs/install.md` (threads row).
- **Checks:** new tests: 4 threads with 4 to 48 blocks per level build the serial table and level geotiffs bit for bit; a top-level script that starts the fill pool runs once and gets the in-process fill bit for bit. The existing test that the patched search builds the upstream table still passes. pytest 615 passed; code health OK (122 files); ruff 657 (+2 F821 `snakemake` for `snakemake.threads` in rules 11 and 17b); parsed `resources.threads`: rule 11, spin-up and 17b `all`, event runs 4.

# 2026-12-24: canal and minor arms leave the river network; no width-depth fallback for the bed (- JS)

- **Why:** RM (1248635) rule 11 stopped in round 0: the side-arm cap did not converge in 8 passes. The rerun after a first fix passed round 1 and stopped in the round-1 GVF; its GVF − SFINCS comparison then showed that routing, GVF and SFINCS treated canals differently:
  - Rule 08 gave canal arms (SWORD lakeflag 2 on the arm's chain, plus `force_exclude`) a zero discharge share, so routing, the side-arm cap and the GVF held them at 0 m3/s, but rule 11 still burned them, at the no-discharge width-depth fallback (5.13 m on RM), and SFINCS round 1 sent 3,135 m3/s into the Amsterdam-Rijnkanaal at Tiel (23261000641), 1,032 m3/s into 23250700185 towards the Volkerak, 357 m3/s into the Maas-Waal canal (23250801081) and 35 m3/s into the Scheldt-Rhine canal route (23250700445).
  - The cap started from width shares and ignored the exclusion: three of its four capped arms in pass 1 were canals at the fallback depth, which looked deeper than their parents, and the override reopened them.
  - A reach at or below `bed.q_min_m3s` took the width-depth fallback (4.41 m on RM), which does not shrink with its share: arms 23250700364 and 23250700065 stayed 'deeper' than their parents (0.94 and 0.56 m) while their shares fell 0.008 -> 0.0006 -> 0.00005. A depth that does not follow discharge has no place in a Manning bed, so the fallback goes and arms too small to matter leave the network instead.
  - Below the closed canal 23250700185, bifurcation 23250700175 and both its arms carried 0 m3/s, and `src.gvf_network.topology` rejected any bifurcation without discharge.
- **Code:**
  - Rule 08: a canal arm and every reach fed only through it leave the network (`src.river_network.reaches_fed_only_through`; the walk stops at a reach with another upstream reach and at a seed reach), logged as `network_edit: canal`. Then a minor arm (`src.river_network.minor_arms`), an arm routed (bankfull, width split) less than `river_processing.minor_arm.max_discharge_m3s` (100 m3/s) where that is below `parent_fraction` (0.1) of its parent's discharge, i.e. below parents above 1,000 m3/s, leaves with the reaches fed only through it, repeated until none is left (`network_edit: minor arm`). Delta outflow points on dropped reaches go too. The `zero_discharge_share` column and `accumulate_discharge`'s `excluded_arms` are gone (rule 08, rule 11, `src.river_bed`, `src.river_network.cap_side_arm_shares`, `analysis/_upstream_profile.py`).
  - `src.river_bed.estimate_river_bed`: Manning depth on every node; a node without design discharge raises instead of taking h = c W^b. Config key `bed.q_min_m3s` removed (also from `analysis/bank_freeboard.py`, `slope_floor.py`, `surface_options.py`, which now keep nodes with Q > 0); new key `river_processing.minor_arm`; comments on `canal_routing` and `side_arm_cap` updated.
  - `cap_side_arm_shares(rivers, depth_by_reach, share_override, width_exponent, tol_m)`: the main arm is the widest arm with a share; every reach's depth counts (no discharge filter).
  - `src.gvf_network.topology`: a bifurcation without discharge is still water (arms at share 0, flat at their downstream level, left out of the split balancing); the closed-edge cut (`cut_to_active`) no longer divides by a zero share. No delta has such a bifurcation after the drops.
- **Effect** (replayed on the clean networks on disk with the new functions):
  - RM: 7 canal arms and 28 reaches fed only through them dropped (35 of 170): the Amsterdam-Rijnkanaal from Tiel to the Lek and on to the Vecht, the Maas-Waal canal, the Lek -> Linge branch, the Hollandsche IJssel -> Drecht branch, the Scheldt-Rhine canal route, and the Volkerak, Bathse Spui and Eastern Scheldt reaches below 23250700185. The Vecht delta outflow point (23261000581) goes with them; the IJssel one stays. Discharge on the kept reaches unchanged (max |dQ| 0 m3/s). Then 2 minor arms with 9 reaches: 23250800915 (69.1 of 1,080 m3/s) and 23261001541 (53.3 of 1,011 m3/s), both rejoining the network; 126 reaches kept, the smallest at 4.6 m3/s (arm 23250700085, 29.7 m3/s below a 965 m3/s parent, stays). The Eastern Scheldt keeps rule 06's GEBCO bathymetry in the DEM, which its round-0 bed already used.
  - Mississippi: no lakeflag-2 reach (none of 312 raw, 145 clean reaches); minor arm 74300400525 (23.1 of 1,230 m3/s) and 6 reaches below it, rejoining the network; 138 kept, smallest 76.7 m3/s.
  - Zambezi: minor arm 12301000045 (18.7 of 2,127 m3/s) and 3 reaches to its sea mouth 12301000016; 21 of 25 kept, smallest 289 m3/s.
  - Mangoky, Chao Phraya, Ebro: no canal, no minor arm, unchanged.
  - No delta outflow point lost to the minor-arm drop; every kept reach has Q > 0 in every delta.
  - Side-arm cap (round-0 loop replayed per delta after the canal drop, node-median depths; rule 11 uses centreline cells, e.g. Chao Phraya 44306300425 0.056 here against 0.049 in rule 11): RM converges after 2 passes, only 23250700065 capped (0.164 -> 0.014); Chao Phraya and Zambezi identical overrides; Mangoky, Mississippi and Ebro nothing capped. Not replayed after the minor-arm drop.
  - RM, Mississippi and Zambezi need rule 08 onwards rerun; not yet run. The new rule-08 param reruns rule 08 for every delta under Snakemake's params trigger; Mangoky, Chao Phraya and Ebro then give the same network.
- **Not changed:** the Eastern Scheldt parent 23250700075 (1847 m wide, 30 m3/s) is a Manning depth of 0.56 m, so arm 23250700065 is still capped against it. The split stays width**1.67.
- **Checks:** new tests: the canal drop takes exactly the reaches fed only through the canal (a seed below it and a reach also fed by the river stay); a minor arm is dropped only below a parent above ten times the threshold; a reach without design discharge stops the bed; a bifurcation without discharge is still water, not a split. pytest 613 passed; code health OK (122 files); ruff 655 (+3 F821 `snakemake` in rule 08's new block); preprocess dry run 15 jobs, as the baseline.

# 2026-12-23: inflow-reach corridor keeps its bends behind the inflow point (- JS)

- **Why:** Mississippi (4267691) round 1 put a 1000 m water level and 1000 m production crests on inflow reach 74230200081. The flat cut at an inflow reach's upstream end kept only the half-plane ahead of its first segment; this reach curves back behind its start, so the cut also removed 41 % of its corridor (2 pieces, 349,556 instead of 588,165 m2). The round-1 confinement walls closed across the gap, inflow 0 had no way out and its level rose from 46 m to the 1000 m wall crest; the reaches below it (742302000xx) missed that discharge (GVF 4-7 m above SFINCS).
- **Code:** `src.river_burn._flush_capped_buffer` removes only the round cap behind the inflow point (the cap disc minus the half-plane ahead, minus wherever the reach's own buffer comes back further along). Used by rule 09 (channel land use and Manning n), rule 11 (bed burn, weir corridor), rule 12a and rule 12c.
- **Effect** (every inflow reach with a network on disk): Mississippi 74230200081 1 piece, 594,576 m2 (+147 px at 50 m); the other 11 inflow reaches (Mississippi 2, Zambezi 1, Mangoky 1, RM 4, Chao Phraya 2, Ebro 1) unchanged at 50 m except RM 23250700205 (+1 px, 47 m2 sliver); no corridor left behind any inflow point within the cap. Vijose, Taiwan and Calvert have no network on disk, not checked. Mississippi needs rule 09 onwards rerun (dry run: 21 jobs); Snakemake does not see the change itself (src module), so `-R grid_align_landuse`.
- **Checks:** new tests: an inflow corridor is flat at its start; one that bends back past its start stays one piece (fails on the old cut). pytest 609 passed; code health OK (122 files); ruff 652 (no new).

# 2026-12-22: less disk I/O around the subgrid builds and map reads (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b's subgrid rebuild no longer writes the per-level `dep_subgrid_lev*.tif` (nothing in adaptation reads them); the measure rasters (`changed_dep`, `foreshore_*`, `urban_raising_*`, `retreat_*`, `sea_mask`, the post-processing landuse) are written deflate-compressed (lossless). Rule 17c takes the land-domain bed level straight from `land_bed_level.nc` instead of reading the whole baseline map to get it back. No values change.

- **Why:** the results disk (USB) dropped out under load on 2026-12-22 (Zambezi rule 11). Most bytes written per delta are subgrid rasters (Chao Phraya: 2.4 GB per rule-11 build, 0.9 GB copied into the skeleton, ~1 GB uncompressed per adaptation measure raster); the event maps are read in full several times, mostly for `zsmax` only.
- **Code:**
  - `src.mesh_model.QuadtreeTwin.create_subgrid(write_level_tifs=...)` (default `write_dep_tif`): rule 11's production table and rule 17b's rebuilds skip the level geotiffs; only round 1 writes them (the pocket cap reads them). Round 1 no longer writes `manning_subgrid.tif` (nothing reads it). A build deletes the tifs it no longer writes, so earlier runs' leftovers go.
  - The skeleton's subgrid table and the adapted run's subgrid tifs stay copies: hard links were tried and fail in Snakemake, which touches a rule's outputs after the job and so made rule 12a's linked input newer than its outputs (Mangoky, Mississippi and Chao Phraya stopped at rule 12a on it). Writers of the subgrid files delete the file before writing (`src.io.fresh_path`).
  - `src.postprocessing.load_sfincs_output(variables=...)`: `compute_max_inundation` reads only `zsmax` on a mesh, not the hourly `zs` stack. Every time-varying map variable (also the hourly `zsmax`) is painted onto the raster one frame at a time when read: Zambezi's coast event (487 hourly `zsmax` frames) ran out of memory in rule 15's Check 1 on a 15 GB machine when the whole stack was painted at once; on its river event (299 frames) the same flooded count as before (16,861,692 / 42,971,275 px) at a peak of 7.1 GB.
  - `src.raster.gtiff_options`: deflate, tiled, predictor 3 (float) or 2 (integer) for the adaptation rasters.
  - `resources: raw_io=1` on rules 03, 05 and 07a, as on 02, 06 and 07d.
- **Effect** (Ebro 2433835): rule-11 production folder 184 -> 46 MB, round 1 190 -> 186 MB; adaptation `accommodate_1` 438 -> 176 MB (e.g. `urban_raising_dep_subgrid.tif` 68.7 -> 13.6 MB). Chao Phraya, from its file sizes: about 2 GB less per rule-11 run.
- **Checks (parity, maintain):** Ebro rule 11 rerun with the new code against `mesh_v250`'s rule 11 of 2026-12-21: round-1 and production `sfincs_subgrid.nc`, round-1 level tifs, `dep_subgrid.tif` and `manning_subgrid.tif` all identical in value; round-1 `sfincs.weir` byte-identical; GVF-SFINCS bias, MAE and max identical; `calibration_state.csv` identical. Rule 12a reruns on Ebro with copies (5/5 jobs). `compute_max_inundation` zsmax-only against all variables on the new compound, river and coast maps: identical flood depth (955,577 / 279,520 / 259,613 wet px). Full `all` (19 jobs) and `adapt` for `accommodate_1` (23 jobs) ran through. New tests: table and regular tifs identical without level tifs; `fresh_path` removes the file; the compressed GeoTIFF round trip is lossless. pytest 607 passed; code health OK (122 files); ruff 652 (no new); dry-run Ebro preprocess 15, build 24.
- **Not done** (TODO B72-B75): production table reuse, event `dtmaxout`, levels from the his file instead of hourly maps, int16 storage. Rule 11's chunk maps and last restart are kept (a resume from the restart would need them).

# 2026-12-21: bifurcation split reported, no longer checked (- JS)

- **Why:** rule 11 stopped when SFINCS's round-1 split at a bifurcation was more than 0.05 off the routed share. Round 1 holds the protection-RP discharge and storm tide, while the routing (width**1.67, side-arm cap) is built for bankfull flow under a calm sea; a stage rise adds proportionally more conveyance to wide, shallow arms. Zambezi (1416812) 12210000045 stopped on it without a network error: SFINCS 0.35 west, routed 0.24; 1D conveyance along both arms gives 0.21 at the bankfull surface, 0.28 at the round-1 stage and 0.34 with SFINCS's head drops. The check was meant to catch water going down the wrong arm, which the network edits and the side-arm cap now guard against.
- **Config:** `river_depth_modelling.bifurcation_check` (`max_share_error`, `accepted`) removed.
- **Code:** rule 11 still sets the cross-sections and writes `round1/bifurcation_split.csv`, logs each split and goes on; the run report lists each bifurcation as INFO (`src.run_report.bifurcation_rows` takes only the table). `analysis/depth_sensitivity.py` no longer overrides the check.
- **Docs:** running.md (report table), river_depth_gvf.md (bifurcations).
- **Effect:** no output changes; rule 11 no longer stops on a split.
- **Checks:** pytest 602 passed; code health OK (122 files); ruff 654 (F821 635, one fewer); dry-run Ebro preprocess 15, build 24. Not rerun in SFINCS (the check only read round 1's output).

# 2026-12-21: side-arm cap measures depth below the water surface (- JS)

- **Why:** the round-0 side-arm cap compared each reach's median of DEM - bed over its centreline cells. FathomDEM over water is not the water surface, so the depth it saw differed from the Manning depth the bed was cut with (Zambezi 1416812 parent 12210000045: 6.12 m against 8.63 m below the surface).
- **Code:** rule 11 takes the depth as rule 10's surface - bed at the centreline cells (the same sampling and per-reach median); `src.river_network.cap_side_arm_shares` unchanged.
- **Effect** (round 0 only, rule 11 stopped before SFINCS, scratch copies):
  - Chao Phraya (3279946): the same two arms capped; 44306300425 (parent 15.5 m, arm 36.7 m) 0.208 -> 0.049 as before; 44306300025 (9.9 / 13.2 m) 0.065 -> 0.041 (before 0.039).
  - Zambezi (1416812): west arm 12210000035 still capped, at the uncapped share its stretch is 0.61 m deeper than the parent below the surface (8.63 / 9.24 m), but milder: routed west share 0.244 (before 0.183; width rule 0.274; SFINCS round 1 0.35).
  - No other reach is capped in either delta.
- **Checks:** ruff on rule 11 adds nothing; round 0 on both deltas (above). Full rule 11 on both not yet run.

# 2026-12-21: calibration run length from the steady test alone (- JS)

- **Why:** the run length (ramp + max(T_walled, 1.75 × L²/D) + 12 h margin) mispredicted settling at both ends. The diffusive time L²/D = Pe × L/c overstates steep, shallow rivers by about their Péclet number (Taiwan 2209166: Pe 29, 51 h predicted, steady within the first 12 h; Mangoky 1475442: Pe ~60, 382 h predicted, so rule 11 stopped on calibration_max_days before running) and understates rivers under a storm-tide backwater (Chao Phraya 3279946: 75 h predicted, about 180 h needed). Since round 1 continues from its restart until steady, no estimate is needed.
- **Config** (`river_depth_modelling`): `calibration_run: {first_hr: 36, chunk_hr: 48, max_days: 30}` replaces `calibration_margin_hr`, `run_length` (method, settle_factor, settle_slope_floor) and `calibration_max_days`. `wave_regime_rT` stays for rule event_timing and analysis/travel_time.py. The spin-up keeps its own `spinup.chunk_hr` and `spinup.max_days`.
- **Rule 11:** rounds 1-2 run ramp_hr + first_hr (42 h; first_hr must be at least 3 × steady_check.window_hr), then restarts of 48 h while a centreline cell's rise still to come exceeds tol_m, at most max_days. The walled travel and settling times are no longer computed; `{basin}_walled_travel.csv` is no longer written; `steady_check.csv` drops `t_walled_hr` and `t_settle_hr`.
- **Code removed:** `src.river_profile.settle_time_hr`, `src.sfincs_run.hours_to_settle` and their tests. `walled_travel_time` and `mainstem_profile` stay (rule event_timing, analysis).
- **Analysis:** `analysis/travel_time.py` computes the walled travel time at the calibration discharge itself (crossings from the calibration discharge points, `q_calib`, sea at round 1's highest held storm tide); Ebro 7.865 h and Chao Phraya 35.779 h, identical to the old CSV. Rule suite_travel_time reads the bed nodes and discharge points instead of the CSV. `analysis/run_lengths.py` panel (a) shows the new scheme.
- **Docs:** methods.md (calibration run; the wave-regime explanation moved to the event-timing paragraph, where the walled travel time is still used), river_depth_gvf.md, river_depth_review_summary.md.
- **Checks:** pytest 602 passed (4 tests removed with their functions); code health OK (122 files); ruff 655 (F821 636, I001 18, E402 1; F821 down 4); dry-run Ebro preprocess 15, build 24; analysis_suite dry run schedules suite_travel_time. Not yet run: rule 11 before/after on Ebro and Chao Phraya.

# 2026-12-19: normal depth of a round-off discharge (- JS)

- **Why:** Rhine-Meuse (1248635) rule 11 stopped in the round-0 bed estimate: a node carried Q = 3e-10 m3/s (flow-accumulation round-off; W 478 m, S 1e-5), whose normal depth lies below the solver's 0.1 mm lower bound, so `brentq` got a bracket without a sign change.
- **Code:** `src.gvf_solver.normal_depth` returns the 0.1 mm bound when that depth already carries more friction than the slope; every other input takes the unchanged path, so basins that ran before (Ebro, Chao Phraya) are unaffected.
- **Checks:** new test `test_normal_depth_of_round_off_discharge_is_the_lower_bound`; pytest 606 passed; ruff clean on the changed files.

# 2026-12-18: Mississippi on the common 100 m frame (- JS)

- **Why:** Mississippi's (4267691) 150 m frame came from the regular grid, where every cell was at frame resolution, and was kept to fit memory. On the quadtree mesh, cells are the frame cell times powers of two, so the 150 m frame gave finer refinement than every other delta (base/coast/channel 300/75/37.5 m against 400/100/50 m) and no comparable mesh.
- **Config:** `sfincs.grid.resolution_overrides_m` emptied (`{}`); every delta uses `resolution_m: 100`.
- **Effect:** Mississippi's mesh is 400/100/50 m like the others; its frame rasters go from 150 m to 100 m (about 46 M frame cells over the polygon bounding box, against 37 M for Chao Phraya). No other delta changes.
- **Checks:** mesh levels materialised from the config (Mississippi 400/100/50 m, before 300/75/37.5 m; Ebro 400/100/50 m both); dry-run Ebro preprocess 15, build 24; Mississippi preprocess 15.

# 2026-12-18: round-1 steady check on the rise still to come; round 1 continued until steady (- JS)

- **Why:** Chao Phraya (3279946) round 1 passed close to the old test (last 12 h rise over 5 cm: a warning on 24 % of centreline cells at 150 h) while its lower reaches were still 19 cm short of steady. The rise there shrank by a factor of only 0.73 per 12 h, so the last window's rise held about a third of what was left, and the run was never extended.
- **Steady test:** rule 11's `steady_check` extrapolates per centreline cell from its last three `window_hr` means: with the last two rises d1, d2 and r = d2/d1, the rise still to come is d2 r/(1 − r) (`src.sfincs_run.remaining_rise_m`). r is capped at the new key `steady_check.ratio_max: 0.9` (and set to it where d1 ≤ 0), so a rise that does not shrink counts at most 9 times. Without the cap, 1 % of Ebro's settled cells (rises under 1 mm, noise) would extrapolate without bound. `steady_check.csv` replaces `max_rise_m` by `last_rise_max_m` and adds `ratio_max`, `remaining_rise_p95_m` and `remaining_rise_max_m`; `run_hr` is the end of the continued run. The run report's "round 1 steady" row compares `remaining_rise_max_m` with `tol_m`. The spin-up (rule 13a) keeps its window-to-window test.
- **Continuation:** the round-1 and round-2 forcing now spans `calibration_max_days` (the run still stops at the settle length). While a cell has more than `tol_m` still to rise, the round continues from its SFINCS restart (water levels and fluxes) for the hours the extrapolation needs to bring the rest under `tol_m` (`hours_to_settle`), capped at `calibration_max_days`; still not steady there → the existing warning (or error with `fail: true`). Earlier chunks are kept as `sfincs_map_chunkNN.nc`/`sfincs_his_chunkNN.nc`; `zsmax`/`zvolmax` of the last map are the maximum over all chunks (`src.sfincs_map.fold_max_fields`), so readers of `sfincs_map.nc` (crests, rule 17a, node levels) see the whole period. The forcing figure is cut at the run end (`plot_run_forcing(span=...)`).
- **Effect:**
  - Ebro (2433835) round 1 (65 h): not continued; 0 cells still to rise more than 5 cm (at most 0.006 cm). sfincs.weir, calibration_state.csv, gvf_nodes.csv, gvf_weir_edges.csv, crest_on_grid.tif, the weir gpkg and the map's zs/zsmax are identical to the run before the change.
  - Chao Phraya, check alone on the manual continuation from the 150 h restart: cut at 186 h the old test passes (last 12 h at most 3.3 cm), the new one flags 3,756 cells, at most 8.7 cm still to rise; at 210 h at most 4.7 cm, at 280 h 0.7 cm. The rise predicted at 186 h and 210 h came true to 84–93 % (p5–p95) against the run to 280 h, the rest still to come after 280 h included.
  - Chao Phraya, full rule 11: round 1 continued once, 150 h → 210 h; at 210 h no cell has more than 4.65 cm still to rise (p95 4.6 cm). Against the manual run to 280 h, zsmax at the nodes is at most 3.4 cm lower. Round-1 crests rise against the 150 h run: median 0, p95 +15 cm, max +16 cm; 26 % of the 45,410 weir edges more than 5 cm higher. GVF − round-1 zsmax per node (1,619): bias +2.8 cm (150 h: +6.7), MAE 2.9, p95 5.8, max 11.4 cm; none below by more than the buffer.
- **Checks:** pytest 605 passed; code health OK (122 files); ruff 659 (F821 640, I001 18, E402 1; F821 up by 1 from a new `snakemake.threads` use in rule 11); dry-run Ebro preprocess 15, build 24 (unchanged).

# 2026-12-18: weir crests from the GVF (mode b, crest_source) (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17a (flood attribution) takes its class-4 reference flood from the last SFINCS calibration round, now resolved by `calibration_reference_root` (`workflow/rules/00_common.smk`). With `crest_source: gvf` and `verify_crests: false`, rule 11 runs no SFINCS round, so rule 17a stops with a message asking for `verify_crests: true`. How attribution should work without a calibration run is open (TODO B68). The default (`crest_source: round1`) changes nothing for adaptation.

- **Config** (`river_depth_modelling`): `crest_source` (`round1` default, or `gvf`), `gvf_crest_buffer_m` 0.05, `coastal_crest_stations` 3. The default keeps every crest as before.
- **Rule 11 with `crest_source: gvf`:** round 1 is written (mesh, subgrid table, forcing) but not run, and its stale SFINCS output is deleted. Crest per edge = ceil_cm(max(GVF level + 0.05 m, coastal storm tide) + freeboard_m), one value per mesh cell (maximum over its pixels), so a coarse face gets a single crest.
  - River water side: the GVF level of the nearest node in the same channel-water component, so a node is reached through water, never across land. Pixels whose cell bed (`z_zmin`) is not below that level get no GVF level (`src.gvf_network.channel_level_field`). This replaces mode a's match by distance.
  - Coastal storm tide: the inverse-distance (1/d) mean of the 3 nearest stations' storm tide at the FLOPROS coastal RP (`coastal_level_field`). It sets the coastal crests and floors every edge.
  - The centreline crest summary and `calibration_state.csv` use the GVF level. `crest_on_grid.tif` is written without a round. `CALIB_ROUNDS` lists only the rounds that run SFINCS.
- **`src.mesh_paint.PaintGrid.per_cell`:** new `"max"` (NaN pixels ignored).
- **Ebro (2433835), scratch run, crest per edge, mode b − round 1 (all 4,966 edges matched):**
  - River edges (2,292): median +5.0 cm (the buffer), p5 0, p95 +9 cm, min −22 cm, max +20 cm; 0.8 % more than 5 cm lower.
  - Other edges (2,674, coast and off-network water): median −1 cm, p5 −4 cm, p95 +8 cm, min −23 cm; 2.8 % more than 5 cm lower. The coastal storm tide is +0.07 to +0.08 m, against round 1's 0.08 m fallback and its simulated coastal levels.
  - The −20 cm edges sit at the river mouth and at one bay in the south, where round 1 holds coastal amplification that the station storm tide lacks.
  - The 15 edges that mode a put up to +8.3 m now match round 1 within 0.2 m.
  - Rule 11 skips the round-1 SFINCS run.
- **Tests:** `channel_level_field` (water reaches nodes only through water, dry beds stay unset), `coastal_level_field` (bounded by the nearest stations), `per_cell("max")`.
- **Checks:** pytest 596 passed; code health OK (122 files); ruff 658 (F821 639, all `snakemake` names); dry-run Ebro preprocess 15, build 24 (unchanged), preprocess with `crest_source: gvf` 15.

# 2026-12-18: map reads at a few mesh cells (- JS)

- `src.sfincs_map.MapCells.read` reads the contiguous block spanning the requested cells, then indexes it in memory, instead of xarray's point-wise lazy indexing. Rule 11 on Chao Phraya (3279946) spent more than 3.5 h reading `zs` at 10,176 centreline cells. The new read takes 1.8 s for 10,000 cells of the same map, and the values are identical to a full read.

# 2026-12-18: network GVF beside round 1 (mode a) (- JS)

Folds the pilot GVF (`GCFM_UU_gvf_fit/chao_phraya/setup/gvf_grid_conveyance.py`, fast path) into the pipeline and runs it beside round 1 of rule 11. Its levels and the crests they would give are reported; crests, outputs and the DAG are unchanged.

- **Code:**
  - New `src.gvf_network`: the pilot with every rule it used built in and no switches. Rules: compiled RK4 reach integration (no velocity head, R = depth); grid factor f = sqrt(R_gvf / R_grid) per reach and per 1 km window, from the subgrid face conveyance of the channel corridor's water-side cells; ends beyond the active mesh cut to its edge; parallel-reach joins; SWORD dam reaches with a grid f however short; sea sinks for long, wide channels to the sea; sea links (corridor for ends more than 20 km from the open boundary) for the rest; side arms starting at the main arm's level where they leave its corridor; head-balanced bifurcation shares.
  - Node conveyance width is the reach's burned width everywhere. The pilot's wet estuary widths on hand-picked reaches are dropped: on the pilot's inputs, burned widths alone match its scores against the SFINCS protection runs within 0.4 cm on MAE, bias and p95. That holds for all nodes and the main path in Ebro, Chao Phraya and Rhine-Meuse; up to 16 estuary nodes per basin come out 4–7 cm higher, and no node drops more than 0.5 cm. An automatic estuary rule (all reaches, at the protection event's levels) widened the Ebro mouth node from 492 to 991 m over the storm-tide-wetted flats and lowered the GVF by up to 5.3 cm on the mouth reach. Passes repeat until no node moves more than 3 mm (at most 8).
  - Rule 11, after round 1: GVF on round 0's bed at the calibration discharge, sea ends at round 1's storm tide (the highest station level, as round 1's initial sea), on round 1's mesh and water side. Writes `round1/gvf_nodes.csv`, `gvf_passes.csv`, `gvf_reach_f.csv`, `gvf_sea_links.csv`, `gvf_weir_edges.csv` and `gvf_summary.json`, and logs bias, MAE, p95 and the share below −0.05 m of GVF − SFINCS per node and of GVF crest − round-1 crest per river weir edge. A weir edge counts as a river edge within half the node width plus two cells of a node.
- **Environment:** `numba=0.68` in `environment.yml` and the CI pip list (it was already in the Windows lock file as an indirect dependency).
- **Parity with the pilot** (same inputs as the pilot's `gvf_fast` runs, three passes): Ebro and Chao Phraya, design and protection events, max |Δlevel| ≤ 0.001 mm. Rhine-Meuse ≤ 1.0 mm (design) and ≤ 2.1 mm (protection) at pass 3. The pilot's outputs predate its corridor sea link, which only Rhine-Meuse's four ends farther than 20 km from the boundary use (accepted at 3 mm).
- **Ebro (2433835), scratch run of rule 11:**
  - 3 passes (last two change 0.36 and 0.00 cm).
  - Per node, GVF − round-1 zsmax (123 nodes): bias +1.1 cm, MAE 1.9 cm, p95 4.6 cm, max 7.7 cm; 95.9 % within ±5 cm, 1 node more than 5 cm below, 4 more than 5 cm above. The pilot against its own protection run: MAE 1.9, p95 4.4, max 7.8 cm.
  - Crest per river weir edge (2,292 of 4,966 edges): median +1 cm, p5 −3 cm, p95 +5 cm; 2.5 % below round 1 by more than 5 cm. The largest is −27 cm at the mouth (node 117), where round 1 holds coastal amplification the GVF lacks.
  - 15 edges (0.7 %) at upstream nodes show more than +1 m (up to +8.3 m). Their water side never got wet in round 1 (crest at the 0.08 m fallback): off-channel water matched to the river by distance. Mode b needs a matching rule that follows the water side to the channel.
- **Chao Phraya (3279946), scratch run of rule 11 (network edits on):**
  - 4 passes (last two change 1.1 and 0.09 cm).
  - Per node, GVF − round-1 zsmax (1,619 nodes): bias +6.7 cm, MAE 6.8 cm, median +3.2 cm, p95 21 cm, max 21.6 cm; 66.9 % within ±5 cm, none more than 5 cm below, 536 more than 5 cm above. By round-1 level: median +8.9 cm at 3–5 m, +3.2 cm at 5–10 m, +0.9 cm above 10 m.
  - Round 1 was not steady: after 150 h, 2,434 of 10,176 centreline cells (24 %) still rose more than 5 cm in the last 12 h (up to 8.6 cm); the rise per 12 h shrank by a factor of about 0.73 every 12 h.
  - Round 1 continued by hand from its 150 h restart to 280 h (forcing held at its last values; at the restart, levels identical at all nodes): the lower reaches rose up to 19 cm more, and the last 12 h rose at most 0.3 cm. GVF − zsmax per node: bias +2.0 cm, MAE 2.1 cm, p95 4.4 cm, max 11.4 cm; 98.6 % within ±5 cm, none more than 5 cm below, 22 more than 5 cm above, all on the 2.2 km-wide mouth reach 44305000035 (up to +11 cm).
  - Crest per river weir edge (20,956 of 45,410 edges): median +3 cm, p5 0, p95 +21 cm, min −8 cm, max +22 cm; 0.07 % below round 1 by more than 5 cm; no edge more than +1 m.
- **Tests:** `test_gvf_network.py` (normal depth on a uniform reach, chain and parallel resistance, split routing, junction widths, stats).
- **Checks:** pytest 594 passed; code health OK (122 files); ruff 654 (F821 635); dry-run Ebro preprocess 15, build 24 jobs (unchanged).

# 2026-12-18: river network edits: widen, prune, split exponent, side-arm cap (- JS)

Ports the four network edits of the Chao Phraya GVF fit ("wavg15cap") into the pipeline. They keep narrow side channels from taking more discharge and depth than the global width data justify.

- **Code:**
  - `src.river_network.widen_narrow_stretches`: a stretch between junctions that holds a reach narrower than `narrow_stretch_width_m` gets the stretch's length-weighted mean width (lengths in UTM).
  - `src.river_network.prune_narrow_branches`: stretches still narrower than `min_channel_width_m` are dropped, then dead ends, until none is left; it stops with an error if a seed reach would go.
  - `accumulate_discharge` splits at bifurcations by width^`split_width_exponent` (was width^1). All callers pass it, including the analysis scripts.
  - `src.river_network.cap_side_arm_shares`: an arm whose median depth is more than `side_arm_cap.tol_m` below its parent's gets its share scaled by (h_parent/h_arm)^(5/3); the remainder goes to the widest arm. Shares start from width^exponent, as in the fit; a capped bifurcation's override replaces a canal exclusion there (none on 2433835 or 3279946; 1248635 has one configured, 23261000641). Rule 11 round 0 repeats bed estimate and cap until no arm is capped (at most `max_iterations`, else it stops), writes `round0/split_override.json`, and routes the calibration discharge with it.
  - Rule 08 widens and prunes after the mouth-width check and before its flow accumulation, so `bankfull_discharge_acc` uses the edited network; outflow points on dropped reaches are removed. It writes `diagnostics/{basin}_river_network_edits.gpkg` (each reach's own width, width after widening, edit class).
  - New analysis figure `figures/analysis/08_river_network_edits.png` (rule 19a, `src.plots.plot_network_edits`): (a) map of kept, widened, dropped-narrow and dropped-dead-end reaches with counts and lengths, (b) each reach's width before against after with the 15 and 30 m thresholds.
  - Analysis routing (`_upstream_profile.routed_discharge`, `_basin_inputs.round0`, `check_river_bed`; used by upstream_boundary, check_upstream_boundary, surge_reach, travel_time, gvf_setup, gvf_gap and others) reads rule 11's `round0/split_override.json` where it exists (`_basin_inputs.split_override`), else `river_processing.split_override`. `check_bifurcation_options` keeps rule 08's routing, which has no cap.
- **Config:** `river_processing.split_width_exponent: 1.67`, `narrow_stretch_width_m: 30`, `min_channel_width_m: 15`; `river_depth_modelling.side_arm_cap: {tol_m: 0.5, max_iterations: 8}`.
- **Tests:** exponent, widen, prune (reasons, dead ends, seed guard) and cap in `test_accumulate_discharge.py` and `test_network_qa.py`; figure smoke test in `test_plots_smoke.py`; `split_override` source in `test_upstream_profile.py`.
- **Results:**
  - Ebro (2433835): no change (no reach under 30 m; 8/8 reaches kept, widths identical).
  - Chao Phraya (3279946), rules 08 and 11 round 0 on a scratch copy: 4 stretches widened (64 reaches), 16 reaches dropped, 85/101 kept (48 widened, 37 unchanged; 418 km unchanged, 374 km widened, 135 km dropped), network identical to the fit's. The cap acts on two arms in pass 1 (44306300425: 37.0 m vs parent 15.6 m, share 0.208 → 0.049; 44306300025: 13.6 m vs 9.9 m, 0.065 → 0.039) and none in pass 2; the override equals the fit's `split_override_capped.json`. Round 0 bed: median depth 8.98 m, max 33.58 m. Rounds with SFINCS not run; whether the bifurcation check passes with the capped shares is open (TODO B66).
- **Checks:** pytest 588 passed; code health OK (121 files); ruff 654 (F821 635, from `snakemake` names); dry-run Ebro preprocess 15, build 24 jobs, 26 with `analysis=True` (unchanged).

# 2026-12-18: figures and analysis readers on the refined mesh (- JS)

- **Code:**
  - `src.sfincs_map.read_map` reads a variable of any `sfincs_map.nc` per cell of its model's mesh (regular or quadtree), frame by frame; `nearest_active_cells` finds the active mesh cell nearest each point.
  - `src.mesh_model.mesh_grid_data` paints a mesh model's mask, bed level and roughness on a raster of its finest cells; roughness is the cell mean of `manning_subgrid.tif`. It replaces `regular_grid_data`.
  - Rule 12a's elevation, mask and roughness maps (`plot_skeleton_maps`, now given the mesh) draw the mesh instead of the 100 m regular frame. The mask caption counts cells per size, and boundary cells are marked at the mesh cell centres. `analysis/redraw_pipeline_figures.py` uses the same reader.
  - Analysis readers on the mesh: `_upstream_profile.sample_sfincs_at_nodes` (upstream-boundary check of the run report and suite), `surge_reach`, `gvf_setup`, `_basin_inputs.map_cells` (`gvf_gap`), `check_crest_calibration`, `check_surge_boundary` (skeleton read from the mesh instead of `gis/mask.tif` and `gis/dep.tif`) and `dike_drainage`.
  - In `dike_drainage`, weir faces and check valves are now pairs of mesh cells found on either side of each finest-cell stretch of the weir. `write_valve_file` takes a cell-centre function, so the regular synthetic valve models (`_valve_models`) keep their (n, m) faces.
- **Tests:** 4 new tests (`read_map` on a regular and on a refined map, nearest active cell, `mesh_grid_data` on a refined mesh). The tests for the skeleton maps, `check_surge_boundary`, `sample_sfincs_at_nodes`, `dike_drainage` and the valve case now build mesh-model fixtures.
- **Checks:**
  - On the scratch Ebro (2433835) mesh run: `redraw_pipeline_figures` redrew 8 of 8 figure groups, and `upstream_boundary`, `surge_reach`, `check_surge_boundary`, `gvf_gap` and `gvf_setup compute` all ran without error.
  - Upstream boundary from SFINCS, `coast_100_0SLR`: influence length 48.9 km, margin 9.7 km, pass (the GVF event gives 49.4 km).
  - Not run end-to-end: `check_crest_calibration` (needs round 2, `verify_crests: true`) and the `dike_drainage` reruns.
  - pytest 581 passed; `tests/check_code_health.py` OK (121 files); ruff 646 (unchanged); no rule files changed.
- **Results:** the 12a mask caption now reads 35,807 cells (3,554 of 400 m, 2,049 of 200 m, 16,692 of 100 m, 13,512 of 50 m), 148 water-level boundary cells; on the regular frame it read 84,282 cells of 100 m and 599 boundary cells. Model results unchanged.

# 2026-12-18: adaptation on the refined mesh (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b now rebuilds an adapted subgrid table per mesh level from rule 11's elevation sources with the measure's changed pixels on top, so cells a measure does not touch keep the skeleton's table exactly. The water-retention restart shift is applied per mesh cell (`patch_restart_zs(src, dst, mesh, cells, dz)`), and rule 12c routes closure lines along mesh-cell faces. Water retention is not tested end-to-end (the Ebro inlet geometry is missing).

- **Code:**
  - Rule 11 writes `production/subgrid_sources.json`: the elevation, regular-elevation and roughness source lists of the production table (`src.mesh_model.write_subgrid_sources`).
  - Rule 17b adopts the skeleton mesh (`QuadtreeTwin.adopt_mesh_file`) and registers those sources (`use_sources`). A subgrid measure writes `changed_dep_subgrid.tif` (NaN where the measure left the bed alone) and the table is rebuilt from that raster followed by rule 11's sources, per level.
  - Water retention takes the per-cell bed change as the change of each cell's lowest pixel (`cell_min`).
  - Rule 12c: closure lines that run through the inside of a coarse cell are moved onto its faces, the shorter way round; line ends inside a cell are cut back (`PaintGrid.route_along_faces`). Rows of one line are merged first, since a traced closure comes as one row per pixel edge.
  - `frame_mask` carries the mesh's boundary codes onto the regular frame.
  - New rule inputs: `adapt_apply_pre` gets `sfincs_grid` and `subgrid_sources` and the param `subgrid_pixel_max_m`; `adapt_build_forcing_pre` gets `sfincs_grid` and `landuse_on_grid`. New rule-11 output `subgrid_sources`.
- **Tests:** 2 new tests in `tests/unit/test_mesh_build.py` (a rebuild without changes equals the direct table, and a lowered box changes only its cell; `cell_min`), 1 in `tests/unit/test_mesh_paint.py` (a line through coarse cells is routed along their faces); restart tests on per-cell selections.
- **Checks:**
  - `snakemake adapt` for Ebro (2433835), `compound_100_0SLR`, strategies `grey_protect_open_1`, `accommodate_1`, `retreat_1`, on a scratch copy with SFINCS v2.5.0. Rules 11 to 16 reran first, with viscosity and friction2d off: 25 of 25 jobs.
  - All three adapted runs are stable (largest hourly level swing 0.00 m).
  - Adapted tables against the skeleton's (35,807 cells): accommodate changes 689 cells; retreat changes no cell bed, only face roughness (`uv_navg` on 1,480 faces).
  - The Ebro closure (26 pixel edges) routes to 25 pixel edges on 23 faces.
  - pytest 578 passed; `tests/check_code_health.py` OK (121 files); ruff 646 (F821 from `snakemake` in scripts); dry-run job counts unchanged (preprocess 15, build 24).
- **Results (Ebro, `compound_100_0SLR`, viscosity and friction2d off):**

  | run | flooded area (km²) | urban exposed (km²) | volume (km³) |
  |---|---|---|---|
  | baseline | 95.56 | 0.73 | 0.184 |
  | grey_protect_open_1 | 25.91 | 0.30 | 0.160 |
  | accommodate_1 | 95.15 | 0.02 | 0.183 |
  | retreat_1 | 95.32 | 0.01 | 0.183 |

  The baseline differs from the step-8 run (133.5 km², 0.203 km³) because rules 11 to 16 reran with viscosity and friction2d off; this run does not separate that effect from anything else.

# 2026-12-18: SFINCS viscosity and friction2d off (- JS)

> **⚠ KIARA, PLEASE REVIEW:** adaptation runs inherit both switches from the skeleton's `sfincs.inp`, so every adapted run also runs without viscosity and the 2D friction term.

- **Config:** new keys `sfincs.viscosity: 0` and `sfincs.friction2d: 0` (`config/config.yml`). Rules 11 and 12a pass them to SFINCS next to `advection`, so the calibration rounds, the skeleton, spin-up, events and adaptation runs all have them off. Before, neither was set: hydromt-sfincs 2.0.0 wrote its default `viscosity = 1`, and `friction2d` was left to SFINCS's default.
- **Why:** the GVF that is to set the crests (TODO B64) is fitted against steady SFINCS runs with advection, viscosity and friction2d all off. With viscosity on, the Ebro protection-discharge levels stand a mean 4.7 cm above the GVF instead of 1.9 cm. friction2d was decided off on 2026-12-14: in the synthetic subgrid test it put non-aligned channels 4–8 cm above uniform flow (within 1 cm off), and on the Chao Phraya it raised levels by 38 cm on average.
- **Results:** none rerun. Every basin changes from rule 11 on at its next build; expected are lower steady channel levels and calibrated crests. The effect on overland flow at an angle to the grid is untested. Dry-run job counts unchanged (preprocess 15, build 24).

# 2026-12-18: skeleton, spin-up and event runs on the refined mesh (- JS)

- **Code:** rule 12a reads rule 11's production mesh and cell elevation (`QuadtreeTwin.adopt_mesh_file`) and copies its subgrid table; a mesh that differs is an error. It no longer builds a table, so its subgrid-only inputs and params are gone (`elevation_conditioned`, `river_burned_subgrid`, `pocket_cap_subgrid`, `roughness`; `nr_subgrid_pixels`, `nr_levels`, `nrmax`). The initial level is set per mesh cell on the paint grid (`water_surface.initial_levels_on_mesh`, shared with rule 11): sea pixels of `zsini_sea_cells_on_grid.tif` at the calm level, isolated sea pockets dry at the bed, channel pixels at the mean-discharge level. `zsini.tif` is that level on the paint grid. Rules 13a and 14 take the regular frame from `sfincs_grid.json` (`mesh_model.set_regular_grid` / `frame_mask`: active where the mesh covers the frame cell centre) and spread each crossing's discharge over the channel and sea cells of the mesh (`sfincs_run.source_water_cells`), as rule 11 does; both rules gain the `sfincs_grid` and `landuse_on_grid` inputs. `postprocessing` also paints `zs` of a refined map, one frame at a time. `river_burn.channel_cells_on_mesh` replaces the per-cell channel aggregation in rules 11 and 12a.
- **Tests:** 5 new tests in `tests/unit/test_mesh_build.py` (mesh read back from a directory without `sfincs.inp` and its table reused, frame mask, initial levels per cell, source cells, painted `zs`).
- **Checks:** `snakemake build` for Ebro (2433835), `compound_100_0SLR`, on the scratch copy of the rule-11 mesh run, SFINCS v2.5.0 (`sfincs.log` Build-Revision), run before the viscosity/friction2d entry (`viscosity = 1`, no friction2d): 9 of 9 jobs. Skeleton on rule 11's 35,807 cells, table copied (same mesh), 22,516 wet cells initially (40 isolated sea pixels dry). Spin-up steady after one 48 h chunk (largest 12 h change 0.001 m, swing 0.03 m). The event ran in 366 s, swing 0.0017 m, stable. Flood metrics: 133.5 km² flooded (33.3 % of the land), 0.203 km³, mean depth 1.52 m. Run report: 0 FAIL, 1 NEAR (upstream distance for the extreme GVF case, 5.88 km against 5 km), 9 PASS. `pytest -q`: 574 passed; code health OK (121 files); ruff 643 findings (+4 F821, `snakemake` in rules 13a and 14); dry-run job counts unchanged (preprocess 15, build 24).
- **Results:** the skeleton, spin-up and event runs are on the mesh.

# 2026-12-18: rule 11 on the refined mesh (- JS)

- **Code:** rule 11 builds the quadtree mesh (`src.mesh_build`, config `sfincs.grid.mesh`) after excavation and runs round 1, round 2 and the production table on it. Every mesh cell's elevation is the mean of the regular cells it covers. Weirs, land use, the channel mask and the initial water level (`sfincs.ini`, float32 per cell) are painted at the finest cell size. Discharge enters at the water cells within half a regular cell of each source cell, split by area. Centreline levels come from the covering cell with the lowest `z_zmin`, and cross-section levels from the highest covering cell. Regular cells that the mesh cut as inactive read NaN and are counted in the log. The pocket cap reads each cell's own pixels from the level rasters (`mesh_model.LevelSubgrid`; the unwritten half pixel row hydromt leaves on each level's edge is refilled from the elevation list) and writes one overlay per level, which goes into the production table with nearest resampling. `hydromt_sfincs_patch.patch_quadtree_subgrid` vectorises hydromt-sfincs 2.0.0's block search, gives each level the fewest even pixels per cell side no larger than `sfincs.subgrid.pixel_max_m`, and fixes the level-raster window (it used `nr_subgrid_pixels` instead of the level's pixel count). `postprocessing.load_sfincs_output` paints zsmax and zb of a refined map onto the finest-cell raster; time series are not painted yet. Rule 12a stops with an error on a refined mesh until it builds on the mesh (TODO B64).
- **Config:** new `sfincs.subgrid.pixel_max_m: 10`. `pocket_cap.max_wet_area_m2: 3000` → `max_wet_fraction: 0.3`: a cell is a pocket if some but less than 30 % of its area is wet. The area held for 100 m cells only (30 % of 100 m × 100 m); on Ebro's mesh it marked 4,255 pockets, the fraction 1,315.
- **Tests:** 5 new tests in `tests/unit/test_mesh_build.py` (pixels per level, level blocks, the regular subgrid raster, `sfincs.ini` per cell, the vectorised block search against hydromt's own); the pocket-cap tests use the fraction, with a new test that the pocket depends on the wet fraction, not the cell size.
- **Checks:** Ebro (2433835) rule 11 on a scratch copy with SFINCS v2.5.0, run before the viscosity/friction2d entry (`viscosity = 1`, no friction2d): mesh 35,807 cells (50 m 13,512; 100 m 16,692; 200 m 2,049; 400 m 3,554), subgrid pixels 10/10/10/8.33 m, 4,966 confinement weir segments, round-1 SFINCS 68 s. 56 of 3,931 cross-section cells off the mesh. Round 1 stable (largest centreline swing 0.04 m, 0/752 above 1 m) and steady (0/752 rising more than 0.05 m). 1,143 of 4,966 crests raised to the face's uv_zmin + 1 cm. 11 pixel blocks refilled. 1,315 pocket cells (63,020 pixels). Centreline crest 0.20 / 2.66 / 8.82 m (min / median / max). No comparison with the 100 m grid: mesh, network and resolution differ by design. `pytest -q`: 569 passed; code health OK (121 files); ruff 642 findings (+2 F821, `snakemake` in rule 11).
- **Results:** rule 11's outputs are on the mesh; levels and crests differ from the 100 m grid.

# 2026-12-17: quadtree mesh builder (- JS)

- **Code:** new `src.mesh_build.build_mesh` refines the regular frame grid into a quadtree mesh. Channels are the burned river pixels plus a bank buffer, tiled. The coast band is the sea/land boundary inside the domain, buffered. Cells touching either are refined to the target size, and the build fails if any comes out coarser. A cell is active when enough of its area covers active frame cells. Water-level (2) and outflow (3) codes go only to active cells on the mesh edge, and inactive cells are cut. Level sizes come from the frame cell (base = frame × nearest power of two; finer levels halve until ≤ target), so the 150 m basin 4267691 gets a 300 m base. No rule uses it yet.
- **Config:** new block `sfincs.grid.mesh`: base 400 m, channel 50 m with a 25 m bank buffer, coast 100 m over ±500 m, tiles 2000 m, active fraction 0.5 (the tester's final mesh).
- **Tests:** `tests/unit/test_mesh_build.py` (levels, channel and coast refinement, mask on the edge, painted area, config block). New quick-look stage `11_mesh` (cell size, mask code).
- **Checks:** on the Ebro (2433835) frame, with the round-1 mask, land use and burned-channel raster, the mesh and mask are identical to those from the tester's builder (`g2_cp_q400.py`): 35,807 active cells (50 m 13,512; 100 m 16,692; 200 m 2,049; 400 m 3,554). `pytest -q`: 563 passed; code health OK (121 files); ruff 640 findings (unchanged).

# 2026-12-17: cell-count config keys as areas and lengths (- JS)

> **⚠ KIARA, PLEASE REVIEW:** `adaptation.lines.ext_cells: 2` is now `ext_m: 200.0`, the distance (m) a river-mouth closure extends past the bank into land (`src.adaptation_lines.mouth_closures`, rule 12c). Rule 12c also takes the weir-builder's `min_component_area_m2` (below). Same values at the 100 m grid; the Ebro lines are identical.

- **Config:** `river_processing.river_depth_modelling.min_component_cells: 30` → `min_component_area_m2: 300000` (smallest land island or water patch that keeps its own weir ring); `adaptation.lines.ext_cells: 2` → `ext_m: 200.0`. Both no longer depend on the cell size, so they hold on refined meshes.
- **Code:** rules 11 and 12c convert the area to paint pixels (`round(area / dx²)`), and `mouth_closures` takes `ext_m` directly. The library functions keep counting components in pixels of the raster they are given. `docs/methods.md` and the adaptation-lines test use the new keys.
- **Checks:** parsed values on the Ebro (2433835) grid: 30 pixels and 200.0 m, as before; rule 12c's labelled weir (3,327 segments), 13 closures and pump identical to the previous entry's run. `pytest -q`: 556 passed; code health OK (120 files); ruff 640 findings (unchanged); dry-run job counts unchanged (preprocess 15, build 24).
- **Results:** none.

# 2026-12-17: weirs and adaptation lines traced on the mesh painted at its finest cell size (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 12c (`build_adaptation_lines`) now runs on the skeleton mesh painted at its finest cell size (`src.mesh_paint.PaintGrid`): land use per mesh cell is its most frequent class, the baseline weir is split into paint-pixel edges for the tracer, and the labelled weir is regrouped to one segment per mesh face (a face whose pixel edges get different kinds is an error). A closure that crosses a cell's interior instead of running along faces is an error. The weir-builder's smallest component is counted in paint pixels. On today's one-level mesh the paint grid is the regular grid, and the Ebro lines are identical (see Checks).

- **Code:** new `src.mesh_paint.PaintGrid`: a raster at the mesh's finest cell size with the mesh cell of every pixel. It paints per-cell values onto the raster, aggregates a raster per cell (any, majority, mean, most frequent), samples a raster per cell, paints per-face values (u and v rasters), and regroups traced pixel edges into one 2-point segment per mesh face (`to_faces`; columns listed as uniform must agree along the face). Rule 11 traces the confinement, diagnostic and production weirs on the painted bed/valid mask, channel mask (a cell is channel if any of its pixels is) and land use (most frequent class per cell), reads the round-1 zsmax per paint pixel, and writes every weir as one segment per face. `sfincs_run.read_face_zmin` returns uv_zmin per mesh face (NaN next to inactive cells); rule 11 paints it for the crest floor. `protection_weir.cap_pocket_cells` works per mesh cell, with one subgrid elevation raster per mesh level (pixel area from the cell's own size); rule 11 passes level 1, the only level of the one-level twin. The crest-gap raster, the ocean-wetland mask and `zsini_sea_cells` are written on the paint grid. Rule 12a draws the weir map on the paint grid. `QuadtreeTwin.mesh()` and `cell_elevation()` give the twin's mesh and cell elevation.
- **Checks:** all runs on SFINCS v2.3.0 (a stale `GCFM_SFINCS_EXE` overrode `site.yml`). Old regular-grid path vs new paint path on the Ebro (2433835) round-1 and skeleton files (read only): valid mask, land use, channel mask (3,007 cells), confinement weir (3,578 edges, already one per edge), production weir (3,578 segments, same order and coordinates), crests, u/v zmin, floored crests (495 raised), pocket overlay (50,841 px) and pocket cells (547), and rule 12c's labelled weir (3,327 segments), kinds, 13 closures, pump and estuary all identical. Full run (`snakemake adapt`, `compound_100_0SLR`, `grey_protect_open` + `accommodate`, to scratch) against the previous entry's run: weir files, maps (zsmax, vmax, zs; 9 runs), observation series, tables, model inputs and the adaptation line files identical; the same 4 jobs fail in both (TODO X66). 9 new tests (`tests/unit/test_mesh_paint.py` on one-level and three-level meshes, twin mesh in `test_mesh_model.py`); pocket-cap and face-zmin tests on a mesh. `pytest -q`: 556 passed; code health OK (120 files); ruff 640 findings (unchanged); dry-run job counts unchanged (preprocess 15, build 24).
- **Results:** none.

# 2026-12-17: models written as one-level quadtree meshes (- JS)

> **⚠ KIARA, PLEASE REVIEW:** the adaptation module now works on quadtree model files. Rule 17b copies the skeleton's `sfincs.nc` (instead of `sfincs.msk`) and gives the in-memory model its regular grid from that mesh (`src.mesh_model.set_regular_grid`). The rebuilt subgrid table after a DEM change comes from hydromt's `quadtree_subgrid` (`adaptation_method_pre._rebuild_subgrid` → `QuadtreeTwin.create_subgrid`), with the regular builder's settings, and is written by `QuadtreeTwin.write_table`. Water retention patches the spin-up restart per mesh cell (`sfincs_restart.patch_restart_zs(src, dst, mesh, mask, dz)`; its `ind_path`/`grid_shape` arguments are replaced by the mesh). Rule 12c reads the skeleton mask from the mesh. On Ebro the adaptation runs match the old code within 0.33 mm (see Checks).

- **Code:** new `src.mesh_model`. Rules 11 and 12a still build a regular hydromt model in memory; `QuadtreeTwin` writes its grid as a one-level `sfincs.nc` (no refinement, inactive cells kept) and builds the subgrid table with hydromt's `quadtree_subgrid`, passing the regular builder's `max_gradient`, `zmin` and `manning_level` so the table matches. hydromt writes the subgrid rasters per level, half a cell shifted and with the last east and north half cell empty; they are converted back to the regular `subgrid/dep_subgrid.tif` and `manning_subgrid.tif` layout that rules 12b and 12c read. `sfincs.inp` drops `mskfile`/`indexfile`/`depfile` and gets `qtrfile = sfincs.nc`. Readers of the skeleton (rules 12c, 13a, 14, 17b, `postprocessing.load_sfincs_output`, `sfincs_run.read_face_zmin`, `analysis/redraw_pipeline_figures.py`) take their regular raster template from the mesh (`regular_mask`, `set_regular_grid`, `regular_grid_data`). `copy_subgrid_table` moved to `src.mesh_model` and compares the mesh fingerprints of both `sfincs.nc` before copying rule 11's production table to the skeleton. `place_discharge_points` uses the grid region (a quadtree model's `region` is its outer mesh).
- **Outputs:** `sfincs.msk`, `sfincs.ind` and `sfincs.dep` are no longer written (round 1, production, skeleton, adaptation skeletons); `sfincs.nc` is new, and rule 11's declared production outputs list it instead of the mask files. `sfincs_subgrid.nc` has the quadtree layout (all cells and faces of the mesh, incl. inactive). Map output stays on (n, m): SFINCS writes a regular map for a one-level mesh.
- **Checks:** both runs on SFINCS v2.3.0 (a stale `GCFM_SFINCS_EXE` overrode `site.yml`). Before/after run on Ebro (2433835), `snakemake adapt` with `compound_100_0SLR` and strategies `grey_protect_open`, `accommodate`, both to scratch (51 of 63 jobs each; the same 4 jobs fail in both, `grey_protect_open_04`/`_09`, from the `coastal_levee.elevation` bound, TODO X66). Weir files and calibration state identical; spin-up and round-1 restarts and `sfincs.ini` byte-identical. Per mesh cell over 9 maps (round 1, spin-up, three events, four adaptation runs): zsmax max |d| 0.33 mm (accommodate_04; ≤ 0.05 mm elsewhere, 0 for spin-up, round 1, coast event and grey_protect_open_1), wet cells (h > 5 cm) identical in all. Observation points: peaks within 0.12 mm, time series within 1.75 mm (p99 ≤ 0.07 mm). `flood_metrics.csv`: volume within 15 m³ (7e-8 relative), other columns within 2e-6. Subgrid table vs the regular one: identical except `z_volmax` (max 0.94 mm, 3 cells); subgrid rasters within 2.4e-5 m. 6 new tests (`tests/unit/test_mesh_model.py`); restart, adaptation, discharge-point and subgrid-patch tests updated. `pytest -q`: 547 passed; code health OK (119 files); ruff 640 findings (unchanged); dry-run job counts unchanged (preprocess 15, build 24).
- **Results:** levels move by at most 0.33 mm (above).

# 2026-12-17: map and restart reading per mesh cell (- JS)

> **⚠ KIARA, PLEASE REVIEW:** `src.adaptation_scaling._read_zsmax` (the `from_forcing` river levels and levee shortfalls) now reads the baseline run's zsmax per mesh cell through `src.sfincs_map` instead of over the map's (n, m) array. The values per cell are the same; only their order changed, and it is used only through max and distance queries. The baseline run directory must hold the run's `sfincs.inp` next to `sfincs_map.nc`, as production runs do.

- **Code:** new `src.sfincs_map`: `model_mesh` builds a run's `Mesh` from its `sfincs.inp` (regular: `sfincs.ind`/`sfincs.msk`; quadtree: `qtrfile`), `MapCells` reads `sfincs_map.nc` variables per mesh cell from regular (n, m) and quadtree (`nmesh2d_face`) maps, matched on cell centres, and rejects a map of another mesh. `src.sfincs_restart.read_restart_zs` / `write_restart_zs` read and write a restart's water level per mesh cell, and reject a restart whose cell count differs from the mesh's active cells. Switched to them: rule 11's centreline, cross-section and zsmax-field reads (KD-tree on map centres → `Mesh.locate`), the river-network stability and steadiness checks (`river_cells_on_map` → `river_cells`), the crest-gap map (`plots.plot_crest_gap_map`) and `adaptation_scaling._read_zsmax`. Rule 14 checks the spin-up restart against the skeleton mesh before pointing the event at it. Not yet switched: `postprocessing.load_sfincs_output`, `sfincs_run.read_face_zmin`, `sfincs_restart.patch_restart_zs` (adaptation), `copy_subgrid_table` (rule 11's production table directory has no `sfincs.inp`) and `analysis/`.
- **Checks:** parity of old and new readers on the Ebro (2433835) results, read only: stability and steadiness dicts identical on the three events and the spin-up; rule-11 zsmax field identical (46,811 wet cells), zs at 2000 random cells identical; mesh mask equals the map's `msk`; adaptation zsmax identical per cell; restart zs in Mesh order equals the `sfincs.ind` order for the spin-up and a round-1 restart. 7 new tests (`tests/unit/test_sfincs_map.py`); the river-cell, run-stability and adaptation-scaling tests use a mesh. `pytest -q`: 541 passed; code health OK (118 files); repo-wide ruff 641 → 640 findings.
- **Results:** none.

# 2026-12-17: quadtree mesh object (- JS)

- **Code:** `src.grid.Mesh`, the cells and faces of a SFINCS quadtree mesh in hydromt_sfincs' layout. Cells are ordered by level, m, n; a one-level mesh keeps the regular grid's `sfincs.ind` order. Faces are the subgrid table's uv points in their `npuv` order, with length, direction and end points. It also provides point-to-cell lookup, cell area, `cut_inactive` and a fingerprint of grid and mask. Built from the regular grid definition (`from_grid_def`) or read from `sfincs.nc` (`from_quadtree`, which checks hydromt's neighbour arrays against its own). No rule uses it yet: first step of moving the pipeline to quadtree meshes (decided 2026-12-17; next steps in TODO B64).
- **Checks:** 10 new tests (`tests/unit/test_mesh.py`) against hydromt_sfincs quadtrees on synthetic grids, one-level and three-level. On the pilot meshes of Ebro (35,807 cells) and Rhine-Meuse (639,446 cells): face count equals the subgrid table's `npuv` (73,027; 1,299,821), faces and centres equal the pilot reader's, every centre locates to its own cell. `pytest -q`: 534 passed; no new ruff findings.
- **Results:** none.

# 2026-12-17: SFINCS advection off (- JS)

- **Config:** `sfincs.advection` 1 → 0 (`config/config.yml`). Rules 11 and 12a read it, so the calibration rounds, spin-up, events and adaptation runs all run without momentum advection.
- **Why:** the river depth method and `docs/river_depth_gvf.md` assume advection off. With advection on, steady channel levels stood well above the 1D GVF profile: a median 0.76 m in earlier runs, 2.79 m on the Ebro round 1 under SFINCS v2.5.0, against 0.19 m (Ebro) and 0.25 m (Chao Phraya) with it off. The rule-11 GVF to be added (TODO B64) reproduces SFINCS with advection off. TODO X65 (docs vs config) is resolved by this.
- **Results:** none rerun. Every basin changes from rule 11 on at its next build. Expected from the earlier advection tests: lower channel and crest levels (Ebro on v2.5.0 with advection on: calibrated crests +1.02 m median, flooded area 130 vs 195 km² off) and a shorter time step.

# 2026-12-14: river discharge spread over a full channel cross-section (- JS)

> **⚠ KIARA, PLEASE REVIEW:** the `max_discharge` scaling of `from_forcing` measures (`src/adaptation_scaling.py`) now reads the baseline discharge summed per river crossing (`src.sfincs_run.read_discharge_by_crossing`) instead of the largest `sfincs.dis` column, because a crossing's discharge is now split over several columns. For one column per crossing the value is the same as before. No adaptation run was made.

- **Code:** the same change as commit `97e6b87` on `upgrade-sfincs-hydromt`, applied to this branch. `src.sfincs_run.place_discharge_points` (rules 11, 13a, 14) no longer puts a crossing's whole discharge into one cell. From the snapped centreline cell it walks along the reach in steps of one cell, nearest first, up to 2 km (`MAX_SOURCE_SHIFT_M`), to the first channel-normal cross-section whose full `width` lies in active cells (`full_width_source_cells`), and splits the discharge evenly over those cells. Sources are named `src{crossing}_{k}`. Without a full cross-section within 2 km it takes the one with the most active cells and logs a warning. The callers pass their river network. `read_boundary_forcing` (rule forcing figures), the `max_discharge` scaling and `analysis/domain_figures.py` sum the sources per crossing again. `snap_points_to_centerline_cells` also returns the reach of the snapped cell. Four new tests; the placement tests check the split. `pytest -q tests/unit`: 524 passed (env `gcfm_upgrade`); ruff count unchanged.
- **Why:** Rhine-Meuse (1248635) round 1 failed the stability check (5.80 m hourly swing). The Rhine inflow (17,417 m³/s at the RP 1000 calibration discharge) went into one cell with the domain edge on two sides. That cell held 43–66 m of water over a −6 m bed for the whole run, and the level fell 26 m over the next 14 km. Advection off did not change it (66 m); the discharge spread over the channel did (16.8 m after 12 h).
- **Results** (Rhine-Meuse 1248635, rule 11 round 1, SFINCS v2.5.0, measured on `upgrade-sfincs-hydromt`): the Rhine's discharge goes into 6 cells 200 m inside the domain; the Meuse and the third inflow into 3 cells each, unshifted. The inflow level falls from 43.3 to 17.9 m (2 km: 37.5 to 17.7 m; 10 km: 20.9 to 17.0 m); from 14 km on the levels agree within 0.1 m. Largest hourly swing on the centreline 5.80 to 0.44 m, cells above 1 m 300 to 0. Mean time step 2.04 to 3.25 s. Every basin with a river inflow reruns from rule 11; no basin has been rerun on this branch.

# 2026-12-08: GVF friction distance along the model grid's cell path (- JS)

- **Code:** rule 11's GVF solves (`forward_level_m` at the design discharge, `mean_level_m` at the mean discharge, and the inversion of `bed_method: manning_sea_inversion`) integrate friction along the 4-connected path of 100 m cells each reach line crosses (`src.gvf_target.grid_path_chainage`), the path the burned channel takes in SFINCS, instead of along the reach line. New `chainage` argument of `src.gvf_solver.forward_network`, new `grid_def` argument of `src.river_bed.estimate_river_bed(_from_files)`; rule 11, `analysis/_basin_inputs.round0` and `analysis/check_river_bed.py` pass the grid. The bed is unchanged under `bed_method: manning`. Two new tests.
- **Why:** on the Ebro the cell path is 74.6 km against 58.7 km of reach line (×1.27). The GVF along the line underestimated SFINCS's friction distance, so SFINCS's steady levels sat above the intended surface upstream.
- **Results** (Ebro 2433835, compound_100_0SLR, SFINCS v2.5.0; rerun from rule 11 against today's SWOT-width build): SFINCS's steady mean-flow level minus `mean_level_m` on the main path, median per 10-km band from the mouth, from −0.001/0.006/0.019/0.037/0.062/0.149 m to −0.002/0.002/0.011/0.015/−0.003/0.006 m (max 0.26 to 0.18 m). `mean_level_m` rises by up to 0.16 m and `forward_level_m` by up to 0.29 m upstream. Bed, calibrated crests, spin-up end (< 0.1 mm), event peak levels (max 0.3 mm) and flood metrics unchanged; run report unchanged apart from the spin-up swing (0.027 to 0.028 m). At the design discharge (separate steady SFINCS run, 971.8 m³/s, calm sea) SFINCS still sits 4–20 cm above the grid-path GVF (median per band; 5–46 cm along the line): SFINCS's subgrid sections there match the GVF rectangle (conveyance ratio 0.92–1.08), and with advection off the gap is within 1.5 cm over the lower 30 km, so the rest is SFINCS's advection term, which the GVF lacks.

# 2026-12-08: channel width from SWOT's median observed width (- JS)

- **Config:** new `river_processing.width_qa.width_source`, set to `swot_p50`; `sword` restores the SWORD width. With `swot_p50`, `width` becomes SWORD v17c's `width_obs_p50` wherever it is positive and the reach has no manual width (`config/sword_width_corrections.csv` still wins); other reaches keep the SWORD width. SWORD's width (MERIT Hydro, static) was up to 3.5 times narrower than SWOT's median on the Ebro, which forced deep channels and high calibrated crests.
- **Code:** `src.river_network.apply_swot_median_width`, called from `normalize_channel_widths` after the width/max_width swap check (otherwise SWOT widths above `max_width` would be swapped back), so rules 07d, 08 and 19a read the same width. Rule 05's sea-fill river barrier (`src.landuse._river_barrier_mask`) uses it too. Replaced reaches carry `width_source = swot_width_obs_p50`. Five new tests.
- **Results** (Ebro 2433835, compound_100_0SLR, SFINCS v2.5.0; rebuilt from rule 05 against the 2026-12-04 build): widths 137.5 to 485.5 m (reach 041), 231 to 405.6 m (033), 228 to 388.7 m (013), 313 to 390.5 m (021), 135 to 232.7 m (051), 150 to 193.5 m (071); 016 and 064 have no SWOT median and keep 348 and 251 m (016 then takes 388.7 m from the mouth-width rule). Rule 11's round-1 channel depth falls from a median 5.69 to 3.74 m (752 centreline cells; reach 041 5.48 to 2.54 m) and the calibrated crests from a median 4.85 to 3.26 m (upstream end 14.87 to 10.26 m). In the event the channel peaks fall by more than 1 m along most of the river, and the lower crests let more water onto the delta plain: flooded area 129.9 to 205.5 km² (flood extent 32.5 to 51.3 %), mean depth 1.84 to 1.17 m, maximum depth 14.92 to 9.67 m, volume 0.239 to 0.241 km³, urban area exposed 4.81 to 3.30 km². Run report: FAIL 2 to FAIL 0, NEAR 1 (upstream distance for the extreme GVF event 5.88 km against 5 km; event 4.91 to 9.26 km). Of this, the wider barrier in rule 05 alone turns 4,681 10 m pixels at the mouth from sea into inland water (31 cells on the 100 m grid) and adds 0.31 km² of flooded area.

# 2026-12-04: SFINCS v2.5.0 (- JS)

> **⚠ KIARA, PLEASE REVIEW:** adapted runs move to SFINCS v2.5.0 as well, and no adaptation run was made. Levee and barrier weirs act differently because advection stays on next to them (below). Weir segments that overlap on one face no longer add up their lengths (TODO B62, closed). Every run gets its own copy of `sfincs.drn` (`src.sfincs_run.write_sfincs_inp`), because v2.5.0 writes `sfincs.toml.drn` next to the file it reads. Pump and valve discharge (`drainage_discharge`) counts positive from intake to outfall.

- **Solver:** the pipeline runs SFINCS v2.5.0 ("Hautacam" release, 2026.02) instead of v2.3.0. v2.5.0 builds its advection mask before it reads the weirs, so faces next to a weir keep advection; v2.3.0 switched it off there (Ebro: 11,656 faces, among them 952 of the 1,484 faces from a river cell to its neighbour). Accepted, with advection = 1 as before. With advection off, or without weirs, v2.5.0 reproduces v2.3.0 to the millimetre (Ebro event, same inputs).
- **Results** (Ebro 2433835, compound_100_0SLR; full build from scratch on v2.5.0 against the v2.3.0 build, same code and hydromt-sfincs 2.0.0): rule 11's steady calibration levels rise by a median 1.03 m (all 752 river cells, up to 3.14 m), and the calibrated crests with them (751 cells, median +1.02 m, up to +3.14 m). In the event, the peak water level rises at 62 of 72 observation points (median +0.88 m; inflow 12.42 to 15.28 m). The higher crests keep more of the flood in the channel: flooded area 195.0 to 129.9 km² (flood extent 48.8 to 32.5 %), mean depth 1.09 to 1.84 m, maximum depth 12.21 to 14.92 m, volume 0.212 to 0.239 km³, urban area exposed 4.42 to 4.81 km². Every run-report check passes or fails as before; the level swings fall (event 0.006 to 0.002 m, spin-up 0.032 to 0.022 m). The event's SFINCS run time is unchanged (427 and 425 s).
- **Reruns on a new binary (B64):** rules 11, 13a, 15 and adapt_run_event_pre take the binary's build revision (its `$Rev:` strings, `src.io.sfincs_build_revision`) as a param. A binary of another release reruns them from rule 11 on; the same binary at another path does not. Dry runs therefore need the real binary (README, `docs/install.md`, `config/site.example.yml`). The first run after this change reruns every basin from rule 11, since the param is new.
- **Drainage file (B65):** `write_sfincs_inp` copies `sfincs.drn` into each run folder instead of pointing at the skeleton's.
- **Output readers (B66):** v2.5.0 writes the fill value (read as NaN) where a cell or observation point is dry. `src.sfincs_run.observation_levels` puts completely dry observation points at their bed level `point_zb`, the level v2.3.0 wrote; the water-level plots of rules 13b and 15 and `analysis/peak_lag.py`, `lag_plateau.py` and `dike_drainage.py` use it. `analysis/_valve_models.py` drops `storeqdrain`, since v2.5.0 always writes `drainage_discharge`. The readers of `msk` (`> 0`) and `vmax` (Froude check) need no change.
- **TODO:** B62, B64, B65 and B66 done; B61 now asks for the valve variants on v2.5.0; new X65 (`docs/river_depth_gvf.md` still explains advection off).

# 2026-12-04: hydromt-sfincs 2.0.0 and hydromt 1.4.1 (- JS)

> **⚠ KIARA, PLEASE REVIEW:** the adaptation path was checked against the new releases' source code and on the Ebro skeleton, not rerun (see "Adaptation" below). One fix: water retention read the crest of nearby levees in a form 2.0.0 no longer produces (`apply_water_retention`, new `_mean_vertex_crest` in `src/adaptation_method_pre.py`).

- **Environment:** `environment.yml` pins `hydromt=1.4` (was 1.3), lists `ipython=9.19` (hydromt-sfincs 2.0.0 imports IPython when loaded without declaring it) and pins pip `hydromt-sfincs==2.0.0` (was 2.0.0rc2). The lock adds hydromt 1.4.1, ipython 9.19.1 with nine small dependencies, rio-vrt 0.3.1 (a hydromt 1.4 dependency) and newer ca-certificates and certifi; every other package is unchanged. CI installs the same three.
- **Code, same behaviour:** the release renames `initial_conditions.create(ini=)` to `zsini=` (rules 11, 12a, `analysis/_valve_models.py`) and the grid layer `ini` to `zs` (12a), and moves `write_geoms` from `utils` to `writers` (`sfincs_run.write_weir_file`) and `downscale_floodmap` to `hydromt_sfincs.workflows` (`postprocessing.py`, `analysis/dike_drainage.py`, the postprocessing smoke test).
- **`hydromt_sfincs_patch.py`:** pinned to 2.0.0 and hydromt 1.4.1; unpinned, both workarounds switch off. 2.0.0 allocates the subgrid write buffers as float32 itself, so `patch_subgrid_write` only zlib-compresses the table now (its float32 numpy stand-in and test are gone). Rule 12a rerun with it: `sfincs_subgrid.nc` byte-identical, the other skeleton files identical in content. The gap-fill patch is unchanged: hydromt 1.4.1 still fills with griddata.
- **Parity** (Ebro 2433835, compound_100_0SLR, SFINCS v2.3.0; all 24 build jobs from scratch in the rc2 environment and in the new one, same code apart from the renames): SFINCS output of calibration round 1, spin-up and event identical in every variable except `total_runtime`; flood metrics, run report, every gpkg layer and the PNG figures identical; the PDFs differ only in their creation date. Run time 995 s and 1,004 s (both at once, 6 cores each).
- **Adaptation** (rules 12c, 17a, 17b, 17c; checked against the hydromt-sfincs 2.0.0 and hydromt 1.4.1 sources and on the Ebro skeleton, no adaptation run): 2.0.0 reads `sfincs.weir` into 2D lines with the crests in an `elevation` column, and `weirs.create` stores its crests there too; rc2 kept them as the lines' Z. `apply_water_retention` took the crest of the weirs within 500 m of its zone from Z and stopped with an IndexError on 2.0.0; `_mean_vertex_crest` reads Z or the column (Ebro skeleton, 427 weir lines: 0.187869 m in both versions; tested for both forms). Checked and unchanged: the levee crests and weir merge (`_levee_crests`, `merge_weir_preserve_unmatched`), `weirs.create` with a constant crest or one sampled from `dep_subgrid.tif` (20 Ebro lines: identical crests), the drainage-structure file (same reader and writer), the subgrid rebuild (same arguments and defaults), 17c's maximum coastal water level (boundary points now numbered from 0, matched to their series by position) and 17b's writes, which still land in the adapted folder after `root.set`.
- **What the release writes differently:** `sfincs.inp` loses `baro`, `btfilter`, `nuvisc`, `zsini`, `pavbnd`, `rhoa`, `rhow`, `dtwnd` and the wind-drag table (`cdnrb`, `cdwnd`, `cdval`), and gains `crsgeo`, `qinf`, `rotation`, `storetzsmax`, `timestep_analysis`, `sfincs_version = 2.5.0` and, in calibration runs, `dtrstout`. All equal SFINCS v2.3.0's defaults (`sfincs_input.f90`) except the wind drag: SFINCS's own table ends at 0.0015 at 50 m/s where rc2 wrote 0.0025, which matters only with wind forcing (no run has any). The skeleton's `dtmapout` is 3600 instead of 0; the skeleton itself is not run. The roughness file is `sfincs.man` (same bytes as `sfincs.manning`) and the skeleton's `gis/ini.tif` is `gis/zs.tif` (same data). Weir crests stay rounded to 1 cm (`write_weir_file`), although the release writes them to the millimetre. Maps drawn with `plot_basemap` (rule 17a, `analysis/water_level_animation.py`) carry the release's fixed credit "© Powered by HydroMT-SFINCS | Deltares".
- **Not from the upgrade:** the column order of `diagnostics/river_crossings.gpkg` and the float32 last bit of `geoid_offset.tif` differ between any two runs (two runs in the rc2 environment differ the same way); accepted.
- **TODO:** B67 done.

# 2026-12-03: discharge points named src<index> for SFINCS v2.5.0 (- JS)

- `src.sfincs_run.place_discharge_points` names each discharge point `src<crossing index>` (`"src4"`) instead of leaving hydromt-sfincs's default `"Point 001"`. **Why:** the SFINCS v2.5.0 release splits every `sfincs.src` line on whitespace and stops on a quoted name with a space ("src file line 1 has 4 tokens -- expected 2 (x y) or 3 (x y name)", exit code 1, empty map and his files; Ebro spin-up and event tried). Fixed on SFINCS main after the release (commit 32b9c13, #401); hydromt-sfincs 2.0.0 keeps the old default names.
- Names only: coordinates and discharge series unchanged (hydromt-sfincs 2.0.0rc2 writes `288550.0 4533650.0 "src4"`). Ebro (2433835) spin-up and compound_100_0SLR event rerun on SFINCS v2.3.0 with the point renamed (`"Point_001"`): output identical to the original (max |Δ| 0.0 m in zsmax, vmax, final zs and all 72 station series); SFINCS v2.5.0 reads the renamed file and runs to the end. Rules 11, 13a and 14 write the new names when they next run; Snakemake does not rerun them for this change, and `sfincs.src` files written before keep `"Point 001"`, which v2.5.0 rejects.

# 2026-12-03: forcing figure shows each inflow and the protection levels (- JS)

- `20_forcing_timeseries` (`src.plots.plot_run_forcing`): panel (b) draws every discharge boundary point as its own line (river orange, numbered by peak, told apart by line style from `figure_style.SERIES_LINESTYLES`; beyond six, thin grey) instead of a min-max band and mean. A band over inflows of very different size (Chao Phraya: 8,673 vs 555 m3/s at RP100) showed neither inflow. Panel (a) keeps the band over the water-level points.
- Scenario and adapt-pre figures (rule 14) add grey dashed protection levels: the coastal weir crest (`coastal_protection_crest_m`, GOCO06s) in (a) and each inflow's discharge at the FLOPROS river protection RP in (b). Chao Phraya: crest 3.17 m, 7,222 and 970 m3/s at 18.6 yr. Calibration and spin-up figures get the per-inflow lines but no protection levels (their scripts unchanged, so no rerun by the code trigger). Figure and caption only; no model input changes.

# 2026-12-02: end-of-run report per basin (- JS)

- New rules `upstream_boundary_check` and `run_report` (`workflow/rules/20_run_report.smk`, `src/run_report.py`, `scripts/20_run_report.py`), inputs of `build` and `all`; the Snakefile's `onsuccess` prints each targeted basin's `<results_dir>/{basin_id}/run_report/run_report.txt` (table in `run_report.csv`). Checks, each against its existing config limit with PASS / NEAR (within `run_report.near_fraction` = 0.8 of it) / FAIL / INFO: bifurcation split and round-1 steady test (rule 11), spin-up swing, steady and length (13a), event swing (15), forcing smoothness of every run, flood extent and volume consistency (compound >= its counterparts, more SLR >= less), the upstream-boundary distance, and the distinct warnings in the basin's logs (`run_report.log_ignore` drops library noise). The report never fails a run. **Why:** the hard stops (swing, split) leave a finished run always "stable" and hide how close it came (Chao Phraya 3279946 split 44306300275: error 0.048 against 0.05, now NEAR); the upstream-boundary check ran only in `analysis_suite`.
- Upstream boundary now runs by default (~5-11 s per basin on the Ebro): `analysis/upstream_boundary.py --report-csv` with `boundary_check()` (GVF at SWL_ext, GVF at each target's storm tide, SFINCS event for targets with the river at Mean); `gvf_rise` generalises `gvf_profiles` to several events. Suite outputs unchanged: `basin()` summary and profiles identical before/after for 2433835 and 3279946. Ebro (2433835) fails it: margin 4.43 km (SFINCS, coast_100_0SLR) and 4.91 km (GVF event) against 5 km; at SWL_ext the sea reaches past the forcing point.
- `src.log.setup_logging` prefixes warning lines with `WARNING: ` so the report can find them; log text only, no rule reruns. Logs written before show only the verbose-format warnings (rules 12a, 14).
- `config/config.yml`: new `run_report` block. Build DAG 22 → 24 jobs (preprocess unchanged, 15).

# 2026-12-02: rule 11 keeps the round's map when the bifurcation check fails (- JS)

- `11_depth_estimation_modelled.py` `_bifurcation_check`: a failed check now stops through `src.sfincs_run.stop_failed_run`, like the swing check. The round's map is kept as `sfincs_map.unstable.nc`. **Why (TODO B56):** the check raised directly, so Snakemake deleted the declared `round1/sfincs_map.nc` with the failed job; the Chao Phraya (3279946) run of 2026-12-02 lost its 70 min map that way. Error text unchanged, plus the path of the kept map.

# 2026-12-02: side-arm surface tie and side-arm depth cap tried and dropped (- JS)

- No code change remains; rules 10 and 11 compute as in the Chao Phraya (3279946) run of 03:42, now with the width correction at Khlong Bang Luang and the width smoothing below. Tried, each on Chao Phraya with SFINCS (rule 11 round 1, alpha 0.5, advection 1, swing check off):
  - Rule 10 fitting the largest-Q paths and the side arms alone, each arm tilted linearly so its ends meet the main levels (TODO B52: 44306300565, FathomDEM 16.2-16.3 m against 15.13 m at its split, pools with the split into a plateau; node 68 slope 2e-5, bed -0.4 m). Round 0: node 68 bed +5.59 m; upper Tha Chin 1-1.9 m below its FathomDEM levels; two whole-graph fits stopped at the sweep limit.
  - Rule 11 holding every side arm's depth at its split node's depth (44306300565: 30 m wide, 26 m deep at 328 m3/s, bed 15 m below the split). First with each arm's share cut to its Manning capacity at that depth: SFINCS / routed share 44306300025 0.33/0.06, 44306300565 0.44/0.04, 44306300425 0.05/0.17. Then with the width split: 0.34/0.10, 0.45/0.09, 0.13/0.22; 44306300365 0.22/0.29 in both (03:42 run: errors at most 0.05).
  - Both SFINCS runs choke along 44306300195: -7.5 and -8.0 m over the reach (fitted -1.0 m), hourly swings up to 2.7 and 1.65 m; the network upstream stands 13-15 m above the fitted surface (03:42 run ~7 m), the 30 m arms' walled corridors fill above their banks and take the large shares; downstream of 205 ~3 m above the fitted surface. 7993 and 4727 of 11897 centreline cells still rose more than 5 cm over the last 12 h (03:42 run: 24).
- Round 0 with the code as now (in memory, rule-10 surface of the 03:42 run, current network): main channel 44306300135-265 3284 m3/s (03:42 run 2695), bed at 195 -8.0 m (-5.7), 165-185 -10.7 to -14.2 m (-7.8 to -10.8); side arms 44306300565 328 m3/s (658), bed -8.7 m (-3.3), max depth 26.3 m; 44306300025 389 (649); 44306300385 1058 (1802), max depth 37.9 m (60.2); nodes deeper than 30 m 16 → 7; forward check median 0.408 → 0.342 m, p95 1.025 → 0.881 m. The main-channel discharge and bed shift come from the width corrections at 565, 025 and 135, since dropped (entry below).

# 2026-12-02: river width smoothed along the largest-Q path at junctions (- JS)

- `src.river_bed.node_widths`: the running median and mean of the node widths cross a bifurcation or confluence only along the largest-Q path (`src.gvf_target.main_path_edges`); before, they ran across every junction, so an arm took the main channel's width over its first 2.5 km and short arms entirely. **Why:** Chao Phraya (3279946) 44306300025 (1.2 km) had node widths of 180 m against its own 30 m, 44306300014 138 against 58.5 m; the entry of 44306300565 narrowed from 194 to its own ~30 m over 5 km, a shallow ramp at the arm entry.
- Effect, rule 11 round 0 on the stored rules 08-10 outputs with the width corrections below (`analysis/_basin_inputs.round0`): Ebro (2433835) unchanged. Chao Phraya: width changed by more than 1 m at 167 of 1896 nodes, bed by more than 0.1 m at 176; node width over own reach width, 5th-95th percentile over reaches, 0.81-1.19 → 0.83-1.08. 44306300025 180 → 52 m, depth 4.5 → 10.4 m; 44306300565 first node 194 → 27 m wide, bed +9.8 → -11.1 m (26 m deep at 328 m3/s), now 15 m below the bifurcation node (+4.0 m). Forward check median 0.343 → 0.342 m; nodes deeper than 30 m 7 → 7. Not rerun.
- Test: smoothing keeps an arm's own width next to the bifurcation.

# 2026-12-02: Chao Phraya width correction at Khlong Bang Luang (- JS)

- `config/sword_width_corrections.csv`, 3279946: 44306300425 (Khlong Bang Luang) 77.5 → 35 m. **Why:** the width split sent 42 % of the Chao Phraya at 44306300265 down Khlong Bang Luang, which joins 44306300405 into 44306300385 (39 m wide): 1802 m3/s there, a bed down to -57.7 m (TODO B51).
- Tried and dropped: also 44306300565 63 → 30 m, 44306300025 54 → 30 m, 44306300135 258 → 300 m. They moved ~590 m3/s from those arms into the main channel (44306300135-265 2695 → 3284 m3/s) and deepened its bed at 165-205 by 2-3 m (195: -5.7 → -8.0 m); both SFINCS runs with them choked along 44306300195 (entry above).
- Effect at 30 m, rule 11 round 0 in memory (current code, rule-10 surface of the 03:42 run) against the 03:42 run: main channel 44306300135-265 unchanged (2695 m3/s, same bed); 44306300385 1802 → 1257 m3/s, max depth 60.2 → 43.7 m; 44306300425 1144 → 599 m3/s, max depth 15.8 → 20.8 m; 44306300275 1550 → 2096 m3/s, max depth 13.6 → 15.3 m; nodes deeper than 30 m 16 → 9; forward check median 0.408 → 0.350 m, p95 1.025 → 0.902 m. 44306300025 max depth 6.5 → 14.1 m (it keeps its own 54 m width, entry above). Rules 02-11 and everything downstream rerun for 3279946; Chao Phraya rules 02-11 rerun 2026-12-02 (alpha 0.5, advection 1, swing check off): round 1 stable (largest hourly swing 0.81 m, 44306300205), steady (no centreline cell rose more than 5 cm over the last 12 h). No choke: SFINCS level drop per main-channel reach 031-275 within 0.25 m of the 03:42 run, levels within 0.5 m of it (44306300195: 0.82 m over the reach, fitted 1.00 m). SFINCS / routed share: 44306300025 0.19/0.16, 44306300565 0.24/0.20, 44306300425 0.27/0.22, 44306300365 0.26/0.29. Rule 11 stops on the bifurcation check at 44306300265: error 0.051 against 0.05. Hence 35 m: routed share of 44306300425 0.22 → ~0.25 (width share 35/140), closer to SFINCS's 0.27; Chao Phraya rules 02-11 rerun at 35 m 2026-12-03 (same settings): rule 11 passes. SFINCS / routed share 44306300025 0.18/0.16, 44306300565 0.23/0.20, 44306300425 0.29/0.25, 44306300365 0.26/0.29 (errors at most 0.04); largest hourly swing 0.76 m (44306300205); no centreline cell rising more than 5 cm over the last 12 h. Main-channel SFINCS levels 031-265 within 0.15 m of the 03:42 run. Against the 03:42 run: 44306300385 1802 → 1332 m3/s, max depth 60.2 → 46.0 m (lowest bed -57.7 → -43.6 m); nodes deeper than 30 m 16 → 11; forward check median 0.408 → 0.351 m, p95 1.025 → 0.906 m. Chao Phraya build rerun 2026-12-03 for river_100_0SLR and compound_100_0SLR (alpha 0.5, swing check on): spin-up steady after 96 h (swing 0.10 m); event swings 0.90 m (river) and 0.89 m (compound), limit 1 m; flooded 971 km2 / 3.23 km3 (river) and 1071 km2 / 3.39 km3 (compound). Run report: FAIL on the river event's sea-level forcing step (TODO B59) and the stress-case upstream boundary of the Tha Chin (TODO B60); coast_100_0SLR not rerun.

# 2026-12-02: surface-options profile figure layout (- JS)

- `analysis/surface_options.py` `plot_profile`: draws the bank-top triangles only when a bank-top point lies above the axis. With none, the empty unclipped marker line sat at the figure origin, constrained layout gave up and panel (a) was squashed (Chao Phraya, 3279946). Redrawn for 2433835 and 3279946 from the saved data; Ebro unchanged in content. Test: the panels keep their height without such points (fails before the change).
- Bed spikes in the Chao Phraya long profile traced: bifurcation nodes (fixed, see the next entry) and reach 44306300385, 50-60 m deep (TODO B51).

# 2026-12-02: river bed at bifurcations and confluences (- JS)

- `src.river_bed`: a node shared by reaches takes the discharge of the largest-Q one (`src.gvf_target.node_discharge`), as it takes that path's slope; before, it took the discharge of the reach it is stored under. At branch nodes (three or more reaches meet) the bed is the mean of the beds of the next node up- and downstream along the largest-Q path (`junction_depth`; `src.gvf_target.main_path_neighbours`, `branch_nodes`). **Why:** the branch node mixed reaches: Chao Phraya (3279946) node 42 at the split of 44306300125 into 44306300135 and 44306300565 took the side arm's 658 m3/s with the main channel's slope (1.5e-4) and width (245 m): depth 3.1 m, bed +12.1 m against +0.2 and +8.4 m beside it. The discharge change alone turned three other branch nodes into holes 1-2.5 m below the main channel beside them (slope and width still mixed with the narrower arms), hence the interpolation.
- Effect, rule 11 round 0 re-run on the stored rules 08-10 outputs (`analysis/_basin_inputs.round0`): Ebro (2433835) unchanged (no branch node). Chao Phraya: 8 branch nodes; 7 lay outside the beds of their two neighbours, by up to 6.55 m, now none (node 853 -1.83 → -8.42 m, 792 -3.24 → -7.24 m, 42 +12.09 → +4.28 m, 1077 -11.28 → -9.50 m); other nodes within 0.033 m. Forward check (steady 1D level on the bed minus the surface) median 0.408 → 0.356 m. Rule 11 and everything downstream rerun for every basin (code trigger); not yet rerun. Node 42's upstream neighbour stays a hole (+0.2 m): TODO B52.
- Tests: the branch node takes the largest discharge; its bed lies between its main-path neighbours, other nodes unchanged. `docs/methods.md` (river bed, *Branch nodes*).


# 2026-12-01: synthetic check-valve test on a slope and a bathtub delta (- JS)

- `analysis/valve_test_case.py`, `_valve_models.py`, `_valve_figures.py`, `config/valve_test_case.yml` (new, with tests): 70 SFINCS runs (plus one confined run for the dike crests) on two idealised deltas with a river, one falling to the coast, one with its low ground inland (floor +0.5 m). **Why:** the Ebro showed a minor valve effect on drainage after the event, and its terrain is peculiar. No pipeline change.
- `analysis/dike_drainage.py`: the valve-file writer is now `write_valve_file`, shared with the test case; behaviour unchanged.
- Check: in a closed tank SFINCS follows the analytic level within 0.1 mm; reversed valves let nothing in. No run has water on protected land before the event, except no dikes at floors 0 and -0.5 m (15.5 and 41.8 Mm³, tidal).
- Water deeper than 5 cm on protected land, million m³, peak / day 3 / day 14 after the forcing peak:
  - slope: river all dikes 109.4 / 61.1 / 58.7, valves 79.0 / 5.0 / 0, no dikes 85.4 / 8.0 / 0; coastal 32.7 / 32.6 / 32.6, 32.5 / 0 / 0, 78.0 / 0 / 0; compound 131.7 / 61.1 / 58.7, 114.0 / 5.0 / 0, 136.3 / 8.0 / 0.
  - bathtub: river 124.7 / 124.3 / 124.7, 108.7 / 28.7 / 0, 150.1 / 42.0 / 0; coastal 32.5 / 32.3 / 32.3, 32.4 / 4.6 / 0, 109.3 / 5.6 / 0; compound 182.2 / 139.6 / 138.1, 156.1 / 29.8 / 0, 209.0 / 42.2 / 0. With valves a film below 5 cm is left, 1.1 to 1.7 Mm³ on the bathtub and 0.2 to 0.7 on the slope.
- Water left by all dikes equals the volume below the gravity floor (lowest crest on the way out) on day 14 within 0.01 Mm³ in all 19 runs with all dikes and no valves.
- Where valves leave water (day 14, river event): floor -0.5 m 6.9 Mm³ (3.9 below the gravity floor), low ground away from the river 37.6 (36.0) on the bathtub and 2.6 (2.4) on the slope; floors 0, +0.5, +1.0 m, both ditch and tide variants 0 to 0.4.
- Capacity (river event, day 7 / 14): bathtub c = 100 on every face 2.8 / 0, c = 10 3.0 / 0, c = 1 30.2 / 2.0, one sluice (c = 10) per 2 km 61.6 / 24.5; slope c = 1 0 / 0, sluices 8.1 / 0.
- Ebro river event (extended run, valves c = 100), why the valves pass 356 Mm³ while 17 Mm³ stands on protected land: throughput, not drainage of stored water. All valves stand on land cells fully enclosed by weirs; storage of all pixels in those polders peaks at 17.0 Mm³, and while the land drains (hours 130-160) the storage drop equals the valve volume (1.75 Mm³). 98 % of the valve volume passes while river and land level are above the crest, 96 % west of x = 296 km; inflow over the weirs follows as 367 Mm³ from the balance (417 Mm³ from a weir formula on hourly levels), and 77 % of the valve volume leaves a 100 m cell that takes in weir inflow in the same hour.
- `fig1_setup` shows the coastal dike (profile end-on and plan view); the `fig3` maps show a strip of sea and the dikes of each column.

# 2026-12-01: dike drainage figure 2 in absolute terms on all protected land (- JS)

- `analysis/dike_drainage.py recession`: `fig2_recession` plots flooded area (km²) and water volume (million m³) on all protected land, y axis shared along a row, instead of the share of each run's own peak on the comparable land. Caption rewritten. `dike_drainage_recession.csv` and the report are unchanged.
- **Why:** the shares hid that the runs peak at very different sizes, and the mask removed the land that is wet without dikes from the start, which is where the diked runs keep their water. Ebro river event, share of the added volume left at the run end: all dikes + check valves 5 % masked, 65 % on all protected land; no dikes 12 % and 9 %. The statement of 2026-11-23 that diked runs with valves drain as fast as or faster than no dikes holds on the comparable land only, and there because the runs flood different land: in the river event 19.3 of the 33.5 km² flooded with dikes is higher ground (mean bed 1.05 m) that stays dry without dikes and drains within about 40 h, while 34.6 km² of low ground (0.05 m) floods only without dikes. On the 13.7 km² of comparable land that both flood, valves and no dikes hold the same water from hour 140 on (2.5 / 2.3 million m³ at hour 140, 0.53 / 0.60 at hour 290), so valves are not faster there. In the compound event the same-land comparison (50.6 km²) gives 4.2 / 7.7 million m³ at hour 140, starting from 14.6 / 18.6 at hour 100.
- **Ebro, flooded protected land at the run end** (all dikes / all dikes + check valves / no dikes): river 43 / 39 / 166 km², coastal 1.2 / 1.1 / 166 km², compound 83 / 75 / 168 km².

# 2026-12-01: MDT converted to the model datum (- JS)

> **⚠ KIARA, PLEASE REVIEW:** the sea and every storm-tide level sit lower in the model datum (Ebro -0.32 m, Chao Phraya -0.21 m), so adaptation elevations given in metres above datum mean something else relative to the sea: `offshore_barrier` with a `fixed` elevation (0.4 m) and the `min_elevation: 0` floor in `config/adaptation_strategies.yml`. Levels resolved from `max_coastal_water_level` follow the sea by themselves. No adaptation code or config changed.

- The MDT (CNES-CLS22) and the DEM did not share their conventions: the MDT stands on the TOPEX/Poseidon level surface in the mean-tide system, the DEM after rule 06's geoid offset on EGM2008's level surface in the zero-tide system. `src/vertical_datum.py` (new) computes the height between them, -0.294 - 0.1985 P2(sin lat) m, from published constants and the ellipsoid in the MDT file; `src.surge.load_mdt` adds it, so GEBCO (rule 06) and COAST-RP (rule 07d) both get it. `load_mdt` now fails if the file names no ellipsoid.
- The geoid is unchanged (EGM2008 to GOCO06s, degree 300). Its offset is tide-free EGM2008 minus zero-tide GOCO06s (fitted P2 amplitude 0.061 m, tide step 0.060 m), so it already takes the DEM to zero tide and the factor 1 + k on the permanent tide does not apply.
- Check against an independent mean sea surface (DTU21, open ocean more than 200 km offshore, below 60 degrees, EGM2008 to degree 720): released MDT minus sea level in the model datum = 0.2925 + 0.206 P2 m, predicted 0.294 + 0.1985 P2 m. In the DEM's original EGM2008 frame 0.2938 + 0.268 P2 m, predicted 0.294 + 0.258 P2 m. Left after the conversion, median: open ocean -0.001 m, western Mediterranean -0.010 m, Ebro coast -0.02 m, Gulf of Thailand -0.02 m, southern North Sea +0.02 m. The hybrid MDT's CMEMS2020 values in the Mediterranean therefore share the convention; the Black Sea (-0.02 m, sd 0.24 m) is too noisy to tell. No tide gauges were used.
- FathomDEM's reference, read from the documents and measured: tiles are tagged EGM2008 (v2.0); it is built on Copernicus GLO-30, whose handbook names NGA's EGM2008 undulations on WGS84 (the grid with the -0.410 m zero-degree term), and is identical to GLO-30 on flattened water in the tiles compared. DEM plus the published EGM2008 grid (PROJ) minus ICESat-2 ATL08 ground (segments without canopy, flat, January-March 2020), median over sites: 14 deserts FathomDEM +0.09 m, GLO-30 +0.02 m (mode +0.05 m both); 10 deltas FathomDEM +0.24 m (-0.05 to +0.82 m; Ebro +0.09 m from 52 points, Chao Phraya +0.30 m), GLO-30 +0.12 m. A DEM without the zero-degree term would show -0.41 m. So the conversion applies to FathomDEM as to DeltaDTM; FathomDEM's delta surface itself stands higher than DeltaDTM's (-0.04 m in the other project's check, other sites).
- Effect on the stored stations: calm sea level Ebro (2433835) -0.050 → -0.372 m, Chao Phraya (3279946) 1.199 → 0.988 m. Storm-tide levels and the coastal protection crest (Ebro 0.396 → 0.074 m, Chao Phraya 3.382 → 3.171 m) and the GEBCO bed near the coast move by the same amount; land does not. Fewer river nodes are raised to the sea: Ebro 85 of 130 raw levels lay below it, now none; Chao Phraya 365 → 348 of 1999. All three sea mouths stay mouths.
- Rules 06 and 07d rerun (code trigger), and everything downstream, for every basin; with `--rerun-triggers mtime` they have to be forced (`-R get_elevation get_boundary_forcings`). Calibrated beds and crests of earlier runs do not match the new sea level.
- `docs/methods.md` (Datums) describes the conversion. `config/data_catalogue.yml`: descriptions of `mdt_cnes_cls22`, `goco06s` and `egm2008_geoid` state the conventions and the conversion (no path or name changed; `docs/data.md` unchanged).
- **Rerun** (build and analysis suite, `coast`/`river`/`compound_100_0SLR`, alpha 0.5, advection 1):
  - Ebro (2433835): all runs stable (event swings ≤ 0.006 m; spin-up 0.03 m). Against the 2026-11-30 runs (also advection 1), flooded area / volume: coastal 16.4 → 17.1 km² / 86.2 → 81.7 Mm³, compound 199.1 → 195.0 km² / 218.5 → 212.1 Mm³, river 128.5 → 132.8 km² / 188.8 → 187.6 Mm³. No attribution to the MDT alone was made. 1D Froude number at the river event's peak p95 0.26, max 0.27 (bankfull max 0.24); SFINCS river event above 0.3 in 0.2 % of wet cells. Upstream boundary: margins 4.4 km (SFINCS event) and 4.9 km (GVF event), below the 5 km rule; GVF extreme level (rise 1.61 m at the mouth) still 0.09 m at the forcing point, no margin. River surface slope on the 1e-5 floor over the last 14 km.
  - Chao Phraya (3279946): rule 11 round 1 stops as unstable, no new events. Centreline 1.08 m in 1 of 11897 cells, but 31 wet cells anywhere on the grid swing above 1 m, up to 3.7 m: at reach 44306300205 (17 cells) and at two places in rows 1971-1996 about 32-35 km from it. At reach 44306300205 they swing in most hours until the run ends. No run of this setup with advection off was made.
  - The 2026-11-30 run also failed at Chao Phraya rule 11, before the MDT conversion (its error text is not kept); the 2026-11-27 run with advection off, alpha 0.5, passed.
  - Chao Phraya rerun with the swing check off (`--config sfincs="{'alpha_reversal_max_m': 1.0e9}"`, `--rerun-triggers mtime`), stopped by hand after the coastal event: round 1 calibrated through its 1.08 m swing; spin-up steady after 96 h, largest river-network swing 0.14 m; `coast_100_0SLR` largest swing 0.11 m. Compound and river events, analysis suite and surface options not run; the old compound and river event outputs (alpha 0.25, before this calibration) are still on disk. `stability.csv` of these runs says `unstable = False` because of the raised threshold.

# 2026-11-30: schematic of the coast-only event length (- JS)

- `analysis/coast_event_length.py` (new, with tests): schematic of how rule 14 sets the length of a coast-only run (threshold window, 60 h minimum, ramp, surge travel), drawn with the pipeline's own functions on a synthetic surge. No model change.

# 2026-11-30: SFINCS advection on (- JS)

- `config/config.yml` `sfincs.advection` 0 → 1 for every basin, to rerun the Ebro (2433835) and Chao Phraya (3279946) with the momentum advection term. Rules 11 and 12a and everything after them rerun for every basin; results not yet rerun. `docs/river_depth_gvf.md` still describes advection off.

# 2026-11-26: distance-weighted network smoothing and velocity-head term in the river depth (- JS)

- `workflow/src/gvf_target.py` `smooth_on_network`: diffusion with the network Laplacian weighted by edge length, stepped implicitly (same step size and step count as before), instead of averaging neighbours by count. The count average inflated the fall per metre on edges shorter than the 500 m node spacing by spacing/length: Ebro (2433835) inflow node slope 1.58e-3, 7.5 × the 2.1e-4 below it (66 m edge), while the raw FathomDEM level is flat (5.00–5.01 m) over the last 3 km. Used by rule 10's surface and slope and by rule 11's width smoothing. Tests: a linear profile on uneven spacing stays linear; a step spreads like a running mean of the window.
- Ebro effect of the smoother alone (rules 10-11 round 0, 123 flowing nodes): inflow slope 2.3e-4, inflow depth 4.55 m (was 2.52 m), bed at the last four nodes lower by 0.24–2.02 m; elsewhere bed median +0.04 m, p95 +0.09 m; surface within 0.007 m; widths up to 6.8 m different; forward GVF minus surface median +0.155 → +0.159 m, p95 +0.786 → +0.798 m.
- `workflow/src/river_bed.py`: `velocity_head_depth` computes the Manning depth at the friction slope S_f = S_surface − d(u²/2g)/dx (steady 1D energy, x downstream) instead of the surface slope, by fixed-point iteration (tolerance 1 mm); the added term is the one the GVF solver keeps in its (1 − Fr²) denominator. The velocity head is smoothed over the slope's smoothing length and differenced along the largest-Q path, as rule 10 takes the slope: node to node, the iteration diverges on short edges (Ebro inflow, 66 m edge: depth 4.5 → 1.5 m). New required key `river_depth_modelling.bed.velocity_head`, `true` in `config/config.yml` (`false`: depth at the surface slope). `RiverBed` and the node table gain `friction_slope`. Tests: term vanishes in uniform flow; raises S_f where depth grows downstream; holds at a 70 m head reach.
- Ebro effect of the velocity head on the corrected surface: S_f/S median 1.02, up to 1.12, highest at 19–35 km where the channel deepens towards the floored lower reach; bed median +0.01 m, p95 +0.19 m, max +0.28 m; inflow depth 4.54 m; the 40 floored nodes unchanged. Both changes together against the stored bed: median +0.08 m, p95 +0.21 m, inflow −2.02 m. Off with the old smoother reproduces the stored bed exactly. No SFINCS runs; Chao Phraya not tested.
- Rule 11's params change (new key) and rule 10's output changes, so Snakemake reruns rules 10 and 11 and everything downstream for every basin. `docs/methods.md` and `docs/river_depth_gvf.md` describe the friction slope.
- Ebro preprocess rerun (rules 01–11, including the pending storm-tide event-length change and a timestamp-only change of `config/sword_width_corrections.csv`); the stored bed equals the new round-0 bed. Calibration sea level unchanged (0.40 m); round 1 steady by 21 h of 53 h, no cell rising. SFINCS round-1 level minus the 1D GVF level (`analysis/gvf_gap.py`, per-reach medians): median 0.332 → 0.332 m, p95 0.545 → 0.495 m; unchanged within 6 mm on six reaches, lower at the two inflow reaches (0.533 → 0.507 m, 0.552 → 0.467 m); SFINCS above the 1D level on every reach, the gap growing upstream from 0.06 m at the mouth. `docs/river_depth_gvf.md` gives the Ebro gap as 0.33 m (was 0.19 m, from an older run). Ebro event runs (build) not rerun.
- Chao Phraya (3279946) preprocess rerun (rules 07c–11, 6 rule jobs) at alpha 0.5 (global value; no per-basin override): round 1 stable (average time step 2.47 s), steady by 164 h (p95; last cell 165 h) of 195 h, no cell rising. SFINCS round-1 level minus the 1D GVF level, per-reach medians over 101 reaches: median 0.31 m (was 0.24 m, from an older run), 5th–95th percentile −0.36 to 0.87 m, SFINCS higher on 75 % of reaches; negative on the lower part of 44308000 (down to −0.47 m) and in mid-river (44306300165–195, down to about −0.3 m), so not a steady upstream growth. Bifurcation shares within 0.04 of the routed ones (44306300275: 0.75 against 0.71). Chao Phraya event runs (build) not rerun.
- Calibrated crest medians (rule 11 round 1, centreline summary) on the current beds: Ebro 3.33 m (min 0.51, max 10.68), Chao Phraya 9.27 m (min 3.39, max 21.67); `docs/river_depth_gvf.md` had 3.73 and 9.58 m from the advection-off run of the older bed.

# 2026-11-26: dike drainage figures for the paper (- JS)

- `analysis/dike_drainage.py`: figures cut to the three the paper uses. Removed the protected-land time series, summary-metric and peak-vs-end figures (old fig1, fig3, fig4) and their code; `dike_drainage_peak_vs_end.csv` stays, the report reads it.
- River-event maps renamed `fig1_river_maps_<delta>` and transposed to 3 rows (max. depth, duration, depth at end) × 5 columns (dike representations), panels laid out in mm to fill the 180 mm width (138 mm tall for the Ebro, was 285 mm with wide gaps).
- Recession figure renamed `fig2_recession` (was fig5), columns ordered river, coastal, compound, and drawn over the whole run (x: time since event start, forcing peak as a dashed line; y: share of the run's own peak) instead of from the forcing peak on.
- fig1 and figS1 read the extended runs (whole run, 168 h after the event end) instead of the event runs; `run --extended` also runs the valve-coefficient variants (c 20 river, c 1000 all three events) so figS1 covers the whole run. Ebro: c 20 and c 100 end the same (river event, water on comparable land 0.61 Mm³ for both after 168 h, against 3.16 Mm³ without valves; on all protected land 11.0 and 10.9 Mm³ against 14.8); c 1000 is unstable in the river and compound events (max. swing 2.0 and 1.8 m), as in the event runs, and is left out; stable in the coastal event.
- figS1: one legend for all panels below them (was in panels a and c, over the data); the coefficient lines named like the other representations.
- `report` reads the extended runs and writes `dike_drainage_report_<delta>.md` beside the figures in `<results_dir>/figures/analysis/dike_drainage/` (was `dike_drainage_report.md` in the basin folder, from the event runs). New in it: comparable land and recession definitions, key results as recession on comparable land (hours to half, share left 168 h after the forcing peak), the valve-coefficient comparison, and recession tables for area and volume on comparable and all protected land.
- Files of the old figure names and the old report deleted from `<results_dir>/figures/analysis/dike_drainage/` and `<results_dir>/2433835/figures/analysis/dike_drainage/`.

# 2026-11-23: surge event length from the protection level (- JS)

> **⚠ KIARA, PLEASE REVIEW:** rule 17b `adapt_build_forcing_pre` reuses `14_build_sfincs.py` and the shared `build_sfincs_params` (new param `protection_fraction`), so adaptation runs with a surge return period get the same longer, asymmetric surge window as the production runs. Please check that the pre/post adaptation comparisons still line up with the baseline runs.

- `config/config.yml` `boundary_forcings.surge.hydrograph`:
  - `window_hr` (60 h) and `window_overrides_hr` are now the minimum half-window.
  - New: `protection_fraction` (0.5) and `max_window_hr` (240 h).
- **Shapes:** rule 07c builds the surge shapes over ±`max_window_hr` instead of ±60 h, and rule 07d carries the whole span into `surge_forcing.nc`.
  - **Why:** the ±60 h window cut the Ebro shapes. Of the GTSM events matched to the 100-year level, 85 % are still above 5 % of their peak 60 h after it (median 101 h to 5 %, 117 h to zero surge). The cut shape fell from 0.22–0.27 of its peak at 54 h to 0 at 60 h.
- **Event length (rule 14, `src.surge.surge_event_window`):** each limb of a surge event runs until the storm-tide envelope falls below `protection_fraction` × the coastal protection level, and never less than 60 h.
  - The envelope is tidal high water plus the surge, above the calm level. It is taken at the station that stays above longest.
  - SLR raises the calm level, not the envelope, so it does not lengthen the event. Counting it would keep Ebro's +0.3 m runs above the 0.22 m threshold for the whole cap.
  - `src.sfincs_run.event_timeline` takes separate before and after windows.
- **Ramp (`src.surge._hydrograph_surge_matrix`):** the hydrograph is cut at its window start. Rule 14 stores `hg_before_hr`; the rule 07d preview uses `hg_window_hr`.
  - From the restart, the boundary ramps from calm to the cut hydrograph's first value. It used to blend into the moving tide plus surge.
  - Ebro 100-year: −0.05 → 0.08 m over 6 h. The largest hourly step is 0.035 m, against 0.042 m in the current `sfincs.bzs`.
  - In a compound run padded for the river, the sea ramps into the tide after the restart, and the surge ramps in over the 6 h before its window start.
- **Effect** (computed from the existing GTSM data and forcing, not yet rerun through the pipeline):

  | basin | protection above calm | 100-year limbs, before / after peak (was 60 / 60 h) | 500-year limbs | run, ramp + window |
  |---|---|---|---|---|
  | Ebro (2433835) | 0.45 m | 69 / 91 h | 74 / 102 h | 126 → 166 h (100-year) |
  | 3279946 | 2.18 m | 64 / 60 h | 68 / 60 h | 126 → 130 h |

  - The Ebro boundary no longer drops sharply to calm at ±60 h.
- **Reruns:** rules 07c and 07d onward for every basin with a surge (rule 11 included, through `surge_forcing.nc`), then all surge scenarios.
- `docs/methods.md` describes the new window. The coast and compound run-end times are dropped from it until the reruns.

# 2026-11-23: Chao Phraya at alpha 0.5; coastal dike with check valves (- JS)

- `config/config.yml`: `sfincs.alpha_overrides` emptied; the 3279946 entry (0.25) dated from before the stability check ignored single dips, so every basin now runs at `sfincs.alpha` 0.5. The Chao Phraya is rebuilt from rule 11; its dike drainage runs restart on the new build. Docs no longer name a basin override.

- `analysis/dike_drainage.py`: fifth dike representation, coastal dike only with check valves (`coastal_dike_only_check_valves_c100`): the valves of the all-dikes valve run on the kept coastal faces (`write_check_valves` takes the weir file), spun up separately with the valves. The experiment is now all or coastal dikes, each with and without valves, plus no dikes; "weirs only" is labelled "all dikes" in the figures. Ebro: 1,765 valves on 1,840 coastal faces, all runs stable (swing ≤ 0.001 m). Against the coastal dike without valves, the peak flooded land drops on the river event from 244.7 to 184.9 km² and the end from 232.9 to 167.6 km²; compound 250.1 → 232.8 km² peak, 231.9 → 189.5 km² end; coastal 183.6 → 182.0 km² peak, 169.5 → 158.7 km² end.
- Fig. 1 plots flooded protected land and water on it in absolute terms instead of the change since the event start: without dikes 154 km² of it is wet before the event (coastal dike only 28 km²), which the change hid (compound event, no dikes: 85 km² added, 239 km² at the peak). Fig. 4's caption says each run is measured against its own start.
- Recession test (`run --extended`, `summary --extended`, `recession`): the five representations rerun with each event continued 168 h, discharge falling from its last value to the mean along the mirrored rising limb (Ebro river: 2,962 → 289 m³/s in 55 h; compound 2,622 → 289 in 50 h) and the sea level blended to calm over 6 h; the summary downscales the hourly maps with a pixel-to-cell lookup built once per run instead of hydromt's per-map reprojection (identical depths and wet masks on 5 test hours of the Ebro compound no-dike run; 1.2 → 0.15 s per map, all hourly maps read at once); recession of the added flooded area and volume on the comparable land per scenario (protected land dry in the first hour of the no-dike run; land wet then lies below the open water level without dikes), tide removed with a 13 h running mean; t75/t50/t25 per run in `extended/dike_drainage_recession.csv`, `fig5_recession`. Reason: the event runs end 0–60 h after the peak with the river still at 80 % of its peak discharge, too early to see whether dikes with valves drain as fast as no dikes. Times count from the forcing peak (river and compound: peak discharge, run hour 79; coastal: peak sea level, run hour 66), the same moment for every representation. Ebro, 15 runs, all stable; on the comparable land (river/compound/coastal), hours from the forcing peak until half the added water volume is gone and share left 168 h after the forcing peak: no dikes 64/52/33 h, 12/7/8 %; all dikes + check valves 38/42/32 h, 5/7/5 %; all dikes 38/43/– h, 27/26/94 %; coastal dike + check valves 64/60/51 h, 14/9/18 %; coastal dike only 104/112/67 h, 20/20/23 % (– not reached). With check valves the diked runs drain as fast as or faster than no dikes and keep the same or less water; without valves 26–27 % stays behind the riverbank dikes. In the coastal event the riverbank dikes keep the comparable land nearly dry (peak 0.04 km², 6,000 m³), so its shares there carry no weight. On all protected land, including the land wet without dikes from the start, the diked runs keep 65–96 % of the added volume after a week against 5–9 % without dikes: that water lies on land that is wet without dikes anyway.
- `summary` keeps the rows and maps of runs already summarised and not rerun since; `--recompute` redoes all.

# 2026-11-22: Chao Phraya arm width 35 m (- JS)

- `config/sword_width_corrections.csv`: 3279946 reach 44306300365 from 42 m to 35 m. Rule 11 round 1 stopped on the bifurcation check at 44306300275: SFINCS sent 0.724 of the flow down 44306200025 against a routed 0.667 (error 0.057, tolerance 0.05). With 35 m the routed share becomes 0.706 / 0.294; SFINCS gives 0.746 (error 0.040, passes). Every 3279946 rule from 02 reruns.
- Rule 12a writes a name for every observation point (`obs<obs_id>`) into `sfincs.obs`. SFINCS 2.3.0 stopped at start-up (forrtl severe 66, internal write overflow) when it had to name more than 999 unnamed points itself; the Chao Phraya has 1,001. Point order and output are unchanged; only the station names in `sfincs_his.nc` differ.

# 2026-11-22: stability check ignores single dips (- JS)

- `src.sfincs_run.level_reversal_m` counts a swing only when a river-network cell's hourly level alternates twice in a row (up-down-up or down-up-down), with the smallest of the three steps; before, any step undone by the next hour counted with the smaller of the two. The threshold (`sfincs.alpha_reversal_max_m`, 1 m) is unchanged.
- **Why:** Chao Phraya (3279946) rule 11 round 1 at alpha 0.25 stopped on a start-up dip near the inflow: 11 cells rising 2.2 m, falling 1.0 m and rising again within the first 10 h of 195 h (swing 1.00-1.01 m). That is not an oscillation.
- **Effect:**
  - Chao Phraya round 1: largest swing 1.01 → 0.55 m, now passes.
  - Ebro (2433835): production spin-up and events stay stable (at most 0.004 m). Its check-valve runs at c = 1000 stay unstable (river 2.79 → 2.0 m, compound 2.27 → 1.8 m).
- `analysis/dike_drainage.py summary` recomputes the check per run instead of reading `stability.csv`.
- `analysis/dike_drainage.py` also compares the peak of each run with its end, from the existing runs: start, peak and end of flooded land, water on land, flooded protected land, water on protected land and urban area flooded, and the share of what the event added left at the end (`dike_drainage_peak_vs_end.csv`, report table, `fig4_peak_vs_end`).
- `config/config.yml`: the `alpha_reversal_max_m` comment describes the new check.

# 2026-11-21: dike drainage analysis, check valves against weirs only, coastal dike only and no dikes (- JS)

- New `analysis/dike_drainage.py` (`run`, `summary`, `figures`, `report`).
  - It compares the production event runs (dike = SFINCS weirs) with three variants:
    - weirs + a SFINCS check valve (drainage type 3, Q = c sqrt(dh), land to water only) on every weir face;
    - coastal dike only: weir faces with an open-sea cell (`zsini_sea_cells_on_grid`) on one side kept, riverbank faces removed, from its own spin-up;
    - no dikes, from its own no-dike spin-up.
  - Variant runs go to `<results_dir>/../dike_drainage_runs/`. Tables, maps and `dike_drainage_report.md` go to `<results_dir>/<basin>/figures/analysis/dike_drainage/`; the figures, for several deltas together (`figures --basins`), to `<results_dir>/figures/analysis/dike_drainage/`.
  - Pipeline outputs are untouched. The recomputed weirs-only flood metrics match `flood_metrics.csv` exactly.
  - New tests in `tests/unit/test_dike_drainage.py`.
- **Why:** with weirs only, overtopped water below the crest cannot drain back, so floodplains stay flooded after the river falls.
- **Result on the Ebro, the three 100-year scenarios at 0 m SLR, all runs stable:**
  - **Check valves** (3,147 of 3,327 weir faces, c = 100 m^2.5/s) leave peak extent, urban exposure and mean flood duration nearly unchanged: river 95.6 → 92.9 km², compound 185.3 → 183.6 km².
  - **End of the run:** they reduce the area still flooded by 6 % (river) and 5 % (compound), and the share of event water left on the protected land from 89 % to 78 % (river) and from 96 % to 84 % (compound).
  - **Valve strength:** c = 20 gives the same as c = 100. c = 1000 is unstable on the river and compound events (hourly swings 2.8 and 2.3 m on the river network, starting at hour 65 at valve land cells in the upper river, rows 438-444); on the coastal event it equals c = 100.
  - **No dikes:** 1.4 to 14 times more land floods at the peak; 154 km² of the protected land already lies under the calm sea and tide before the event.
  - **Coastal dike only** (1,840 coastal faces kept, 1,487 riverbank faces removed; 28 km² of protected land wet at the start):
    - The river event floods 244.7 km² at the peak, more than without any dike (222.3 km²). All of the added water stays behind the coastal dike to the end of the run (232.9 km² still flooded).
    - The coastal event floods 183.6 km² against 16.3 km² with all dikes: the storm tide enters through the river mouth and spills over the unprotected banks.

# 2026-11-20: pocket cells beside the weir lowered to their crest (- JS)

- **What changed:**
  - After round 1, rule 11 marks every cell beside a weir edge that has some, but less than 3,000 m², of its area below crest + 0.02 to 0.5 m: a "pocket".
  - It lowers the pocket's subgrid pixels above the crest to the crest (`src.protection_weir.cap_pocket_cells`, new config block `river_depth_modelling.pocket_cap`).
  - The lowered pixels are a new rule-11 output, `{basin}_pocket_cap_subgrid.tif`, the first subgrid elevation source of a production table in `depth_crest_calibration/production/`.
  - Round 2 runs on that table, and rule 12a now copies it instead of round 1's (or builds it from the same sources when its mask differs). This is the one place the cap is made.
- **Why:** SFINCS sets the weir discharge from the previous step's levels without relaxation. On the Ebro, cells on the gorge sides with only a few subgrid pixels at river level (165-600 m² wet) swung 0.3-0.85 m from one step to the next once overtopped. That happened at alpha 0.25 too. At alpha 0.5 it spread into the river and the probe blew up (6 m swings). A smaller alpha only delays it to a deeper overtopping. Diagnosis: `D:/GCFM_UU/scratch_plan/b42_probe/ebro_weir_instability.md`.
- **Effect on the Ebro 6 h probe** (rule 11 round-1 restart with production crests, 3,247 → 3,739 m³/s; 565 pocket cells):

  | | alpha 0.5, capped | alpha 0.25, uncapped |
  |---|---|---|
  | largest hourly swing | 0.01 m | 0.64 m |
  | cells oscillating | 0 | 11 |
  | time step | 4.74 s | 2.37 s |

  - With a 2,000 m² threshold (462 cells), one cell with 2,200 m² wet still oscillated by 8 cm.
  - Peak levels are within 1 cm in 90 % of cells; 217 cells change by more than 0.1 m.
  - The overtopping front across the delta floodplain arrives about 9 min later, because the capped pockets hold about 0.4 Mm³ more water. Wet area at 6 h is −0.3 %.
- Pipeline results move only after rule 11 is rerun; that rerun is needed for every basin, since rule 11 has a new output. DAG job counts unchanged.

# 2026-11-20: schematic of the SFINCS run lengths (- JS)

- New `analysis/run_lengths.py` draws how each run gets its length:
  - rule 11's calibration: `ramp_hr` + max(T_walled, `settle_factor` x t_settle) + `calibration_margin_hr`;
  - rule 13a's spin-up: chunks of `chunk_hr` until the steady check passes;
  - rule 14's event run: `src.sfincs_run.event_timeline`, with the surge and river parts offset by the compound lag.
- Fixed lengths are read from `config.yml`. The per-basin travel, settle and event-shape times are illustrative, because the results on this machine predate the spin-up `stability.csv` and the event-timing outputs.
- Writes `<results_dir>/figures/analysis/run_lengths_schematic.png/.pdf/.txt`. No pipeline output changes.

# 2026-11-19: forcing smoothness checked before every SFINCS run (- JS)

- **What changed:** new `src.sfincs_run.check_forcing_smoothness`, called by rules 11, 13a and 15 before SFINCS starts. It reads the run's `disfile` and `bzsfile`, interpolates them hourly as SFINCS does, and logs a warning on a discharge kink (largest hour-to-hour slope change over the largest hourly change above `sfincs.forcing_checks.discharge_kink_ratio_max`, 0.6) or a water-level jump (an hourly step above `water_level_jump_min_m`, 0.05 m, larger than `water_level_jump_ratio_max`, 3, times both neighbouring steps). Water levels are checked for jumps only: GTSM tides turn sharply at low water (kink ratios up to 1). The thresholds are read from config, not rule params, so changing them reruns nothing.
- **Why:** the forcing generators were tested on synthetic input only; this checks what each run actually reads.
- **Effect:** none on results. All 9 existing runs of 2433835 and 3279946 (calibration, spin-ups, coast and river events) pass: discharge kink ratios up to 0.46 (calibration ramp), water-level jump ratios up to 1.83 (Chao Phraya tide). A discharge step or the corner of a straight ramp gives 1.0; a 0.3 m sea-level step on the Ebro's tide about 15.

# 2026-11-18: one alpha per basin; unstable runs stop (- JS)

- **What changed:** `sfincs.alpha` is one value (0.5); `sfincs.alpha_overrides` sets a basin's alpha where the cause of an instability cannot be fixed (3279946: 0.25). Rule 11 runs round 1 once at that alpha instead of trying 0.5, 0.35, 0.25 in turn; rule 12a takes the same value from config instead of rule 11's `alpha_check.csv`, which is no longer written. An unstable run now stops its rule: rule 11's round 1, the spin-up (rule 13a, which also stops when not steady after `max_days`), every event run and every adaptation `pre` run (rule 15). The error names the swing, the worst cell and the remedy; the map is kept as `sfincs_map.unstable.nc`. Before, the run was marked (warning, `unstable` columns, red banner) and the pipeline went on.
- **Why:** results from an unstable run should not reach the flood metrics; a per-basin alpha is the explicit, last-resort fix.
- **Effect:** none on runs that were stable. 3279946 keeps 0.25 (as rule 11 chose). 2433835 runs at 0.5 instead of 0.25, to find what makes it unstable there (river_100 event: inflow level swinging 5-9 m per hour) rather than pay for the smaller time step; it will stop until that is fixed. The six other deltas run at 0.5 and stop if unstable there. DAG job counts unchanged (preprocess 15, build 22).

# 2026-11-18: spin-up sea ramp half-cosine (- JS)

- **Spin-up sea ramp (TODO X61):** rule 13a ramps the sea boundary from the starting level to each station's calm level over `boundary_ramp_hr` (6 h) as a half-cosine sampled hourly (`src.surge.sea_ramp`, using `src.river_forcing.cosine_ramp`), like the calibration and event ramps; before, a straight line between two points. Start and end levels are unchanged, so the spin-up's steady state is too; only the first 6 h differ. Spin-up and every run restarted from it rerun.

# 2026-11-18: river inflow from the GloFAS cell containing the crossing (- JS)

- **What changed:** rule 07d takes the GloFAS cell containing each inflow crossing's point (`src.river_forcing.containing_glofas_cell`) instead of the highest-mean cell within 5 km. A containing cell with mean discharge below `glofas_min_mean_discharge_m3s` (10) leaves the crossing without GloFAS forcing, as before. A check logs a warning when a cell within `glofas_check_radius_km` (10) carries at least `glofas_check_ratio` (1.5) times that mean. Two crossings in the same cell stop the rule; before, the second reused the first's fit and the discharge entered twice. Config: `glofas_search_radius_km` replaced by `glofas_check_radius_km` and `glofas_check_ratio`.
- **Why:** the search could take a larger river within 5 km instead of the crossing's own; a shared cell double-counts inflow (TODO B25).
- **Effect** (12 inflow crossings, 8 deltas): 3 move to a neighbouring cell on the same river, with mean discharge changing by at most 0.1 % (1248635 reach 23261000201: 2349.5 -> 2348.6 m³/s; 2444235: 114.6 -> 114.3; 3279946 reach 44306200155: 123.6 -> 123.5); their return-period fits are redone on the new cell's series. 9 keep their cell. No check warning (largest neighbour within 10 km at most 1.02 times the own cell's mean), no shared cell. Rule 07d and everything downstream rerun for every basin.

# 2026-11-18: bifurcation junction moved to the arms' last intersection; B37 and B43 widths (- JS)

- **What changed:** new `src.river_network.trim_overlapping_bifurcation_arms`, run by rule 08 after `fix_tjunction_tails`. Where two downstream arms intersect other than at the parent's end (and other than where both end, a loop closing), the intersection farthest from the junction becomes the parent's new end. The parent is extended to it along the widest arm through it; those arms are cut to start there, and any other arm starts there too, joining its own line at the point nearest to it, so every arm leaves from one point. `reach_length` and the SWORD distance fields follow their reporting end (v17c variable reference): arms change `reach_length`, `dist_out`, `hydro_dist_out`, `dist_out_dijkstra` and `pathlen_out` by their change in length, and gain the extension in `hydro_dist_hw`; `pathlen_hw` (downstream end) follows both the parent's extension and the arm's own change.
- **Why:** SWORD arms run together or cross just below some junctions, so the split sits upstream of where the channels part.
- **Effect** (uncleaned networks, all 8 deltas, 34 arm pairs): 4 junctions move; 1416812 (5 bifurcations, no intersecting arms) and the five deltas without bifurcations are unchanged.
  - 1248635: 23261000201 by 21 m.
  - 3279946: 44306300275 by 42 m (B37's bifurcation), 44306300265 by 45 m.
  - 1248635: 23261001561 by 44 m along 23261001541 (three arms, B43): 23261001451 and 23261001541 are cut by 44 m, 23261001571 starts at the new end and joins its line 10 m on (2305 -> 2272 m). Its arms 23261001571 and 23261001541 also meet where both end, which is not counted.
  - Topology and widths are unchanged, so routed discharges are too; all moves are under one 100 m cell. Rule 08 and everything downstream rerun for every basin (code change); burned channels, depths and flooding will move only near these junctions.
- **Width correction (B37):** `config/sword_width_corrections.csv` sets 3279946 reach 44306300365 from SWORD's 144.79 m to 42 m, the width of the reach below it (44306300355). The routed share at bifurcation 44306300275 changes from 0.367 / 0.633 to 0.667 / 0.333 (44306200025 / 44306300365), and with it the discharge on every reach below either arm. The table is an input of rule 02, so every basin reruns from rule 02; only 3279946's widths change.
- **Width correction (B43):** 1248635 reach 23261001541 (Ossenwaard) from SWORD's 278.5 m to 50 m. Width shares at 23261001561 (23261001451 / 23261001571 / 23261001541) change from 0.328 / 0.305 / 0.367 to 0.469 / 0.436 / 0.094; only 1248635's widths change.
- **Bifurcation check:** 44306300275 removed from `river_depth_modelling.bifurcation_check.accepted` (now empty), so rule 11 stops if SFINCS's split there is still more than 0.05 off. Not yet rerun.

# 2026-11-17: model grid covers the whole delta polygon (- JS)

**What changed:**
- `src/grid.py:build_grid_def` (rule 04) floors/ceils the delta polygon's bounds to multiples of `dx` in the domain's UTM CRS instead of calling hydromt's `create_grid_from_region(align=True)`, which rounded them and left polygon tips of up to half a cell outside the grid. The active mask already takes every cell the polygon touches (`all_touched`); those cells now exist.
- Cell positions are unchanged (both lattices sit on multiples of `dx`; origin moves by 0 or 1 whole cell); CRS and EPSG identical for all 8 basins. Grids grow by 0–2 rows/columns, e.g. 2433835 515×383 → 516×383 (one row on the south side), 1248635 834×2001 → 836×2003.
- Cells touched by the polygon, before → after: 1248635 +10, 1416812 +4, 1475442 +14, 2209166 +1, 2433835 +1, 2444235 +5, 3279946 +4, 620947 +6; none lost. Every basin reruns from rule 04, because the grid JSON changes; results move only through these edge cells. DAG job counts unchanged (preprocess 15, build 22).

# 2026-11-17: adaptation subgrid rebuilds read their rasters in dask chunks (- JS)

> **⚠ KIARA, PLEASE REVIEW: `_rebuild_subgrid` in `src/adaptation_method_pre.py`** (used by nbs_land_reclamation, water_retention, urban_raising, retreat) now registers its file inputs as chunked catalog entries named `adapt_<file stem>`. Tables are unchanged; check that nothing of yours relies on the bare paths.

**What changed:**
- `_rebuild_subgrid` passed elevation and roughness to `sf.subgrid.create` as bare paths, which hydromt opens unchunked, so every subgrid block decompressed the whole file. Path inputs now go through `raster_catalog_entry` (2048 px chunks), as in rules 11 and 12a. In-memory elevations (water_retention, urban_raising load `dep` first) are passed through unchanged.
- Parity on the 2433835 skeleton, old vs new `_rebuild_subgrid` (elevation as path and as a modified in-memory array, native roughness path): `sfincs_subgrid` table (18 variables), `dep_subgrid.tif` and `manning_subgrid.tif` identical. Runtime on 2433835 unchanged (43–49 s, noise); the gain is expected on large rasters with many blocks (3279946 in rule 12a: ~10 s → ~1.5 s per block's merge).
- `advance_*` strategies do not rebuild the subgrid and are unaffected.

# 2026-11-17: Windows lock file filled from a real `gcfm` env (- JS)

**What changed:**
- `environment.win-64.lock.yml` held `dependencies: []` because the sync hook had exported an empty `gcfm` env, so `conda env create -f environment.win-64.lock.yml` built an empty env. `gcfm` is now built from `environment.yml` (436 packages) and the lock file is its export (`tools/sync_environment.py`).
- Versions differ from the previous working env `hmt_sfincs_dev` only by patch releases within the environment.yml pins (e.g. numpy 2.4.3 → 2.4.6, snakemake 9.21.0 → 9.21.1).
- Checked in `gcfm`: `pytest -q` 433 passed; preprocess/build dry-runs for 2433835 `compound_100_0SLR` 15/22 jobs (unchanged); `tests/check_code_health.py` OK. No pipeline outputs were rerun.

# 2026-11-16: pipeline maps and the analysis figures (peak lag, surface options, GESLA screen) follow the figure rules (- JS)

> **⚠ KIARA, PLEASE REVIEW: the adaptation figures change with it.** The `post` max-depth map of rule 17c and the `pre` max-depth and forcing figures of rule 17b get the layouts below; for 17c the unstable-run warning is now a footnote inside the figure instead of a banner stamped on the PNG (the inundation-ratio plot keeps the banner).

**What changed:**
- Skeleton maps of rule 12a: new `plot_skeleton_maps` replaces hydromt's `plot_basemap` (title, framed legend, raw metre axes, terrain colours). `10_build_grid.png` is no longer written (rule 12a output and the `build` target list drop it); the grid outline (dashed) and its size go to the mask map. `11_build_elevation`: bed elevation in blues below 0 m and browns above, each side stretched to its own range (`TwoSlopeNorm` at 0 m), capped at -20 and +30 m with arrows beyond (2433835: -10.1 to 32.0 m), observation points as black dots. `12_build_mask`: active cells and water-level (and outflow) boundary cells in Okabe-Ito colours, boundary cells marked at their centres, above the domain line, so a one-cell edge shows. `13_build_roughness`: Manning's n in viridis classes with edges 0.02, 0.03, 0.04, 0.05, 0.07, 0.10, 0.13 s m^-1/3. Inactive cells are left out of all three; same map layout as the max-depth maps. `14_build_zsini`: new `plot_initial_water_level` in the same layout, viridis from the calm sea level to the 98th percentile of the river channel cells (2433835: -0.05 to +10.17 m), only active cells drawn (hydromt writes `sfincs.ini` for mask > 0 only, so zsini elsewhere never reaches SFINCS); caption counts sea cells at the calm level (44,841), river channel cells at the water surface (2,010) and isolated sea-pocket cells dry at bed level (15, -8.72 to -1.20 m); the old title, raw metre axes, `Blues` scale and 15 % buffer are gone.
- Map layout shared by the model maps (`_model_map_figure`, `_finish_model_map`, `_north_up` in `src/plots.py`): legend in one row under the map, so it never covers data. `_overlay_layers` takes no river network when none is drawn. DAG job counts unchanged (preprocess 15, build 22).
- `analysis/peak_lag.py`: one figure per mouth, `90_peak_lag_<coast>_<river>_<mouth>.png` (was one figure for all mouths, `90_peak_lag_<coast>_<river>.png`, no longer written). Two panels on a shared time axis instead of twin y-axes: (a) water level at the mouth in the coastal run, (b) raw (thin) and tide-filtered discharge through the mouth in the river run; time is measured from each run's own boundary peak (was hours from tref), and both mouth-peak times are drawn in both panels, so the gap between them is the compound lag, marked in (a) by a double arrow labelled with its value (marked `style-override` in the code: an annotation the user asked for) (2433835: surge 0.2 h, river 16.3 h, lag -16.2 h). Coast blue and river orange, legend below, no titles or grid, caption with the lag and travel times; `peak_lag_summary.csv` unchanged (rows identical to the previous version). Smoke test in `tests/unit/test_peak_lag_figure.py`.
- `analysis/surface_options.py` profile figure: two panels on a shared distance axis instead of eight series in one, (a) the three water-surface options with SWOT node levels (dark dots) and bank top (grey dots; points above the axis drawn as triangles on its top edge, 18 for 2433835, instead of stretching the axis to 70 m), (b) the round-0 beds hung from them; option colours and line styles from the new `SURFACE_OPTION_STYLE` in `src/figure_style.py` (FathomDEM two-scale black solid, SWOT two-scale bluish green dash-dot, SWOT single sky blue dotted); no title or grid, legend below, caption with the median surface-minus-SWOT gap per option. The figure's data go to `90_surface_options_profile_data.csv`, and `--redraw` redraws from it without rebuilding the surfaces. `90_surface_options_summary.csv` identical to the committed script on the same outputs. Smoke test in `tests/unit/test_surface_options_figure.py`.
- `analysis/inspect_gesla_gauges.py` screen figure: no figure or panel titles; each gauge panel gets a short row header (site and status, e.g. "TarragonaTG, excluded"), the reason, years, lag, correlation, RMSE, trend and steps go to the caption, which opens with how many gauges pass (2433835: 0 of 1); y label "Gauge minus GTSM (m)", fixed at +-0.3 m (`DIFF_LIM_M`) with months beyond it drawn at the edge and counted; datum steps dashed vermillion (were solid red), thin grey zero line, no grid, legend below (step entry only when a step is drawn); panels share both axes, letters from two gauges up; 180 mm, PNG at 300 dpi plus PDF. Screen and coverage CSVs unchanged. Smoke test in `tests/unit/test_gesla_screen_figure.py`.
- `read_boundary_forcing` returns `tstop`. `figure_style.save_figure` keeps fontTools at WARNING, so PDF font subsetting does not flood INFO logs.
- `plot_crest_profiles` (`30_calib_crest_profile`, rule 11): no titles (seed ids, path length, crest and bed ranges go to the caption); DEM grey dotted (context), river bed dark solid, dike crest Okabe-Ito vermillion dashed, in one frameless legend row below the plot (marked `style-override` in the code: the figure rules prefer direct labels; the user chose the legend below, as on the maps); no grid; y label "Elevation (m +GOCO06s)", x "Distance downstream of the seed reach (km)"; panel letters only with several seeds; 180 x 70 mm per seed, PNG at 300 dpi (was 150) plus PDF and caption.
- `plot_run_forcing` (`20_forcing_timeseries__*`, rules 11, 13a, 14, 17b): no titles, panels (a) water level and (b) discharge; several boundary points drawn as their range (band) and mean (line) instead of one unlabelled line each (9 for basin 2433835); water level in the coast blue, discharge in the river orange (`EVENT_STYLE`); y labels "Water level (m +GOCO06s)" and "Discharge (m³ s⁻¹)"; no grid, no boxed maxima (point counts and maxima go to the caption); time in days since the model start, showing only tstart to tstop (the part the run reads: event files start at tref, before the restart, and the spin-up file runs 14 days for a 2-day run), values at both ends interpolated, maxima taken over that window; 180 × 110 mm, PNG at 300 dpi (was 150) plus PDF and caption. Optional `unstable_note` footnote (used by the redraw script; rules 11 and 13a still stamp the PNG, TODO.md X59).
- Pipeline figures (`<results_dir>/<basin>/figures/`) now follow the deliverable figure rules (CLAUDE.md, Figures); the first is `plot_max_inundation_map` (`40_run_max_flood_depth__*`, rules 11, 13a, 16, 17c): no title or grid, map in the model's UTM CRS (was reprojected to lon/lat) with a light lon/lat graticule labelled in degrees and a scale bar, tight around the domain (3 % pad, was 30 %), 180 mm wide with the height following the domain, style-module land grey without edges, frameless legend, PNG at 300 dpi (was 100) plus PDF, and a caption `.txt` (run, flooded land cells, wet threshold, CRS, legend). The depth scale stays continuous `Blues`, 0–5 m with an extend arrow. Depth values are unchanged.
- Rules 16 and 17c pass the run's stability note into the plot (`unstable_note`), so the warning is in the PDF too; rules 11 and 13a still stamp the PNG (TODO.md).
- `src/figure_style.py`: `style_context()` (project rcParams without touching global state), `draw_land`, `land_legend_handle`, `add_scale_bar`, `map_figure_height_mm`, `warning_footnote`; `map_axes` keeps all four spines. `draw_depth_map` (shared with `analysis/flood_map_attribution.py`, whose own land layer and legend now use `draw_land` and `land_legend_handle` too) and `analysis/_basin_inputs.add_land` draw land with `draw_land`.
- Figure rules: maps keep their frame; regional maps keep a light lon/lat graticule next to the scale bar; single-panel figures carry no panel letter. `map_axes` draws the graticule on a cartopy axes in the model CRS (`map_projection`).

# 2026-11-16: redraw pipeline figures without rerunning the model (- JS)

**What changed:**
- New `analysis/redraw_pipeline_figures.py [basin_id]` redraws a basin's pipeline figures (`<results_dir>/<basin_id>/figures/`) from the outputs the rules left behind, with the same `src.plots` calls as rules 11, 12a, 13a, 14 and 16: skeleton basemaps (10–13), zsini (14), crest profile (30, from `round_profiles_seed*.csv`), and forcing (20) and max-depth (40) figures of every calibration round, spin-up and event run found. Not redrawn: the coastal-weir map (15), which needs the weir diagnostics held in memory during rule 12a. Smoke test in `tests/unit/test_redraw_pipeline_figures.py`.
- Run on `D:\GCFM_UU\results_plan\2433835`: 16 figures redrawn; 15 byte-identical to the rule outputs, the elevation map differs in bytes only (same image).

# 2026-11-16: delta polygons from 9_polygons.gpkg (- JS)

**What changed:**
- `config/data_catalogue.yml` `delta_polygons` reads `DeltaWebs/modified/9_polygons.gpkg` instead of `9_polygons_KL.gpkg`, which does not exist on this machine (Snakemake stopped while listing basins); `docs/data.md` follows. Existing basin domains are not rebuilt by this (no domain job in a dry run of basin 2433835).

# 2026-11-16: figure style module (- JS)

> **⚠ KIARA, PLEASE REVIEW: the attribution maps (rule 17a, `attribution_plot.py`) change colour.** River, coastal and compound classes are now orange `#E69F00`, blue `#0072B2` and reddish purple `#CC79A7` (Okabe-Ito, colour-blind safe), the same as in `analysis/flood_map_attribution.py`; embanked water keeps `#7a9cb1`. Rule 17a does not rerun by itself (Snakemake does not track `src` imports); force it to redraw existing maps.

**What changed:**
- `workflow/src/figure_style.py` (moved from `analysis/_figure_style.py`, so the pipeline and `analysis/` import the same module) holds the style of the deliverable figures: `apply_style()` sets rcParams (one sans-serif font, 7–8 pt text, no top/right spines, Okabe-Ito colour cycle, viridis default map, embedded TrueType fonts), `figure_size()` gives inches for a 180 mm wide figure, and the project colour assignments live there: `APPROACH_STYLE`, `MEASURE_ORDER`, `MEASURE_STYLE`, `SCALE_MARKER` (the values `pre_post_response_figures.py` used, unchanged) and the new `EVENT_STYLE` / `EVENT_LABELS` (coast blue solid circle, river orange dashed square, compound purple dotted triangle).
- `add_land` moved to `analysis/_basin_inputs.py` (it needs the analysis basin paths). `analysis/_common.py` puts `workflow/` on `sys.path` when imported, so analysis scripts import `src.figure_style` directly.
- Event colours: the attribution maps of `flood_map_attribution.py` (was `#d1c740` / `#3277d3` / `#d883e9`) and rule 17a (was `#d1c740` / `#2168c5` / `#b063c0`) use `EVENT_STYLE`.
- "Fluvial flood" is "River flood" in `pre_post_response_figures.py` and `hmin_sensitivity_fig.py`, as in the other figures.
- One save implementation: `figure_style.save_figure` writes through `src.plots.save_figure` (retries on Windows file locks), defaults to 300 dpi and also writes a PDF next to the PNG. The four scripts already using it (`depth_sensitivity`, `gvf_setup`, `travel_time`, `upstream_boundary`) keep their own dpi and gain a PDF.
- Why: one place for figure style, so the deliverable scripts can drop their own font, size and colour settings one at a time. No script calls `apply_style()` yet.
- Smoke tests in `tests/unit/test_figure_style.py`.

# 2026-11-16: readable rule graph from plot_dag.py (- JS)

**What changed:**
- `plot_dag.py` draws the rule graph itself instead of passing Snakemake's DOT straight to Graphviz: rules grouped into coloured stage panels by rule-file number (domain and input data, boundary forcing, river bed and dike crests, model set-up, simulation, flood metrics, adaptation, analysis), each labelled with its number (07d, 12a, ...); rules that run SFINCS outlined twice; the target rule and every arrow implied by a longer path left out. Each rule graph gets a `.txt` caption.
- New options `--config`, passed to `snakemake --config`, and `--columns 2`, which starts a second column at model set-up (simulation, flood metrics and adaptation below it) with right-angled arrows, so the graph fits a slide (about 1:1 instead of 1:2.4).
- Snakemake is called with `--cores 1`; without it `00_common.smk` stops the graph, so the script failed for every target.
- `docs/running.md` describes the figure and the option; smoke tests in `tests/unit/test_plot_dag.py`.

**Effect:** the `adapt` rule graph (Ebro, `advance_1`) shows 28 rules with 33 arrows instead of 115; `all` shows 21 rules. The job DAG (`--dag`) is unchanged.

# 2026-11-16: main merged into adaptation_modelling; rule 12c lines in auto/ (- JS)

> **⚠ KIARA, PLEASE REVIEW: the subgrid fix is main's version, and rule 12c
> writes to a new subfolder.**
> - Both branches made the adapted `pre` subgrid rebuild use the baseline's
>   `nr_levels`/`nrmax`. The merge keeps main's interface (one `subgrid_table`
>   param); behaviour is the same (20 levels, `nrmax` from `config.yml`).
> - Rule 12c `build_adaptation_lines` writes to
>   `<adaptation_data_root>/{basin_id}/auto/` instead of
>   `<adaptation_data_root>/{basin_id}/`. Move or delete the generated files
>   already in your basin folders (`coastal_protection_weir_PC/PO.geojson`,
>   `river_protection_weir_PO.geojson`, `pump_river_mouth.geojson`,
>   `adaptation_lines.gpkg/.png`, `build_info.json`); 12c rebuilds them in
>   `auto/` on the next `adapt` run.

**Merge conflicts and how they were resolved** (branch = adaptation_modelling):

| file | conflict | resolution |
|---|---|---|
| `workflow/src/adaptation_method_pre.py` | same subgrid fix on both sides: branch `_rebuild_subgrid(mod, dep, elevation, roughness, nr_subgrid_pixels, nr_levels, nrmax)`, main `_rebuild_subgrid(mod, elevation, roughness, dep, nr_subgrid_pixels, subgrid_table)`; 10 hunks in the helper, the four measures' signatures and their calls | main's side in all hunks |
| `workflow/scripts/17b_adapt_pre.py` | branch passes `nr_levels`/`nrmax`, main `subgrid_table` | main's side |
| `workflow/rules/17b_adapt_pre.smk` | auto-merged, but carried both sides' params | branch's `nr_levels`/`nrmax` params removed; main's `subgrid_table` kept |
| `workflow/src/adaptation_method_post.py` | same hmin-dry fix on both sides; 3 comment-only hunks | branch's comments (also say the reported volumes stay physical) |
| `tests/unit/test_adaptation_method_post_smoke.py` | branch's lagoon-storage tests and main's `test_nbs_reduction_dries_cells_at_or_below_hmin` added at the same place | both kept |
| `analysis/pre_post_response_figures.py` (`results_figures.py` on main) | branch made `out` a parameter of `plot_bump`; main added `flag_unstable` after the hard-coded `out` | `out` stays a parameter; main's `flag_unstable(fig, UNSTABLE_RUNS)` added |
| `CLAUDE.md` | branch changed the rule 12c output path in the `adapt` line; main added the `analysis_suite` line | both, with the `auto/` path above |
| `CHANGELOG.md` | both sides added entries at the top | entries of both sides ordered by date, newest first |

**Rule 12c folder:** `adaptation_lines_dir` (`workflow/rules/00_common.smk`)
returns `<adaptation_data_root>/{basin_id}/auto`, so generated lines are kept
apart from the hand-drawn measure files and the folder name matches the
`auto/<name>` location syntax. Without `adaptation_data_root` it is still
`<results_dir>/{basin_id}/adaptation_lines`. Docs, `CLAUDE.md`, README, the
comment in `config/adaptation_strategies.yml` and `tools/make_data_table.py`
follow.

**Effect:** no result changes beyond those in the entries of both branches.
Rule 12c reruns once (its outputs moved); the adapt jobs of `auto/` strategies
rerun because their input paths changed.

# 2026-11-10: post measures count a cell left at or below metrics.hmin as dry (-KL)

- The four post measures that lower depths part-way (`nbs_land_reclamation`,
  `water_retention`, `pumps`, `lagoon_storage` in `src/adaptation_method_post.py`)
  dried a cell only at depth <= 0. The baseline flood map they start from, and
  the baseline and pre metrics, keep only depth > `metrics.hmin` (0.05 m), so a
  cell lowered to 0-0.05 m still counted as flooded in post but would be dry in
  pre. Post therefore overstated flooded area and urban exposure against pre
  and baseline. In the Ebro post maps (`2433835_V9`) these cells were up to 17%
  of the flooded cells: river_100 `protect_closed_09` 221,720 of 1,306,800,
  `NbS_protect_open_04` 225,038 of 1,341,287, `advance_04` 259,654 of
  1,865,120; compound_500 `advance_09` 9.6%; coastal `NbS_protect_open_*`
  1-2%. Strategies without these measures had none.
- They now dry a cell at depth <= `hmin`. `17c_adapt_post.py` passes `hmin`
  through `dispatch_rules`. The removed and remaining volumes they report stay
  physical; only the flooded/dry test changes.
- New unit test: `lagoon_storage` leaves 0.03 m in a cell and it comes out dry.
- Post metrics need rerunning (rule `adapt_metrics_post`, no SFINCS).

# 2026-11-10: adapted pre models rebuild the subgrid with the baseline's 20 water-level bins (-KL)

- The four pre measures that rebuild the subgrid (`nbs_land_reclamation`,
  `water_retention`, `urban_raising`, `retreat` in
  `src/adaptation_method_pre.py`) called `subgrid.create` without `nr_levels`.
  hydromt-sfincs 2.0.0rc2 then uses 10 water-level bins per cell, while the
  baseline skeleton (rule 12a) and the calibration (rule 11) use 20 from
  `config.yml` `sfincs.subgrid.nr_levels`. The rebuild covers the whole domain,
  so every adapted pre run differed from its baseline in table resolution as
  well as in the measure. All 54 existing Ebro pre models (`accommodate_*`,
  `NbS_protect_open_*`, `retreat_*` x 6 scenarios) have 10 levels; the
  baseline has 20.
- The four measures now share one `_rebuild_subgrid` helper that passes
  `nr_levels` and `nrmax`, read from `config.yml` by rule `adapt_apply_pre`. It
  raises an error if they are missing, instead of falling back to the library
  default.
- Existing adapted pre results are out of date: `adapt_apply_pre` reruns on
  the changed params, and the adapted event runs and pre metrics downstream of it.

# 2026-11-09: unresolved inflow reach ids stay None under pandas 3 (- JS)

**What changed:**
- `src.river_forcing.resolve_inside_domain_reaches` stores `inside_reach_id` as an object column, so a crossing with no reach inside the domain keeps `None`. pandas 3 turns a list of strings into its string dtype and stores the gap as `NaN`.
- Rule 07d labels an unresolved crossing by its own reach id: the fallback now tests the id with `normalize_reach_id` instead of `or`, which took `NaN` as a value (label `reachnan`).

**Why:** CI pip-installs unpinned packages and got pandas 3.1, so `test_boundary_crossing_resolves_to_first_reach_entering_domain` failed (`nan != None`). The pipeline environment pins pandas 2.3.

**Effect:** none on results under pandas 2.3. Unit tests: 413 pass under pandas 2.3 and under pandas 3.1 (Python 3.11 with CI's pip list).

# 2026-11-08: event timeline from the protection discharge, both peaks at the mouth (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation `pre` runs use the same timeline.**
> `adapt_build_forcing_pre` runs `14_build_sfincs.py`, so its river events start
> at the protection discharge and its runs get the new lengths below; it reads
> `protection_levels.json`.

**What changed (rule 14, `src.event_timing`, `src.sfincs_run.event_timeline`, `src.river_forcing`):**
- **River event:** `Q_start` = the main inflow's discharge at the riverine protection return period when the peak exceeds it, else `start_fraction` (0.5) of the way from the mean to the peak (`event_start_discharge`). From the restart the discharge holds the mean, ramps (half-cosine, `max(min_ramp_hr, π/2 × (Q_start − mean) / (max_rise_per_hr × peak))`) up to the event's last upward crossing of `Q_start` within `max_rising_days` before the peak, follows the scaled GloFAS event and ends when it falls below `Q_start` again (at most `river_fall_max_hr` after the peak), plus the river travel time (`event_window`). It started at the rising limb's lowest daily flow and ended below bankfull.
- **Surge event:** blend from the calm sea, `window_hr` each side of the peak, plus the surge travel time (rule 12d's `surge_travel_hr`).
- **Timeline:** the part that needs more time before its peak starts at the restart; the other waits in mean conditions (mean discharge, average tide); the run ends when the later part ends. River-only runs end with the river part (they ran at least to the end of a surge window).
- `real_flood_event_matrix` is `real_flood_event` and returns the event without a ramp; `ramp_from_mean` adds it in rule 14. `falling_limb_hr` is replaced by `event_window`. New key `event_hydrograph.start_fraction: 0.5`; `max_rising_days` now bounds the search for the crossing.

**Why:** below the protection discharge nothing leaves the diked river, so the event only matters from there; the run length follows the scenario's own hydrograph and both travel times.

**Effect (rule 14's timeline on the existing inputs; nothing rerun):**

| | Ebro | Chao Phraya |
|---|---|---|
| mean / `Q_start` (protection) / peak, 100-year river (m3/s) | 289 / 3,247 / 3,739 | 1,358 / 7,222 / 8,673 |
| ramp; `Q_start` reached before / passed again after the peak | 62 h; 17 h / 39 h | 53 h; 57 h / 96 h |
| run end after tref: `river_100_0SLR`, `coast_100_0SLR`, `compound_100_0SLR` | 182, 174, 203 h | 355, 222, 362 h |
| before (river_100_03SLR, coast_100_03SLR) | ~332, ~174 h | 471, 270 h |

The Ebro river run ends 39 h after the peak with the inflow still at ~2,600 m3/s (TODO B41).

**Reruns:** the builds and event runs of every scenario.

# 2026-11-08: compound lag and river travel time per scenario, at its own sea level (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation `pre` runs read the scenario's timing.**
> `adapt_build_forcing_pre` reads `runs/{scenario}/event_timing.csv` instead of
> the basin-level file; lag and river tail now depend on the scenario's sea level.

**What changed:**
- **Rule `event_timing` per scenario** (`runs/{scenario}/event_timing.csv`, was `event_timing/{basin}_event_timing.csv` per basin): the sea at the mouth is the scenario's, the mean over the surge stations of the storm-tide peak level at its `surge_rp_yr`, else of the calm level, both plus its `slr_m` × fingerprint (`src.event_timing.scenario_sea_level_m`). It was rule 11's calibration storm tide, read from `walled_travel.csv`, which rule 12d no longer reads (that file stays a rule 11 output for `analysis/travel_time.py`).
- **`sfincs.boundary_setup.travel_wave_ramp_hr: 6`**: the rise time against which rule 12d picks each node's wave speed; it was rule 11's calibration `ramp_hr` (same value), so retuning the calibration no longer moves the lag.
- `analysis/lag_plateau.py` and `lag_cooccurrence.py` read the lag of the scenario they analyse.

**Why:** the river wave slows over the drowned lower reach when the sea is higher, so the lag and the river tail depend on the scenario's surge and SLR.

**Effect (rule 12d's script on the existing inputs; nothing rerun):**

| scenario | sea at the mouth (m) Ebro / Chao Phraya | river travel (h) | lag (h) |
|---|---|---|---|
| before, every scenario | 0.40 / 3.42 | 15.8 / 58.9 | −15.6 / −58.7 |
| `river_100_0SLR` | −0.05 / 1.20 | 15.1 / 53.1 | −14.9 / −52.8 |
| `compound_100_0SLR` | 0.42 / 3.51 | 15.8 / 59.1 | −15.7 / −58.9 |
| `river_100_03SLR` | 0.29 / 1.88 | 15.6 / 54.8 | −15.5 / −54.6 |
| `compound_100_03SLR`, `coast_100_03SLR` | 0.76 / 4.20 | 16.3 / 61.0 | −16.2 / −60.8 |

The Chao Phraya rows use its earlier `results/` network (its `results_plan` copy awaits the rule 11 rerun).

**Reruns:** rule `event_timing` and the builds and event runs of every scenario.

# 2026-11-08: audit fixes: default scenarios, rerun triggers, untracked inputs, docs (- JS)

> **⚠ KIARA, PLEASE REVIEW: default scenarios and levee measures.**
> The `default` scenario is gone. Without `target_scenarios` the workflow runs
> `default_scenarios` (config.yml): `compound_100_0SLR` and its attribution
> counterparts `river_100_0SLR` and `coast_100_0SLR`, plus the new `mean_0SLR`
> for their own counterparts, so `adapt` works on them. `apply_river_levee` and
> `apply_coastal_levee` (pre) now share one body (`_apply_levee`); behaviour
> unchanged.

**What changed:**
- **Scenarios:** `default` (surge 250 yr, river 50 yr, 0.3 m SLR; no counterparts, so `adapt` failed on it) replaced by `compound_100_0SLR`, `river_100_0SLR`, `coast_100_0SLR` and `mean_0SLR` (scenarios.yml) and the new `default_scenarios` key (config.yml).
- **Rerun triggers:** rule 07d takes only `event_hydrograph.source` and `max_rising_days` (the rest shapes the event in rule 14) and its surge preview at the fixed `eva.preview_rp_yr` instead of the `default` scenario's RP, so neither reruns rule 07d and rule 11's calibration. The SFINCS executable, the timeout and the plot settings (`animation_fps`, `min_inundation_depth_m`) are read by the scripts of rules 11, 13a and 15 instead of being params, so a new executable path or plot setting reruns no SFINCS run.
- **Tracked inputs:** `{basin}_walled_travel.csv` is a rule 11 output and an input of rule 12d and `suite_travel_time`; the GTSM station subset is an input of rule `extract_gtsm_series` (missing file stops the DAG). `read_calm_sea_level_m` raises instead of returning 0 m when `calm_sea_level_m` is absent; a site setting taken from its environment variable is logged.
- **Froude cap:** `walled_travel_time` takes `bed.froude_cap` (it used the solver default) and reports `froude_capped` per node; rules 11 and 12d log the count.
- **Spin-up animation** (rule 13b) runs through every chunk (`sfincs_map_chunkNN.nc`, then `sfincs_map.nc`).
- **Hygiene:** `EVAResult.q_rp100` renamed `q_preview` (it holds the flow at `eva.preview_rp_yr`); `water_surface.LANDUSE_SEA_CODE` imported from `src.landuse`; history wording and an orphaned comment removed from config.yml.
- **Docs:** methods.md: calibration run length with the settle term, rule 03 for protection levels, flooded = depth > `hmin`, the event timeline for both signs of the lag; river_depth_gvf.md: the `auto` lag in the timing table; config.yml, rule 14 and rule 15 docstrings to match the code.

**Why:** the review's findings that rerun expensive rules for settings that do not change results, read files no rule declares, or describe a removed state.

**Effect:** no result changes. Rule 07d reruns once for its new params (and with it everything downstream, already pending).

# 2026-11-08: observation points from every inflow to the water-level boundary, 1 km apart (- JS)

**What changed:**
- **Placement (rule 12a, `src.observation_points`):** a point at every active inflow; one per `observation_points.spacing_m` (1000 m) along every reach downstream of them through every bifurcation arm, on rule 11's river-bed nodes; one at each river mouth and one `mouth_upstream_m` above it (kept, with its cross-section); and one per `spacing_m` along each mouth's fastest wet path to the water-level boundary, ending on it. Replaces `n_top_crossings` (2) x `n_per_crossing` (5) points spread along the two largest inflows' first-arm paths, which had no point at the inflow and none seaward of the mouths.
- **`{basin}_obs_points.gpkg`** (new skeleton output): every point in `sfincs.obs` order with kind (inflow, river, mouth, sea), reach and distance from the mouth.
- **Figure:** the spin-up water-level figure (13b) and a new one per event and adaptation `pre` run (`52_run_water_level__<run>.png`, with `analysis`) plot the river points (a) and the sea points (b), each line coloured by its distance from the mouth, no legend, with a `.txt` caption (`src.plots.plot_observation_levels`). `src.event_timing.sea_path` returns the surge path's cells.

**Why:** the observation series should show the water level from each inflow down every branch and across the sea leg to the boundary, at a spacing that resolves how the river and surge peaks travel.

**Effect (Ebro, from the skeleton inputs; nothing rerun):** 6 points before, now 70 river points (0-65.5 km above the mouth), 2 at the mouth and 5 sea points over the 4.9 km to the boundary. No flood result changes; the obs output grows (a few hundred to ~1,500 points per basin).

**Reruns:** rule 12a onward (skeleton, spin-ups, event runs), with the other pending reruns.

# 2026-11-08: one spin-up per sea-level rise, run in chunks until the rivers have settled (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation `pre` runs restart from the new spin-ups.**
> `adapt_apply_pre` copies the restart of the spin-up with the scenario's `slr_m`
> (`spin_up/slr_<slr_m>/`), and `adapt_build_forcing_pre` starts the event at that
> spin-up's end (`stability.csv` `spinup_hr`) instead of after a fixed
> `spinup_days`. The SLR ramp after the event start is gone: the restart already
> has the scenario's SLR.

**What changed:**
- **One spin-up per `slr_m`** of the requested scenarios (rule 13a, wildcard `slr`, `spin_up/slr_<slr_m>/`): mean discharge, sea at each station's calm level plus that `slr_m` × fingerprint. Each event and adaptation run restarts from the one with its own `slr_m`. Removed: `sfincs.spinup.scenario` and `sfincs.boundary_setup.slr_ramp_hr` (and `src.surge._ramp_in_slr`), which bridged the single 0.3 m spin-up to other `slr_m`.
- **Length from the run itself:** the spin-up runs in chunks of `sfincs.spinup.chunk_hr` (48 h), each restarting from the last, until rule 11's steady test passes on the river-network cells (12 h mean level change ≤ 5 cm in both directions, `src.sfincs_run.river_network_steady`), at most `sfincs.spinup.max_days` (14). Removed: `spinup_days` (2) and `spinup_overrides_days` (3279946: 6). A spin-up not steady by then is kept and marked (`stability.csv` `steady` false, "Check stability: spin-up not steady" banner, `spinup_unstable` in its events' metrics).
- **Event start:** rule 14 starts the event at the spin-up's end (`stability.csv` `spinup_hr`) and keeps rule 07d's distance from the event start to the river peak; the forcing files' lead-in (`boundary_forcings.lead_days`, 2 d for every basin) no longer has to equal the spin-up length. The spin-up needs the storm-tide hydrograph timeline (checked at startup).
- **Outputs:** spin-up figures and rule 13b's sanity checks per `slr_m` (`*__spinup_slr<slr_m>.png`, `13_spinup_slr<slr_m>_*`); the spin-up map is the last chunk's (earlier chunks kept as `sfincs_map_chunkNN.nc`), its observation series (`sfincs_his.nc`) cover all chunks, its max-depth figure the maximum over all chunks. The analysis scripts read the spin-up of the scenario they analyse (`analysis/_basin_inputs.spinup_dir`).

**Why:** events with another `slr_m` than the shared spin-up started from the wrong sea level and needed a 24 h SLR ramp; the hand-set spin-up lengths were 3.7× (2433835) and 1.7× (3279946) longer than the rivers needed. A settle estimate at mean discharge (L²/D) gave 64 h and 522 h, far above the measured 13 h and 87 h, because the spin-up starts from rule 11's steady mean-flow levels; running until settled measures it instead.

**Effect (expected from the existing spin-ups; nothing rerun):** 2433835 one chunk (48 h, as before; steady after 13 h); 3279946 two chunks (96 h instead of 144 h; steady after 87 h). `boundary_forcings.lead_days` 2 for 3279946 (was 6), which shifts only the forcing files' own time axis.

**Reruns:** from rule 07d for 3279946 (lead-in 6 -> 2 d), then every spin-up, event and adaptation run of both deltas.

# 2026-11-08: unstable SFINCS runs are marked, not stopped; alpha per-basin override (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation outputs carry the stability flag.**
> `adapt_run_event_pre` writes `stability.csv` and no longer fails on river-network
> swings; `flood_metrics.csv` of baseline, `pre` and `post` runs gets the columns
> `unstable`, `spinup_unstable`, `max_swing_m` and `alpha` (`post` rows take the
> baseline run's), and so does `metrics_comparison.csv`. Their figures get a red
> banner when the run is unstable.

**What changed:**
- **Spin-up, event and adaptation `pre` runs** (rules 13a, 15, `adapt_run_event_pre`) run the river-network swing check (`src.sfincs_run.river_network_stability`) and write `stability.csv` next to the run (alpha, largest swing, cells above `alpha_reversal_max_m`, worst cell, unstable; events also `spinup_unstable`). An unstable run logs a warning and continues; the event check no longer raises.
- **Outputs:** `flood_metrics.csv` (rules 16, `adapt_flood_metrics_pre`, `adapt_metrics_post`) gets `unstable` (run or its spin-up), `spinup_unstable`, `max_swing_m` and `alpha`. Unstable runs get a red "Check stability: ..." banner on their forcing, inundation-ratio and max-depth figures (`src.plots.stamp_unstable`); the analysis figures drawn from runs (`flood_maps`, `pre_post_floodmap`, `pre_post_heatmap`, `results_figures`) get a red footnote naming them (`analysis/_figure_style.flag_unstable`); `pre_post_heatmap`'s CSV gets an `unstable` column.
- **Rule 11:** with no stable alpha candidate the last (smallest) is kept and marked unstable (warning, banner on the round-1 figures) instead of failing.
- **`sfincs.alpha_overrides: {2433835: 0.25}`:** a basin's override is the only alpha rule 11 tries. The Ebro's calibration round is stable at 0.5, but its 100-year river event swings 2.7 m there.
- **`sfincs.spinup.dtmapout_s`** must be 3600 s, like `simulation.dtmapout`: the check compares hourly steps.

**Why:** an unstable run should be visible wherever its results are used, so it can be judged and rerun, instead of stopping the whole build.

**Effect:** no flood result changes. On the existing runs the check gives Ebro `river_100_03SLR` 0.02 m and Chao Phraya `coast_100_03SLR` 0.17 m (stable, alpha 0.25), and the alpha 0.5 test run 2.73 m at 194 cells (unstable).

**Reruns:** the Ebro from rule 11 (alpha 0.5 -> 0.25 by the override); every spin-up, event and metrics rule for the new `stability.csv`.

# 2026-11-08: inland water at the channel's Manning n (- JS)

**What changed:** rule 09 gives every land-use pixel of `landuse.water_code` (80: wide river reaches and side arms outside the channel polygons, lakes, lagoons, ponds) `river_processing.channel_manning_n` (0.03) instead of the lookup's 0.02 (`src.landuse.write_roughness_raster(water=...)`). The open sea (200) keeps 0.02.

**Why:** the river bed is fitted with n = 0.03 (rule 11). River water outside the channel polygons ran at 0.02, so the same river had two frictions and the bed was too deep for the friction the model applied there.

**Effect (model-grid roughness recomputed from the existing inputs; nothing rerun):**

| | Ebro | Chao Phraya |
|---|---|---|
| active cells whose n changes | 2.2 % | 8.5 % |
| mean change on those cells | +0.0043 | +0.0034 |
| mean n of class-80 cells | 0.029 -> 0.034 | 0.032 -> 0.038 |
| open sea | unchanged (0.020) | unchanged (0.021) |

The Ebro change sits mostly in the delta lagoons and the river's side reaches, the Chao Phraya change in scattered ponds (much of it aquaculture near the coast) and river reaches.

**Reruns:** every basin from rule 09 (`grid_align_landuse`) onward, including rule 11's calibration.

# 2026-11-08: adaptation subgrid levels and post-measure dry threshold match the baseline (- JS)

> **⚠ KIARA, PLEASE REVIEW: both fixes are in the adaptation methods.**
> `pre` measures that rebuild the subgrid (nbs_land_reclamation, water_retention,
> urban_raising, retreat) now use the baseline's 20 subgrid levels instead of
> hydromt_sfincs' default 10. The `post` measures nbs_land_reclamation,
> water_retention and pumps now dry a lowered cell at `metrics.hmin` (0.05 m)
> instead of 0 m.

**What changed:**
- **Subgrid levels (`pre`):** the four `subgrid.create` calls in `src/adaptation_method_pre.py` passed no `nr_levels`/`nrmax`, so hydromt_sfincs' defaults (10 levels) applied, against `sfincs.subgrid.nr_levels: 20` in rules 11 and 12a. They now go through one helper, `_rebuild_subgrid`, which takes `sfincs.subgrid` from rule `adapt_apply_pre`.
- **Dry threshold (`post`):** baseline and `pre` flood maps keep depth > `metrics.hmin`; the three volume-lowering `post` measures kept every cell above 0 m, so cells left with 0-0.05 m still counted as flooded.
- **`sfincs.simulation.dtmapout`** must be 3600 s (checked at startup): the river-network swing check of rules 11 and 15 compares hourly level steps.

**Why:** the pre-vs-baseline and post-vs-baseline differences should come from the measure only; a coarser subgrid table and a different flooded threshold added differences of their own.

**Effect:** no rerun yet. `pre` runs of the four subgrid measures and `post` results of the three measures change; post flooded area and urban exposure drop by the cells left at 0-0.05 m.

**Reruns:** `adapt` for strategies with those measures.

# 2026-11-06: SFINCS alpha per basin from rule 11's calibration round (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation runs take the basin's alpha.**
> The adaptation `pre` runs inherit alpha from the skeleton's `sfincs.inp`,
> now rule 11's choice per basin instead of the fixed 0.25, and
> `adapt_run_event_pre` runs the new river-network swing check of
> `15_run_event.py`, so an unstable adaptation run now fails instead of
> finishing.

**What changed:**
- **`sfincs.alpha`** is the candidate list `[0.5, 0.35, 0.25]` (was 0.25). Rule 11's calibration round 1 runs with each in turn and keeps the first stable one; rule 12a writes it into the skeleton, so spin-up, event and adaptation runs use it. Every attempt is logged and written to `diagnostics/{basin_id}_alpha_check.csv`; no stable candidate fails rule 11.
- **Instability test** (`alpha_reversal_max_m: 1.0`, `src.sfincs_run.level_reversal_m`): a river-network cell's hourly level step undone in the next hour by more than 1 m, or a level turning non-finite. Floodplain cells off the network are not looked at. A failed SFINCS run (non-zero exit, e.g. a write error) stops rule 11 with that error instead of counting as unstable.
- **Event runs** (`15_run_event.py`, also `adapt_run_event_pre`) run the same test on the cells along the clean river network and fail above the threshold.

**Why:** 0.25 was set for every basin because the Ebro river event went unstable at 0.5; basins stable at 0.5 run about twice as fast.

**Threshold, from existing runs (no new SFINCS run):** the largest hourly change does not separate stable from unstable runs (the stable Chao Phraya calibration round rises 1.34 m/h while the flood front fills the channel), the up-down swing does:

| run | alpha | largest hourly change | largest swing | cells > 1 m |
|---|---|---|---|---|
| Ebro calibration round 1, `river_100`, `coast_100` | 0.25 | 0.89 / 0.27 / 0.04 m | 0.00 / 0.02 / 0.01 m | 0 |
| Chao Phraya calibration round 1, `river_100`, `coast_100` | 0.25 | 1.34 / 0.42 / 0.61 m | 0.02 / 0.13 / 0.17 m | 0 |
| Ebro split test, 1 / 5 inflow points | 0.5 | 10.2 / 7.9 m | 2.73 / 2.91 m | 194 / 234 |

**Reruns:** rule 11 onward for every basin (new output `alpha_check.csv`, and the skeleton's alpha may change).

# 2026-11-06: compound lag and event-run length from peak travel times (- JS)

> **⚠ KIARA, PLEASE REVIEW: adaptation `pre` runs share this timeline.**
> `adapt_build_forcing_pre` runs `14_build_sfincs.py` with the same params, so
> its runs change length like the baseline runs (coast-only runs shorter, river
> runs shorter for the Ebro and slightly longer for the Chao Phraya) and need the new `event_timing` output. The Ebro surge window
> also drops from 168 h to 60 h (KGL's `window_overrides_hr`).

**What changed:**
- **New rule `event_timing` (`12d`, `src/event_timing.py`):** per basin, the time the river peak needs from the main inflow (largest bankfull discharge) to its mouth, as the walled travel time at routed bankfull discharge, and the surge peak's time from the water-level boundary to that mouth (`sqrt(g h)`). It writes `<results_dir>/{basin_id}/event_timing/{basin_id}_event_timing.csv`, from rule 11's outputs and the skeleton, with no SFINCS run.
- **Compound lag:** `sfincs.boundary_setup.compound.lag_hr: auto` sets it to surge minus river travel time, so both peaks reach the main mouth together. A number still fixes it for every basin. The per-basin `lag_overrides_hr` (Ebro −21 h, Chao Phraya −41 h, read off finished runs) is removed.
- **Event-run length:** a river event runs until its main inflow falls below bankfull (measured on the scenario's own hydrograph; `river_fall_max_hr`, at most 100 h after the peak), plus the river travel time. Every run lasts at least to the end of the surge window (60 h after the surge peak). In a compound run both forcings share one time axis and the run ends at the later of the two ends. This replaces `event_after_peak_hr` (60 h) and `event_after_peak_overrides_hr` (Chao Phraya 150 h).
- **Surge window:** `window_overrides_hr` is now empty; the Ebro's 168 h existed to keep the river's falling limb in the run, which the river tail now does.
- **Code moves:** `gravity_wave_travel` moves from `analysis/check_event_timing.py` to `src/event_timing.py`. `analysis/estimate_peak_travel.py` and its test are deleted; the rule replaces them. `analysis/lag_plateau.py` reads the lag the build uses. `flood_wave_travel_time_methods.md` describes the rule as the implemented first version and lists the run-length cap as an open item.

**Why:** the lags and tails were hand-set per basin from finished runs, so a new basin started with lag 0 and a 60 h tail. The walled bankfull estimate matched the SFINCS mouth-discharge plateau in both test deltas (`docs/river_depth_gvf.md`).

**Effect (from the existing forcing; nothing rerun):**

| | Ebro | Chao Phraya |
|---|---|---|
| river travel / surge travel | 15.8 h / 0.15 h | 58.9 h / 0.19 h |
| compound lag | −15.6 h (was −21 h) | −58.7 h (was −41 h) |
| `river_100_03SLR` run end after tref | about 332 h (was 384 h) | 471 h (was 462 h) |
| `coast_100_03SLR` run end after tref | about 174 h (was 390 h) | 270 h (was 360 h) |

- Both 100-year river events stay above bankfull beyond 200 h after the peak, so the 100 h cap sets their tails; flooding that drains after the cap is not modelled (TODO B41).
- The Chao Phraya estimate follows the main inflow. The suite's 65.5 h is the slower second inflow.
- Ebro values are approximate until rule 07d places the river peak again with the 60 h surge window.
- **Reruns:** for the Ebro, rules 07a/07d onward, including rule 11's crest calibration, which reads `surge_forcing.nc`; then every event run of both deltas.

# 2026-11-06: unused river-bed checks and switches removed (- JS)

No production result changes; each removed item was at its no-op value or reported only.
- `river_depth_modelling.calibration_q_scale` and `calibration_sfincs_settings` (sensitivity hooks for a deleted sweep, at 1.0 and `{}`): removed from the config, rule 11 and its script.
- `river_depth_modelling.bed.forward_bands_m`: removed; the forward check logs and reports p5/median/p95 only (`surface_options.csv` loses `forward_within_0.5m`).
- `src.gvf_solver.forward_network(return_capped=...)`: removed with its test; the Froude cap itself stays.

**Inflow split test (no code change):** the Ebro `river_100_03SLR` event at `alpha` 0.5, from the spin-up restart to 12 h after the river peak, once with one discharge point and once with the discharge split over five points along the first 800 m. Both blow up at the same time (inflow about 2500 m³/s). The inflow level reaches 54 m with one point and 48 m with five, the upper 7 km of gorge (1D Froude 0.3-0.5) stand at about 24 m in both, and the largest hourly step is 10.2 m and 10.8 m. Production at 0.25 stays below 16.7 m, with a largest hourly step of 0.27 m along the first 15 km. Splitting the inflow is not pursued; `alpha` 0.25 stays. Runs in `D:/GCFM_UU/scratch/discharge_split/`.

# 2026-11-06: analysis suite for the river bed, timing and boundary; analysis scripts consolidated (- JS)

**New target `analysis_suite`** (`workflow/rules/90_analysis_suite.smk`, `config/analysis_suite.yml`):
- Cross-delta figures from finished runs for the basins and coast/river events listed in the config, in `<results_dir>/figures/analysis/`.
- Every figure comes with a description `<figure>.txt`, panel letters and, on maps, land in light grey, with no titles (`analysis/_figure_style.py`; the rule is in CLAUDE.md).
- `gvf_setup/` (`analysis/gvf_setup.py`): the concept of the bed method, 1D and SFINCS Froude numbers (river event), one long profile per basin, and a scorecard of ten bed alternatives against production (`surface_options.py` gains the sea-inversion variants, depth p95/max, the crest height above the river-centre DEM and the peak Froude number; the suite no longer runs `channel_capacity.py`).
- `travel_time/` (`analysis/travel_time.py`): river peak reference points and the walled estimates at calibration and bankfull discharge.
- `upstream_boundary/` (`analysis/upstream_boundary.py`): sea reach of the SFINCS event against the steady GVF at the event and the extreme sea level.
- `depth_sensitivity/` (`analysis/depth_sensitivity.py`): opt-in, since it runs rule 11 and the build per basin and scale. The runs live in `<results_dir>/../depth_sensitivity_runs`.
- Smoke tests: `tests/unit/test_analysis_suite.py`.

**Findings on the current production runs (advection 0, `alpha` 0.25):**
- **1D Froude number:** Chao Phraya is below 0.3 everywhere except 0.4 % of nodes at Q_mean. On the Ebro, 8-12 % of nodes (the upper gorge) are between 0.3 and 0.5, and none is above 0.5.
- **Walled estimate at bankfull discharge:** 15.8 h (Ebro) and 65.5 h (Chao Phraya), against SFINCS plateau midpoints of 17.8 h and at least 54.6 h. At the calibration discharge it gives 6.2 and 40.8 h.
- **Sea reach:** the steady GVF and the SFINCS event agree within 1 km on both deltas.
- **Bed alternatives:** scored on consistency, crest demand (crest minus river-centre DEM), Froude band at the event peak and depth (worse when over 1.5 times production's). Each of the ten is worse than production somewhere, so production stays. The closest, SWOT single 20 km at bankfull (E), needs lower crests but raises the Chao Phraya peak Froude number from 0.22 to 0.46.

**Config:** `sfincs.simulation.storevelmax: 1`, so event maps carry `vmax` for the SFINCS Froude check. Existing event runs have none (TODO B40).

**Analysis scripts:**
- Renamed to topic names: `_basin_inputs`, `bank_freeboard`, `gvf_gap`, `slope_floor`, `surface_options` (surfaces now in `figures/analysis/surfaces/`), `surface_stages`, `depth_sensitivity`, `lag_cooccurrence`.
- Deleted: the one-off phase scripts, `mc_peak_travel.py`, `benchmark_peak_travel.py` with its test, `channel_capacity.py` (overflow at Q_mean is no longer a criterion; TODO B38 with it), the synthetic trench `advection_channel.py` with its test and `alpha_stability.py` (an `alpha` check in rule 11 is to replace it), and `benchmark_upstream_boundary.py` (the suite's GVF-vs-SFINCS-event comparison replaces it; TODO B31 closed).
- The phase reports, the test-and-implementation plan and `docs/readout_river_depth_gvf.md` are merged into `docs/river_depth_gvf.md`.

**Review summary:** `docs/river_depth_review_summary.md`: a self-contained summary of the method, findings, weaknesses and open questions, for an outside review against the literature.

**TODO:** B34 removed (resolved by the settling-time run length; 0 cells still rising); B38 repointed; B40 added.

# 2026-11-06: river peak travel and surge reach on the production model (- JS)

**Analysis only; pipeline code, config and results unchanged.** Report: analysis/timing_boundary_report.md.

**Calibration settling with advection 0** (rule 11 `steady_check.csv`): round 1 settles by 21 h (Ebro, 65 h run) and 171 h (Chao Phraya, 219 h run), with no cells still rising. `settle_factor` 1.75, measured with advection 1, still holds.

**River peak travel** (`peak_lag.py`, `lag_plateau.py`, `estimate_peak_travel.py` on the advection-0 runs):
- **Ebro:** inflow to mouth 16.3 h in SFINCS, against 6.2 h walled (rule 11) and 1.5-5.6 h from 1D celerities. Plateau-midpoint lag -17.7 h against the configured -21 h (tau95 10 h).
- **Chao Phraya:** the mouth discharge plateau is open-ended. The lag is -54 h or later, against the configured -41 h (tau95 36 h). Only 1237 of 9206 m3/s leaves through the main mouth at its peak.
- Both configured lags stay. The walled estimate's error does not reach production, since the settling time sets the calibration run length.

**Surge reach** (new `analysis/surge_reach.py`): coastal run zsmax against the spin-up end level along each forcing mainstem, with `testing.upstream_boundary_check` thresholds.
- **Ebro:** reach 53 km; forcing point at 65 km, margin 12 km.
- **Chao Phraya:** reach 198 and 275 km; forcing points at 265 and 294 km, margins 66 and 18 km.
- No rise at any forcing point. The reach is within 2-4 km of the earlier steady SFINCS benchmark.

**TODO B32** reworded: the Chao Phraya river run ends on the mouth plateau.

# 2026-11-05: pre/post response figures plot the events chosen in EVENT_ORDER (-KL)

- `analysis/pre_post_response_figures.py`: `EVENT_ORDER` now selects the events
  to plot, and other events in `metrics_comparison.csv` are dropped. Before,
  any event missing from the list (the new `*_100_03SLR` runs) stopped the
  script with `ValueError: 'coast_100_03SLR' is not in list`.
- Outputs computed over the selected events add their return period and SLR
  to their names (`EVENT_TAG`, e.g. `_100_03SLR`): the scale-response
  figures, the urban risk-reduction table, both Kendall tau-b tables and the
  bump chart. 100-yr and 500-yr selections no longer overwrite each other.
  `EVENT_LABELS` gains the 100-yr events.
- `SCATTER_EVENTS` is the coastal event in `EVENT_ORDER` instead of a fixed
  `coast_500_03SLR`, which stopped the script when only 100-yr events were
  selected.

# 2026-11-05: depth sensitivity on the advection-0 baseline, alpha stability search, GESLA check (- JS)

**Analysis only; pipeline code, config and results unchanged.**

**Depth sensitivity rerun** (`phase1_depth_sensitivity.py`, analysis/phase1_report.md 1.9). Beds × 0.7 and × 1.3 against the advection 0 / `alpha` 0.25 baseline, scenarios `coast_100_03SLR` and `river_100_03SLR`:
- **Ebro river:** flooded area +4 % / **−64 %** (178.6 → 63.4 km² at × 1.3); urban exposed 4.9 / 3.4 / 0.5 km².
- **Ebro coast:** area unchanged, volume −6 % / +6 %.
- **Chao Phraya coast:** area −5 % / +6 %, volume −13 % / +13 %, urban exposed 603 / 650 / 720 km².
- **Chao Phraya river:** +1 % / −3 %. The −30 % / −26 % against the advection-1 baseline was that baseline's backwater.
- Bifurcation splits stay within 0.05 at both scales, apart from the accepted 44306300275.

**Alpha stability search** (new `analysis/phase2c_alpha_stability.py`, analysis/phase2_report.md 2c):
- `phase2_advection_channel.build_case` gains options for the ramp time, bed drops, inflow position and spread, and extra `sfincs.inp` keywords. Its defaults build byte-identical models.
- On the synthetic trench, no ramp, bed-step, inflow, cell-size, `theta`, `wiggle_suppression` or `viscosity` setting replaces the small `alpha`.
- `alpha` 0.35 is stable in every 100 m case, one step below the first failure (0.4). It is untested on a real event, so `sfincs.alpha` stays 0.25.
- `event` and `event-compare` rerun a finished event with other `sfincs.inp` keywords, for that test.

**GESLA storm-tide check** (analysis/phase6_report.md 6.2): GTSM matches the Tarragona gauge (13 years) within 0.03 m on the median annual maximum and the 10-year level. Chao Phraya has no usable gauge.

**TODO B39:** coast-only scenarios carry the river's rising limb in their forcing length; the storm tide crosses the delta within hours, so their event runs could be several times shorter.

# 2026-11-04: sea inversion of the river bed as an option (- JS)

**New option:** `river_depth_modelling.bed.bed_method: manning | manning_sea_inversion` (default `manning`), with `slope_resolved_min: 3.0e-5` and `inversion_width_exponent_fallback: 0.4`.
- On connected nodes with a slope at or below `slope_resolved_min` that reach the sea, the depth becomes c·W^b.
- c is set so that the GVF level from the sea meets the surface at the resolved nodes next to them.
- `RiverBed.inverted` and the node table's `inverted` column mark those nodes.

**Why the default stays** (analysis/phase4_report.md, `analysis/phase4_capacity.py`). Channel capacity (Q_cap, the discharge at which the GVF level reaches the bank top) and the inversion settle Phase 4:
- **Bankfull discharge:** the inversion needs a channel 35–40 m deep in the flat lower reaches. A 1.5-year flood cannot sit below the mean-stage surface.
- **Period-median discharge:** the depths are plausible (3 m and 8.5 m), but on Chao Phraya 428–629 nodes cannot carry the mean discharge within their banks.
- **Result:** both gates fail, and `design_discharge: bankfull` and `bed_method: manning` stay.

**Results unchanged:** the defaults are the old behaviour.

# 2026-11-04: SWOT surface source, single fit and period-median discharge as options (- JS)

**New rule-10 options** under `river_processing.water_surface`; the defaults are unchanged:
- `surface_source: fathom | sword_swot`, with `swot_min_obs: 10` and `swot_max_mad_m: 3.0`;
- `surface_fit: two_scale | single`, with `single_smoothing_m: 20000`.

With `sword_swot`, the fit starts from SWORD v17c's SWOT node levels (`wse_obs_p50` + rule 06's EGM2008 → GOCO06s offset), via `sword.read_swot_node_levels`. The node table gains `level_source_m` and `level_source`. Rule 10 takes the SWORD regions, the geoid offset and the domain as new inputs.

**New design discharge:** `design_discharge: period_median`, the GloFAS daily median from `period_start: 2023-07-01` to the series end (`river_bed.period_median_discharge`).

**Why the defaults stay** (analysis/phase3_report.md):
- Ebro's 1 m offset from SWOT is in FathomDEM's raw medians on the incised upper reaches: +1.7 m in the gorge, +0.9 m on reach 051.
- On the Chao Phraya main stem, FathomDEM stands 2–5 m above SWOT over 130 km.
- Even so, no SWOT option halves the share of nodes on the slope floor (Ebro 0.29 → 0.26–0.43, Chao Phraya 0.25 → 0.36–0.40).
- The forward check passes on both basins only with the SWOT single fit and the period-median discharge: median 0.02 / 0.17 m at 40 km.
- That combination goes to Phase 4.
- The 0.5 m spread threshold proposed in the plan would reject 65 % of Ebro's SWOT nodes and 99 % of Chao Phraya's.

**Results unchanged:** the defaults are the old behaviour, and 397 unit tests pass.

# 2026-11-04: rule 11 checks the discharge split at bifurcations (- JS)

**Bifurcation check.** Rule 11's round 1 now always sets SFINCS cross-sections across each arm of every bifurcation on the seeds' widest paths. This replaces the `crosssections` diagnostic key with `river_depth_modelling.bifurcation_check`.
- It compares SFINCS's end-of-run share per arm with the share the calibration discharge was routed with, and writes `round1/bifurcation_split.csv`.
- It stops when the two differ by more than `max_share_error: 0.05`.
- The fix is to correct the river network there, or to set the new `river_processing.split_override`. That key holds `{reach: {arm: share}}` and is applied in rule 08, the river bed and rule 11's routing.

**Why.** On the steady Chao Phraya round 1 with advection off (analysis/phase5_report.md), three of the four bifurcations match the width share to within 0.02; under advection 1 two were reversed. The fourth, 44306300275, is off by 0.18: SFINCS gives 0.55 / 0.45, the width rule 0.37 / 0.63.
- Its two arms form a 60 km loop whose SWORD alignment at the junction sends the flow straight into the narrow arm.
- That reach is listed in `bifurcation_check.accepted` until the network is revised (TODO B37).
- The planned hydraulic split was dropped. The round-0 bed is hung below the observed surface at whatever share an arm gets, so the 1D model accepts any split.

**Results unchanged.** The override is empty and the check only reads output, so round 0's node table is byte-identical on 2433835 and 3279946.

# 2026-11-04: river-bed solver constants in config (- JS)

- `river_processing.river_depth_modelling.bed` gains four keys that were hard-coded in `src/river_bed.py` and `src/gvf_solver.py`, all at their old values:
  - `bathymetry_margin_m: 0.1`
  - `froude_cap: 0.95`
  - `gvf_max_step_m: 50`
  - `forward_bands_m: [0.5, 1.0]`
- `gvf_solver.forward_network` passes `max_step_m` through to the reach integration.
- Results unchanged: rule 11's round-0 node table and forward-check summary are byte-identical before and after on 2433835 and 3279946.
- Two constants from the plan's list stay in code because the pipeline never reaches them:
  - `h_dry_m` only acts on reaches without discharge, which `forward_network` does not integrate;
  - `burn_river_channel`'s `margin_m` is ignored when a target grid is given, and rule 11 always gives one.
- Rule 11's `bed` params changed, so Snakemake reruns rule 11 on its next run.

# 2026-11-03: NbS pre runs: retention inlet snapped onto the levee; metrics on baseline land (-KL)

- **Retention inlet (`adaptation_method_pre.apply_water_retention`):** the
  inlet trace lies 2-80 m (mostly 15-30 m) beside the river levee, beyond
  `apply_river_levee`'s 2 m match, so no levee segment was lowered: a 2.57 m
  weir was added next to the 2.82-4.02 m levee, which still held the river
  back. The existing levee segments whose midpoint lies within the new
  `inlet_snap_distance` (default 100 m) of the trace are now lowered by
  `inlet_sill_below_crest` instead (Ebro: 31 segments on both banks, 3.1 km,
  for the 2.7 km trace, which follows both banks; crest 2.82-4.50 ->
  2.62-4.30 m). Raises when no levee is near the zone or the trace.
- **Pre metrics on baseline land (`16_flood_metrics.py`, rule
  `adapt_flood_metrics_pre`):** land `nbs_land_reclamation` reclaims from the
  sea counted as land, and it floods: `NbS_protect_open_1` grew the land area
  from 353 to 443 km2 and added ~103 km2 / 0.078 km3 of flooding on the new
  foreshore (coast and compound). Metrics of every `pre` run are now masked to
  the skeleton's `land_bed_level.nc`; the `water_retention` zone stays
  excluded as before. The written `max_flood_depth.tif` is unchanged.
- **Results:** not yet rerun; `NbS_protect_open` `pre` needs `adapt_apply_pre`
  onwards for the inlet, every other `pre` strategy only
  `adapt_flood_metrics_pre`.

# 2026-11-03: lagoon storage behind the advance barrier in post-processing (-KL)

- **Why:** the PRE advance run models the lagoon between the offshore barrier
  and the coast, which holds river water the pumps cannot discharge and coastal
  water overtopping the barrier before either reaches land. POST sent all of it
  onto land.
- **What changed:** new measure `lagoon_storage` (`config/measures.yml`,
  postprocessing only; unscaled `locations`, `width` [m], `depth` [m]), added to
  `advance` after `pumps` with `{basin_id}/coastline_for_lagoon.geojson`,
  2000 m and 0.1 m (measured barrier-to-coast distance in the Ebro: mean
  2.1 km, median 1.7 km). `adaptation_method_post.apply_lagoon_storage` takes
  coastline length x width x depth off the class 1-3 flooding that
  `offshore_barrier` and `pumps` leave, as one uniform layer, so river and
  overtopping water share one storage. The PRE function returns the model
  unchanged (the barrier's weir already encloses the lagoon). `docs/methods.md`
  describes it; `docs/data.md` regenerated (also adds the missing
  `water_retention_inlet.geojson` row).
- **Results (Ebro, 50.1 km coastline -> 10.0 Mm3; class 1-3 volume left after
  POST, Mm3):** `coast_100_03SLR` `_04`/`_09` (barrier overtopped) 262.2 ->
  252.2; `river_100_03SLR` `_04` 63.0 -> 53.0, `_09` 36.9 -> 26.9;
  `compound_100_03SLR` `_04` 271.6 -> 261.6, `_09` 126.2 -> 116.1. `_1`
  unchanged at 0 (barrier holds, pumps match the peak discharge). At `_04` the
  unpumped river volume (~920 Mm3) is far above what the open-mouth flood map
  holds, so the lagoon there reduces the map's capped volume, not the real
  excess.

# 2026-11-03: SFINCS advection off, time-step factor 0.25 (- JS)

- **What changed:** new keys `sfincs.advection` (default 0) and `sfincs.alpha` (default 0.25), set by rules 11 and 12a. Spin-up, events and adaptation inherit both from the skeleton. Before, nothing set them and SFINCS's defaults applied (advection 1, alpha 0.5).
- **Why alpha 0.25:** with advection off and alpha 0.5, the Ebro `river_100_03SLR` event went unstable above about 2500 m³/s. The level at the inflow cell swung 5-9 m per hour up to 54 m, and the backwater raised the upper gorge to a flat 24 m. At alpha 0.25 the inflow level rises smoothly to 16.7 m (largest hourly step 0.19 m). Moving the inflow 1.6 km into the domain changes nothing at alpha 0.25 and does not cure the swings at 0.5. The synthetic trench is stable at 0.25 and reaches normal depth within 0.01 m. Events take about twice as long.
- **Why:** with advection on, steady channel levels stood well above the 1D GVF profile. Of the settings tested in the Ebro sweep (`analysis/phase2_ebro_sweep.py`), only advection off closes the gap:
  - Ebro median 0.76 → 0.19 m.
  - Steady Chao Phraya median 3.43 → 0.25 m.
  - The Chao Phraya central-branch constriction (+7 m) disappears, and with it the backwater into the narrow arms.
- **Check against an exact answer:** a synthetic trench at normal depth (`analysis/phase2_advection_channel.py`) settles at the same level with advection on or off when aligned with the grid. With advection on it stands +2.3 m too high on a 45° staircase and +8.7 m on a meander at 3000 m³/s; with advection off, +0.8 and +1.1 m. The added head comes from the cell path turning, not from physics.
- New pytest marker `needs_sfincs` for tests that run the SFINCS binary; off by default.
- **Results moved** (100-year, 0.3 m SLR, against advection 1 / alpha 0.5; `analysis/phase2_report.md`):
  - Calibrated crests, median: Ebro 4.27 → 3.73 m, Chao Phraya 11.15 → 9.58 m.
  - Ebro coast: unchanged (area 260.4 km², volume −0.1 %).
  - Ebro river: area 173.1 → 178.6 km² (+3.2 %), volume −10.1 %. Max depth 26.8 → 11.4 m; the old maximum was a pile-up at the inflow.
  - Chao Phraya coast: area 1866 → 1937 km² (+3.8 %), volume +1.0 %.
  - Chao Phraya river: area 1553 → 1099 km² (−29.3 %), volume −28.6 %; the advection backwater no longer floods the upper delta.
  - Main-path gap at the upstream 20 %: Ebro 0.97 → 0.24 m, Chao Phraya 6.59 → 0.07 m.

# 2026-11-02: 1D-2D gap per reach and branch (- JS)

- **What changed:** new `analysis/phase2_gap_slope.py`. Per reach it computes the slope excess (SFINCS minus 1D level against distance to the sea), the path ratio and the width in cells. It plots the gap per centreline cell on a map, and the gap and levels along the network as one line per reach, with each cell's distance taken from its own reach's nodes. Diagnostic only.
- **Why:** to test whether the grid staircase causes the steady 1D-2D gap.
- **Result:**
  - No staircase: slope excess does not correlate with path ratio (Spearman −0.05 on Chao Phraya).
  - On Chao Phraya the gap follows the discharge each branch gets in SFINCS relative to its width share. A constriction on the central branch at 222-255 km raises the junction at 280 km by 7 m. The narrow western and middle arms carry 1.9-2.0 times their 1D discharge and stand 6-7 m high. The separate eastern inflow stands +1 m, like Ebro.

# 2026-11-02: observed surge-river peak timing (- JS)

- **What changed:** new `analysis/phase7_lag_cooccurrence.py`. It pairs GTSM surge peaks with GloFAS discharge peaks (1979-2024) within ±7 days and compares the lag with the configured compound lag. Diagnostic only; no config or rule change.
- **Why:** to see whether the configured lags describe observed events or a design worst case.
- **Result:**
  - Chao Phraya: surge peaks fall in Nov-Mar and river peaks in Aug-Oct, with no pair in 46 years.
  - Ebro: 20 % of surge peaks are followed by a river peak, median +89 h later, beyond the hydrograph's 95 % half-width of 14 h.
  - The configured lags (-21, -41 h) are therefore the aligned worst case (`analysis/phase7_report.md`).

# 2026-11-02: calibration run length from the diffusive settling time (- JS)

- **What changed:** rule 11's calibration run length is now
  `ramp_hr + max(T_walled, settle_factor x L^2/D) + calibration_margin_hr`
  (`run_length.method: settle`, `settle_factor: 1.75`). Before, it was
  `ramp_hr + T_walled + margin` (method `walled`, still available).
  - L^2/D is the diffusive settling time of the walled profile, with
    D = Q/(2 W S) (`src.river_profile.settle_time_hr`).
  - `steady_check` compares 12 h mean levels (`window_hr: 12`, was 3) and
    writes `round{i}/steady_check.csv` with the time each cell took to settle.
- **Why:** T_walled is when the wave front reaches the coast, not when the
  levels behind it stop rising. In 362 h test runs, Chao Phraya's river-bed
  nodes settled at 177/203 h (p50/p90). The 59 h walled run stopped 1.87 m
  (median) and 5.18 m (p90) below the steady levels, and the crests were set
  from those levels. Ebro settles at 24 h. The factor 1.75 is set by Chao Phraya;
  Ebro alone would need 0.67. Single-hour snapshots flagged the ±0.5-2 m hourly
  noise on Chao Phraya's steep upstream reach as rising, hence the 12 h means.
- **Effect** (scenarios 100_03SLR, plan results root; `analysis/phase6_report.md`):
  - Ebro: unchanged (crests identical, coast flooding identical, river +2 %).
    The run length goes from 25 to 65 h.
  - Chao Phraya: the run length goes from 59 to 219 h; rule 11 takes 98.5 min
    instead of 33.4 min. Crest median rises from 6.7 to 9.1 m. Flooded area
    falls by 8 % for coast (2037 to 1866 km²) and by 34 % for river (2366 to
    1553 km²). The 1D-2D gap median rises from 0.56 to 3.43 m: the steady 2D
    channel stands well above the 1D GVF profile.
  - The main-mouth discharge plateau now closes (315-391 h). Its midpoint lag of
    -40.7 h matches the configured -41 h.

# 2026-10-31: mouth closure walks upstream; pumps across the closure; analysis scripts (-KL)

- **Mouth closure (rule 12c, `src.adaptation_lines.mouth_closures`):** where
  SWORD carries the river on past the coastline, no crossing at the outlet
  reaches land, and the mouth was left open (Chao Phraya). The anchor now walks
  upstream (up to `adaptation.lines.max_walk_m`) to the first crossing no wider
  than `max_width_factor` x the reach width, then takes the narrowest within
  `refine_m` beyond it. The report gains `anchor_moved_upstream_m`.
- **Pump lines:** `pumps_per_mouth` straight lines perpendicular to the
  closure, spread evenly along it, `pump_half_length_m` either side, instead of
  the river centreline from `pump_upstream_m` upstream. `apply_pumps` already
  splits the discharge over the lines. Rule 12c and the protect_closed runs
  rebuild on every basin; the Ebro's pump line changes shape.
- **Rule 12c active mask:** read from the skeleton's grid instead of
  `gis/mask.tif`. hydromt_sfincs writes the GIS copy north-up, while
  `landuse_on_grid.tif` and the model grid are y-ascending, so the grid check
  failed and rule 12c never ran (Ebro: same 87,115 active cells; one mouth,
  closed and sealed with a 600 m closure, 1 pump).
- **Rule 12c output folder:** the `auto/<name>` lines, `adaptation_lines.gpkg`
  and `build_info.json` now go to `<adaptation_data_root>/{basin_id}/`, next to
  the basin's hand-drawn measure files, instead of
  `<results_dir>/{basin_id}/adaptation_lines/` (still used when
  `adaptation_data_root` is not set, so preprocess/build do not require it).
  `figures/60_adapt_lines.png` stays under results.
- **Analysis:** `results_figures.py` adds the urban risk-reduction table PRE vs
  POST and Kendall's tau-b tables (replacing Kendall's W in the bump chart),
  new bump-chart order and adaptation-wheel colours, and drops the basin
  comparison of return-period curves. `domain_figures.py` adds a 1 m
  elevation-class map. New `flood_depth_maps.py`: one depth map per event for
  the no-adaptation runs.


# 2026-10-31: calibration sea ramped to the storm tide and held (- JS)

- **What changed:** rule 11's rounds 1-2 now ramp every sea station from the
  calm level to its storm tide at the coastal protection RP over `ramp_hr`
  (the rivers' half-cosine), then hold it to the run end. Before, they used the
  event runs' storm-tide hydrograph (tide plus surge shape), peaking at
  `ramp_hr + T_walled` and blended in over `ramp_hr`. The sea still starts
  calm; the rivers are unchanged.
- **Why:** the hydrograph touched each design peak for about one hour at the
  boundary, too short to fill bays and lagoons to that level or to stand at the
  dike. It also tied the surge timing to `T_walled`, which is still being
  benchmarked. On the low-RP, high-tide basins the boundary was mostly a tide
  swinging 3-4 m below the calm level (1416812 RP 3, 1475442 RP 2).
- **Effect on the boundary** (current `surge_forcing.nc` and walled travel
  times, 7 basins; 1248635 skipped, its stored travel time predates the canal
  fix): the peak level is reached in both. Hours within 1 cm of the peak go
  from 1 (2433835: 3) to 15-54 h, 71-90 % of the run.
- **Expected effect on crests:** coastal and lower-river crests rise or stay
  the same, since round 1 now holds the design storm tide until the river
  arrives. Not yet run: rerun rule 11 on every basin.

# 2026-10-31: lag-vs-plateau figure for the compound lag (- JS)

- New `analysis/lag_plateau.py` (writes
  `<results_dir>/figures/analysis/lag_plateau_<coast>_<river>.png/.csv`). At the
  main mouth, the tide-filtered (signed) river discharge does not peak but
  plateaus, so the script reports the span within 98% of its maximum and
  the lag that puts the surge peak at its midpoint, next to the configured
  lag, with the coastal run's mouth level shifted to both.
- 100-yr, +0.3 m SLR: Ebro plateau 216-258 h at ~3208 m3/s (inflow peak
  216 h, 3739 m3/s), midpoint lag -21 h (config -12); Chao Phraya plateau
  from 293 h at ~1024 m3/s, still on at the end of the filter window
  (426 h; inflow peak 312 h, 9206 m3/s), midpoint lag <= -47 h (config -41).
  `compound.lag_overrides_hr` set to `{2433835: -21, 3279946: -41}` (from
  -12/-41): Ebro's surge peak at the plateau midpoint (237 h), Chao
  Phraya's at 353 h, inside its plateau. Only compound runs (surge and river
  RP both set) rerun.

# 2026-10-30g: Chao Phraya event runs last 150 h after the last design peak (- JS)

- New `sfincs.boundary_setup.event_after_peak_overrides_hr` (per basin id, read
  by `event_after_peak_hr()` in `workflow/rules/00_common.smk`), set to
  `{3279946: 150}`; other basins keep `event_after_peak_hr: 60`.
- Why: in `river_100_03SLR` for 3279946 the run ended at 372 h (inflow peak 312 h
  + 60 h). The Godin-filtered main-mouth discharge was still rising at the
  last valid filter time (~336 h; 998 -> 1023 m3/s from 288 to 336 h, vs
  9206 m3/s inflow), so `analysis/peak_lag.py` reported the end of the
  record as the mouth peak (lag -20 h). CP event runs now end at >= 462 h;
  rule 14 and later rerun for that basin.

# 2026-10-30e: CI pins hydromt 1.3.1 (- JS)

- The CI unit-test job pip-installed `hydromt` unpinned and got 1.4.1.
  `src.hydromt_sfincs_patch.patch_nearest_extrapolation` refuses any version
  other than 1.3.1, so `test_nearest_extrapolation_patch_matches_griddata_nearest`
  failed (1 of 376). `.github/workflows/ci.yml` now installs `hydromt==1.3.1`,
  the version `environment.yml` pins. Checked by running the suite in a venv built
  from the CI pip list: 1 failed before the pin, 376 passed after.

# 2026-10-30f: Muskingum-Cunge peak-travel test (- JS)

- **`analysis/mc_peak_travel.py`:** routes a river run's inflow down the
  mainstem with three-point variable-parameter Muskingum-Cunge on compound
  sections (channel; floodplain from the conditioned DEM, gated by the
  skeleton's weir crests or open) and compares with the SFINCS mouth section.
  Ebro `river_100_03SLR` (64 km): MC peak travel 7.8 h (channel), 7.0 h
  (crests), 14.2 h (open), attenuation <= 1.2 %; SFINCS 7.2 h raw, 12.2 h both
  Godin-filtered, -13 % to -14 %. The SFINCS rising limb follows MC up to
  ~3200 m3/s, then stays flat for ~2 days, so the mouth peak hour is poorly
  defined.

# 2026-10-30d: event timeline set in rule 14 from the compound lag; tide runs on (- JS)

- **Event timeline (rule 14, `src.sfincs_run.event_timeline`):** the river
  keeps rule 07d's place after the restart; with a surge and a river RP the
  surge peaks `compound.lag_hr` before it (> 0 delays the river), a surge
  alone right after its blend and half-window. Runs end
  `boundary_setup.event_after_peak_hr` (60 h) after the last design peak.
  Rule 14 builds its own time axis, so a new lag rebuilds the event runs only,
  not rule 07d or the crest calibration (rule 11). The river shift of the
  compound lag is gone in storm-tide mode.
- **Tide beyond the window:** `src.surge.periodic_tide` repeats the average
  tide with its own period (11-26 h autocorrelation peak) instead of holding
  its edge value, so it lasts through the river flood.
- **Restart blend:** the boundary blends from the restart's calm level into
  the event (tide included) from the event start with a half-cosine weight
  over `hydrograph.ramp_hr`.
- **`analysis/peak_lag.py`:** lag = surge travel - river travel to the mouth,
  independent of where each run places its peak.
- `sfincs.spinup.spinup_overrides_days`: `3279946: 6`;
  `compound.lag_overrides_hr`: `2433835: -12`, `3279946: -41` (placeholders
  until `peak_lag.py` has run).
- `spinup_days()` keeps the configured value's type, so an int `spinup_days`
  does not show up as a changed rule-07d param.

# 2026-10-30c: spin-up at mean conditions with SLR; per-basin spin-up and lag; mouth outputs (- JS)

- **Spin-up scenario:** `sfincs.spinup.scenario` (`mean_03SLR`) sets the
  spin-up's SLR: the sea is held at each station's calm level + its `slr_m` x
  fingerprint (tide-averaged), the rivers at their mean discharge. It must be a
  mean-conditions scenario (river `Mean`, surge `Tide` or null).
  - Event boundaries ramp the SLR term from the spin-up's to the scenario's
    over `slr_ramp_hr` (`src.surge._ramp_in_slr`), so a 0.3 m scenario
    restarts without a step and without a ramp.
- **Per-basin spin-up length:** `sfincs.spinup.spinup_overrides_days` sets a
  basin's spin-up and, with it, its forcing lead-in (rule 07d), which the event
  run must match. The restart is renamed to the fixed `spin_up/sfincs.spinup.rst`.
- **Per-basin compound lag:** `compound.lag_overrides_hr` (> 0 delays the
  river).
- **River mouths:** the skeleton adds an obs point and a cross-section
  (`sfincs.crs`) `observation_points.mouth_upstream_m` (1 km) up every mouth
  reach (rule 10's mouth nodes; `src.river_depth_calibration.mouth_sections`),
  inherited by every event run, and writes `<basin>_mouths.gpkg`.
- **`analysis/peak_lag.py`:** surge and river peak arrival at every mouth from
  a coastal-only and a river-only run (default `coast_100_03SLR`,
  `river_100_03SLR`; river discharge tide-filtered) and the lag that makes
  them coincide at the main mouth.
- The forcing (rule 07d) of a basin with a spin-up override, the skeleton, the
  spin-up and every event run rebuild.

# 2026-10-30b: crest calibration against the storm-tide hydrograph; held sea only for timing (- JS)

- **Rule 11 sea boundary:** rounds 1 and 2 force every station with the event
  runs' storm-tide wave (`src.surge.storm_tide_event` at the coastal protection
  RP), peaking at `ramp_hr + T_walled`, when the calibration discharge reaches
  the coast, and blended in from the calm level over `ramp_hr` with the rivers'
  half-cosine ramp (`src.river_forcing.cosine_ramp`).
  - Replaces the sea held at the storm tide from t = 0. Crests now see the
    wave production sends, including its tide.
  - The sea starts calm; sea and channel cells are no longer raised to the
    storm tide at the start.
- **Timing check:** `analysis/benchmark_peak_travel.py --run <basin>` copies
  round 1, holds the sea at each boundary point's peak, raises the wet initial
  cells to it and reruns SFINCS in `<results_dir>/../scratch_peak_travel/`; the
  benchmark reads that run instead of round 1.
- Rule 11 and everything after it rerun on every basin.

# 2026-10-30: attribution class 4 from the crest calibration run, not the spin-up (- JS)

> **⚠ KIARA, PLEASE REVIEW: this changes the adaptation module's results.**
> Water-retention sizing (`baseline_excess_volume`) and every post-processing
> measure that clears attribution classes 1 to 3 (levees, offshore barrier,
> pumps, retention) are affected. Revert or adjust if this does not match your
> intended definition.

- **What changed:** class 4 of the attribution mask is now every pixel wet in
  rule 11's last crest calibration round (round 2 with `verify_crests`, else
  round 1). That run carries the design discharge (FLOPROS riverine RP) and the
  coastal storm tide, held by the dikes. Before, class 4 was every pixel wet in
  the spin-up (mean discharge, calm sea).
- **Why:** class 4 is left out of `baseline_excess_volume` and of the
  post-processing removals. With the spin-up as reference, all in-channel water
  between the mean-flow channel and the dike crest counted as river flooding
  "in excess", which oversizes water retention. The calibration run is what the
  embanked system holds at its protection standard, so the excess is now the
  water beyond that.
- **Effect** (2433835 `default` run, hmin 0.05 m): class 4 grows from 15.35 to
  20.59 km²; flooding outside class 4 falls from 254.87 to 249.65 km² and from
  278.6 to 267.7 Mm³ (-3.9%). The full `baseline_excess_volume` was not
  recomputed: no counterpart runs exist on this machine.
- **Caveats:** pixels are excluded whole, so in-channel water ABOVE the design
  level in a larger event still drops out (only the overflow onto the floodplain
  counts); the reference run is at present-day sea level, while the scenarios
  add 0.3 m. The label in the attribution figure is now "Embanked water".
- Rule `attribution_mask` now reads the calibration round's `sfincs_map.nc`
  instead of `spin_up/sfincs_map.nc`; its intermediate raster is
  `calibration_max_flood_depth.tif` (was `spinup_max_flood_depth.tif`).

# 2026-10-30: adaptation_modelling (PR #17) merged into the restructured pipeline (- JS)

> **⚠ KIARA, PLEASE REVIEW** the points where this merge departs from your
> branch: the run-event animation and `flood_timeseries.csv` are gated by
> `analysis: true` instead of `animation_scenarios`/`timeseries_scenarios`;
> `inlet` is resolved like `locations` (`{basin_id}/...`); the attribution
> counterparts use this branch's `_yr` keys and no `discharge_multiplier`.

Kiara's changes of 2026-10-21 to 2026-10-27 (entries below, `-KL`) were
written against the old layout. Where they live now:

- **Levees raise today's profile** (`raise_by`): `src/adaptation_scaling.py`,
  `src/adaptation_method_pre.py`. Kinds use this branch's names
  (`max_coastal_water_level`, `max_river_water_level`).
- **Retention inlet**: `apply_water_retention(inlet=...)`. `inlet` is a
  file param resolved like `locations` (`src.adaptation_strategies.FILE_PARAMS`,
  `{basin_id}/` and `auto/` forms). `config/adaptation_strategies.yml` now
  references `<adaptation_data_root>/{basin_id}/water_retention_inlet.geojson`,
  which is not on this machine yet: `NbS_protect_open_*` stops at a missing
  input until it is added.
- **Pumps**: preprocessing splits the total capacity over the pump lines;
  postprocessing limits the river + compound flood volume to the unpumped
  river volume.
- **Post river levee**: compares against the max zsmax along the levee line.
- **Chained subgrid measures**: in `17b_adapt_pre.py`.
- **Adaptation lines**: the seaward tail cut and the nearest-water fallback
  are in `src/adaptation_lines.py` (rule 12c), not `tools/build_adaptation_lines.py`.
- **Attribution counterparts**: one driver at the scenario's level, the other
  at mean conditions (`surge_rp_yr: Tide` / `river_rp_yr: Mean`), same `slr_m`.
- **Scenarios**: `mean_03SLR` and `storm_gloria` added; `compound_100`
  renamed to `compound_100_03SLR`; `coast_only_100`, `river_only_100` and
  `compound_500` removed.
- **Run-event animation and `flood_timeseries.csv`**: these are now
  `analysis: true` outputs of rules `run_event` and `adapt_run_event_pre`,
  not the PR's `animation_scenarios` / `timeseries_scenarios` lists, so a
  plain build skips both (about 12 min per run).
- **Analysis scripts**: ported into this branch's `analysis/` scripts and
  conventions. `analysis/csi_pre_vs_post.py` is removed, as the PR removed its
  source; `pre_post_heatmap.py` and `pre_post_floodmap.py` replace it.

New unit tests cover `raise_by`, the levee crests, the unpumped volume, the
seaward tail cut and the inlet path. Dry runs: preprocess 15 jobs, build 21
(23 with `analysis=True`, as before the merge), adapt `advance_1` on
`compound_100_03SLR` 34.

# 2026-10-30: SWORD reach lines oriented downstream in rule 02 (- JS)

- **Why:** SWORD v17c draws every reach from its downstream to its upstream end
  (all 448 rule 02 reaches in the 8 basins). Rules 07d, 10 and 11 reversed
  them in memory, but rule 08's T-junction fix ran on the lines as drawn, so it
  matched the wrong reach ends.
- **Change:** `src.sword.read_sword_reaches` reverses upstream-running lines
  after the clip (`orient_reaches_downstream`), so `river_network.gpkg` runs
  downstream; the later in-memory checks flip nothing.
- **Effect** (rules 02 and 08 rerun into scratch, all 8 basins):
  - rule 02: the same reaches and attributes, every line reversed;
  - rule 08: T-junction fixes now 8 on 1248635 (was 3, all at the
    wrong end), 4 on 1416812 (was 0), 2 on 3279946 (was 0); tails 19-64 m
    moved onto the downstream reach. 30 reaches change shape (21, 5, 4); reach
    ids, discharge, flags and delta outflow points are unchanged;
  - 1475442, 2209166, 2433835, 2444235, 620947: geometry reversed only.
- Every basin reruns from rule 02.

# 2026-10-30: calibration sea held at the storm tide; walled travel time benchmarked on it (- JS)

- **Held sea in rule 11:** calibration rounds 1 and 2 hold every sea station
  at its storm tide at the coastal protection RP from the start, instead of
  ramping it from the calm level over `ramp_hr`.
  - Sea and river channel cells start no lower than the highest station's
    storm tide (`src.water_surface.raise_wet_cells_to`). Only the rivers ramp.
  - With the ramped sea, the level at the mouth reached its half rise at
    3.0–4.5 h on all 7 basins, the sea ramp's own midpoint. The sea's rise also
    ran up the channels (3279946: about 150 km), so the river's arrival at the
    mouth could not be read off.
  - Without a coastal protection RP the sea stays at the calm level, as before.
  - The skeleton's `zsini`, the spin-up and the event runs are unchanged.
  - Coastal crests that came from a ramp-driven transient at the dike may come
    out lower. Not yet run.
- **Benchmark:** `analysis/benchmark_peak_travel.py` compares rule 11's walled
  travel time with the time the water level in round 1 reaches half its rise,
  after the inflow's half rise.
  - It runs on each forcing point's mainstem, with rule 11's own inputs, and
    compares at the mouth.
  - It refuses runs whose sea boundary changes. All 7 existing runs predate
    the held sea, so there are no results until rule 11 reruns.
- **Found on the old runs:**
  - Round 2 was bit-identical to round 1, since no crest was overtopped.
  - On 3279946, the run was still changing at its 59 h end (TODO B34).

# 2026-10-29: subgrid table built once per basin; chunked source rasters (- JS)

- **Skeleton reuses rule 11's subgrid table:** rule 11 declares round 1's
  `sfincs_subgrid.nc`, `subgrid/*.tif`, `sfincs.ind` and `sfincs.msk` as
  outputs. Rule 12a copies the table when its own mask files are
  byte-identical (`src.hydromt_sfincs_patch.copy_subgrid_table`), and builds
  it only if they differ.
  - The two builds used the same sources and settings.
  - 3279946: rule 12a takes 4.5 min instead of 19.5 min. Every skeleton file
    is byte-identical to the previous build, except the weir GeoPackage's
    write timestamp.
- **Chunked catalog rasters:** rules 11 and 12a open their catalog rasters in
  2048 px dask chunks (`raster_catalog_entry`).
  - Unchunked, each subgrid block's clip-and-load decompressed the whole file
    (3279946: about 10 s of a block's merge; 1.5 s chunked).
  - 2433835: the table and subgrid GeoTIFFs are equal to the unchunked build.

# 2026-10-29: river event from its real rising limb; smooth river forcing (- JS)

- **Smooth GloFAS event:** the event's daily means are joined by a monotone
  cubic (PCHIP) instead of straight lines (`src.river_forcing.real_flood_event_matrix`).
  - Straight lines gave a dQ/dt staircase with a step every 24 h and a sharp
    corner at the peak.
  - The peak keeps its value (the RP-table discharge the crests are
    calibrated for) and its hour.
- **Rising-limb start:** the event starts at the main inflow's lowest daily flow
  within `event_hydrograph.max_rising_days` (7) before the peak, instead of at
  the fixed event start (2.5 days before the peak).
  - In storm-tide mode, rule 07d moves both peaks later to make room. The surge
    holds the calm level until its window.
  - Event runs go from 120 to 228 h on all basins except 2433835 (336 h,
    unchanged).
  - At RP100, the discharge where the event takes over from the mean fell from
    0.64–0.81 to 0.34–0.58 of the peak on 1248635, 1475442, 3279946 and 620947.
    Their floods rise over weeks, so the start stays above the mean.
- **Cosine ramps for all river forcing:** every river discharge ramp uses one
  half-cosine weight, `src.river_forcing.cosine_ramp`.
  - This covers the event blend (rule 14) and rule 11's calibration ramp.
  - The event blend length is `max(min_ramp_hr, π/2 · gap / (max_rise_per_hr · peak))`,
    so `max_rise_per_hr` is the blend's steepest rise. It is lowered from 0.05
    to 0.02 of the peak per hour; real GloFAS rises are about 0.01.
  - The 6–13 h linear blocks that lifted 30–58 % of the peak are now 13–39 h
    bell-shaped rises. The largest RP100 slope change drops 4–12×
    (e.g. 3279946: 174 → 16 m³/s/h²).
  - Sea-level ramps stay linear.

# 2026-10-29: calibration run length from the wave regime; mainstem follows the network discharge (- JS)

- Rule 11's walled travel time takes per node the speed of its wave regime:
  the gravity speed u + sqrt(g h) where friction acts slower than the ramp
  (r * ramp_hr below `wave_regime_rT[0]` = 0.3, r = g n^2 u / h^(4/3)), the
  kinematic 5/3 u elsewhere, including the transition up to 3
  (`src.river_profile.walled_travel_time`, `t_wave_hr`, `friction_rT`,
  `regime`). The all-kinematic estimate ran to weeks in wide, deep, slow
  reaches: 1248635 Meuse 516 h over 80 km (51 h now), so the rule failed
  `calibration_max_days`; the Waal/Lek path stays at 33 h.

- `mainstem_profile` picks the path at bifurcations by the network's own reach
  discharge (rule 11 passes the calibration discharge). A short reach owns no
  river-bed node, so with the node table alone 1248635's Rhine path went into a
  zero-discharge canal arm (velocity 0, travel time infinite).

# 2026-10-28: upstream boundary check from steady GVF levels (- JS)

- `analysis/check_upstream_boundary.py` judges each forcing point by the rise
  of the steady GVF level on rule 11's round-0 bed when the sea goes from calm
  to the RP100 storm tide plus 0.5 m SLR (`HANDOFF_upstream_boundary.md`
  phase 2): pass at mean discharge if the rise at the forcing point is below
  0.05 m and the point lies 5 km beyond where the rise falls below the
  threshold. Also reports where that sea level meets the calm level at mean
  discharge, h/S, an e-folding fit and the 10 m rule; writes a CSV, a profile
  per forcing point and a map. The v1 kinematic/attenuation radii are removed;
  `--extra-reach` tests other boundary positions. 2433835: the forcing point
  at 65.5 km passes (rise 0.000 m, influence 54.3 km); the old boundary at
  47.5 km fails (rise 0.80 m). 2209166 passes (rise 0 at 42.1 km, influence
  13.8 km); 3279946 passes on both forcing reaches (264.5 and 293.6 km,
  influence 198.3 and 275.9 km).
- `analysis/benchmark_upstream_boundary.py <basin> ...` reruns built models
  steady at mean discharge with the sea calm and at SWL_ext and compares the
  SFINCS influence end with the GVF one along each main arm, for six sea
  conditions and three discharges in GVF; writes
  `figs/upstream_boundary_benchmark/` (README with method, results and the
  parameter choice, summary, per-arm profiles, GVF/SFINCS maps). GVF/SFINCS
  0.97-1.00 on five arms of 2433835, 2209166 and 3279946, SFINCS at most
  2.9 km further; no amplification along the channels (one 3279946 arm rises
  1.24x its mouth's A0 from a neighbouring coast's higher storm level, below
  the basin's largest A0). Steady GVF is the criterion; the analytical
  damping model is not implemented.
- SWL_ext is the most extreme case per surge station: the highest storm tide
  plus SLR × fingerprint over every scenario in `scenarios.yml` with a surge
  RP and a stress case (RP100 + 1 m SLR, which sets it in all three basins;
  0.6-1.7 m above RP100 + 0.5 m).
- `testing.upstream_boundary_check` drops `effective_period_fraction`,
  `surge_rp_yr` and holds the check's parameters: `stress_surge_rp_yr` 100,
  `stress_slr_m` 1.0, `level_tol_m` 0.05, `margin_km` 5 (covers the 2.9 km by
  which GVF fell short of SFINCS), `high_gradient_elevation_m` 10. The 10 m
  rule is reported for comparison only: on 2209166 (2.0 m/km) the 10 m
  contour lies 4.5 km beyond the SFINCS influence end, on 3279946
  (0.04 m/km, 4 m surge) only 0.5 km.
- Rule 07d orients the reach lines downstream before taking the domain entry
  point (`src.river_forcing.resolve_inside_domain_reaches`). SWORD lines often
  run upstream, so the forcing point sat at the entering reach's downstream
  end and the reach above it carried no inflow. 2433835: forcing point moves
  6.85 km upstream to the domain edge (290565, 4538195); highest crest 12.23
  -> 16.87 m on the reach that now carries flow; flooded area 270.5 -> 270.8
  km², volume 0.4105 -> 0.4137 km³; the event run takes 935 s instead of 577 s.

# 2026-10-27e: one river surface for the DEM, zsini and the river bed; GVF inversion removed (- JS)

- Rule 10 is renamed `river_surface` (`10_river_surface.smk/.py`, log and
  figure `10_river_surface.*`; data file names unchanged). It pins the sea
  mouths at `calm_sea_level_m` and raises node medians below it to it before
  the non-increasing fit, holds the mouths fixed through the smoothing, and no
  longer cuts the network at rising edges or structures (both reported only).
  It adds the slope along each node's largest-Q path, the node class and a
  SWOT slope check to the node table. 2433835: 81 of 136 node medians were
  below the sea; the surface no longer runs 0.2 m below it in the lower 34 km.
- The slope comes from the same fit smoothed over `water_surface.slope_smoothing_m`
  (40 km); the level keeps `smoothing_m` (5 km). FathomDEM's stepped surface
  gave near-zero slopes on its flat treads at 5 km, and a 40 km level rides
  above concave profiles (2209166: p90 11 m above FathomDEM). Against slope at
  5 km, nine-basin check: nodes on the slope floor 2433835 54 -> 29 %, 4267691
  77 -> 52 %; bed jumps > 1 m 3279946 441 -> 59, 4267691 694 -> 358; level
  unchanged.
- Rule 11's forward check reports the deviation of the steady GVF level from
  the surface (p5/median/p95, share within 0.5 and 1 m) for all river nodes
  and the largest-Q paths, and maps it in the new output
  `visuals/11_calibration/river_network_forward_check.png` (-3 to 3 m),
  instead of the share within 0.1 m off the slope floor.
- Rule 11's round-0 bed hangs from that surface: depth = rectangular Manning
  depth at the design discharge and `max(slope, slope_floor)`, bed = surface −
  depth. Its own slope estimate (SWOT / FathomDEM fits, 30 km running median)
  and level integration with FathomDEM anchors are gone, so round 0's `zs`,
  the `zsini` river cells and the conditioned DEM share one level. Node widths
  are smoothed across reach boundaries. A steady GVF solve on the bed over the
  whole network is logged as a check. 2433835: bed jumps > 1 m 5 -> 3, nodes
  below the sea 76 -> 0, forward check within 0.1 m on the main path off the
  slope floor and its backwater 86 %.
- Removed: the GVF bed inversion (`src/gvf.py`, the inverse half of
  `src/gvf_solver.py`, `build_gvf_targets`) and config keys
  `river_depth_modelling.gvf` (whole block), `bed.{info_margin_m,
  reach_fit_min_m, window_m, min_fit_points, min_plateaus, min_info_fraction,
  slope_smoothing_m, anchor_median_m, anchor_length_m, mouth_level_tol_m}`,
  `water_surface.{split_at_structures, cut_rising_edges}`. Moved:
  `mouth_level_tol_m` and `water_body` to `water_surface`.

# 2026-10-27d: subgrid tables build about 3x faster (- JS)

- hydromt fills the pixels still empty after its inverse-distance step (mostly
  the inactive area outside the delta polygon) with `griddata(method="nearest")`
  over every valid pixel of a block, about 17 s per block. That fill is now a
  distance transform, which gives the same nearest pixel on a regular raster
  (`src.hydromt_sfincs_patch.patch_nearest_extrapolation`, rules 11, 12a and
  17b; pinned hydromt 1.3.1 only). 2433835: 133 -> 43 s per build, subgrid
  table bit-identical.

# 2026-10-27c: weir crests floored at the subgrid face level, so SFINCS keeps every weir (- JS)

- SFINCS keeps a weir face only if its crest is above the face's subgrid
  minimum level (`uv_zmin`); otherwise the face opens as plain subgrid flow
  from that level. Crests taken from round 1's water level fell below the bank
  on many faces, so round 2 and the production model ran without part of the
  dike they were calibrated with. 2433835: round 2 kept 2,894 of 3,266 faces,
  differed from round 1 from hour 2 on by up to 0.20 m (651 cells > 1 cm) and
  "overtopped" 351 edges by up to 0.19 m.
- Every crest is now at least its face's `uv_zmin` + 1 cm, read from round 1's
  subgrid table, which round 2 and rule 12a share
  (`src.protection_weir.floor_crests_above_face_zmin`,
  `src.sfincs_run.read_face_zmin`). Protection is unchanged: the bank holds
  water to that level anyway. 2433835: 373 of 3,513 edges raised (median
  0.82 m); SFINCS keeps all 3,266 faces and round 2 equals round 1 (0 cells
  > 1 cm).
- The crest gap map and the round-2 log report only exceedances above 1 cm,
  the crest precision (`src.surge.CREST_PRECISION_M`).

# 2026-10-27b: river bed from the water-surface slope; inland "sea" removed; 2-day spin-up (- JS)

- Round-0 river bed (rule 11) is now level − Manning depth at the GloFAS mean
  discharge, with one water-surface slope per reach (SWOT reliable > FathomDEM
  reach fit > 40 km window > floor 2e-5), the level integrated from the sea and
  anchored to FathomDEM over 2 km, SWORD node widths, and GEBCO only where it is
  real bathymetry (`src/river_bed.py`, `river_depth_modelling.bed`). Replaces
  the GVF inversion, whose flat FathomDEM plateaus and below-sea targets drove
  beds to the 30 m cap. On the current inputs: p95 depth 4267691 33 -> 24 m,
  3279946 27 -> 8 m, 1416812 24 -> 9 m; nodes deeper than 30 m 950 -> 13
  (4267691); the 1416812 GEBCO-clamp sill is gone. Rule 11 gains the SWORD
  regional files as input.
- The depth is computed for the GloFAS bankfull discharge
  (`bed.design_discharge: bankfull`; `mean` restores the mean discharge),
  below the mean-flow level.
- Land use: a border water body whose median FathomDEM level exceeds
  `landuse.sea_max_elevation_m` (3 m) is inland water, not sea (LC100 calls
  some inland riverbeds open sea): 1475442 loses an 80,785 px "sea" patch at
  37.5 m inside its river, 1416812 two bodies at 10.5 and 20 m, 2209166 two
  ponds on reclaimed land (151 px at 4.2 and 5.6 m).
- Spin-up 2 days (`spinup_days`, `boundary_forcings.lead_days`); the workflow
  refuses to start if the two differ, as the event run starts at the end of
  the lead-in.
- GVF solver: a reach with a single free bed node no longer crashes SciPy's
  sparse least squares.

# 2026-10-26e: river channel starts wet; calibration discharge ramps from mean discharge (- JS)

- zsini (calibration and skeleton): dry river channel cells start at the river
  water surface (nearest surface node, mean discharge) instead of dry; sea cells keep
  `calm_sea_level_m`, land stays dry (`src.water_surface.river_cells_at_surface`).
  The skeleton rule gains the water-surface input. 2433835: 1,309 channel cells wet at
  -0.23..-0.14 m; the spin-up river settles in 1-2 h instead of still rising
  0.3 m/h at 24 h; riverbank crests median 2.95 -> 2.10 m, because the
  dry-channel fill wave no longer sets them; coastal crests unchanged.
- Calibration rounds 1-2 ramp each crossing's discharge from its
  `mean_discharge_m3s` (was bankfull) to the calibration discharge over
  `discharge_ramp_hr`, so the inflow matches the wet start. 2433835: crests
  identical; round-2 exceedances 199 -> 200 edges (max 0.25 m), the excess
  comes from round 2 running a few cm above round 1 against crests with zero
  freeboard, not from the start.

# 2026-10-27: rules renumbered in run order; merged rules; diagnostics moved to analysis/ (- JS)

- Rules and scripts are numbered in the order they run (01 domain, 02 river
  network, 03 protection levels, 04 SFINCS grid, 05 land-use source, 06
  elevation, 07a-d forcing, 08 cleaned network, 09 land surface, 10 water
  surface, 11 depth and crest calibration, 12a skeleton, 12b land bed level, 12c
  adaptation lines, 13a spin-up, 13b sanity checks, 14 scenario build, 15 event,
  16 metrics, 17a-c attribution and adaptation, 18 comparison). Log and figure
  names follow (e.g. `05a_elevation.png` -> `06_elevation.png`,
  `10_calibration/` -> `11_calibration/`).
- Merged: delta polygon + model domain (`determine_model_domain`); land-use
  source + land polygons (`prepare_landuse`); elevation + land use on its grid
  (`get_elevation`, which already resampled the land use to find sea pixels);
  channel land use + roughness + grid alignment (`grid_align_landuse`).
- Removed: `sea_mask.tif` and its figure (no rule read it); the rules
  `plot_river_network`, `test_upstream_boundary` and
  `test_bifurcation_calibration_options`, now `analysis/plot_river_network.py`,
  `analysis/check_upstream_boundary.py`, `analysis/check_bifurcation_options.py`.
- Ebro preprocessing 23 -> 15 jobs (build 27 -> 22); outputs identical on Ebro
  (every data file of rules 01-10 and the GVF bed), apart from the renamed and
  dropped files.
- Grid rotation removed: `sfincs.grid.rotated` and `rotated_overrides` are gone,
  the grid is always axis-aligned (`rotation` 0 in the grid JSON);
  `domain_bbox.json` no longer has `grid_frame`. Grid definitions and clipping
  bounds of all 9 basins identical to the previous `rotated: false` code.

# 2026-10-26d: river channel is water: islands skipped, channel land use and roughness (- JS)

- Water surface (rule 09) samples only water pixels (`landuse.water_code`, 80)
  along the centreline; islands and bars the SWORD line crosses no longer set
  the level. 2433835, reach 21604100021 (2.2 km over a grassland island):
  smoothed level 2.23..0.86 m -> -0.23 m, false "rising" cut gone.
- New rule `channel_landuse` (08b): `landuse_channels.tif`, every non-sea
  pixel within width/2 of a cleaned reach set to water; read by every rule
  after 09 (09b, 10, 17, 18a, 18b). 2433835: 1.29 km2 converted (0.06 km2
  urban); urban exposed in the spin-up 0.08 -> 0.03 km2.
- Channel Manning n (`river_processing.channel_manning_n`) is set inside the
  channel in `roughness.tif` (05c) and `roughness_on_grid.tif` (09b), so also
  on the main grid. `river_roughness_subgrid.tif` (rule 10) and its first place
  in the subgrid roughness lists of rules 10 and 13 are removed; rule 10's
  first calibration round now also sees the channel n.
- `src.river_burn.channel_polygons` is the one channel definition (burn, land
  use, roughness).
- River mouth: sea-class GVF nodes (`fixed_bed`, `water_body`) take the lower of
  their GEBCO bed and the river bed carried down from the nearest estimated
  node (`src.gvf.carry_bed_to_sea`), applied to the burned channel only. 2433835:
  the sill where the bed rose from -10.4 m to -2.7 m over 0.5 km (then GEBCO -5
  to -1 m) is gone; the bed stays at -10.4 m to the sea.
- Figures: rule 10's round profiles turn reaches whose SWORD line runs upstream
  (all 5 on 2433835's main path were drawn back to front, which put the mouth
  next to the island); round 0 shows the GVF bed instead of the DEM; rule 09's
  water-surface figure shows every centreline pixel, the skipped ones (islands,
  banks, sea) in orange.

# 2026-10-26c: workflow: GTSM read once, cached land bed level, compressed outputs, per-basin adaptation inputs (- JS)

- GTSM: `tools/subset_gtsm_stations.py` reads the monthly reanalysis once into
  `GTSM_storm_tide_hourly/station_subset.nc` (catalogue `gtsm_station_subset`)
  for all basins' stations; rule `extract_gtsm_series` reads the subset (about
  5 s instead of about 10 min per basin) and fails if a station is missing.
  Output `gtsm_hourly.nc` identical on 2433835.
- New rule `land_bed_level` (13c): `sfincs_skeleton/land_bed_level.nc`, the
  bed level on the flood-depth grid with open sea masked, computed once per
  skeleton (and per adapted skeleton in `adapt_apply_pre`) instead of in every
  spin-up, event, metrics and attribution job. Depths, metrics and the flood
  time series identical on 2433835.
- Compression, lossless: `max_flood_depth.tif`, `spinup_max_flood_depth.tif`,
  `sea_mask.tif` deflate + 256 px tiles (2433835: 54 -> 6.7 MB, 7.1 -> 0.08
  MB); `sfincs_subgrid.nc` zlib (48.6 -> 27.5 MB; SFINCS output identical).
- Adaptation measure files live under a new site setting
  `adaptation_data_root` (`GCFM_ADAPTATION_DATA_ROOT`), one folder per basin:
  strategy `locations` take `{basin_id}` (e.g.
  `{basin_id}/offshore_island.geojson`), so `advance` and `NbS_protect_open`
  no longer use Ebro's geometries for every basin.
- A missing raw input now stops the DAG (input functions `raw_input`,
  `raw_region_inputs`); before, Snakemake silently dropped the job and reused
  its old outputs.
- Threads per rule from `config.yml` `resources.threads` (`rule_threads`);
  SFINCS rules use all `--cores` (output bit-identical at 4, 7 and 14
  threads). Rules reading large raw data claim `raw_io`, limited to 1 by the
  workflow profile `workflow/profiles/default/config.yaml`.

# 2026-10-26b: GVF is the only river-depth method (- JS)

- `river_depth_modelling.method` and the round-0 SFINCS depth calibration
  (`method: modelled`) are removed: the confined round-0 run and its
  continuation to steady state, the excavation (`excavation_fraction`), the
  mouth and no-dig rules, the exit cross-sections and flow balance
  (`round0_level`, `steady_state`). Rule 10 now runs SFINCS twice (rounds 1-2,
  crests); round 0 is the GVF bed and writes its calibration state as before.
  On 1248635 that saves the 5 simulated round-0 days (about 75 min).
- Removed with it: `compute_excavation_depth`, `steady_state_metrics`,
  `is_steady`, `compute_end_of_run_zs`, `cell_depth_segments`
  (src.river_depth_calibration), `set_sfincs_inp_keys` (src.sfincs_run) and
  `tests/unit/test_round0_steady.py`. The channel roughness raster always
  carries `channel_manning_n` under the burn.

# 2026-10-26: water surface smoothed across structures; network median window (- JS)

- `river_processing.water_surface.split_at_structures: false` (new key): the
  water surface, and so the conditioned DEM and the GVF target and bed, are
  smoothed across weirs, locks and dams instead of keeping the mean-flow level
  drop as a step. Those structures open in floods; kept as a step, the bed
  above them sat about one drop higher (1248635: median bed step 1.23 m, max
  5.83 m over +-2 km at 18 structures; smoothed: 0.77 / 2.84 m, no level jump).
  Structures are still detected, logged and drawn in `09_water_surface.png`.
  Downstream rises stay cut (`cut_rising_edges`).
- Node medians take their +-1 km window across junctions into the
  neighbouring reaches: a short reach whose FathomDEM pixels are a lock or
  bridge (1248635: a 0.4 km lock reach at +3 m among river at -0.2 m) no longer
  sets the level; rising cuts in 1248635 9 -> 6.
- 1248635 GVF on the new surface: depth p10/50/90 2.3/5.0/12.4 m, level RMSE
  0.161 m, 3 bound hits.

# 2026-10-20 - 2026-10-25: repository clean-up, portability, performance (- JS)

- Housekeeping: repo `CLAUDE.md` (entry points, protected files, baselines),
  `TODO.md` decision table; stale and duplicate files deleted (`Leuven_et_al/`,
  `config/adaptation_strategies_manual.yml`, `tests/archive/`, one-off test
  scripts, old subgrid-bug notes, `tools/build_deltadtm_mask_vrt.py`);
  stand-alone figure and check scripts moved from `tests/` to `analysis/`
  (`KL_` prefixes dropped, shared helpers in `analysis/_common.py`).
- Tests: synthetic smoke tests for every core `src` module and quick-look
  figures per stage (`tests/unit/quicklook.py`); docstrings and comments
  trimmed to one summary line plus units, assumptions and references.
- Names carry units and one name per concept: return periods `*_rp_yr`
  (scenarios `surge_rp_yr`, `river_rp_yr`), ramps `*_ramp_hr`,
  `water_level_buffer_m`, `glofas_min_mean_discharge_m3s`, EVA
  `bankfull_rp_yr` / `preview_rp_yr`; one `river_processing.channel_manning_n`
  replaces the GVF and testing copies. Scenario `discharge_multiplier` removed.
- Portability: machine paths only in `config/site.yml` (template
  `config/site.example.yml`, keys overridable by `GCFM_*` variables); conda
  env `gcfm` with a portable `environment.yml` and an exact
  `environment.win-64.lock.yml`; README as front door, `docs/install.md`,
  `docs/running.md`, `docs/methods.md` (replaces `Reference_memory.txt`) and
  `docs/data.md` generated from the data catalogue by `tools/make_data_table.py`;
  every tool parses `--help` without running. `all` is the default target.
- Adaptation lines are a workflow rule (`build_adaptation_lines`, 13b; was a
  manual tool) referenced as `locations: auto/<name>`; its settings moved to
  `adaptation.lines` in `config.yml`.
- Shared helpers instead of copies: one `sfincs.inp` writer
  (`write_sfincs_inp`), zsini dry-out and Kahn ordering consolidated.
- Performance on 2433835, outputs unchanged: bifurcation calibration options
  (11b) 259 -> 3 s; river network clip (06) 12 -> 1 s; event run (16)
  1278 -> 572 s (bit-identical); rule 10 reuses an
  unchanged subgrid table (275 -> 219 s). A station-chunked GTSM copy was
  tried and dropped (-6% only).

# 2026-10-23b: river water surface from FathomDEM; conditioned DEM and GVF target built from it (- JS)

- Rule 09 (`src/water_surface.py`, settings `river_processing.water_surface`)
  replaces the centreline running minimum. On the GVF node network: median of
  the land centreline pixels within 1 km of each node, structures at level
  drops, network isotonic regression, 5 km smoothing (ends mirrored), isotonic
  again; all-sea nodes take `calm_sea_level_m`. Every land pixel of a channel
  buffer is set to that surface; sea pixels keep their GEBCO bed. New output
  `{basin}_river_water_surface.gpkg`; new inputs `landuse.tif` and
  `surge_forcing.nc`.
- GVF (`method: gvf`) uses that surface as its target instead of SWORD `wse`;
  the SWORD-wse target, the geoid inputs of rule 10 and `src.gvf.geoid_offset_at`
  are removed. Pairing stays GloFAS mean discharge. The burn floor and the
  water-body beds come from the conditioned DEM for both methods.
- 1248635, before/after (scratch run on the current inputs): reaches with a
  conditioned centreline pixel below -9 m 25 -> 0; per-reach centreline median
  minus raw FathomDEM p10/50/90 -9.31/-0.21/0.00 -> -0.17/0.00/+0.19 m; surface
  gradient 1.55 cm/km (SWOT median 1.80). GVF depth p10/50/90 2.6/5.3/12.5 m
  (SWORD target: 2.5/8.0/12.3), level RMSE 0.155 m, 7 bound hits. Rule 09
  logic 11 s. Changes every basin from rule 09 on, for both depth methods.
- `enforce_non_increasing` updates node-disjoint edge batches with numpy
  (same optimum, 1 mm tolerance; 95 -> under 5 s on 1248635);
  `line_window_cells` takes `along_step_m` for a nearest-point chainage
  (conditioning 40 -> 6 s).
- New rule 09 figure `visuals/09_water_surface.png`
  (`src.plots.plot_water_surface_profiles`): per seed along its widest arm,
  FathomDEM land pixels, node medians, smoothed surface, structure junctions
  coloured by SWORD obstruction type.

# 2026-10-23: published SWORD v17c replaces the unpublished export (- JS)

- `river_network` is now the published SWORD v17c (July 2026): one
  GeoPackage per region in `<raw_data_root>/SWORD/v17c/`, layer `reaches`.
  `src/sword.py` reads every region within the domain box and maps the
  published topology (`rch_id_dn_1..4`, `rch_id_up_1..4`, `n_rch_down`,
  `is_mainstem`) to the fields the pipeline uses (`rch_id_dn`/`rch_id_up` id
  lists, `n_rch_dn`, `is_mainstem_edge`); all published fields are kept,
  including the SWOT statistics (`wse_obs_*`, `width_obs_*`, `slope_obs_*`,
  `n_obs`).
- The 9 manual widths moved from a modified copy of the SWORD file into
  `config/sword_width_corrections.csv`, applied by rule 06 (stops when a
  reach's SWORD width no longer matches; marks `width_source = manual`).
  `tools/prepare_modified_sword_dataset.py` and the `river_network_original`
  catalogue entry are removed; rule 11b compares the network without and with
  the table.
- Against the unpublished export, `wse`, `width`, `max_width`, `slope`,
  `dist_out` and reach lengths are identical on all 248,672 shared reaches.
  Changed: `facc` (95,853 reaches), `obstr_type` (19,901; 98 in the test
  deltas, mostly 0 -> 5; 5 is undocumented in the variable reference and is
  read as 0, kept as `obstr_type_published`),
  `lakeflag` (4,351), `type` (2,648) and downstream links (1,725). Rule 06 on
  1248635 and 4267691: same reaches and widths; `rch_id_dn` changes on 16 and
  14 reaches (partly order only, e.g. 74230100061 now drains into
  74230100011).

# 2026-10-26: Change the way pump capacity is calculated in post approach, analysis scripts moved to own folder (-KL)

## analysis scripts moved to their own folder (-KL)

The analysis and figure scripts lived in `tests/` next to the pipeline's
diagnostics. They now have their own top-level folder, `analysis/`, without
the `KL_` prefix and renamed. The scripts find the repo from their own location one level down, as before,
so `analysis/` needs no path changes. `tests/` keeps the pipeline checks.

## Change the way pump capacity is calculated in post approach
`apply_pumps` (src/adaptation_method_post.py) removed capacity x flood
duration from the river + compound flood cells. That spends all pump
capacity on floodplain water, as if the river itself needed no pumping.
Behind a closed mouth (protect_closed's coastal levee, advance's offshore
barrier), the pumps must first carry the whole river to sea. The duration
also covered the whole 336 h window (the river stays above its start level
throughout). So in river_100_03SLR, scale 0.4 (1510 m3/s) already removed
1.8e9 m3 against 8.2e7 m3 of flood water, and post-processing cleared all
river flooding at every scale.

Now the river + compound flood volume is limited to the river volume the
pumps cannot discharge, integral of max(Q_river(t) - capacity, 0) dt over the
event (new `_unpumped_river_volume_m3`, discharge summed over all
`sfincs.dis` points, replacing `_river_flood_duration_s`). The difference is
removed as the same uniform layer as before. river_100_03SLR: scale 0.4
leaves 9.2e8 m3 unpumped (full risk), 0.9 leaves 3.0e7 m3 (about 36% of the
flood volume), 1 leaves 0 (fully drained). The flood map is from an
open-mouth run, so the rule scales the volume of its flooding and does not
move it to where water would pond behind the closed mouth. Rerun the
protect_closed and advance post-processing runs (`--forcerun
adapt_metrics_post`, since Snakemake does not track changes to src modules).

# 2026-10-23: event flood time series only on request (-KL)

## event flood time series only on request

`16_run_event.py` (rules run_event and adapt_run_event_pre) rasterized every
map frame onto the subgrid for `flood_timeseries.csv` after each SFINCS run:
~12 min per run with the 168 h event window (337 hourly frames), single
threaded while the job holds all `--cores`. Nothing downstream reads the CSV
(metrics, strategy sizing and the comparison all use zsmax). Now only for
scenarios listed in the new top-level config key `timeseries_scenarios`
(default `[]`), like `animation_scenarios`; every other run writes a
header-only CSV, so the rules' declared outputs are unchanged. As with the
animation change, add `--rerun-triggers mtime params input` to avoid
rerunning finished event runs because the script changed.

# 2026-10-21: edits to adaptation strategies and adjustment to scenarios for attribution runs (-KL)

## event flood animations only on request

`16_run_event.py` (rules run_event and adapt_run_event_pre) made a flood
animation (`02_flood_animation.mp4`) for every event run, which took ~15 min
after each SFINCS run. Now only for scenarios listed in the new top-level
config key `animation_scenarios` (default `[]`), e.g.
`--config animation_scenarios="['river_100_03SLR']"` -- that scenario's
baseline and adaptation runs. Every other run writes an empty placeholder
file, so the rules' declared outputs are unchanged; the flood time series CSV
is still computed for every run. Editing the script makes Snakemake treat
every finished event run as changed: add `--rerun-triggers mtime params
input` to the next run to avoid rerunning them for this alone.

## water_retention inlet (test) (-KL)

The retention zone's ring weir sat at the nearby levee crest (~4.29 m) all
around it, also behind the river levee, so river water hardly got in
(river_100_03SLR: 2-11% of the target storage filled). New optional
`water_retention` params: `inlet` (polyline over existing levee segments,
adaptation_ebro/water_retention_inlet.geojson: 27 segments, 2.7 km, both
banks at the upstream end) and `inlet_sill_below_crest` (default 0.2 m).
With `inlet`, the levee segments under it get their own crest - 0.2 m
(4.42-4.52 -> 4.22-4.32 m, via apply_river_levee with raise_by < 0) and the
ring weir is left out wherever the zone runs along an existing levee (18 of
38.5 km), so the levee is the zone's only wall on the river side. Without
`inlet` nothing changes. To be checked in a test run: when and how full the
basin fills.

## subgrid measures in one strategy build on each other (-KL)

`18a_adapt_pre.py` gave every subgrid measure (nbs_land_reclamation,
water_retention, retreat, urban_raising) the basin's own `dep_subgrid.tif`
and native roughness, and each rebuilds the whole subgrid -- so the last one
erased the earlier ones. In NbS_protect_open (river, compound),
water_retention erased the foreshore: the model bed under it stayed at the
original -6.9 m (instead of 0.0 m) and kept sea roughness, while
`retreat_landuse.tif`/`sea_mask.tif` marked it as land -- so ~105 km2 of
open sea counted as land flooded 3.5-7 m deep (river NbS_1: 705 of 898 Mm3
of the flood volume). Coastal NbS runs (no water_retention) were unaffected.

Now each subgrid measure after the first starts from copies of the previous
one's `subgrid/dep_subgrid.tif` and `manning_subgrid.tif`
(`after_<measure>_*.tif` in the strategy's sfincs_skeleton), so the order of
the measures no longer decides which survives. Rerun every NbS_protect_open
PRE run (river, compound).

## preprocessed pump capacity is split over the pump lines (-KL)

`apply_pumps` (adaptation_method_pre.py) passed the strategy's `discharge`
to every line in `locations`, and SFINCS gives every line in sfincs.drn its
own discharge -- so advance's 7 pumps (advance_pumps.geojson) had 7x the
intended capacity: river_100_03SLR advance_04 / advance_1 = 10,600 / 26,400
m3/s in total vs a 3775 m3/s river peak, which pumped the water behind the
offshore barrier down to -0.3 / -3 m and made every scale identical. Now
`discharge` is the measure's total capacity, split evenly over the lines
(same total the postprocessing pumps rule already used). protect_closed
(1 line, pump_river_mouth.geojson) is unchanged. Rerun every advance PRE
run.

## attribution compares against mean conditions, not a null driver (-KL)

The attribution mask (rule attribution_mask, 18c) used to compare a scenario
against single-driver siblings with the OTHER driver null (river_only_100,
coast_only). A null sea is a flat boundary at -10.5 m (13_build_sfincs.py,
river_only), which removes the sea's backwater from the river run, and
coast_only had no SLR -- so in river_100_03SLR (river 100 + tide + 0.3 m SLR)
53 km2 (26% of the flooded area), the low seaward land the tide + SLR
reaches, was flooded in neither sibling: class 0, which no postprocessing
rule touches (e.g. advance's offshore barrier removed it in PRE but not in
POST).

`attribution_counterparts` (00_common.smk) now returns, per scenario, one run
per driver that keeps that driver at the scenario's event level and the other
at mean conditions (surge_rp Tide / river_rp Mean), same slr_m, matched on
those values (not on names). New scenario `mean_03SLR` (Tide / Mean / 0.3 m
SLR). coast_100_03SLR -> (mean_03SLR, itself); river_100_03SLR -> (itself,
mean_03SLR); compound_100_03SLR -> (river_100_03SLR, coast_100_03SLR). The
null-driver scenarios (coast_only, river_only, *_only_100) are no longer used
for attribution. Class 3 is now "flooded by either driver alone" -- for a
single-driver scenario, flooded already under mean conditions with SLR. In a
compound scenario class 0 is the genuine compound interaction (flooded only
when both drivers act together); no postprocessing rule handles it yet.

Rerun: build + run mean_03SLR, then attribution_mask, every POST run, and the
NbS_protect_open PRE runs (water_retention is sized from
baseline_excess_volume, classes 1 and 3).

## preprocessed levees raise today's levee instead of replacing its crest (-KL)

A coastal_levee/river_levee resolved from `max_coastal_waterlevel` or
`max_river_waterlevel` used to set every segment on its polyline to one flat
crest (scale x max water level). That crest replaced today's levee, so lower
scales LOWERED it (coast: 0.31 m at scale 0.4 vs today's 0.40 m; river:
2.21 m at scale 0.4 lowered 85% of the river levee segments by up to 3 m,
which is why river grey_protect_open_04 came out worse than no adaptation),
and the flat river crest at scale 1 sat up to 5 m above the water level near
the mouth.

Now `src/adaptation_scaling.py` also adds `raise_by` = scale x the largest
shortfall of today's levee on the polyline (target water level - existing
crest; target = max coastal water level for the coast, each segment's own
local baseline `zsmax` for the river), and the preprocessing levee
(`_levee_crests`) raises every segment on a baseline levee by `raise_by`:
the new crest follows today's profile and is never lowered. Segments with no
baseline levee under them (protect_closed's river-mouth closure) still get
`elevation` (scale x max water level). No freeboard. Basin 2433835: largest
shortfall 0.37 m on the coast, 0.40 m on the river (coast_100_03SLR /
river_100_03SLR), so scale 1/0.9/0.4 raise by 0.37/0.33/0.15 m and
0.40/0.36/0.16 m.

`elevation` itself is unchanged, so the postprocessing levees (binary: scale
x max water level vs max water level) are unchanged. Rerun every
grey_protect_open and protect_closed PRE run.

# 2026-10-16: adaptation strategies written once at scale 1, levee lines derived from the baseline weir, SLR ramped in at the event start (-KL)

## Strategies are written once, at scale 1, per flood event type

`config/adaptation_strategies.yml` used to list every strategy three times
(`_04`, `_09`, `_1`), each with hand-computed values, plus commented-out
copies per flood event that had to be swapped in by hand (protect_closed's
pumps were still scaled from 1316 m3/s although `coast_500`'s river is
289 m3/s). Now each strategy is a FAMILY written once at scale 1; the old
file is kept as `config/adaptation_strategies_manual.yml`.

- `scales: [0.4, 0.9, 1.0]` generates `<family>_04/_09/_1` (`_scale_tag` in
  `00_common.smk`), so strategy names, result folders and
  `target_strategies` are unchanged. A parameter is multiplied by the scale
  only when `config/measures.yml` flags it `scale: true` (elevation,
  discharge, distance, storage_fraction, raise_fraction, retreat_fraction;
  not attenuation_rate, locations, merge, target_code, min_elevation).
- A parameter value is a number (same for every event type), a
  `{coastal: .., river: .., compound: ..}` map, `{fixed: x}` (never scaled),
  or a keyword resolved from the scenario's own baseline run:
  `max_coastal_waterlevel` (max of `sfincs.bzs`), `max_discharge` (max of
  `sfincs.dis`), `max_river_waterlevel` (max baseline `zsmax` in the cells
  within one cell of the measure's own polyline, first `zsmax` step dropped
  -- it holds the restart start-up shock), and `current_protection` (today's
  baseline weir crest, never scaled; see below).
- New per-scenario key `event: coastal | river | compound` in
  `config/scenarios.yml` selects the per-event values. The forcing mode
  cannot: `coast_500` (surge + mean river) has the same mode as a compound
  scenario.
- `strategy_def_for(strategy, scenario)` (`00_common.smk`) returns the
  concrete parameters for one scenario, leaving the keywords as
  `{"from_forcing": ...}` markers (the baseline files do not exist yet when
  the DAG is built). Every strategy x event type is validated at start-up:
  unknown keyword, incomplete event map, keyword on an unscaled parameter,
  value outside measures.yml's min/max, measure not in measures.yml.
- New `src/adaptation_scaling.py` (`resolve_forcing_params`) replaces the
  markers at run time; called at the top of `18a_adapt_pre.py` and
  `18b_adapt_post.py`, so pre and post always use the same values. Every
  resolved value is logged with its source (e.g.
  `coastal_levee.elevation = max_coastal_waterlevel 1.020 x 0.4 = 0.408`).
- Rules `adapt_apply_pre` and `adapt_metrics_post` take the baseline
  `sfincs.inp` (`.bzs`/`.dis` sit next to it; only `sfincs.inp` is a declared
  output of `build_sfincs`), the baseline `sfincs_map.nc` and the skeleton
  `sfincs.weir` as new inputs.
- `target_strategies` also accepts a family name, meaning all of its scales,
  and both can be mixed: `target_strategies="['protect_closed','retreat_1']"`.
- New `tests/KL_check_adaptation_scaling.py.`: prints
  every strategy's resolved values on an existing results folder, without
  Snakemake.

## `current_protection`: the levee facing the other flood driver stays as it is

In a river flood, protect_closed's and grey_protect_open's coastal levee stay as is (current protection), and in a coastal flood grey_protect_open's river levee keeps current
protection.

- Pre (`src.adaptation_method_pre._levee_crests`, used by
  `apply_coastal_levee`/`apply_river_levee`): every segment of the measure's
  line keeps the crest of the baseline weir segment it lies on (midpoint
  within 2 m, the same rule as `merge_weir_preserve_unmatched`); segments
  without a baseline levee under them -- protect_closed's river-mouth
  closure -- get the highest matched crest (`fill_crest`). Not a single
  uniform height: the river levee runs from 0.52 m at the mouth to 5.31 m
  upstream. Needs `merge: false`.
- Post (`src.adaptation_method_post`): a levee at current protection clears
  no flood class (the baseline flood map already contains today's levees)
  and counts as not holding in the joint compound check.
- Levee lines are read through `_read_levee_trace`, which drops empty
  geometries (rows whose geometry was deleted in QGIS).

## Adaptation lines are derived from the baseline weir (protect more automated than manual line drawing before)

New `src/adaptation_lines.py` and `tools/build_adaptation_lines.py BASIN_ID
OUT` (not part of the workflow) write a basin's levee, closure and pump
lines from its own baseline protection weir, so they sit on the current
model grid's cell edges: `coastal_protection_weir_PC/PO.geojson`,
`river_protection_weir_PO.geojson`, `pump_river_mouth.geojson`, plus a
labelled `.gpkg`, an overview `.png` and `build_info.json`. Each segment
gets a `kind` (`coast`, `river`, `estuary`, `closure`); the river mouth is
closed by the narrowest straight crossing at each SWORD outlet reach. Rerun
whenever a basin's grid changes. For 2433835 the coastal PO and river PO
lines split the baseline weir exactly (1,789 + 1,028 = 2,817 segments, no
overlap). The strategies now point at `adaptation_ebro/auto/`: the
hand-drawn lines match only 89 of the current weir's coastal segments, and
`current_protection` would have added ~160 km of new coastal levee from them.

## SLR ramped in at the event start

The spin-up is shared by all scenarios and has no SLR: it ends with the sea
at -0.05 m (2433835), while a scenario with `slr_m: 0.3` started its event
boundary at 0.29 m. That 0.34 m step sent a front in that overtopped 1,625 to
1,671 of the 1,789 coastal weir segments in the first two hours (up to
1.23 m on the sea side of a 0.40 m crest), although the tide alone (max
0.35 m) stays below the crest. Every SLR scenario was affected, and this was
the 2.33 m start-up shock seen in `coast_500`.

- New `src.surge._ramp_in_slr`, applied in both branches of
  `build_design_surge_matrix`: up to the event start the SLR term is removed
  (the boundary equals the spin-up's own rounded calm level exactly), then it
  rises linearly to its full value over `slr_ramp_hours`. Raises if the ramp
  would run past the surge peak.
- Config `sfincs.boundary_setup.slr_ramp_hours: 24` (0 = old step). Not under
  `boundary_forcings.surge.slr`: rule 07 receives that whole block, so a key
  there would rerun everything from rule 07. A parameter of rules
  `build_sfincs` and `adapt_build_forcing_pre` only.
- Checked on 2433835's forcing (Tide and RP100, +0.3 m): event start at
  -0.049 m, full SLR from hour 48 on, peaks unchanged (0.350 / 0.770 m);
  `slr_ramp_hours: 0` and `slr_m: 0` reproduce the old forcing exactly. Not
  yet checked in a SFINCS run.

Every scenario's `build_sfincs` and `run_event` rerun once (new parameter);
results without SLR come out identical. Flood metrics of SLR runs built
before this change include the artificial overtopping.

## Event window of 2433835: 70 -> 168 h

The chosen river flood (GloFAS 2018-04-14, x1.13 to the RP100 of
3,775 m3/s) was still at 2,552 m3/s -- 2.6 x bankfull (975 m3/s) -- when the
70 h window ended, and only drops below bankfull ~14 days after the peak.
`window_overrides_hr: 2433835: 168` keeps it to ~1.6 x bankfull and starts
the event further down the rising limb, which shrinks the discharge ramp
at the event start. Runs are ~2.3 x longer; reruns storm_tide_hydrographs
and rule 07 onward for this basin.

## Accommodate: urban raising by each cell's own flood depth

`urban_raising` takes `raise_fraction` (0.1-1, scaled) and optional
`freeboard` instead of a fixed `elevation`. As in retreat, the deepest-
flooded `raise_fraction` of the flooded urban cells is selected; pre raises
their ground by their own baseline flood depth (+ freeboard), post removes
their flood depth.

## Post-processing thresholds `>=` instead of `>`

`apply_offshore_barrier`, `apply_coastal_levee` and `apply_river_levee`
(post) treat a crest equal to the maximum water level as holding.

## Water retention only where there is river flooding

With `baseline_excess_volume == 0` (no river/compound flooding, e.g. a
coastal-only scenario) water retention is skipped: `18a_adapt_pre.py` skips
the measure (it no longer counts for the land-use/sea-mask/restart
pass-through), and both `apply_water_retention` functions accept 0 and leave
the model / flood map unchanged instead of raising. Retention areas now
`water_retention_area_river.geojson`.

## Known limits:

A raised river levee gets one uniform crest (scale x the
river maximum, set at the upstream end), so at low scales upstream
segments can end up below today's crest (2.46 m against up to 5.31 m at
`_04`); post's river levee check uses the observation points' `point_zs`,
pre's sizing the `zsmax` along the levee line, which can differ; the
adaptation changes are tested offline only (expansion, resolver, levee
crests on the skeleton), not yet in a full SFINCS adaptation run.

# 2026-10-13: river depth map replaces the rule 09 profile plot (- JS)

- New rule 10 output `visuals/10_calibration/river_network_depth.png`
  (`src.plots.plot_river_depth_width`): the river network on the land mask,
  in the model CRS (rotated domain outline). Line colour is the river depth,
  line width the channel width used in the calculation (sqrt-scaled, with a
  width legend). `method: gvf`: water depth at the mean discharge between
  consecutive GVF nodes, dashed where it comes from the width-depth fit
  (no-flow reaches). `method: modelled`: the excavated depth `rivdph`
  between consecutive centreline cells.
- Removed rule 09's diagnostic plot `09_condition_elevation.png` (per-seed
  elevation profiles before and after conditioning) and its code. Rule 09
  itself is unchanged: rules 10 and 13 still use its conditioned DEM.

# 2026-10-12c: river bed from gradually varied flow (GVF plan WP1-WP3) (- JS)

New `river_processing.river_depth_modelling.method: gvf` (default stays
`modelled`). The river bed comes from a steady gradually-varied-flow fit to
SWORD's water levels, after Neal et al. (2021), instead of round 0's
confined SFINCS run and `excavation_fraction`. Rounds 1-2 are unchanged and
still set the weir crests at the protection-RP discharge.

- **Target** (`src/gvf_target.py`): SWORD `wse` per reach, taken as correct,
  moved from EGM2008 to the model datum (GOCO06s) with the same geoid offset
  rule 05a applies to FathomDEM, placed at reach midpoints, interpolated to
  nodes every 500 m, smoothed over 5 km and made non-increasing downstream by
  an exact isotonic regression on the whole network (loops included).
  Junctions share one node (one level); a drop over 0.5 m, or 0.2 m at a
  SWORD obstruction reach, is a structure and splits the node. A rise over
  0.5 m (1248635: the IJssel 1.1 m above its offtake) is cut likewise and
  logged. Wide sea-class or GEBCO-floor sections are water bodies (target
  level, DEM bed).
- **Discharge**: GloFAS `mean_discharge`, routed like the calibration
  discharge (canal arms and outward seeds excluded). Paired with `wse`
  because SWORD's levels are long-term means.
- **Solver** (`src/gvf_solver.py`): dh/dx = (S0 - Sf)/(1 - Fr^2),
  rectangular channel of SWORD width, Manning n = `gvf.manning_channel`
  (0.03), RK4 upstream from the sea (`baseline_m`) at mouths and from the
  target level at other network ends. Beds are inverted by nudging, then
  per-reach bounded least squares with a bed-slope regulariser and a weak
  prior towards the normal depth: where the target is flat (tidal delta)
  the level says almost nothing about the depth, and the fit otherwise runs
  to the 30 m bound. Beds are per reach at junctions (discordant junctions
  allowed); levels are per node. Reaches without discharge get their depth
  from a width-depth fit of the inverted reaches.
- **Rule 10** (`src/gvf.py`): the bed is interpolated onto the centreline
  cells and burned as before, floored by the unconditioned merged DEM (not
  the stage-1/2 conditioned one, whose sticky floors would override it).
  Mouth and no-dig rules are not applied. New output
  `{basin}_river_roughness_subgrid.tif`: n = 0.03 under the burned channel
  (all nodata with `method: modelled`), listed first in the subgrid
  roughness of rounds 1-2 and rule 13. Diagnostics per node in
  `visuals/10_calibration/gvf/`. Not yet in the adaptation rules' subgrid
  rebuilds (`src/adaptation_method_pre.py`).
- 1248635, standalone solve: 2,299 nodes, level RMSE 0.08 m on the inverted
  nodes, inverted depth p10/50/90 2.5 / 8.0 / 12.3 m, 2 bound hits, junction
  mismatch at most 0.25 m. 53 of 182 reaches carry no mean discharge.
- 20 new unit tests (`tests/unit/test_gvf.py`): hydraulics, uniform and
  backwater reaches, regularisation, n sweep, Froude cap, confluence,
  bifurcation, loop, water body, structure, target builder.

# 2026-10-12b: river network QA and a steady round 0 (GVF plan WP0.2-0.7) (- JS)

Prerequisites from `docs/gvf_plan.md` (WP0), mostly found on basin 1248635
(Rhine-Meuse).

- **WP0.2 Width.** The 30 m widths were not SWORD fill values in `width`:
  SWORD has a real width (Waal 389 m) and `max_width` = 30, and the
  width/max_width swap (`fix_width_max_width_order`) put the 30 into
  `width`. A `max_width` equal to `river_processing.width_qa.max_width_fill_m`
  (30) no longer triggers the swap; new column `width_source` records where
  each width came from. 1248635: 13 reaches back to their SWORD width
  (Waal 389-390, Lek 168-195, Hollandsche IJssel 43-361 m); Mississippi: 4.
  About 2,160 SWORD reaches worldwide had this pattern.
- **WP0.3 Canals in discharge routing.** At a bifurcation, an arm whose
  chain to the next junction contains a SWORD canal (`lakeflag` 2) gets no
  share when a sibling arm is not a canal (`canal_excluded_arms`;
  `river_processing.canal_routing`). SWORD's lock flag is not used: it
  also marks the weir-and-lock complexes on the canalised main rivers.
  `force_exclude` holds 23261000641 (Amsterdam-Rijnkanaal leaving the Waal
  at Tiel, not canal-flagged in SWORD). Stored as `zero_discharge_share`
  (rule 08) and reused by rule 10. 1248635 at RP 1000: Rhine 17,421 m3/s
  now splits into Waal 10,949, Lek 4,225, IJssel 2,246 (was routed half
  into the Amsterdam-Rijnkanaal and the Vecht). Routing only: canals stay
  open in SFINCS.
- **WP0.4 Outward seeds.** A seed reach fed from upstream reaches inside
  the network is a branch SWORD routes out of the delta through the
  crossing (1248635: Drecht). It is no longer a seed: no inflow is injected
  there (`seed_flows_out`, `outflow_crossing_mask` in rules 10, 13, 14) and
  the crossing becomes a free-outflow boundary like the IJssel and Vecht
  exits.
- **WP0.5 Round 0 runs until steady.** Forcing now covers
  `steady_state.max_days` (5); after the first `calibration_days`, round 0
  is continued from its own restart file one `chunk_days` at a time until
  the centreline water level changes less than 1 cm (median) / 5 cm (p95)
  over the last 3 h. The excavation uses the end-of-run level (mean of the
  last two outputs, `round0_level: end_of_run`; `period_max` restores the
  old maximum over the run). Exit cross-sections at every mouth and outflow
  boundary give a flow balance against the injected discharge; an unsteady
  run or an imbalance above `flow_balance_tol` (5%) is logged as a warning
  (`fail: true` makes it an error). Rounds 1 and 2 are unchanged.
- **WP0.6 Mouths.** Checked on 1248635: no round-0 weir crosses a mouth
  channel; the outlets are open. No change.
- **WP0.7 No digging below a sea bed.** Round 0 no longer excavates
  centreline cells that are land-use sea or whose elevation is at the
  GEBCO depth limit (`terrain.gebco_max_depth_m` below mean sea level, which
  rule 09's running minimum also spreads into channels): there the confined
  level is a water surface over a sea bed and 0.8 x the rise dug beds
  around -18 m on 36 reaches of 1248635.
- Unit tests for all of the above in `tests/unit/` (25 tests).

Rerun scope: every basin from rule 07 (widths) onward; basins without
these patterns produce the same network and discharges, but round 0 now
runs until steady and uses the end-of-run level.

# 2026-10-12: discharge accumulation fixed (seed with upstream inflow); unit-test suite (- JS)

`src.river_network.accumulate_discharge` held each seed reach's value fixed
per iteration and then added that iteration's upstream inflow on top, so a
seed reach that also has upstream reaches inside the network gained its
inflow once per iteration (100 iterations). Basin 1248635's Drecht seed
`23261000015` (245 m3/s at RP 1000) came out at 103,693 m3/s, the total
calibration inflow at 127,935 instead of 24,487 m3/s, and the bed of the
reaches around it was dug 25-54 m deep. `bankfull_discharge_acc` (rule 08)
had the same fault.

- **Now a single pass in topological order**: each reach receives its
  upstream reaches' discharge (summed at confluences, split by width at
  bifurcations); a seed adds its own boundary discharge once, on top of its
  in-network inflow (Drecht: 1,513 + 245 = 1,758 m3/s). A seed with
  in-network upstream reaches is logged as a warning, since the forcing at
  that crossing may already include that flow. Directed cycles (none exist
  in the current networks) are logged and processed last.
- `n_iterations` is gone, with `river_processing.flow_accumulation.iterations`
  in `config.yml` and the matching rule params (08, 10, 11b): the result no
  longer depends on an iteration count (the old scheme also silently
  stopped at 100 hops).
- Effect: only 1248635 changes (8 of 182 reaches); the other completed
  basins have no seed with upstream reaches and are bit-identical. 1248635
  reruns from rule 08.
- **New unit-test suite** `tests/unit/` (pytest, synthetic networks only,
  `testpaths` set in `pyproject.toml` so the analysis scripts in `tests/`
  are not collected): chain, confluence, width split, zero-width split,
  bifurcate-then-rejoin, seed with upstream inflow, unreached reaches, a
  250-reach chain, mass conservation on a random network, directed cycle.
  CI runs it in a new `unit-tests` job.

# 2026-10-11: memory fixes for large basins on a rotated grid (- JS)

Two out-of-memory failures from the first all-basin run on the rotated
default (15 GB machine); the six smaller basins completed.

- **Rule 09b, basin 4267691** (`write_roughness_raster`): Manning's n was
  aggregated in full-width row strips of the target grid. On a rotated grid
  the axis-aligned source window behind one strip is nearly the whole
  domain (48,630 x 68,937 land-use pixels, 12.5 GiB). Now aggregated in
  square tiles (`src.landuse._square_tiles`), whose source window is at
  most twice the tile's own area at any rotation. Result unchanged
  (620947: identical to 1e-8); the Mississippi's 1958 x 3125 grid takes
  103 s at 0.7 GB.
- **Rule 10, basin 1416812** (`compute_max_inundation`): opening the
  full-resolution `dep_subgrid.tif` of a rotated model allocates 2-D
  float64 coordinates (16 bytes per pixel, 5 GB for 317 M pixels) before
  anything is coarsened. `get_bed_level(max_bytes=...)` now reads the raster
  block-averaged straight from disk when it would not fit, and counts a
  rotated raster 5x (`_ROTATED_MEMORY_FACTOR`). For that basin the flood
  map and its statistics are computed on 30 m pixels (was 20 m unrotated),
  peak memory 5.5 GB (8.2 GB at 20 m). Basins that fit are untouched.
- `_source_block_window` takes the block's extent from its four corners
  (rasterio's `array_bounds` returns south > north for an unrotated
  south-up block).

Not yet confirmed: basin 4267691 beyond rule 09b, and the adaptation
measures, which still open the full-resolution `dep_subgrid.tif`.

# 2026-10-09d: river events from GloFAS floods instead of a 24 h wave (- JS)

A scenario's river return period used to become a 24 h half-cosine on the
mean discharge. Floods of the main inflow stay above half their height
for 6-9 days (Ebro), 14-35 (Mississippi), 14-38 (Calvert), so river flood
volume inside the event window was 2-8 times too small.

- Rule 07 stores each crossing's daily series in `river_forcing.nc`
  (`discharge_daily(crossing, day)`, `day` = days since 1970-01-01): the
  series the return periods are fitted on, bias-corrected where applicable.
  New attribute `event_start_hr`.
- Rule 13 (`src.river_forcing.real_flood_event_matrix`, via
  `build_design_discharge_matrix(event=...)`): the event is defined by the
  basin's MAIN inflow (largest bankfull discharge). The real flood whose
  peak is nearest the return level is scaled to hit it; a return level above
  every recorded peak (47 years of record: from ~RP 25-100 upward) uses the
  `n_largest` (5) floods, each scaled to it and averaged day by day. Every
  other inflow carries its own discharge on the same date(s) with the same
  scale factor -- one coherent event, in which only the main inflow is at
  the return level. The peak day sits on the river peak hour (the surge peak
  in hydrograph mode); daily means are interpolated linearly.
- The event run still starts from the shared spin-up at mean discharge,
  while a real flood is already at 36-93 % of its peak then: the discharge
  blends from the mean into the event over
  `max(min_ramp_hours, gap / (max_rise_per_hr x peak))` -- a relative limit
  (default 5 % of the peak per hour, at least 6 h), because the fastest real
  rises are ~1 % of the 100-yr peak per hour on small and large rivers alike
  (Ebro 47, Mississippi 557, Calvert 9 m3/s per hour), which an absolute cap
  cannot express.
- Config: `boundary_forcings.river.event_hydrograph` (`source: glofas_event
  | cosine`, `separation_days`, `n_largest`, `min_ramp_hours`,
  `max_rise_per_hr`). A parameter of rule 13 (and of rule 07's preview
  plot). Spin-up, dike calibration and `river_rp: Mean`/null scenarios are
  unchanged.
- Also fixed: with `compound.lag_hr` != 0 the shifted river series was
  padded with bankfull discharge although the base flow is the mean since
  2026-10-08; it is now padded with the series' own base flow.

Every basin needs rule 07 rerun once (it adds `discharge_daily` to
`river_forcing.nc`; rule 13 raises without it).

Tested on basin 2433835 (surge 250 / river 50, no SLR, 70 h window): the
event is the flood of 2018-04-14 scaled x0.975 to 3,265 m3/s, starting from
the spin-up's 289 m3/s at hour 24, peaking at hour 94 with the sea and still
at 2,233 m3/s when the run ends; 36.2 km2 flooded (10.2 % of land), against
31.8 km2 with the 24 h wave and a 60 h window -- the two changes are not
separated. That run used a fixed 6 h ramp; the rule-based ramp was added
afterwards and is tested on the forcing only (Mississippi 9-13 h, Calvert
11-14 h), as is a basin with several inflows (Mississippi: the other inflows
peak at 0.04-1.0 times their own return level).

Known limits: daily means flatten the peak of small, fast rivers; the
channels start the event filled for mean flow, not for the days of rising
water before a real flood (not checked on a large delta); and the river and
sea peaks still coincide by construction.

# 2026-10-09c: storm-tide hydrographs built in the pipeline, one surge shape per return period; dike crests calibrated against production's wave (- JS)

Every basin needs rules select_surge_stations -> extract_gtsm_series ->
storm_tide_hydrographs once (the extraction reads ~60 GB of GTSM files:
12-25 min per basin on a USB hard disk), then rule 07 onward.

## Hydrographs per basin, from the raw GTSM reanalysis

The tide and surge shape used to come from one hand-made file
(`GTSM_storm_tide_rp_hg.nc`, `tests/KL_gtsm_storm_tide.py`), built outside
the workflow for a fixed list of deltas. Three new rules
(`07a_storm_tide_hydrographs.smk`) build them per basin, into
`preprocessing_inputs/forcing/`:

- **select_surge_stations** -> `surge_stations.json`: the COAST-RP stations
  rule 07 forces the sea boundary at (`src.surge.select_surge_stations`, now
  the one selection both rules call).
- **extract_gtsm_series** -> `gtsm_hourly.nc`: hourly total water level and
  surge residual 1950-2024 at those stations (`src/gtsm.py`). The reanalysis
  is one file per month for all ~43,000 stations, so every monthly file has
  to be read. The rule depends ONLY on `surge_stations.json`: Snakemake
  compares the checksum of small inputs, so a rewritten but identical file
  (another delta-polygon file, a rerun of the domain rules) does not
  re-trigger it -- checked. The GTSM folders are parameters, not inputs.
- **storm_tide_hydrographs** -> `storm_tide_hydrographs.nc` +
  `07c_storm_tide_hydrographs.png` (`src/storm_tide_hydrograph.py`).

New catalogue entries `gtsm_total_water_level` / `gtsm_surge_residual` (the
unzipped monthly files) replace `storm_tide_hydrographs`.
`tests/KL_gtsm_storm_tide.py` is unchanged but no longer feeds the pipeline.

## One surge shape per return period

HGRAPHER averages the largest surge events into ONE normalised shape and
scales it to every return period. Checked on Calvert (620947,
`tests/check_surge_shape_duration.py`): among the events used, larger surges
are shorter (rank correlation -0.2 to -0.4), and the one event near the
100-year size lasted 19 h above half its peak against the shape's 59 h.

Now, per station and COAST-RP return period: the shape is averaged over the
events whose surge peak lies within `match_window_m` (0.05 m) of the surge
that return period needs (return level - average high water); the
`min_events` (10) nearest events if fewer; the `min_events` largest if the
target is above every recorded peak. `match_on: water_level` matches the
event's peak total water level against the return level instead -- tried and
rejected as default: at tidal deltas it selects spring tides carrying a
0.2-0.6 m surge (Taiwan, Chao Phraya: 46-58 h shapes scaled to 1.1-1.6 m).
The shapes span the event window (+-`window_hr`), so HGRAPHER's cut at +-36 h
is gone.

`storm_tide_hydrographs.nc` holds, per station: `average_tide(station,
time_hr)`, `surge_shape(station, return_period, time_hr)`, the COAST-RP
`storm_tide_level`, and per shape which events it came from
(`shape_n_events`, `shape_window_m`, `shape_mode` = window | widened |
above_record, `shape_event_surge_m`, `shape_dur50_hr`). `surge_forcing.nc`
carries `hg_surge_shape(station, hg_rp, hg_time_hr)`;
`src.surge.surge_shape_at_rp` interpolates linearly in RP between tabulated
return periods (used for the protection return period in rule 10).

New keys under `boundary_forcings.surge.hydrograph`: `match_on` (surge),
`match_window_m` (0.05), `min_events` (10), `window_overrides_hr`.
`max_match_km` changed meaning and value, 10 -> 0.1: the surge stations and
the hydrograph stations are now the same COAST-RP/GTSM points, so it is a
coincidence tolerance, no longer a search radius.

Known limits: where a return period needs more surge than the reanalysis
ever produced (Zambezi, Mangoky, Chao Phraya from RP 1), every return period
gets the same largest-events shape; and Calvert's largest events are still
multi-day ones, so its cyclone-driven return periods remain too wide (a
cyclone-type shape is still to do). The average tide is unchanged
(identical to the hand-made file at the same station); it is one mean tidal
cycle repeated, with a small step where the copies join (~1 cm at the Ebro,
not checked at strongly tidal deltas).

## Event window per basin

`hydrograph.window_hr` (60) is the default half-length of the storm-tide
event; `hydrograph.window_overrides_hr` sets it per basin id (committed:
`2433835: 70`), resolved by `hydrograph_window_hr()` in `00_common.smk`. It
sets the length of that basin's surge shapes AND of the event: peak (sea and
river) at lead-in + window, forcing and simulation length lead-in + 2 x
window (2433835: peak at hour 94, 164 h). Rule 13 takes the simulation end
from the forcing files, so nothing else needs changing.

- A window must be a multiple of `boundary_forcings.dt_hr` (checked at
  start-up): off the time step, neither peak is sampled and both are
  clipped (70.5 h at dt 1 h: river peak at 99.6 %).
- Rule 07 requires `storm_tide_hydrographs.nc` to have exactly the basin's
  window (a file built with a longer one used to be cut silently).
- Rule 07 receives only the hydrograph keys it reads (`enabled`,
  `ramp_hours`, `max_match_km`), not the whole block: with the override list
  in its parameters, one basin's change would have rerun every basin.
- Changing a basin's window reruns its storm_tide_hydrographs and rule 07
  onward (including its dike calibration), not the GTSM extraction.
- Unchanged assumption: the event run starts at the end of the spin-up,
  which is the start of the window only while `spinup_days` equals
  `lead_days` (both 1). Nothing checks this.

Checked for 2433835 at 70 h (rules 07 to build_sfincs rerun): sea peaks at
+0.44 m and the river at hour 94; the 100-year shapes are at zero 5 h inside
the window start but still at 0.14 of the peak 5 h before its end.

## New diagnostic

`tests/check_surge_shape_duration.py [BASIN_ID]`: why a basin's surge shape
is as wide as it is -- surge peak against duration for every event, the
surge 10 days either side of the events, background level, seasonal cycle,
and the shape recomputed without the slow background, with a +-120 h window
and for stricter/looser event selection. It reuses
`tests/KL_gtsm_storm_tide.py`'s own functions (and reproduces its stored
shape exactly) and caches every station of that script's output file per
year under `GCFM_RESULTS_DIR/diagnostics/surge_shape/_cache/`.

## Dike crests calibrated against the wave production sends

Rule 10's rounds 1-2 forced the protection-level storm tide as a 12 h
half-cosine, while production (rule 13) sends average tide + a multi-day
surge. Both now call `src.surge.storm_tide_event`: rule 10 with the
protection return period's level and shape, peak midway between the end of
the discharge ramp and the end of the run (hour 15 of 24), blended in from
the calm level over the ramp. The calibration run is still 1 day, so only
that part of the hydrograph is seen (run length: to be revisited). Without
hydrograph components in `surge_forcing.nc` the half-cosine is kept.

Tested end to end on basin 2433835 (surge 250 / river 50, no SLR): round 2
has 36 of 1,899 edge cells above their crest, by at most 0.2 cm; the event
boundary peaks at +0.44 m at hour 84 and floods 31.8 km2 (8.9 % of land).

Follow-up, not started: the relative timing (lag) of the storm-tide peaks
across a basin's stations in the GTSM series -- every station currently
peaks at the same instant.

# 2026-10-09: water levels and weir crests to the centimetre, no more 0.1 m round-up (- JS)

Every absolute coastal water level and every weir crest used to be rounded
UP to the next 0.1 m, because `sfincs.weir` held crests at 0.1 m. That limit
comes from hydromt_sfincs' writer, not from SFINCS: `sf.weirs.write()` calls
`utils.write_geoms` without its `fmt_z` argument (default `"%.1f"`). SFINCS
itself honours a finer crest -- checked with one weir across a flat basin
and a slowly rising level: overtopping starts at a left-side level of
0.422 / 0.452 / 0.459 / 0.522 m for crests of 0.4 / 0.430 / 0.437 / 0.5 m
(the constant 0.022 m is the detection lag).

The round-up added 0-10 cm of unphysical level to every forcing (Ebro:
`baseline_m` +0.051 -> +0.10 m) and to every crest, and made return periods
a few centimetres apart identical (Ebro RP 10 and RP 41, 3.7 cm apart, both
0.40 m).

- **Both on the centimetre grid** (`ceil_water_level` is gone). Coastal
  water levels are rounded to the NEAREST centimetre --
  `src.surge.round_level`, used by `calm_sea_levels`, `read_baseline_m`,
  `lookup_storm_tide_at_rp`, `storm_tide_at_rp_interpolated`. Weir crests
  are rounded UP to the next centimetre -- `src.surge.ceil_crest`
  (`src.protection_weir.build_coastal_protection_weir`, rule 10), so a
  crest is never below the level it was computed from.
- **`sfincs.weir` written at 1 cm**: new `src.sfincs_run.write_weir_file(sf)`
  rewrites the file with the same writer function at `fmt_z="%.2f"`, after
  every weir write -- rule 10 (each calibration round), rule 13 skeleton,
  rule 18a (adapted model). The other forcing files were already fine:
  `sfincs.bzs` is written at 1 mm.
- Rule 10's own verification ("edge water-side cells exceed their own
  crest") can still report exceedances of a few millimetres with
  `river_depth_modelling.freeboard_m: 0`: the verification round's water
  levels are not identical to those of the round the crests were derived
  from, and the old 0.1 m round-up used to hide that.

Every basin reruns from rule 10 (calibration boundary and crests) onward.

# 2026-10-09: rotated SFINCS grid is the default; GEBCO/FathomDEM merge reworked (- JS)

## `sfincs.grid.rotated: true`

The rotated model grid (entry of 2026-10-08 below) is now the default.
Validation on basin 620947, default scenario, storm-tide hydrographs
switched off (half-cosine surge), on the new elevation merge of this entry:

| Run | Grid | Clipping box | Flooded area | Flood volume |
|---|---|---|---|---|
| A | unrotated, 473 x 457 cells | polygon bbox | 326.4 km2 | 619 Mm3 |
| C | rotated 35.8 deg, 620 x 224 cells (-36%) | bbox around the rotated rectangle | 326.5 km2 (+0.0%) | 624 Mm3 (+0.8%) |

Flood maps: CSI 0.955, depth where both are wet differs by 0.10 m on
average with no offset (+0.01 m).

On the OLD elevation merge the same pair differed by 15% in area and 16%
in volume. That was not the rotation: a rotated grid on the unrotated run's
exact inputs gave +1.6% / +2.2% (CSI 0.96). It was the clipping box, which
changed the merged sea bed by 0.6 m on average through the tile merge
fixed below. (A weir-staircase explanation was tested and rejected:
reducing every weir's discharge coefficient by its local stair-step excess,
about 21% overall, changed the flood volume by 2-3% and did not close the
gap.)

**Decision: only the model grid rotates.** The preprocessing rasters
(elevation, land use, roughness, sea mask) stay north-up, clipped to the
bbox around the rotated rectangle plus `domain.delta_buffer_m`. Storing
them on the rotated lattice ("stage B") was audited and is NOT pursued.

Not yet tested on a rotated grid: the adaptation rules (18a/b/c, incl. the
attribution map), a large basin, and the storm-tide hydrograph path. On a
large basin rule 09b may need much more memory than before: it reads the
land-use source in full-width row strips, and a strip of a rotated grid
covers a far larger source window. A basin can be kept axis-aligned with
`sfincs.grid.rotated_overrides: {<basin_id>: false}`.

Fixes the validation run exposed (rotated grid only unless noted):

- `rio.transform()` returns an identity transform on a hydromt-native
  rotated grid; rules 10, 13, 13-skeleton and 14 now use
  `.raster.transform` for the model grid (spin-up found no river cells).
- All grids: `config["results_dir"]` is converted to forward slashes -- a
  Windows-style `GCFM_RESULTS_DIR` gave mixed separators that Snakemake did
  not match between the spin-up's restart-file output and its consumers.

## Elevation merge

Rule 05a (`get_elevation`), `terrain` block in `config.yml`:

- **Sea/land from the land use, not the DeltaDTM mask.** FathomDEM is now
  clipped on sea cells = land use 200 (`landuse_source.tif`, rule 02b,
  resampled onto the elevation grid exactly as rule 05b does), the same
  cells zsini, the weir tracing and the water-level boundary treat as sea.
  Rule 05a takes `landuse_source` as input instead of `deltadtm_mask`. On
  basin 620947 the two differ by 15 km2 of sea-connected creeks, estuaries
  and lagoon that land use calls sea and DeltaDTM does not (they used to
  keep FathomDEM's water-surface values), and by a 3.3 km2 strip of beach /
  tidal flat the other way round. `src.raster.clip_ocean_from_topo`, the
  `deltadtm_mask` catalogue entry and `tools/build_deltadtm_mask_vrt.py`
  are no longer used by the pipeline (left in place).
- **GEBCO depth clamp, both ends, relative to local mean sea level** (the
  MDT surface in the GOCO06s frame). `terrain.gebco_max_depth_m` is now
  10 m (was 7 m, and measured from 0 m GOCO06s instead of from MSL, which
  sits about 1 m higher). New `terrain.gebco_min_depth_m` (2 m): on sea
  cells, GEBCO shallower than MSL - 2 m is lowered to it. That removes
  GEBCO's too-shallow / above-sea-level artefacts at the coast, and gives
  every creek and estuary GEBCO cannot resolve a defined depth: they come
  out exactly 2 m deep (620947: 13 km2 of narrow sea, median depth 0.96 m
  before, with values from 8 m below to 10.8 m ABOVE sea level). Not
  applied to non-sea cells, where GEBCO is only the fallback for a land
  pixel FathomDEM has no data for.
- **Coast blend** (`terrain.coast_blend_m`, 300 m; 0 switches it off): in
  the band of sea within that distance of the coastline, the bed is
  interpolated linearly from the nearest FathomDEM elevation (at the coast)
  to GEBCO (at the band's outer edge) -- `src.raster.blend_coast`.
  FathomDEM pixels themselves are never changed. **Open water only**
  (`src.raster.open_water_mask`): sea narrower than twice the band (under
  600 m) is not blended, because a band reaching in from both banks would
  fill a creek back up towards bank level and undo the 2 m clamp. Inside
  the band the bed is by design shallower than the clamp, and below a high
  coast (dune, cliff) it forms a 300 m apron ramping down from that height.
- **Tiles stay on their own pixel lattice** (`target_aligned_pixels=True` in
  the GEBCO merge and in `src.raster.merge_tiled_raster`). With bare bounds
  rasterio starts the output grid at the clipping box's corner and resamples
  onto it (nearest), which shifted the ~450 m GEBCO field by up to half a
  pixel depending on where the box happened to start, and FathomDEM by up
  to half of its ~30 m pixel. On basin 620947 two clipping boxes gave sea
  beds differing by 0.61 m on average (up to several metres) before, 0.03 m
  after; land 0.14 m before, 0.02 m after. This also shifts every existing
  basin's elevation slightly (land: mean +0.007 m on 620947).

`elevation_merged.tif` changes for every basin, so everything from rule 05a
onward reruns.

# 2026-10-08: optional rotated SFINCS grid, one shared grid definition (- JS)

New `sfincs.grid.rotated` (default `false`) and per-basin
`sfincs.grid.rotated_overrides`. With `true` the model grid is fitted to the
minimum rotated rectangle around the delta polygon instead of its
axis-aligned bounding box, which cuts the inactive part of the grid for
elongated, oblique deltas (about -37% cells for 1416812, -36% for 620947,
-6% for 4267691; measured on the existing domain polygons). **Not yet
validated with a SFINCS run** -- keep the default `false` until one basin
has been run both ways.

- New `src/grid.py`: the grid frame (`fit_grid_frame`), the grid definition
  (`build_grid_def` / `load_grid_def`), `create_model_grid`, and
  orientation-independent `cell_size_m` / `cell_area_m2` / `footprint`.
- Rule 02 fits the grid frame and stores it in `domain_bbox.json`
  (`grid_frame`). For a rotated basin the clipping `bounds` are taken around
  the rotated rectangle (+ `delta_buffer_m`), so every preprocessing raster
  covers the whole model grid. Preprocessing rasters themselves stay
  north-up.
- Rule 08c subdivides the frame and writes `{basin_id}_sfincs_grid.json`
  (x0/y0/dx/dy/mmax/nmax/rotation/epsg + transform), now in SfincsModel's
  own orientation (row 0 on the origin side). This file is the only grid
  definition: rules 09, 09b, 10 and 13 (skeleton) read it and the two
  SfincsModels are created from it (`sf.grid.create`), replacing four
  separate `create_from_region(rotated=False)` fits and the y-flip rule 09b
  replicated. Rules 09b, 10 and 13 take `sfincs_grid` as a new input.
  Unrotated grids are identical to before (checked against
  `create_from_region` for all seven existing basins, both orientations).
- Cell size / area no longer read `transform.a`, `a*e` or
  `rio.resolution()` on model-grid rasters, which are dx*cos(rotation) and
  dx*dy*cos^2(rotation) on a rotated grid: `protection_weir.GridArrays`,
  `river_burn.burn_river_channel`, `landuse.write_roughness_raster`,
  `river_conditioning`, `adaptation_method_post` (pump / retention volumes),
  `adaptation_method_pre`, `postprocessing.compute_flood_progression`,
  rules 15 and 16.
- `postprocessing._coarsen_for_memory` rewrites the transform after
  coarsening (rioxarray keeps the fine-pixel one on a rotated raster).
- Plots: new `plots.imshow_on_grid` (draws a model-grid raster through its
  own affine transform) used by the coastal protection weir plot, the crest
  gap map, the wetland dike positions and rule 13's zsini plot;
  `plots.reproject_max_for_plot` warps with `rasterio.warp` from hydromt's
  transform instead of `rio.reproject` (which crops or raises on a rotated
  raster) -- used by the max inundation map, the inundation check and the
  flood animation.

Rerun scope: `sfincs_grid.json` changes format, so every basin reruns from
rule 08c; a basin switched to `rotated: true` reruns from rule 02.

# 2026-10-08: machine-specific paths only from environment variables (- JS)

`results_dir` and `sfincs.simulation.sfincs_exe` are removed from
`config.yml`, and `meta.root` from `data_catalogue.yml` and
`adaptation_strategies.yml`. The three environment variables that used to
*override* those committed values are now the only source, and are
required (see CONTRIBUTING.md "Local machine paths"):

- `GCFM_RESULTS_DIR` → `config["results_dir"]` (`00_common.smk`).
- `GCFM_RAW_DATA_ROOT` → `CATALOGUE["meta"]["root"]`, now set inside
  `src.io.load_catalogue`, so scripts that load the catalogue themselves
  (rule 01, `tests/`) get the same root. Also used as the root for strategy
  measure files (`ADAPT_CATALOGUE_ROOT`).
- `GCFM_SFINCS_EXE` → rule param `sfincs_exe = sfincs_exe_path` in rules
  10 (modelled depth), 14, 16 and 18a — resolved lazily, so rules that
  don't run the solver work without a SFINCS binary.

A missing variable raises an error naming it and the PowerShell command to
set it (`src.io.local_path`). The standalone scripts in `tools/` and
`tests/` no longer hardcode `D:/GCFM_UU/...` and read the same variables.

# 2026-10-08b: fixed main-grid resolution, one river burn on the subgrid pixel grid, empirical depth option and subgrid switch removed (- JS)

Every basin has to be rebuilt from rule build_sfincs_grid (08c) onward.

## Main-grid resolution is a fixed config value (default 100 m)

Rule optimize_grid_resolution (08b) derived dx per basin as
max(20th-percentile channel width / 3, sqrt(polygon area / 4,000,000)). On
large deltas the cell budget always won (4267691: 150 m against a 52 m width
target), so the "3 cells across the channel" criterion was only met on small
ones. The rule, its script, `src/grid_resolution.py`,
`{basin_id}_grid_resolution.json` and the `sfincs.grid.optimize_resolution`
config block are removed.

- `sfincs.grid.resolution_m` (default 100) sets dx for every basin; with
  `nr_subgrid_pixels: 10` the subgrid pixel is 10 m. Channels narrower than a
  cell are carried by the subgrid tables.
- `sfincs.grid.resolution_overrides_m` optionally sets a different dx for
  individual basins (keyed by basin id), e.g. to keep a very large delta
  within the memory of the machine it is built on. Committed with
  `4267691: 150`. Changing one basin's override only reruns that basin.
- Rules 07, 08c, 09b, 10, 13, 14 and 18a take dx from `grid_resolution_m()`
  (`00_common.smk`) as a rule parameter. Rule 07's visible_on_grid diagnostic
  therefore uses the real dx instead of a static 200 m.

## Production now runs on the channel the dike crests were calibrated against

Rule modelled_depth_estimation (10) always burned its calibrated bed on the
model's own subgrid pixel grid for rounds 1 and 2, but kept that file inside
`depth_crest_calibration/`. Production (rule build_sfincs_skeleton, 13) built
its subgrid tables from a second burn on the ~30 m native DEM grid, which
hydromt then resampled: a different channel shape than the one the weir
crests were calibrated with.

- Rule 10 now declares the fine burn as an output,
  `{basin_id}_river_burned_subgrid.tif`, and rule 13 reads it directly for
  `sf.subgrid.create()`. It is already on hydromt's subgrid pixel grid, so no
  resampling takes place; rule 13 raises if transform or shape differ.
- The main-grid channel elevation (`river_burned_dem_sfincs_grid.tif`, same
  filename) is no longer a separate burn at dx that set every cell the
  channel touches to bed level. It is the per-cell MEAN of the subgrid pixels
  with the fine burn in place (`src.river_burn.mean_elevation_on_coarse_grid`),
  so a narrow channel lowers a cell only in proportion to the area it
  occupies. Calibration rounds 1-2 and production both use it. The set of
  channel cells is unchanged.
- The native-resolution `{basin_id}_river_burned_dem.tif` is no longer
  written. Rule 13 was its only consumer.
- `burn_river_channel` now returns the natural DEM on the burn grid in place
  of its former (always-NaN) nodata value.

Tested on basin 2433835 (rules 07-17 rerun at dx = 100 m, storm-tide
hydrographs disabled because the GTSM file was not available):

- With the subgrid on, SFINCS does not use the main-grid `dep` for the flow:
  a spin-up with `sfincs.dep` overwritten by +25 m in every cell gave water
  levels bit-identical to the unchanged run.
- Production's `subgrid/dep_subgrid.tif` is pixel-identical to calibration
  round 1's and round 2's, and all 93,869 burned pixels appear in it
  unchanged.
- The main-grid mean differs from the block mean of `dep_subgrid.tif` by
  0.00 m (median) and at most 0.48 m, in cells the channel only clips (the
  burn's own bilinear terrain vs hydromt's background).
- Round 2: 2 of 2,019 edge cells exceed their crest, by at most 0.004 m.
- `surge 250 / river 50` without SLR floods 14.2 km2 (4.0 % of land),
  against 12.8 km2 (3.6 %) in the 2026-09-17 results at dx = 70 m. The
  committed `default` scenario (same RPs, `slr_m: 0.5` since 2026-09-18)
  floods 266 km2 (75 %): its sea boundary starts at +0.60 m, above the
  +0.40/+0.50 m coastal crest.

## Empirical depth estimation and power-law depth removed

`river_processing.depth_method` and rule empirical_depth_estimation are gone;
the SFINCS-based calibration is the only way river depth and dike crests are
set. Removed with it: `10_depth_estimation_empirical.smk/.py`,
`src/estuarine_depth.py`, `src/river_preburn.py`,
`src.river_network.compute_hydraulic_depth`, the `rivdph_powerlaw` comparison
column, `plot_hydraulic_relations(_with_estuarine)` and
`plot_river_network_width_discharge`, the whole
`river_processing.empirical_estimation` config block, and the
`nienhuis_delta_characteristics` catalogue entry. Rule 13 now imports the
calibrated coastal protection weir unconditionally.

`modify_hydrograph` (in that config block) went with it: rule 07 no longer
writes `protection_discharge`/`protection_rp_yr` to `river_forcing.nc`, and
`build_design_discharge_matrix` lost its `apply_protection_floor` argument.
Riverine protection is represented by the calibrated riverbank weirs only.

## Subgrid is mandatory

`sfincs.subgrid.enabled` and every `include_subgrid` parameter are removed.
The model relies on the subgrid tables to carry channels narrower than a main
cell, so a run without them was never a valid configuration.
`postprocessing.get_bed_level` now raises if `subgrid/dep_subgrid.tif` is
missing instead of falling back to the run output's `zb` (the lowest subgrid
pixel of each cell). `nr_subgrid_pixels`, `nr_levels` and `nrmax` are
unchanged.

# 2026-10-08: storm-tide hydrographs from GTSM, mean-discharge base flow and spin-up, volume-based pumps, Chao Phraya strategies scales (-KL)

## Surge boundary from storm-tide hydrographs (HGRAPHER on GTSM) instead of COAST-HG / half-cosine

The `boundary_forcings.surge.coast_hg` config block and the `Coast_HG`
catalogue entry are replaced by `boundary_forcings.surge.hydrograph` and a
new catalogue entry `storm_tide_hydrographs`
(`GTSM_storm_tide_hourly/GTSM_storm_tide_rp_hg.nc`). The file is built by
the new `tests/KL_gtsm_storm_tide.py`, which ports the HGRAPHER method
(Dullaart et al. 2023) to the hourly GTSMv3 reanalysis 1950-2024 (CDS
`sis-water-level-change-timeseries-cmip6`). Before the analysis it removes
the mean-sea-level trend with a 1-yr running mean, so levels refer to a fixed
local MSL like COAST-RP. Per station it holds the average tide (high water at
t=0), the normalised average surge shape (peak = 1 at t=0), and COAST-RP
storm-tide levels.

- Rule 07: new `src.surge.extract_hydrograph_components` matches each
  surge station to its nearest hydrograph location and cuts the tide and the
  surge shape to `-window_hr..+window_hr`. They are written to
  `surge_forcing.nc` as `hg_time_hr`/`hg_tide_m`/`hg_surge_shape`/`hg_match_km`.
  Rule 07 raises if any station lies more than `max_match_km` from the
  nearest location. The event window starts right after the lead-in, and the
  river wave's lead is shifted so **the river peak lands on the surge peak**.
  The total forcing length becomes lead-in + 2 x `window_hr`. Rule 07 raises
  if half the river period doesn't fit in the window.
- New `src.surge._hydrograph_surge_matrix`, used by
  `build_design_surge_matrix` for every non-null `surge_rp` whenever the
  hydrograph data is present. The boundary is the average tide plus each
  station's calm level (MDT, + SLR x fingerprint). For an RP it adds
  `A x surge_shape`, where `A = RP level - tide high water` (A >= 0). The
  peak, a surge on tidal high water, therefore equals
  `lookup_storm_tide_at_rp` exactly. `Tide` gives the tide only. The
  boundary holds the calm lead-in level before the window and blends into
  the series over `ramp_hours`.
- Removed: `extract_tide_cycle_from_coast_hg`, `tile_periodic_signal`,
  `LUNAR_DAY_HOURS`, and the `tide_cycle_hr`/`tide_cycle_value_m` variables.
  With `hydrograph.enabled: false`, an RP falls back to the old half-cosine
  over `period_hr`, and `surge_rp: Tide` raises an error.
- New config keys: `enabled` (true), `window_hr` (60 -> 120 h event window),
  `ramp_hours` (6), and `max_match_km` (10).

## River base flow is the mean discharge, in the events and the spin-up

- `build_design_discharge_matrix`'s lead-in/tail level is now
  `mean_discharge` for every scenario, no longer bankfull. A river-RP
  scenario now differs from `river_rp: Mean` only by its flood peak.
- The spin-up (rule 14) now holds each crossing at its `mean_discharge`
  instead of the RP=1 discharge (`interpolate_discharge_at_rp`, no longer
  imported there). Spin-up and event base flow now match, so the river no
  longer steps when an event starts from the restart. Rule 18c's "spin-up
  permanent water" class now means wet under a mean-discharge river with a
  calm sea.

## Post-processing pumps: volume over the flood duration, removed as a uniform layer

`apply_pumps` (`src/adaptation_method_post.py`):
- **Pumped volume** = capacity x the **river flood duration**, no longer
  capacity x the whole event run (`tstop - tstart`, which included the calm
  lead-in/tail). New `_river_flood_duration_s` reads the scenario's
  `sfincs.inp`/`sfincs.dis` and counts the time within the event run when
  any discharge point is above its starting level. It returns 0 for
  `river_rp: Mean`/`null`, so the pumps then remove nothing.
- **Removal**: the volume is removed as a uniform layer over the river and
  compound cells (attribution classes 1 and 3). This replaces the naive
  `volume / area`, which under-removed whenever depths weren't uniform. Each
  cell loses `min(depth, d)`, where `d` comes from the new shared helper
  `_uniform_layer_depth`. `apply_water_retention` now uses the same helper
  in place of its own inline copy.
- Fully drained cells now become NODATA instead of 0.0, as in
  `apply_water_retention`, so downstream "flooded" counts are correct.

## Strategies for the Chao Phraya

`config/adaptation_strategies.yml`: `protect_closed_04/09/1` and
`accommodate_04/09/1` now carry Chao Phraya coastal-flood values: levee and
urban raising of 2.3 / 5.1 / 5.7 m, and pumps of 620 / 1395 / 1550 m3/s at
`adaptation_chaophraya/*.geojson`. The previous river-flood values are kept
as comments. `data_catalogue.yml`'s delta polygons were briefly switched to a
Chao-Phraya-only file to run it and now point back at
`DeltaWebs/modified/9_polygons.gpkg` (all 9 deltas, Chao Phraya included).

## New analysis scripts (`tests/`)

- `KL_gtsm_storm_tide.py`: builds the storm-tide hydrograph file (see above).
- `KL_rp100_event_plot.py`: plots the RP100 storm-tide event (tide + surge)
  at the station nearest each delta.
- `KL_csi.py`: compares the post-processed (POST) and re-modelled (PRE) flood
  maps per event and strategy, with PRE as the reference. Reports
  hits/misses/false alarms, CSI, agreement and the Heidke skill score.
- `KL_flood_map_pre_post.py`: maps PRE and POST side by side, with a third
  panel showing where they agree and disagree.
- `KL_results_figures.py`, `KL_flood_maps.py`, `KL_domain_figures.py`: extended.


# 2026-09-18: changes SLR to be outside config.yml, added Tide and Mean river discharge (-KL)

## SLR moved from config.yml to being per scenario, so river flood can run without SLR (`config/scenarios.yml`)

`slr_m` (target global-mean SLR, m) is no longer a single shared value in
`config.yml`'s `boundary_forcings.surge.slr` block -- it is now a per-scenario
key in `config/scenarios.yml` (default `0.0` if omitted), read via
`scenario_params()` in `00_common.smk` and applied at scenario-build time the
same way `discharge_multiplier` already was. Previously every scenario shared
one `slr_m`, so bumping it forced every already-built scenario's forcing to
rebuild; now changing one scenario's `slr_m` only reruns that scenario's
build + event run. `config.yml`'s `slr:` block keeps only `enabled` (gates
whether rule `get_boundary_forcings` fetches/computes the AR6 fingerprint at
all) plus the AR6 lookup coordinates (`ssp_scenario`, `confidence_level`,
`year`, `quantile`) -- these still apply to every scenario of a basin, since
`slr_fingerprint` itself is scenario-independent (dimensionless, only scaled
by `slr_m` downstream).

## New `surge_rp: Tide`

A scenario's `surge_rp` (`config/scenarios.yml`) can now be the string
`Tide` (case-insensitive) instead of `null` or a COAST-RP tabulated RP --
validated in `00_common.smk`. It builds a genuinely oscillating tidal
hydrograph instead of collapsing to a flat calm-sea baseline:

- New `src.surge.extract_tide_cycle_from_coast_hg` pulls one representative
  tidal cycle per station (default one lunar day, `LUNAR_DAY_HOURS` =
  24h50m) from the quiet, pre-storm portion of a COAST-HG hydrograph
  (Dullaart et al. 2023) -- COAST-HG only publishes the combined tide+surge
  signal, no standalone tide-only variable, so this lead-in is used as an
  approximation. Rule `get_boundary_forcings` (07) now writes this cycle
  into `surge_forcing.nc` as `tide_cycle_hr`/`tide_cycle_value_m`. New config
  key `boundary_forcings.surge.coast_hg.variable`:
  `hydrograph_average_tide_signal` (default) or `hydrograph_spring_tide_signal`
  (more conservative, larger amplitude).
- New `src.surge.tile_periodic_signal` repeats that one cycle across the
  full run by wrapping elapsed time modulo the cycle's own period and
  interpolating, so it stays phase-continuous instead of drifting the way a
  plain 24 h tiling would against the real semidiurnal/diurnal tide.
- `build_design_surge_matrix`'s new `"tide"` branch tiles the cycle across
  the whole time axis (NOT rounded to 0.1 m -- it's a varying signal, not a
  single absolute crest/lead-in level) and adds `slr_fingerprint * slr_m` on
  top when SLR is active.

## New `river_rp: Mean`

A scenario's `river_rp` can now be the string `Mean` (case-insensitive)
instead of `null` or a numeric RP -- validated in `00_common.smk`. It builds
a constant hydrograph at the crossing's own grand-mean discharge rather than
bankfull:

- Rule `get_boundary_forcings` (07) now computes `mean_discharge` per
  crossing (grand mean over the full GloFAS record, same possibly
  bias-corrected series the bankfull/EVA fit uses) and writes it into
  `river_forcing.nc`.
- `build_design_discharge_matrix`'s `"mean"` branch uses `mean_discharge` as
  both the lead-in and design level -- a flat, realistic ambient river,
  useful for isolating the other driver (e.g. `coast_100`'s river side).
- **Behaviour change:** `river_rp: null` used to mean "mean conditions" and
  built a constant *bankfull* hydrograph. It now means the river driver is
  fully excluded -- zero discharge, flat hydrograph (matching how
  `surge_rp: null` already meant no surge). Any scenario that wants a
  present-but-inactive river now sets `river_rp: Mean` explicitly instead of
  relying on `null`.

## Related

Every absolute coastal water level (calm-sea baseline, storm-tide RP
lookup, weir crests) is now rounded UP to the next 0.1 m via new
`src.surge.ceil_water_level`, used consistently by `calm_sea_levels`,
`lookup_storm_tide_at_rp`, and the new `storm_tide_at_rp_interpolated`
(arbitrary-RP interpolation, used by rule 10's coastal calibration) -- so a
level is never underestimated by rounding, and every level sits on the same
grid as the weir crests it's compared against.

`config/scenarios.yml` scenarios reworked around the new keywords:
`coast_only`/`river_only` now use `Tide`/`Mean` respectively for the
inactive-but-present driver instead of a small numeric RP; `coast_500` /
`coast_only_500` renamed to `coast_100` / `coast_only_100`; `compound_500`
renamed to `compound_100c_500r`; `discharge_multiplier` reset to `1.0`
everywhere now that `river_rp: 500` etc. reach real RP discharges directly.

# 2026-09-14: selectable land-use source, ESA WorldCover (10 m) alongside Copernicus LC100 (- JS)

`config landuse.source` now picks the land-use source: `copernicus_lc100` (the previous behaviour, 100 m) or `esa_worldcover` (ESA WorldCover 2021 v200, 10 m). **Committed set to `esa_worldcover`**, so a run picks the 10 m source unless the key is switched back. New **rule prepare_landuse (02b)** writes THE per-basin classification both modes share, `{basin}_landuse_source.tif` (WGS84, source resolution, clipped to the domain bbox, in pipeline codes), which rules 03/05b/05c/09b all read -- so nothing downstream is source-conditional.

**The sea.** WorldCover has no open-sea class: sea, lagoons, rivers and lakes are all class 80, while this pipeline identifies the sea everywhere as class 200 (sea_mask, both land masks, the coastal weir's ocean mask, zsini, the water-level boundary). 200 is therefore DERIVED -- the sea is the water you reach swimming in from outside the domain, and the rivers are where that stops:
1. barrier = the basin's own clipped river network (rule 06) buffered to each reach's SWORD width, minus anything LC100 calls sea (SWORD lines run past the shoreline at the mouths);
2. sea = water components MINUS that barrier which touch the domain window's border AND hold at least one LC100 open-sea pixel (the guard against inland lakes/upstream rivers that happen to reach the border: on the Mississippi 44 bodies touch it, 3 qualify);
3. plus WorldCover nodata where LC100 says sea -- the open ocean beyond WorldCover's tile footprint, 11,177 km2 in the Mississippi's own domain.

So LC100 remains an input in both modes. Results: Ebro sea 859 km2 (LC100 itself: 842), water left as class 80 down to 26 km2, lagoons still 80, the channel still 80 above its mouth; Mississippi sea 41,766 km2 with the channel blocked. Large sea-connected bays and lakes ARE sea, Lake Pontchartrain included.

A first version instead grew the sea from LC100's own sea cells and capped it at `sea_fringe_m`. That cap cut through physically continuous water, leaving nearshore sea classified as inland water: 47 km2 on the Ebro and 5,781 km2 on the Mississippi, where no distance separates sea from river and marsh (at 3.2 km it still left 7,407 km2 and began leaking up-river). Replaced, and `landuse.sea_fringe_m` with it (now `river_barrier_width_factor`, `river_barrier_min_width_m`).

**Rule order.** Rule 06 is split into `get_river_network` (the clip) and `plot_river_network` (its map), and the clip now runs BEFORE 02b: the clipped network is 02b's barrier, while the plot draws over rule 03's land mask and 03 reads 02b's output. One rule for both would be a cycle; the order is now 02 -> 06 clip -> 02b -> 03 -> 06 plot. Rule 02b uses this per-basin network, never the raw global SWORD.

**Upscaling.** Classes are categorical, so `landuse.tif` (05b) and `landuse_on_grid.tif` (09b) are now resampled by **mode** instead of nearest-neighbour, which kept one arbitrary source pixel per cell (harmless while the source was coarser than the grid, wrong once it is 10 m). Manning's n is continuous, so `roughness.tif` (05c) and `roughness_on_grid.tif` (09b) are **area-averaged from the source at its own resolution** (`landuse.roughness_aggregation`: `area_mean`, default, or `conveyance` = harmonic mean, the equal-depth composite n hydromt's subgrid tables use) rather than reclassified from the already-upscaled class raster -- which handed a cell that is 60% water and 40% built-up water's own 0.02. On basin 2433835's 70 m grid, 30% of cells hold more than one class and 12.9% of all cells change by more than 0.01 in n.

**Roughness resolution.** `roughness.tif` (05c) is now written on the elevation grid SUBDIVIDED to about the source's own pixel size -- ~10 m under WorldCover, the unchanged ~31 m under LC100 (whose 100 m pixels carry no finer detail). hydromt samples exactly this raster per SUBGRID pixel (7 m at `nr_subgrid_pixels: 10`) and averages it by conveyance itself, so its 100 samples per model cell now see ~49 distinct values instead of ~5. Staying an exact subdivision of the elevation grid keeps CRS and alignment with elevation/subgrid. `roughness_on_grid.tif` (09b) stays exactly on the model grid -- it IS the model's own `manning` field.

**Memory.** At 10 m a delta-sized window is 2.0 GIGApixels for the Mississippi (25M for the Ebro), and connected components on that would alone need an 8.2 GB int32 label array -- more than this machine has. Nothing in `src/landuse.py` holds a full fine window: the sea derivation (connected components + the rasterized river barrier) runs on a coarsened working grid capped at 60M px and is applied back by intersecting with the FINE water mask (so the 10 m coastline survives; only the connectivity geometry is resolved coarsely -- factor 6, i.e. a 55 m working grid, on the Mississippi), and every raster written -- 02b's source, 05b's mode-warp, 05c/09b's roughness -- is streamed in row blocks capped at 20M px. Peak memory is set by those caps, not by the delta's size. Measured on the Mississippi (58,197 x 35,077 px): rule 02b 93 s and a 60 MB file at +11 MB peak RSS, 05b's mode-warp onto the 31 m grid 65 s at +1 MB, 05c's 10.31 m roughness (44,766 x 32,106 px) ~10 min and a 396 MB file, with process RSS ending at 46 MB. On the Ebro the streamed result reproduces the earlier in-memory one: identical mean n (0.0411) on the 31 m grid, and the 0.35% of 05b cells that differ are 98.7% class-boundary cells (mode tie-breaking), scattered, not a shift. The source window is now snapped to whole source pixels, so it is a pure window read rather than a 0.07 px-shifted one.

**Averaging only when downsampling** (fixed the same day): `write_roughness_raster` picks `Resampling.average` only where the source is genuinely finer than the target, and nearest otherwise. Area-averaging LC100's 100 m onto a 31 m grid blended neighbouring classes into intermediate n along every class boundary -- 58,859 distinct values where the source holds 7, i.e. invented sub-pixel detail. Nearest there reproduces the old class-value reclassification exactly, so the `copernicus_lc100` path is unchanged; WorldCover still averages.

**Figure writes survive a transient file lock** (a full rule 10 run died on this): on Windows, an existing PNG that another process holds open for a moment -- an antivirus scan, an image preview, Explorer's thumbnailer -- fails the write with `OSError: [Errno 22] Invalid argument`, not the PermissionError one would expect. It killed `modelled_depth_estimation` at its very LAST figure, after all three SFINCS calibration rounds had finished, and Snakemake then deleted the rule's outputs; reproduced afterwards, where a plain `open(path, "w+b")` failed and `savefig` to the same path succeeded seconds later. New `plots.save_figure` retries 4 times (1/2/3/4 s) and then raises naming the likely cause; every figure write in `src/` goes through it (`plots._save` and the three direct calls, `extreme_values`' three, `attribution_plot`'s one). The `savefig` calls inside `workflow/scripts/*.py` are deliberately NOT touched -- editing them would trigger a rerun of those rules -- so they remain exposed until their next edit.

**Plot fixes** (found by the first real WorldCover run, rules 05c/09b): `plot_roughness` built one colour per distinct value, which is right for a raster reclassified from ~10 classes but overflowed matplotlib's `BoundaryNorm` int16 index at 70,268 values (`OverflowError`), and its per-value loop would have been hopelessly slow. It now switches to a continuous 2nd-98th-percentile scale above `_ROUGHNESS_MAX_DISCRETE_CLASSES` (24) and keeps the labelled discrete colorbar below it. `plot_landuse` gained WorldCover's classes 10 (tree cover) and 95 (mangroves) in `_LC_NAMES`/`_LC_COLORS` -- they were drawn unnamed in default grey -- and its title now names whichever source produced the raster, read from the `landuse_source` tag that rule 02b writes and `warp_landuse_to_grid` carries along, instead of hardcoding "Copernicus LC100, 2019".

**Rule 03** vectorizes the same per-basin source, but decimates it by mode to at most 4M px first (`raster.vectorize_land_from_landuse`'s new `max_pixels`): these polygons are a figure background only, and tracing a 10 m window raw means 26M px on the Ebro (2.0 G on the Mississippi) and enormous speckle for no visible gain. Ebro: 0.2 s, 67 polygons, 835 km2 against the source's own 843.

**Also**: `tools/build_esa_worldcover_vrt.py` indexes the downloaded 3x3 degree tiles into the VRT mosaic the catalogue points at (`--check-deltas` reports the tiles each delta polygon still lacks; all 8 are covered); catalogue entry `land_use_esa_worldcover`; `lu_to_roughness_lookup.csv` gained class 10 (tree cover, n=0.12), WorldCover's replacement for LC100's 111-126; `OCEAN_WETLAND_CLASSES` gained 95 (mangroves, intertidal by definition) and moved, with `SEA_CODE`, into the new `src/landuse.py` (re-exported by `src.protection_weir` under its old names); `src.raster.build_roughness_raster` removed as superseded.

Not changed: rule 04's plot background still vectorizes the raw LC100 source over its own wider window, keeping that rule independent of the model-domain chain (and WorldCover, without a sea class, cannot be vectorized as "not sea" directly). Verified on basin 2433835 for both sources: sea extents agree on the source, elevation and model grids; `snakemake -n` resolves with either setting.

# 2026-09-14 Fixed and tested adaptation code, and added more adaptation measures

**Added**: `nbs_land_reclamation` (coastline extension via seaward land reclamation) and `water_retention` (DEM-lowering detention basin + containing weir, sized against a fixed `baseline_excess_volume` from the new attribution mask) preprocessing measures, previously left as follow-up. `urban_raising` (pre- and post-processing) replaces `dike_ring` for the "accommodate" archetype: raises the DEM (pre) or subtracts depth (post) at every flooded urban cell by a fixed additive amount, delta-wide rather than scoped to one hand-drawn ring -- directly comparable to the other delta-wide strategies, and the two variants are designed to match (raising the bed by X m produces the same residual depth as subtracting X m from flood depth, for the same forcing).

**Fixed**: `dike_ring` was silently broken -- `selected_measures` referenced `apply_dike_ring`, which was commented out, raising `NameError` on import; replaced by `urban_raising` instead of repairing it, since a ring around one hand-drawn zone was never comparable to the other delta-wide strategies anyway.

**CHanged**: `discharge_multiplier` (river discharge scaling) moved from one global `config.yml` setting to per-scenario in `scenarios.yml` (`scenario_params()`, `00_common.smk`) -- lets e.g. `river_500`/`compound_500` be amplified to reach genuinely flood-inducing discharge without also scaling `coast_500`'s own small RP=2 river component. This helped not re-run the whole pipeline when I switched between different flood events (and forgot to change the config.yml file).

**Fixed**: `water_retention`'s excavated pit read as pre-filled at t=0 instead of filling only as flood water arrived. Root cause: with spin-up enabled, every run is seeded from a shared, basin-level restart file whose water level (`zs`) was computed on the *original* terrain -- lowering the bed left `zs` untouched, so the same absolute water level landed on a much deeper pit. New module `src/sfincs_restart.py` reads/patches/writes SFINCS's (previously never parsed anywhere in this codebase) binary `.rst` format -- reverse-engineered and empirically validated against basin 2433835 (byte-exact round-trip; `zs` cross-checked via `sfincs.ind`'s own active-cell ordering against `mod.grid.mask`, zero mismatches across all 263,907 cells). `apply_water_retention` now writes a patched copy with `zs` shifted by the change in each coarse cell's own bed reference, preserving whatever relative depth existed before excavation (dry stays dry, already-wet stays at the same relative depth). That shift is computed as `min(dep_new) - min(dep)` per coarse cell (matching hydromt_sfincs's own subgrid table builder, which keys each cell's bed reference on `elevation.min()`) -- an initial version using the MEAN of the fine-resolution elevation change instead under-shifted boundary cells (confirmed: 690/4,657 cells off by >0.5 m, worst case off by nearly the full 16 m excavation on a real run), which spuriously inflated both the pit's own apparent capacity and flooding elsewhere in the domain. `18a_adapt_pre.smk`/`.py` updated so every strategy gets its own local restart (patched for `water_retention`, copied through unchanged otherwise) instead of sharing the basin-level one directly.

Verified: both new/changed modules import cleanly; `snakemake -n` dry runs resolve for representative strategies with and without `water_retention`/`urban_raising`; the restart patch validated end-to-end against the real `NBS_protect_open_1` retention zone geometry (4,657 coarse cells, all correctly shifted).

# 2026-09-11d: dead-code cleanup (- JS)

Following the re-run of `docs/dead_code_audit.md` (now also covering `tests/` and `tools/`).

**Removed** (no call site anywhere):
- `src/raster.py`: `resample_to_utm_array`, `load_raster_to_utm_array`, `clip_raster`.
- `src/river_depth_calibration.py`: `place_reach_midpoint_observations`, `sample_model_bed_at_points` (and the now-unused `Point` import).
- `src/extreme_values.py`: `analyse_cell_gev_only`, `gpd_return_value` (the pipeline uses `gpd_return_value_table`; the `pot_scale` attribute text in `river_forcing.nc` now points there), `EVAResult.as_flat_dict` (and the `asdict` import), and the unused "reserved for future use" locals `_fit_method` / `_ci_alpha` (the config keys are still read by `analyse_cell`).
- `src/protection_levels.py`: unused `_HAZARDS`.
- `scripts/10_depth_estimation_modelled.py`: unused `region_utm`.
- **`{basin}_intersecting_basins.gpkg`**: rule 02 wrote a second copy of the delta polygon whose only reader was rule 08, passing it to an unused `river_basins` parameter of `plots.plot_cleaned_network` (its overlay code was commented out). The output, the rule-08 input, the parameter, the commented block and `domain_bbox.json`'s hard-coded `n_intersecting_basins: 0` are gone.
- 17 orphaned `.pyc` caches whose sources no longer exist (git-ignored, local only).
- **Broken test scripts** (read files, folders or config keys the pipeline no longer has -- `_river_network_processed.gpkg`, `_river_network_estuarine.gpkg`, `landuse_corrected.tif`, `zsini_coastal_dry.tif`, the old `results/{basin}/sfincs/` layout, `sfincs.grid.resolution`, `sfincs.event`, `river_processing.conditioning`): `tests/test_bank_elevation_check.py`, `test_bank_elevation_check_sfincs.py`, `test_discharge_sensitivity.py`, `test_zsini_sensitivity.py`, `test_discharge_return_period_response.py`, `test_subgrid_river_depth_profile.py`, `diagnose_landuse_correction.py`, `plot_main_grid.py`, `animate_water_level.py` (the pipeline's own `02_flood_animation.mp4` covers it). With them `src/river_network.py`'s `trace_seed_mainstem_paths` and `sample_dem_near_river` lost their only user and were removed too (plus five imports only they used).

**Fixed**:
- `plots.plot_hydraulic_relations_with_estuarine` promised to show `L_e_m` but ignored it: the estuary length is now written as an annotation in the correlation panel (the panel plots depth vs depth, so there is no distance axis for a vertical line).
- `plots._OVERLAY_LEGEND_HANDLES`: `Patch(color=..., edgecolor=...)` emitted a matplotlib UserWarning on every import of `src.plots` -> `facecolor=`.
- Rule 05a docstring still said GEBCO is re-referenced by *subtracting* the MDT (now "adding", matching 2026-09-10's sign fix).

**Added**: `05a_elevation_datum_correction.png` carries a note below the map that FathomDEM and the land-use map behind it (grey) are not fully aligned, and that GEBCO is used where FathomDEM has no coverage (new optional `note` argument of `plots.plot_datum_correction_delta`).

**Kept, as decided**: the adaptation code (the unimplemented `storm_surge_barrier` measure and its commented-out stub, the uniform-signature parameters, `18a`'s unused `skeleton_inp_path`), `workflow/archive/` and `tests/archive/`. Rerun impact: the rule 02 / 08 edits change those rules' code, so Snakemake reruns from rule 02 (outputs are unchanged apart from the dropped file/JSON field).

# 2026-09-11c: land masks from the land use on the model grid; last OSM traces removed (- JS)

No OSM data had been read since 2026-08-06, but the naming hid that: `{basin}_land_polygons.gpkg` (rule 03) is the NATIVE Copernicus land use (!= 200) vectorized, yet plot functions called it `osm_land_path`, and it was also used for the models' water-level boundary (`exclude_polygon` in rules 10/13) although the model grid classifies land/sea with `landuse_on_grid.tif` -- a different geometry (2433835: 2 of 783 boundary cells on land use != 200). Rule 11b still downloaded real OSM web tiles; rules 13 (skeleton diagnostics) and 18c (attribution map) satellite tiles.

**Changed**:
- **Boundary**: rules 10 and 13 create the water-level boundary without polygons, then `src.raster.restrict_waterlevel_boundary_to_sea` returns every boundary cell whose `landuse_on_grid` != 200 to a normal active cell (2433835: 783 -> 781). **Bug fixed the same day**: this first called `create_boundary(btype="waterlevel", reset_bounds=True)` -- with no polygon or elevation filter hydromt's `reset_bounds=True` only resets and returns, so no boundary cell was set and rule 10 failed at `create_boundary_points_from_mask` ("The mask should have values greater than 1"). Now `reset_bounds=False` (the mask is fresh from `create_active` anyway; 2433835: 1455 edge cells -> 780 on open sea, 21 boundary points), and both rules raise a clear error if no sea boundary cell remains.
- **Grid-aligned land mask**: rule 09b (`grid_align_landuse`) writes `{basin}_land_mask_on_grid.gpkg` (`src.raster.vectorize_land_mask_on_grid`: land use != 200 traced from `landuse_on_grid.tif`, vertices exactly on cell corners, WGS84) -- the background of every figure from 09b on (rules 09b, 10 both variants, 11 upstream check, 13, 14, 15, 16, 18a run, 18b, 18c, `tools/replot_event_figures.py`, test plot scripts). Figures made before the SFINCS grid exists (rules 04-09, 11b) keep rule 03's native mask.
- **Web basemaps removed**: 11b's `cimgt.OSM()` tiles -> rule 03's mask; rule 13's four `plot_basemap(bmap="sat")` figures and 18c's attribution map -> the grid mask via new `plots.add_land_background_to_geoaxes`. No internet needed for any figure.
- **Cleanup**: `osm_land_path` -> `land_polygons_path` (plots.py, extreme_values.py, all call sites); the `water_bodies_path` overlay (white patches of land use 200 from a third raster, `landuse.tif`) removed everywhere -- both masks already exclude 200, so it only added a misaligned second outline -- and with it the `landuse.tif` inputs rules 06, 11, 15, 16 and 18a-run took only for that; stale "from OSM land polygons" comment in `src/raster.py`; stale OSM entries in `Reference_memory.txt`. Also fixed `tests/animate_water_level.py` passing `landuse.tif` as its sea mask (never equals 1, so nothing was masked).

Verified: land mask area == land cell count x cell area (664.409 km2 both) with every vertex on a cell corner; boundary helper on the real skeleton mask; a `plot_basemap` figure with the land background renders; code-health check clean; `snakemake -n` resolves. Not changed: `tests/test_zsini_sensitivity.py` / `tests/test_discharge_sensitivity.py` still use the old `exclude_polygon` build -- both were already broken (config keys/files that no longer exist).

# 2026-09-11b: coastal flooding below the protection level -- spin-up startup wave and coastal crest (- JS)

`coast_10` (surge RP 10, river RP 2; protection RP 41 coastal / 51 riverine) showed ~60 km2 of flooding behind the dike. Diagnosed on basin 2433835 (MDT and weirs were fine -- SFINCS reads the weir in spin-up and event; the 290 weir segments SFINCS drops are links whose ground is already above the crest): sea water came OVER the coastal dike at two moments.

1. **Spin-up startup wave.** The sea starts at the calm-sea level (0.0 m) but the spin-up boundary jumped straight to the RP-1 level (0.30 m). The step travels in, shoals and reflects: up to +1.1 m at the 0.40 m coastal crest, up to 650 coastal segments overtopped for ~2 h. The water fills protected lagoons/wetlands (beds ~-1 m), can't drain back over the crest, and the restart carries it into EVERY event run -- 15,440 of coast_10's 17,404 flooded land cells were already wet when the event started, at levels below sea level. A second mismatch: the spin-up ENDED at RP 1 (0.30 m) while every event's boundary lead-in starts at the calm-sea level (0.00 m), so the boundary dropped 0.30 m the instant the event started from the restart. **Fixed**: the spin-up sea is now held at each station's calm-sea level (`calm_sea_levels`, the event lead-in's own level; the river stays at RP 1), ramped from the sea's starting level (zsini's rounded basin mean -- normally identical) over `sfincs.spinup.boundary_ramp_hours` (6 h). Verified by rerunning the 24 h spin-up that way: coastal segments overtopped 602 -> 0, protected cells wet at the end 10,622 (~52 km2) -> 6 (the one small undiked lagoon patch); spin-up end level == coast_10's lead-in at every station. Rule 18c's "spin-up permanent water" class now means wet under an RP-1 river with a calm sea.
2. **Coastal crest vs simulated coastal water level.** The crest was the offshore COAST-RP level at RP 41, but SFINCS's sea level at the dike rises well above the boundary level (coast_10: up to ~0.8 m under a 0.4 m boundary peak; 1,491 of 2,243 coastal segments overtopped at the peak hour). Worsened at the Ebro by a very flat storm-tide curve -- 0.264 m (RP 1) to 0.449 m (RP 1000); RP 10 vs RP 41 only 3.7 cm apart, which the 0.1 m round-up erases (both 0.40 m). **Fixed**: rule 10 forces rounds 1 and 2 with a storm tide at the coastal protection RP (FLOPROS; per station, linear in RP between COAST-RP's tabulated RPs like the crest itself -- new `src.surge.storm_tide_at_rp_interpolated`; production's half-cosine over `surge.period_hr`, starting after the discharge ramp, rising from `baseline_m`), at the production surge stations. Every coastal edge's crest then comes from the simulated level at the dike (per-edge rule, floored at the FLOPROS crest), and round 2 verifies it. River and surge at their protection RPs together is conservative near the mouth. Round 0 (excavation) keeps the steady calm-sea boundary. Raises ValueError if `calibration_days` is shorter than discharge ramp + surge period.

Kept, as decided: the 0.1 m round-up on the forcing (storm tide and calm sea) as well as on the crests. Not changed: the flood metrics still count the river channel (coast_10: 11.4 km2, the 15 m "max depth") and permanent lagoons as flooded land.

**Also** in `config/scenarios.yml`: `coast_10` (surge RP 10 / river RP 2, the scenario this diagnosis ran on), plus `river_50`, `coast_50` and `compound_50` alongside the existing RP-500 set.

# 2026-09-11: inundation-depth maps use a fixed 5 m colour-bar maximum (- JS)

`plot_inundation_check` (01_inundation_ratio), `plot_max_inundation_map` (spin-up / calibration max inundation) and the depth frames of `animate_flood_progression` used to stretch their colour bar to each map's own 99th percentile, so the same colour meant a different depth in every figure. They now share `plots._INUNDATION_DEPTH_CBAR_MAX_M = 5.0` (deeper cells saturate, colour bars keep `extend="max"`). Water-level animations are unchanged (true min/max).

# 2026-09-10e: weir discharge coefficient 1.0 -> 0.6, and the documented overtopping formula corrected (- JS)

`river_depth_modelling.weir_par1` is now **0.6**, SFINCS's own recommended value for `par1` (also hydromt-sfincs' default), instead of 1.0. It is the discharge coefficient Cd of every weir this pipeline builds -- the coastal protection dike and the river-confinement walls -- so it scales overtopping discharge directly: the previous 1.0 passed ~1.7x the flow of the new value for the same exceedance.

The config comment describing the formula was also wrong, and is now SFINCS's actual weir law. Per metre of weir, with h1/h2 the water level above the crest on the high/low side: free flow `q = Cd * 1.7049 * h1^1.5` where 1.7049 = (2/3)^1.5 * sqrt(g) -- the factor the old comment (`Q = Cd*L*head^1.5`) left out entirely; submerged flow `q = Cd * h2 * sqrt(2g (h1 - h2))` once h2 > 2/3 h1; and NO flow at all while both sides sit below the crest, which is what makes the crest a real threshold rather than a resistance. `tests/plot_overtopping_volume.py` reproduced the old, incomplete formula and now matches.

# 2026-09-10d: option to leave ocean-linked wetlands outside the coastal dike (- JS)

**Added**: `river_depth_modelling.unprotected_ocean_wetlands` (default `false`). When `true`, `build_coastal_protection_weir` adds every wetland/lagoon patch (Copernicus LC100 80 = permanent water bodies/tidal flats, 90 = herbaceous wetland; `OCEAN_WETLAND_CLASSES`) that shares a cell edge with the open sea (`ocean_linked_wetland_mask`) to the seaward side, so the coastal dike runs along the patch's landward edge and the patch floods freely. 4-connectivity on purpose (SFINCS only exchanges water across shared edges; a corner-touching patch could never fill from the sea). The cells stay land otherwise -- not sea in `zsini_sea_cells`, counted in flood metrics. Applied in all three calibration rounds and the exported weir, so switching it reruns rule 10 and everything downstream. Basin 2433835 (geometry-only check on the real grid): 8,986 wetland cells (~44 km2) move outside the dike, plus 325 cells of small (<30-cell) land islands inside them that the existing `min_component_cells` rule dissolves; weir 280 -> 287 km. `tests/check_crest_calibration.py` now reports wetland-edge segments as their own category. New rule-10 output `visuals/10_calibration/dike_positions_wetland_switch.png` (`plots.plot_wetland_dike_positions`): both dike traces overlaid on the land-use classes, every run regardless of the setting (the other setting is traced for the figure only) -- grey = same position, red = OFF only, blue = ON only, zoom on the largest ocean-linked wetland patch. Also fixed rule 10's plot titles, which showed "preprocessing_inputs" instead of the basin ID (`calib_root.parent.name` -> the `basin_id` wildcard).

# 2026-09-10c: fixed the MDT sign -- MSL-referenced GEBCO and COAST-RP now get +MDT, not -MDT, to reach GOCO06s (- JS)

MDT (HYBRID-CNES-CLS22) is the mean sea surface's height ABOVE the GOCO06s geoid (CF `standard_name: mean_dynamic_topography`; the file itself shows +0.60 m in the Sargasso Sea, +1.12 m in the western Pacific warm pool, -1.46 m in the Southern Ocean), so H_GOCO06s = H_MSL + MDT -- `data_catalogue.yml` already stated the inverse, H_MSL = H_GOCO06s - MDT. Both MSL-referenced inputs were converted with the wrong sign: rule 05a did `gebco -= mdt` and rule 07 `rp_level = rp_level_raw - mdt` (and `coastal_protection_crest_m = mean_prot_raw - mean(mdt)`). The subtraction is the GOCO06s -> MSL direction, carried over from the archived earlier pipeline that converted the DEM itself to local MSL (`workflow/archive/datum_correction/`). Effect: seabed, calm sea, storm-tide boundary and the coastal crest floor all sat 2*MDT off relative to the (correctly EGM2008 -> GOCO06s-shifted) FathomDEM land -- 2433835 (Ebro, MDT ~ -0.05 m): water ~0.10 m too HIGH; deltas in high-MDT regions (W Pacific, MDT up to ~+1 m) had water up to ~2 m too LOW.

**Fixed**: `src.surge.apply_mdt_correction` and 07's own recomputation use `+ mdt`; 05a uses `gebco += mdt`; `coastal_protection_crest_m = mean_prot_raw + mean(mdt)`; `baseline_m`/`station_baseline` follow automatically (derived as rp_level - rp_level_raw). Diagnostic plots/labels (`plot_surge_corrections`, the surge table, the GEBCO delta title), docstrings, `data_catalogue.yml` and `Reference_memory.txt` updated. Verified on 2433835's stored stations: every level shifts by 2*MDT (-0.092 to -0.110 m); rounded calm sea +0.10 -> 0.00 m. Reruns everything from rules 05a (`get_elevation`) and 07 (`get_boundary_forcings`) downstream -- confirmed via `snakemake -n`.

# 2026-09-10b: weir crests and COAST-RP design water levels rounded UP to the next 0.1 m (- JS)

`sfincs.weir` stores crests at 0.1 m precision with round-to-nearest (hydromt_sfincs `write_geoms`, `fmt_z="%.1f"`): on basin 2433835, 17% of segments were written up to 5 cm below their computed crest, i.e. they started overtopping early. **Changed**: new `src.surge.ceil_water_level` rounds up to the next 0.1 m (float-noise-safe: 0.3 stays 0.3). Applied to every production weir crest in `build_coastal_protection_weir` (after the max(water level, coastal floor) + freeboard_m) -- so what SFINCS reads is exactly the computed crest, never lower -- and to every absolute coastal water level, after MDT/SLR (so in model datum): the COAST-RP storm-tide peak (`lookup_storm_tide_at_rp`: ceil(calm level + storm tide)), the per-station calm-sea lead-in (`calm_sea_levels`), and the scalar `baseline_m` (`read_baseline_m`, now THE reader for rule 10's calibration boundary + zsini and rule 13's skeleton zsini, so start level and boundary agree). Feeds the event boundary (`build_design_surge_matrix`, rule 13), the RP=1 spin-up boundary (rule 14) and rule 11's upstream-boundary check. Basin 2433835: baseline_m +0.051 -> +0.10 m (mean sea level up by ~5 cm everywhere). `surge_forcing.nc` itself is unchanged (rounding happens at read/build time), so rule 07 doesn't rerun. `tests/plot_surge_vs_dike_crest.py` now compares against the floor as built (+ freeboard, rounded up).

# 2026-09-10: river depth/crest calibration reduced to three fixed runs -- crest set per weir edge from the confined, excavated water level (- JS)

Rule `modelled_depth_estimation` used to run up to 11 SFINCS rounds: round 0 split the confined, UN-excavated rise between excavation (80%) and a crest (20%), then up to `n_correction_iterations` coupled rounds raised the crest by `min_crest_increment_per_round_m`, snapped it down to zs + a hardcoded 0.5 m and re-verified, with separate coastal-probe and river-boundary-probe corrections and a nearest-anchor/dilation scheme to paint centerline crests onto the bank cells. It only needed to iterate because the crest was guessed from the un-excavated water level.

**Changed**: three fixed runs of the same calibration model. Round 0 -- 1000 m walls, un-excavated: `rivdph = excavation_fraction * max(zs_max - DEM, 0)` per centerline cell (new `excavation_fraction`, set to 0.8 -- the same excavation share the old `weir_crest_fraction: 0.2` implied), then the existing mouth rules (coastal endpoint at natural bathymetry, bed floored upstream of it). Round 1 -- same walls, excavated channel: with no overbank relief its water level is the highest the calibration discharge can reach, so every weir edge's crest is set directly from it: `crest(edge) = max(zsmax(water-side cell), coastal_protection_crest_m) + freeboard_m`. The same rule covers riverbanks, the mouth, discharge-injection cells and the coast near the river plume. Uses SFINCS's own `zsmax` (every timestep), not the hourly `zs` max: on basin 2433835's old round 0 the hourly max sat up to ~0.1 m below `zsmax` at 1% of wet cells. Round 2 -- verification with the real weir: logs any edge whose water side exceeds its crest and writes the crest gap map, but changes nothing.

`build_coastal_protection_weir` now takes `water_side_crest_on_grid` (looked up on each edge's water side) in place of `river_crest_on_grid`/`coastal_crest_on_grid`/`river_crest_dilation_cells`, and returns `crest_surface`/`edge_water_side_mask` in its diagnostics. `config.yml`: `excavation_fraction` added; `weir_crest_fraction`, `n_correction_iterations`, `min_crest_increment_per_round_m`, `river_crest_dilation_cells` removed; `freeboard_m` is now the only margin (the hidden 0.5 m calibration freeboard is gone). **Removed** as dead code: `GridArrays.dilate_values`, `river_burn.build_nearest_weir_crest_regular`/`build_smoothed_weir_crest_regular`/`_smoothed_weir_crest_profiles`, `river_depth_calibration.compute_calibrated_depth`/`compute_calibrated_weir_crest` (replaced by `compute_excavation_depth`).

Verified: `tests/check_code_health.py` clean; per-edge water-side lookup checked on a synthetic grid (channel, ocean, dry-cell fallback, domain-edge closure); the full-field `zsmax` reader's (n, m) mapping checked cell-for-cell against basin 2433835's existing round-0 `sfincs_map.nc`. Not yet run end-to-end -- left to the user to trigger (rerun `modelled_depth_estimation`; old `round3`-`round10` directories from the previous scheme stay on disk until deleted).

# 2026-08-21 Added adaptation effectiveness assessment (KL)

New pipeline stage for evaluating coastal/river flood adaptation strategies against each scenario, on top of the existing baseline SFINCS workflow. Two config files define the search space: `config/measures.yml` is the menu -- every measure type (`offshore_barrier`, `pumps`, `nbs_land_reclamation`, river levees, retreat, ...) grouped by main strategy (Advance / Grey protect-open / NBS protect-open / Retreat), each with parameter bounds and whether it's supported in `preprocessing` and/or `postprocessing` mode; `config/adaptation_strategies.yml` is the composition -- named strategies, each a set of measures with concrete parameter values, independent of which method runs them (method is chosen at the CLI, validated against `measures.yml`).

**Added**: two ways to apply a strategy. The pre-processing method (`18a_adapt_pre.smk`/`.py`, `src/adaptation_method_pre.py`) mutates a copy of the basin's SFINCS skeleton in place per measure -- weirs, drainage structures, subgrid rebuild, `retreat` land-use edits -- via `dispatch_rules()`, then reuses `13_build_sfincs.py`/`16_run_event.py`/`17_flood_metrics.py` unmodified against the adapted skeleton for a full physical re-simulation (never re-runs spin-up; ported from the author's separate `delta_model` project onto this repo's own `hydromt_sfincs` API). The post-processing method (`18b_adapt_post.smk`/`.py`, `src/adaptation_method_post.py`) applies measures directly to the existing baseline flood-depth raster -- e.g. `apply_offshore_barrier` compares barrier elevation against the scenario's max coastal water level and strips coastal/compound-attributed flooding pixels if the barrier holds -- no re-run needed.

The post-processing method needs to know WHERE flooding came from, so a new flood-source attribution mask (`18c_attribution_mask.smk`/`.py`, `src/attribution_plot.py`) classifies every flooded pixel as river-only / coastal-only / compound / baseline, by comparing each scenario's river-only and coastal-only counterpart runs against spin-up. A new rollup rule (`19_adapt_compare.smk`/`.py`) aggregates baseline/pre/post `flood_metrics.csv` across every scenario x strategy for a basin into one long-format `metrics_comparison.csv`.

Supporting changes: `src/protection_weir.py` gained `merge_weir_preserve_unmatched()` for combining adaptation-added weirs with existing ones; `rules/00_common.smk` extended with strategy/measure lookup helpers (`STRATEGY_DEFS`, `MEASURES_DEFS`, `strategy_measure_input_paths`, `attribution_counterparts`) and target-rule wiring for the new outputs; `tools/build_deltadtm_mask_vrt.py` added as a standalone tool to build a VRT mask from DeltaDTM; `tests/KL_analysis_waterlevel_animation.py` and `tests/KL_figures.py` added for reviewing water-level animations and figures.

`nbs_land_reclamation` and `water_retention` preprocessing measures are deliberately NOT ported yet -- `water_retention`'s `compute_excess_volume()` needs the attribution mask, which didn't exist until this PR; left as follow-up, noted directly in `adaptation_method_pre.py`'s own docstring.


# 2026-08-07e: fixed landuse_on_grid.tif/roughness_on_grid.tif row-order mismatch -- SFINCS needs y-ascending, sfincs_grid.json is stored y-descending (- JS)

User reported `zsini_on_grid` looked "rotated compared to other raster files... very small" after a real pipeline run, while confirming `landuse_on_grid.tif` itself "is oriented correctly and in the right dimensions" compared to other domain rasters. Root cause, found by directly instantiating `SfincsModel.grid.create_from_region()` and comparing its own transform against `sfincs_grid.json`'s stored one for basin 2433835: `hydromt.model.processes.create_grid_from_region` (the standalone function) returns a grid with y DESCENDING (row 0 = north, standard GDAL convention, `dy=-69.97`) -- but `SfincsModel.grid.create_from_region()` (used by every actual model-building script: rule modelled_depth_estimation's calibration model, build_sfincs_skeleton, build_sfincs) explicitly flips it (`if ds.raster.res[1] < 0: ds = ds.raster.flipud()`, hydromt_sfincs's own `regulargrid.py`) to y ASCENDING (row 0 = south, `dy=+69.97`) -- required by SFINCS's own m/n indexing convention (row index increases northward). Rule `build_sfincs_grid` (08c) deliberately calls the standalone function directly, without the flip, specifically to avoid instantiating a SfincsModel (which would leave behind an empty scratch directory) -- so `sfincs_grid.json` is stored in the OPPOSITE row-order convention from every real SfincsModel's own `sf.grid.data`.

09b_grid_align_landuse.py (2026-08-07b) read `sfincs_grid.json`'s raw transform directly to build `landuse_on_grid.tif`/`roughness_on_grid.tif` -- correct and self-consistent as a standalone file (matches other `sfincs_grid.json`-derived rasters like `elevation_conditioned_sfincs_grid.tif`, which is why the user found it "oriented correctly"), but every downstream consumer (rule 10's weir tracing/zsini, rule 13's roughness/weir diagnostics) reads it directly and assigns an actual SfincsModel's `sf.grid.data["dep"]` coords onto it with ZERO reprojection, by design (the whole point of the 09b refactor). That assignment silently mismatched row order: same pixel grid, same shape, opposite row 0. Before the 09b refactor, this was masked by `GridArrays.sample_landuse()`'s real `rasterio.warp.reproject` call, which is transform-aware and handles any orientation difference correctly regardless of sign convention -- replacing it with a raw file read broke that safety net.

**Fixed**: `09b_grid_align_landuse.py` now builds its own grid via `create_grid_from_region` + the SAME `flipud` check `SfincsModel.grid.create_from_region()` applies internally (replicated directly, not by instantiating a SfincsModel -- avoids reintroducing rule 08c's own scratch-directory problem), instead of reading `sfincs_grid.json`'s raw transform. Input swapped from `sfincs_grid` to `grid_resolution.json` + `domain_gpkg` (the same two inputs `create_grid_from_region` needs). No changes needed to any downstream consumer -- they were already written assuming SfincsModel-native orientation, which is now actually true.

Verified directly: built both grids for basin 2433835 and confirmed `new_transform == model_transform` and `new_shape == (531, 497)` matching `SfincsModel.grid.create_from_region()`'s own output exactly (`dy=+69.97`, `y0=4487731.97`, i.e. south-first). `tests/check_code_health.py` clean (61 files); full `snakemake -n` dry run through `compute_flood_metrics` resolves cleanly. Not yet re-verified against an actual rebuilt `zsini.tif`/weir overlay -- left to the user to confirm visually after the next pipeline run.

# 2026-08-07d: fixed a real runtime crash in 10_depth_estimation_modelled.py -- landuse_on_grid.tif vs elevation_conditioned_sfincs_grid.tif shape mismatch (- JS)

User's actual pipeline run for basin 2433835 crashed inside `modelled_depth_estimation`'s own calibration-model zsini construction: `ValueError: operands could not be broadcast together with shapes (531,497) (590,555)`. Root cause: the 2026-08-07b refactor moved this rule's OWN zsini construction (for its disposable calibration model, not production) to compare `landuse_on_grid.tif` (exact `sfincs_grid.json` shape, 531x497) directly against `elevation_conditioned_sfincs_grid.tif` (590x555) for the connected-component dry-out check -- these are NOT the same shape by design: rule `enforce_river_monotonicity` (09) deliberately EXTENDS the latter beyond the exact SFINCS grid bounds (snapped to the same resolution/phase) so HydroMT's `elevation.create()` has a safe margin for edge reprojection -- it was never meant to be pixel-identical in shape to the exact grid, only aligned in transform/phase. The earlier "confirmed pixel-identical" claims from the original zsini investigation were about a DIFFERENT comparison (`zsini_sea_cells_on_grid.tif` vs `sf.grid.data["dep"]`, both built via `grid.transform`/`grid.shape`, i.e. the model's own exact cropped grid) -- conflating the two was the mistake.

**Fixed**: moved this rule's own zsini construction from before grid creation to right after `sf.grid.create_from_region()` + mask setup, using `sf.grid.data["dep"]` (guaranteed the same exact shape as `landuse_on_grid.tif` -- both auto-UTM-fit from the same `domain_gpkg`/`grid_resolution.json`) for the connected-component check instead of `elevation_conditioned_sfincs_grid.tif`. Builds the in-memory `xr.DataArray` and calls `sf.initial_conditions.create(ini=<DataArray>, reproj_method="nearest")` directly -- same zero-reprojection pattern already used in `13_build_sfincs_skeleton.py` -- eliminating the `local_zsini` catalog-file indirection entirely (no more writing a scratch `zsini.tif` file just to register it in a data catalog before the model exists).

Verified: `tests/check_code_health.py` clean (61 files). Could not re-run the actual pipeline to confirm (heavy job, left to the user to trigger) -- the fix directly addresses the reported shape mismatch by construction (both arrays now provably come from the same grid), but should be confirmed against a real rebuild.

# 2026-08-07c: removed sea_mask_corrected.tif entirely -- native resolution was never actually required for flood-diagnostic masking (- JS)

User corrected the previous entry's assumption that `sea_mask_corrected.tif` legitimately needed to stay native resolution "to match subgrid-resolution flood output": "subgrid is only finer than coarse grid but aligned exactly the same way." Checked `src/postprocessing.py`'s three masking functions directly -- every one of them calls `da_sea.raster.reproject_like(da_dep_or_da_h, method="nearest")` at CONSUMPTION time, reprojecting whatever `sea_mask_path` they're given onto their own output grid (`compute_max_inundation`/`compute_flood_timeseries_stats`: the subgrid reference raster; `compute_flood_progression`: the coarse cell-resolution `zb`/`zs`). Subgrid is an exact integer subdivision of the coarse SFINCS grid, sharing its origin/axes -- reprojecting an already coarse, grid-aligned source onto it is a clean, well-defined upsample. The arbitrary-origin NATIVE FathomDEM/landuse pixel grid `sea_mask_corrected.tif` lived on was never actually required for that -- it was the same kind of unnecessary independent native resample already removed elsewhere in this refactor, just not recognized as such the first pass through.

**Fixed**: `sea_mask_corrected.tif` is removed entirely -- both its native-resolution construction in `10_depth_estimation_modelled.py` (`correct_sea_mask_from_grid_mask` call) and its passthrough copy in `10_depth_estimation_empirical.py`. `src.raster.correct_sea_mask_from_grid_mask()` is deleted (now unused everywhere). Rules `run_spinup`/`sanity_checks`/`run_event`/`compute_flood_metrics` (14/15/16/17) now point their `sea_mask` input directly at `zsini_sea_cells_on_grid.tif` (coarse, grid-aligned, weir-corrected -- the SAME file zsini itself is built from) instead. `10_depth_estimation_modelled.py`'s own internal per-round calibration diagnostics (`compute_max_inundation`/`compute_flood_progression` inside the round loop) previously used raw native `sea_mask.tif` too -- switched to a small coarse `ocean_mask_on_grid.tif` written once from `landuse_on_grid` (no `protected_pocket_mask` yet at that point in the round loop, since the weir isn't final -- round diagnostics never claimed weir-aware precision either). The native `sea_mask` input is now unused by both rule-10 siblings and removed from their own `.smk` inputs.

Verified: `tests/check_code_health.py` (61 files, no errors) and a full `snakemake -n` dry run from scratch through `compute_flood_metrics` for basin 2433835/scenario coast_100 resolves the entire DAG (20 rules) with no missing-input or ambiguous-rule errors, confirming `zsini_sea_cells_on_grid.tif` correctly wires into all four downstream flood-diagnostic rules.

# 2026-08-07b: one canonical coarse-grid landuse/roughness/sea classification, resampled exactly once -- no more per-consumer native-resolution resamples (- JS)

User flagged the zsini fix below as still architecturally inconsistent: `13_build_sfincs_skeleton.py` had ended up with TWO different construction methods for the same quantity (a native-resolution file-based pass, then an in-memory coarse override) -- "this is a mess... why do we not just use the same method... I think what i asked before is to map every, EVERY raster input data on the main coarse grid before any further use." Scope, per the user's own follow-up: landuse and everything downstream of it (roughness/friction, sea_mask, weir generation, zsini) -- NOT the DEM, which stays native resolution for subgrid.

**Root cause of the inconsistency**: native `landuse.tif` (rule `get_landuse`, 05b) was being independently resampled onto the SFINCS grid at THREE separate points -- `10_depth_estimation_modelled.py`'s own weir tracing (`GridArrays.sample_landuse`), `13_build_sfincs_skeleton.py`'s own weir-diagnostics section (a second, identical `sample_landuse` call), and HydroMT's own `roughness.create()` reprojection of native `roughness.tif` -- each a separate nearest-neighbor pass over the same source raster, capable of disagreeing with each other at the coastline fringe.

**Fixed**: new rule `grid_align_landuse` (09b, between `enforce_river_monotonicity`/09 and rule 10) resamples native `landuse.tif` onto the SFINCS grid (rule `build_sfincs_grid`'s own `sfincs_grid.json`) exactly ONCE, nearest-neighbor (categorical field, never averaged), producing `landuse_on_grid.tif`. Roughness is then built directly FROM this coarse classification via the same lookup-table reclassification `05c_get_roughness.py` uses on the native raster (`roughness_on_grid.tif`) -- never a separately-resampled continuous raster, so "this cell's roughness" and "this cell's land-use code" always agree by construction. Every downstream consumer of the landuse/sea/roughness classification now reads one of these two files directly, zero further reprojection: `modelled_depth_estimation`/`empirical_depth_estimation` (10, weir tracing + `zsini_sea_cells_on_grid.tif`, now built by BOTH depth_method siblings, not just "modelled"), and `build_sfincs_skeleton` (13, main-grid "manning" field + weir diagnostics). `GridArrays.sample_landuse()` (`src/protection_weir.py`) is removed -- no longer called anywhere.

Native-resolution `roughness.tif`/`landuse.tif` are NOT removed -- native roughness still feeds the SUBGRID table (`sf.subgrid.create`, both in rule 10's calibration model and rule 13's production build), which genuinely needs sub-cell detail for elevation AND roughness together, the same DEM exception the user asked to keep (two catalog entries now exist per script: `local_roughness`, coarse, main grid; `local_roughness_native`, native, subgrid only). `sea_mask_corrected.tif` also stays native -- it serves flood-diagnostic masking downstream (rules 14/15/16/17), matching subgrid-resolution flood *output*, a genuinely different resolution requirement than the SFINCS computational grid, not touched by this change.

`13_build_sfincs_skeleton.py`'s own zsini construction is also simplified as a side effect: since `zsini_sea_cells_on_grid.tif` is now unconditional (both depth_method modes produce it), the earlier native-resolution-pass-then-coarse-override split (2026-08-07 entry below) collapses into a single, unconditional construction -- one raster read, one connected-component fix, one `.create()` call, and the `zsini.tif` output FILE is now written directly from the same array that ends up in `sfincs.ini`, so a standalone inspection of the file always matches the simulation (previously the file lagged behind the in-memory override, which the user separately noticed as "thin stripes of no-data near the weir" in the on-disk file even though the actual `sfincs.ini` was already correct).

Verified: `tests/check_code_health.py` (61 files, no errors) and a `snakemake -n` dry run confirm `grid_align_landuse` schedules before `modelled_depth_estimation`/`build_sfincs_skeleton` and both correctly pick up `landuse_on_grid.tif`/`roughness_on_grid.tif` as new inputs.

# 2026-08-07: found and fixed the REAL zsini bug -- a double nearest-neighbor round-trip was silently un-doing ~53% of the weir correction (- JS)

User checked spin-up's own `sfincs.inp`, found it references a `sfincs.ini` still showing flooding behind dikes despite 2026-08-06h/i's fix, and asked what actually builds that file. Traced it: `13_build_sfincs_skeleton.py` builds `zsini`/`sfincs.ini` by reprojecting a NATIVE-resolution `sea_mask_corrected.tif` onto the SFINCS regular grid via HydroMT's own `reproject_like(method="nearest")`. That's a SECOND independent nearest-neighbor pass on top of `correct_sea_mask_from_grid_mask`'s own reprojection (coarse `protected_pocket_mask` -> native resolution, in rule `modelled_depth_estimation`). Verified empirically (after fixing a `round()`-vs-`floor()` pixel-indexing bug in the verification script itself, which had initially hidden the real result behind ~50% indexing noise): with the OLD approach, only 679/1,450 corrected fringe pixels (47%) actually ended up dry in the real, built `sfincs.ini` -- the rest were still wet, i.e. still flooding from the initial condition alone, exactly as the user reported. Two independent nearest-neighbor implementations don't invert each other cleanly, even on a grid confirmed pixel-identical between the two rules (`mmax=497, nmax=531, dx=dy=69.967, x0=289242.2, y0=4487731.966666667` -- checked directly against both rules' own `sfincs.inp`).

**Fixed**: `10_depth_estimation_modelled.py` now ALSO writes `{basin_id}_zsini_sea_cells_on_grid.tif` -- the real-open-sea classification (`ocean_mask & ~protected_pocket_mask`) written directly at THIS rule's own grid resolution, using `grid.transform`/`grid.crs` as-is, with NO reprojection at all (this is the exact same grid `13_build_sfincs_skeleton.py`'s own `sf.grid.data["dep"]` uses). `13_build_sfincs_skeleton.py` reads this file directly into an in-memory `xr.DataArray` built on `sf.grid.data["dep"]`'s own coords/transform/CRS, re-applies the same connected-component dry-out fix (now at coarse resolution, using the model's own `dep`/`mask`), and passes it to `sf.initial_conditions.create(ini=<DataArray>, reproj_method="nearest")` a SECOND time, right after the existing native-resolution call -- since source and destination grids are now identical, `reproject_like` is a confirmed true no-op (validated directly against the real skeleton model: 0/263,907 mismatched cells against a synthetic checkerboard test array), so this simply overwrites the previous, partially-inconsistent `ini` layer with a fully consistent one. Only applies in "modelled" mode (empirical mode has no weir/`protected_pocket_mask` at all, so its existing single-pass native reprojection was never at risk).

Re-verified after a full rebuild of both rules: all 1,450/1,450 targeted fringe pixels are now dry in the real, rebuilt `sfincs.ini` (was 679/1,450 before). `sea_mask_corrected.tif` (native resolution) is unaffected and still used for flood-diagnostic masking downstream (rules 14/15/16/17) -- a small residual resampling imprecision there affects only reporting/statistics, not the simulation's own physics, so it was left as a lower-priority concern relative to the zsini bug.

# 2026-08-06i: removed landuse_corrected.tif entirely -- sea_mask_corrected.tif already carried the exact same information, duplication spotted by user (- JS)

2026-08-06h added `landuse_corrected.tif` (for flood-diagnostic masking) alongside `sea_mask_corrected.tif` (for zsini), both derived from the same `protected_pocket_mask`. User pointed out this duplicates the same information: `src.postprocessing`'s three masking functions (`compute_max_inundation`, `compute_flood_progression`, `compute_flood_timeseries_stats`) only ever used `landuse_path` for one boolean check, `landuse.isin(WATER_LANDUSE_CODES)` i.e. `landuse==200` -- exactly what `sea_mask.tif` already encodes by construction (`sea_mask = lu_arr==200`, `05b_get_landuse.py`). Maintaining a second corrected raster just to re-derive the identical boolean was pure duplication.

**Fixed**: those three functions now take a `sea_mask_path` argument directly (`water_mask = da_sea_grid == 1.0`) instead of `landuse_path`/`WATER_LANDUSE_CODES`; the `WATER_LANDUSE_CODES` constant and the `water_landuse_codes` parameter are removed entirely (their whole role is now just "is sea_mask 1.0 here"). `landuse_corrected.tif` is removed as a rule 10 output (both `modelled_depth_estimation` and its `empirical_depth_estimation` sibling), along with `src.raster.relabel_landuse_from_grid_mask()` (now unused). Rules `run_spinup`/`sanity_checks`/`run_event`/`compute_flood_metrics` (14/15/16/17) now take a `sea_mask` input (`sea_mask_corrected.tif`) for the three masking functions, and their `landuse` input reverts to the RAW `landuse.tif` -- still needed, but only for two genuinely separate purposes unaffected by the weir correction either way: `compute_risk_metrics`'s `urban_code` (50) check, and `plot_inundation_check`'s cosmetic `water_bodies_path` background (checks `landuse==200` directly for drawing, unrelated to the stats masking).

`compute_risk_metrics` (urban exposure stats, rule `compute_flood_metrics` only) is unaffected and unchanged -- the 200->80 correction never touches code 50, so raw `landuse.tif` was already correct for that specific purpose. Verified against basin 2433835's real, already-computed `sea_mask_corrected.tif`/`sfincs_map.nc` (no pipeline rebuild needed, since the rule 10 output this reads was untouched by this refactor) -- all three refactored functions ran successfully end-to-end.

# 2026-08-06h: corrected root cause of 2026-08-06g -- grid-resolution mismatch, not isolated pockets; also fixed the real zsini/simulation bug, not just diagnostics (- JS)

2026-08-06g's own hypothesis (isolated landuse==200 components disconnected from the main ocean) turned out to be wrong for the reported basin (2433835): its landuse.tif/sea_mask.tif have exactly ONE connected sea component at native resolution -- confirmed by direct inspection, twice, after two rebuild-and-check cycles both came back with 0 relabeled pixels. Also ruled out, by reading `_pad_for_edge_tracing`/`seaward_edges` directly: a weir segment can only ever be drawn between a `land_mask` cell and an adjacent `water_like` cell (strict complements by construction), so a weir "cutting across" still-contiguous open water is structurally impossible in this algorithm -- ruling out a second hypothesis too.

**Actual root cause** (user's own diagnosis, from visually overlaying the weir on the landuse.tif): the weir is traced on `landuse_on_grid` -- the native landuse.tif (~30 m) resampled via NEAREST-NEIGHBOR onto the much coarser SFINCS regular grid (~70 m, `GridArrays.sample_landuse`). That resampling necessarily generalizes the true coastline to the coarse grid's own cell edges, so `land_mask` (the model's own "this is the protected/dry side" decision) disagrees with the fine native landuse.tif in a fringe running along the ENTIRE coastline -- not as isolated pockets, which is exactly why component-based detection kept finding nothing.

**Fixed**: `protected_pocket_mask` (`src/protection_weir.py`) is now `land_mask | separately_ringed_pocket` -- trusting the weir-building algorithm's own final `land_mask` directly as ground truth for "the protected side" (broad, essentially the whole inland footprint), instead of re-deriving connectivity. `relabel_landuse_from_grid_mask`'s own native-resolution `from_code==200` restriction naturally scopes this down to just the actual coastal mismatch fringe (an ordinary inland cell is never landuse==200 to begin with). `separately_ringed_pocket` (the original per-component check) is kept as an additional, narrower case: an ocean_mask component large enough to survive into `water_like` but not the main open-ocean component, walled off with its own ring while staying classified `water_like` throughout.

**Also fixed a second, more serious bug the user identified**: the original fix only touched `landuse_corrected.tif`, used by flood-diagnostic consumers (masking) -- but `13_build_sfincs_skeleton.py` builds the REAL production `zsini.tif` directly from `sea_mask.tif` (`sea_mask==1` -> initialize wet at `baseline_m`). An uncorrected fringe cell inside the protected area would start wet regardless of the weir, and SFINCS would then show it as "flooded" purely from its own initial condition (wherever `zsini > bed elevation`) -- a real simulation artifact, not just a masking/reporting issue. Added `correct_sea_mask_from_grid_mask()` (`src/raster.py`, same mechanism as `relabel_landuse_from_grid_mask` but clearing sea_mask's own `1.0 -> nodata` instead of relabeling a landuse code -- kept separate since `sea_mask.tif` also excludes nodata-elevation cells that `landuse.tif` doesn't know about). `10_depth_estimation_modelled.py` now writes `{basin_id}_sea_mask_corrected.tif` alongside `landuse_corrected.tif`; `13_build_sfincs_skeleton.smk`'s own `sea_mask` input now points at this corrected file instead of rule 05b's raw one -- this is the change that actually matters for the simulation. `10_depth_estimation_empirical.py` (builds no weir) passes both rasters through unchanged, same "unified filename, no depth_method-conditional file selection" convention as `landuse_corrected.tif`.

Verified via two new synthetic unit tests: a direct fine/coarse resampling scenario reproducing the exact resolution-mismatch mechanism (confirms `relabel_landuse_from_grid_mask`/`correct_sea_mask_from_grid_mask` correctly relabel/clear exactly the diagonal coastline fringe and leave deep land/ocean untouched), plus updated assertions on the original two-scenario test (large surviving pocket, small discarded-into-land patch) to match the new, intentionally broader `protected_pocket_mask` semantics.

# 2026-08-06g: relabel ocean pockets enclosed by the final coastal weir as permanent water body (landuse 80), not open sea (- JS) [root cause corrected by 2026-08-06h above]

User reported land behind the weir still showing landuse==200 (sea) in flood diagnostics. Root cause: `build_coastal_protection_weir()` classifies ALL landuse==200 cells as `water_like` and traces a protective ring around every large-enough connected component of it -- not just the real, open-ocean-connected one. A landuse==200 patch positioned inland (source-data imprecision, or a tidal pool caught in the same connected component as the coast) that's large enough to survive `min_component_cells` gets its own weir ring too, becoming a diked/enclosed pocket -- but the underlying landuse classification never changed, so it stayed "sea" for every downstream consumer (flood-depth masking, in particular).

**Fixed**: `build_coastal_protection_weir()` (`src/protection_weir.py`) now also computes `protected_pocket_mask` -- ocean-classified cells that survive into `water_like` but belong to a DIFFERENT connected component than the largest one (the real open ocean, same "single largest component" convention already used by the skeleton's own isolated-sea-pocket zsini fix). `10_depth_estimation_modelled.py` uses this (via a new `src.raster.relabel_landuse_from_grid_mask` helper) to write a NEW output, `{basin_id}_landuse_corrected.tif`: a copy of the native-resolution landuse.tif with these specific pixels relabeled 200 → 80 (permanent water body). Deliberately a SEPARATE file, not an in-place edit -- landuse.tif stays the untouched ground truth for roughness, the weir algorithm's own `ocean_mask` on any future rerun (relabeling in place would create a feedback loop: `build_coastal_protection_weir` treats landuse==80 as plain land, so the ring around a relabeled pocket would silently vanish on the very next rerun), and the skeleton's own weir-diagnostic plot (shows the original classification the weir was actually traced against).

Rules `run_spinup`, `sanity_checks`, `run_event`, and `compute_flood_metrics` (14/15/16/17) now read `landuse_corrected.tif` instead of the raw `landuse.tif` for their own flood-depth masking (`src.postprocessing.WATER_LANDUSE_CODES`) -- since that constant is deliberately `(200,)` only, not `(80, 200)` (see the earlier, explicit `[[project_water_landuse_codes_bug]]` decision to keep inland water/rivers visible in flood stats), relabeled pockets now show up as meaningful flood-depth data instead of being blanked out as featureless open sea. `sea_mask.tif`/zsini are UNAFFECTED (still derived from the raw, uncorrected landuse.tif) -- these pockets are still permanent water physically, so they should still initialize wet at `baseline_m`; only their classification LABEL for diagnostic-masking purposes changes. Manning's n for codes 80 and 200 are numerically identical in `lu_to_roughness_lookup.csv` (0.02 both), so roughness.tif needs no corresponding fix. `10_depth_estimation_empirical.py` (the sibling rule for `depth_method == "empirical"`, which never builds a coastal weir) writes `landuse_corrected.tif` too, as an unchanged passthrough copy of `landuse.tif` -- same "both siblings write the same canonical filename" convention already used for `river_burned_dem`/`coastal_protection_weir`, so downstream rules never need depth_method-conditional file selection.

# 2026-08-06f: fixed 13_build_sfincs.py's own "05_forcing.png" diagnostic to actually reflect slr_m/discharge_multiplier (- JS)

Missed on the first pass: `13_build_sfincs.py` rebuilds the surge/river forcing a SECOND time, independently, purely to plot "what was really built" for this scenario (`05_forcing.png` -- its own comment says so explicitly, mirroring the real build "RP-for-RP and mode-for-mode"). That second call site (`build_design_surge_matrix(_sds, design_rp_surge_yr)` / `build_design_discharge_matrix(_rds, _active_mask, design_rp_river_yr, apply_protection_floor=...)`, ~line 477/485) never got the `slr_m=effective_slr_m`/`discharge_multiplier=discharge_multiplier` arguments added alongside the main build calls -- so the plot would have silently shown the UNSCALED forcing while `sfincs.bzs`/`sfincs.dis` actually contained the scaled one. Fixed by passing both through to this second call site too. Rule 07's own preview call (`07_get_boundary_forcings.py`, fixed diagnostic RP, explicitly basin-level/illustrative-only) is correctly unaffected by design -- it never reads either factor, exactly like the calibration/skeleton/spin-up.

# 2026-08-06e: added boundary_forcings.river.discharge_multiplier -- a deferred, build-time scaling factor on river discharge (- JS)

Following the same pattern just established for surge.slr.slr_m: added `discharge_multiplier` (default 1.0), a uniform scaling factor applied to the built discharge hydrograph at every active river seed/boundary crossing. `src.river_forcing.build_design_discharge_matrix()` gained a `discharge_multiplier` argument, multiplying the final hydrograph (bankfull lead-in and event peak alike -- equivalent to scaling both endpoints before building the sinusoid, since the wave shape is affine). Applied ONLY in `13_build_sfincs.py` (which reads it as its own param, `boundary_forcings.river.discharge_multiplier`), never baked into `river_forcing.nc` and never passed to rule 10's weir/depth calibration (`build_calibration_seed_discharge`, a separate function) or rule `run_spinup` (`interpolate_discharge_at_rp`, also separate) -- both remain naturally unaffected since they don't call `build_design_discharge_matrix` at all. Also fixed the compound-lag shift's own bankfull padding value (previously read `river_ds.bankfull_discharge` directly, unmultiplied) to scale by the same factor, keeping the padding consistent with the now-multiplied discharge data it pads.

# 2026-08-06d: SLR fingerprint application deferred to scenario-build time -- surge_forcing.nc no longer depends on the slr_m target (- JS)

Changing `boundary_forcings.surge.slr.slr_m` was forcing a full rerun of rule 10's expensive weir/depth calibration and rule `build_sfincs_skeleton`, even though neither actually uses the storm-surge magnitude (only the MDT-only `baseline_m` for zsini). Root cause: `apply_slr_fingerprint()` used to scale the AR6 fingerprint by `slr_m` immediately and bake the result into `rp_level`/`station_baseline`, which fed into `surge_forcing.nc`'s scalar `baseline_m` too -- and Snakemake invalidates every declared consumer of a file on ANY change to it, regardless of which field inside actually changed.

**Fixed per explicit direction**: `apply_slr_fingerprint()` now only computes and stores the dimensionless `slr_fingerprint` ratio (local/global-mean SLR, depends only on `ssp_scenario`/`confidence_level`/`year`/`quantile`); it no longer touches `rp_level` or takes `slr_m` at all. `07_boundary_forcings.smk`'s own `surge_slr` param dict now excludes `slr_m` entirely, so rule `get_boundary_forcings` (and therefore `surge_forcing.nc`'s mtime) is completely independent of the slr_m config value. `lookup_storm_tide_at_rp()`/`build_design_surge_matrix()` (`src/surge.py`) gained an optional `slr_m` argument, applying `slr_fingerprint * slr_m` on top of the MDT-only levels at call time; `13_build_sfincs.py` reads `slr_m`/`slr_enabled` as its OWN params and passes them through -- so changing slr_m now only reruns the cheap per-scenario `build_sfincs` + its downstream event run, never rule 07, rule 10, or the skeleton build. `14_run_spinup.py` deliberately does NOT pass `slr_m` (stays MDT-only) -- SLR applies only to the actual named-scenario's own forcing, not shared basin-level infrastructure; the event's own lead-in absorbs the resulting handoff transient, same as it already does for the MDT-only zsini. Updated `plots.py`'s two rule-07 diagnostics (`plot_surge_corrections`, the forcing-timeseries per-station table) to show the fingerprint ratio instead of a baked-in SLR value, and `tests/plot_surge_vs_dike_crest.py` (a standalone, non-Snakemake script) to read the config's slr_m target itself and apply it explicitly, matching production.

# 2026-08-06c: removed the flood-stability half of the calibration's early-stop check -- containment alone now converges it (- JS)

Basin 2433835's river-depth calibration was burning through every one of its `n_correction_iterations` (10) even though the log showed zero overtopping (`0 badly overtopped, 0 near target`, centerline + coastal + river-boundary probes) from round 4 onward. Traced it to the early-stop condition in `10_depth_estimation_modelled.py`, which required BOTH: (a) `contained` (no overtopping anywhere -- the part that was actually satisfied), AND (b) `flood_stable` (the realized inundated-cell count within 10% of round 0's own count). Round 0 is confined by an effectively un-overtoppable 1000 m wall, so its own flooded footprint is artificially tiny (266,009 cells for this basin) -- the real, correctly-contained crest settled into its own genuine, stable steady state at 695,312 cells (2.61x round 0's) from round 3 onward and never got within 10% of the artificial baseline, so `flood_stable` never fired despite `contained` being true for many rounds running.

**Fixed per explicit direction**: removed the `flood_stable` condition and the `current_inundated_count`/`round0_inundated_count` tracking entirely. Convergence now fires on `contained` alone -- physically the right criterion (no overtopping = nothing left to correct), and inspecting for overtopping directly is exactly what this was for. Updated the loop's own comments and `config.yml`'s `n_correction_iterations` description to match; noted why the removed check existed and why it was overly protective, so a future session doesn't reintroduce it by reflex.

# 2026-08-06b: OSM land polygons removed from the pipeline entirely -- land_polygons.gpkg (rule 03) is now vectorized straight from landuse, and flood diagnostics mask out real sea (- JS)

Follow-up to the sea_mask fix earlier today: per explicit direction, OSM is no longer used anywhere as a "what counts as land" source, project-wide.

**`WATER_LANDUSE_CODES`** (`postprocessing.py`): changed from `(0, 2000)` (a deliberate no-op chosen in an earlier session so ocean/rivers stayed visible in flood diagnostics) to `(200,)` (the real sea code). `compute_max_inundation`, `compute_flood_timeseries_stats`, and `compute_flood_progression` now actually exclude open sea from flood-extent depth/area/volume stats and from `plot_max_inundation_map`/`animate_flood_progression`/`plot_inundation_check`. This intentionally reverses the earlier "don't touch, ocean stays unmasked on purpose" decision -- noted in memory in case a future session sees the old value referenced anywhere.

**`land_polygons.gpkg`** (rule `get_land_polygons`, 03): previously clipped the OSM land-polygons dataset to the domain bbox. Now vectorizes `landuse != 200` from the same global Copernicus landuse raster `get_landuse` (05b) already uses, native WGS84, via a new shared helper `src.raster.vectorize_land_from_landuse`. The rule's name, output key, and output file path are all unchanged, so **every one of its ~15 downstream consumers needed zero code changes** -- every diagnostic plot's background overlay, and the two real, functional `exclude_polygon` uses in `10_depth_estimation_modelled.py`/`13_build_sfincs_skeleton.py`'s own waterlevel boundary mask, all automatically pick up the landuse-derived file. This also makes the boundary mask agree with `sea_mask.tif` and `src.protection_weir`'s own `ocean_mask` -- all three now trace back to the exact same `landuse == 200` criterion.

**`get_protection_levels`** (rule 04) had its own, separate, independent OSM read (not via rule 03 -- its docstring explicitly says it depends only on the delta polygon, not the model-domain chain, so it can't just depend on rule 03's per-basin output either). Fixed the same way: vectorizes its own small window directly from the raw landuse catalogue source via the same shared helper, written to a throwaway temp file (never a declared Snakemake output) since `plot_protection_levels` expects a file path.

**Removed**: the `osm_land` data-catalogue entry (`config/data_catalogue.yml`) -- no longer referenced anywhere.

Verified via `tests/check_code_health.py` and `snakemake -n all` (single basin/scenario): `get_land_polygons`/`get_protection_levels` correctly show as needing re-run (their own logic changed); everything downstream cascades normally with no DAG breakage.

# 2026-08-06: sea_mask.tif is now landuse==200 only, no OSM land polygons -- fixes "already wet at t=0 with no weir" on land the weir never walled off (- JS)

Debugging a scenario where land was already flooded at the very start of the run (before any real forcing had time to act), even though the coastal weir looked correctly positioned and zsini looked fine in isolation: traced `sea_mask.tif` (rule get_landuse, 05b) and found it was built as `~land_mask | (lu_arr == 200)` -- sea wherever OSM's own land polygon didn't cover the cell, OR wherever landuse said 200, whichever was more generous. Meanwhile `src.protection_weir`'s own `ocean_mask` (used to decide where the coastal protection weir actually gets traced, in `10_depth_estimation_modelled.py`, `13_build_sfincs_skeleton.py`, and `protection_weir.py` itself) has only ever checked `landuse == 200`, nothing else.

Quantified the disagreement on basin 2433835: of all pixels `sea_mask` called sea, 3.9% (12,898 px) had a landuse code other than 200 -- 87% of those were code 80 ("inland water" in the Copernicus LC100 scheme, i.e. tidal flats/lagoons), and OSM's own coastline data was the reason `sea_mask` still called them sea despite the differing landuse code. Net effect: `zsini` (built from `sea_mask`) started those cells wet, correctly reflecting OSM's view -- but the weir (built from the narrower `landuse==200` check) never walled them off, since it disagreed with OSM about whether they were water at all. Already-flooded land at t=0, no barrier standing against it.

**Fixed per explicit direction**: `sea_mask.tif` is now `landuse == 200` alone -- the OSM land-polygon term is dropped entirely (`05b_get_landuse.py`). This makes `zsini` and the weir's `ocean_mask` agree by construction: both now read the exact same landuse criterion, so they can't drift apart again. `land_polygons` stays as a rule input, but only for the diagnostic plots' own overlay (`plot_landuse`/`plot_sea_mask`), not the classification itself.

# 2026-08-05b: rule 13's own forcing-timeseries plot always showed a fixed preview RP, never the scenario's actual surge_rp -- fixed, and removed the redundant config constant that caused it (- JS)

While debugging a "surprisingly little flooding at surge_rp=500" report, traced `boundary_forcings.surge.return_period` (config.yml): it's a basin-level, scenario-independent diagnostic-preview RP (the surge-side twin of the already-documented `boundary_forcings.river.eva.rp_fl`) used only for rule 07's own `rp_level`/`rp_level_raw` preview columns and `07_surge_correction.png` -- it was never used anywhere near `baseline_m`/`coastal_protection_crest_m` or any other production quantity (confirmed by tracing the actual math: `baseline_m = mean(-mdt + slr_m)`, which cancels out the RP entirely).

**Real bug found along the way**: `13_build_sfincs.py`'s own forcing-timeseries diagnostic plot (`05_forcing.png`) read `surge_forcing.nc`'s stored `water_level` field directly -- built at that same fixed preview RP -- instead of rebuilding it at the scenario's own `design_rp_surge_yr`. The river panel of the same plot already correctly used `design_rp_river_yr`; the surge panel did not. So `05_forcing.png` has been silently showing the wrong surge curve for every scenario whose `surge_rp` differs from the config's fixed preview value -- never what actually went into that scenario's own `sfincs.bzs` (which correctly used `build_design_surge_matrix(surge_ds, design_rp_surge_yr)` elsewhere in the same script all along).

**Fixed**:
- `13_build_sfincs.py`: the diagnostic plot now rebuilds the surge matrix via `build_design_surge_matrix(surge_ds, design_rp_surge_yr)` (flat `river_only_flat_level_m` for `forcing_mode="river_only"`), mirroring the river panel exactly. Plot title now labels which RP (or flat mode) is actually shown.
- `boundary_forcings.surge.return_period` removed from `config.yml`. Rule `get_boundary_forcings` (07) now sources its own diagnostic-preview RP from the `"default"` scenario's own `surge_rp` (`config/scenarios.yml`) instead of a separate, redundant constant -- one source of truth instead of two numbers that can silently drift apart. Still fully basin-level and independent of `target_scenarios` (always reads `scenario_params("default")`, never whichever scenario is actually requested), preserving the exact no-recoupling property `rp_fl` was designed for. Added a fail-fast check in `07_boundary_forcings.smk` if `"default"` itself has `surge_rp: null`.
- **Also found and fixed**: `config/scenarios.yml`'s `"default"` scenario had `surge_rp: 200`, not a COAST-RP tabulated value (`1, 2, 5, 10, 25, 50, 100, 250, 500, 1000`) -- this broke `00_common.smk`'s own validation and blocked every single snakemake invocation, unrelated to the above. Reset to `250` (nearest tabulated value) per user direction.

Verified via `tests/check_code_health.py` and a `snakemake -n build` dry run (3 scenarios): `get_boundary_forcings` still runs once per basin, `build_sfincs` once per scenario, unchanged from before.

# 2026-08-05: fixed NoDataException in build_sfincs/run_spinup -- sf.config's tref/tstart/tstop were never set before calling water_level.create()/discharge_points.create() (- JS)

A colleague's first real end-to-end run hit `hydromt.error.NoDataException: DataFrame has no data after time slicing.` inside `sf.water_level.create()` in `14_run_spinup.py`.

**Root cause**: `water_level.create()`/`discharge_points.create()` internally call `self.model.get_model_time()`, which reads `tstart`/`tstop` straight off the in-memory `sf.config` (a hydromt_sfincs Pydantic model), then time-slices the passed-in forcing DataFrame against that range. Both `13_build_sfincs.py` and `14_run_spinup.py` load their basin's skeleton read-only (`13_build_sfincs_skeleton.py`'s own output), which deliberately never writes `tref`/`tstart`/`tstop` into its `sfincs.inp` (the skeleton isn't meant to be runnable on its own) -- so `sf.config` still carried hydromt_sfincs's own class defaults (today's date, `datetime.now()`) at the moment `.create()` ran. Both scripts only wrote the *real* `tref`/`tstart`/`tstop` afterward, into a hand-crafted `sfincs.inp` text file (plain file I/O, bypassing `sf.config.write()`) -- so the in-memory model's own time window never matched the forcing timeseries actually being passed in (indexed at the pipeline's real `tref`, e.g. 2000-01-01), and the slice came back empty. `10_depth_estimation_modelled.py` already had the correct pattern (`sf.config.set` for `tref`/`tstart`/`tstop` right after computing them, with a comment noting it should match `13_build_sfincs.py`) -- the skeleton-split rewrite of `13_build_sfincs.py`/`14_run_spinup.py` earlier this session dropped that step.

**Fixed**: added `sf.config.set("tref", tref)` / `sf.config.set("tstart", tref)` / `sf.config.set("tstop", tstop)` right after computing `tref`/`tstop` in both scripts, before any `.create()` call. No effect on the actual `sfincs.inp` written to disk (still hand-crafted, unchanged) -- this only fixes what the in-memory `.create()` calls see.

# 2026-08-04d: removed quadtree grid support entirely -- regular grid only from now on (- JS)

The project will not use quadtree grids, so every quadtree-specific code path was removed rather than left as dead, never-enabled config.

**Removed**: `sfincs.grid.quadtree` config block (and the now-orphaned `weir_crest_junction_blend_m` key, whose only caller was the quadtree weir fallback below) from `config.yml`; the `quadtree.enabled requires subgrid.enabled` validation in `00_common.smk`; `src/quadtree_refinement.py` (whole file, `build_refinement_polygons`); `GridArrays.from_quadtree`/`weighted_graph`/`_seaward_edges_quadtree(_with_values)` and the `grid_type` dispatch in `src/protection_weir.py` (now regular-grid only); `build_channel_mask_quadtree`/`build_smoothed_weir_crest_quadtree`/`_quadtree_face_polygons` in `src/river_burn.py`; `plot_refinement_zones`/`_mesh_overlay_setup` and the mesh-native (`xu.UgridDataArray`) branch of `animate_flood_progression` in `src/plots.py`; `_mosaic_quadtree_dep_levels` and the `UgridDataArray` branches of `compute_flood_progression` in `src/postprocessing.py` (`get_bed_level` now only reads `dep_subgrid.tif`); the `elif depth_method == "modelled" and quadtree_enabled:` weir-building branch and the post-write `ncinifile`/`inifile` workaround in `13_build_sfincs_skeleton.py`; the `quadtree_enabled`-conditional centerline-snapping branches in `13_build_sfincs.py`/`14_run_spinup.py` (now unconditional); the `refinement_polygons.gpkg`/`01b_refinement_zones.png` conditional outputs in `13_build_sfincs_skeleton.smk` and the `Snakefile`; and the quadtree-only `dep_subgrid_lev*.tif` handling in `tests/test_subgrid_river_depth_profile.py`/`tests/test_bank_elevation_check_sfincs.py`/`tests/plot_main_grid.py`.

**Not removed** (flagged instead, since it's a separate, pre-existing dead-code question outside this scope): `build_smoothed_weir_crest_regular` (+ its helper `_smoothed_weir_crest_profiles`) in `river_burn.py` now has zero remaining callers -- its only caller was the removed quadtree fallback. Left in place for the user to decide on separately.

Verified via `tests/check_code_health.py` and a `snakemake -n` dry run.

# 2026-08-04c: fixed a stale "elevation_merged" name in build_sfincs_skeleton that actually meant elevation_conditioned (- JS)

While confirming grid/subgrid generation is handled identically for both `depth_method` modes, found that `build_sfincs_skeleton`'s own input key, Python variable, and data-catalog key were all named `elevation_merged`/`local_elevation_merged` -- but the rule's own input mapping had always pointed that key at `elevation_conditioned.tif` (post-monotonicity), never the actual raw `elevation_merged.tif` (rule 05a's output). This predates today's skeleton split -- it was already this way in the original monolithic `13_build_sfincs.py`, just carried forward faithfully. Initially misread this as a real raw-vs-conditioned inconsistency between the skeleton's own subgrid fallback and `10_depth_estimation_modelled.py`'s own subgrid fallback (which correctly uses a key named `local_elevation_conditioned`) -- they were already reading the identical file, just under a confusing name.

**Fixed**: renamed the input key (`elevation_merged` → `elevation_conditioned`), the Python variable (`elevation_merged_path` → `elevation_conditioned_path`), and the data-catalog key (`local_elevation_merged` → `local_elevation_conditioned`) throughout `13_build_sfincs_skeleton.smk`/`.py` to say what they've always actually been. No behavior change -- `elevation_list_subgrid`'s fallback source is the same file as before, just correctly named now, and now visibly matches `modelled_depth_estimation`'s own convention. Also corrected two `Reference_memory.txt` passages that had independently inherited the same stale naming (one claimed a 3-level elevation fallback for the main grid -- burned > conditioned > raw merged -- that was never real; the code has always been a 2-level fallback, burned > conditioned only).

# 2026-08-04b: decoupled spin-up from scenario RP changes -- split rule build_sfincs into a basin-level skeleton + per-scenario forcing (- JS)

Changing a scenario's own design RP (surge_rp/river_rp in config/scenarios.yml) used to force rule `run_spinup` to re-run too, even though spin-up physically doesn't depend on the event's design RP at all -- it depended on that scenario's own `sfincs.inp`, which rule `build_sfincs` rewrote in full (grid/elevation/mask/weir/roughness/subgrid/forcing, one atomic `sf.write()`) on every RP change.

**Root cause**: traced through the whole of `13_build_sfincs.py` and confirmed most of it (grid, elevation, mask, weir, roughness, subgrid, observation points, simulation timing) is scenario-INDEPENDENT -- only initial conditions (forcing_mode-dependent), water-level/discharge forcing, and `rstfile`/`tstart` actually vary by scenario. But since the whole model was written as one atomic `sf.write()`, even the independent files got rewritten (mtime touched) on every RP change, which is enough to invalidate any downstream Snakemake rule depending on them regardless of which specific file it declared as input.

**Fixed** by splitting rule `build_sfincs` into two:
- **`build_sfincs_skeleton`** (new, basin-level, no `{scenario}` wildcard): builds everything scenario-independent, writes to a new `results/{basin_id}/sfincs_skeleton/`.
- **`build_sfincs`** (per-scenario, much smaller now): loads the skeleton read-only, redirects writes to `runs/{scenario}/sfincs/` (`sf.root.set(...)`, the same pattern already used in `10_depth_estimation_modelled.py`'s own calibration round loop), builds only the forcing components, writes ONLY those (`sf.water_level.write()`/`sf.discharge_points.write()` -- confirmed independently callable per-component writers), and hand-crafts this scenario's own `sfincs.inp`: the skeleton's grid-header and geometry `*file` entries are forwarded via a relative path (new `src.sfincs_run.parse_sfincs_inp`/`forward_geometry_files` helpers, same technique `14_run_spinup.py` already used for borrowing from the old per-scenario build). HydroMT's own config-writing path (`get_set_file_variable`) silently absolutizes any file reference outside the model's current root instead of preserving a relative path, so this genuinely can't be done via `sf.write()`/`sf.config.write()` -- confirmed via a scoped investigation of the `hydromt_sfincs` source.

Rule `run_spinup` was rewritten the same way, and moved to basin-level (`results/{basin_id}/spin_up/`, confirmed with the user -- since it's now provably identical for every scenario of a basin, running it once per scenario would just be redundant SFINCS execution): it always runs at a fixed **RP=1** (coast AND river -- both exactly tabulated in COAST-RP and the river GPD return-value table respectively, no extrapolation needed), held CONSTANT over `spinup_days` (a flat 2-point timeseries, not a sinusoidal ramp), built via the existing `lookup_storm_tide_at_rp`/`interpolate_discharge_at_rp` lookups -- no longer sliced from any scenario's own event hydrograph. Rule `sanity_checks` moved to basin-level too (it only ever analyses spin-up's own output).

**Side fix found along the way**: `compute_max_inundation`/`compute_flood_timeseries_stats` (rules `run_event`, `compute_flood_metrics`) take a separate "subgrid lookup root" argument -- previously always the scenario's own `sfincs_root` (correct, since subgrid lived there). Now that the subgrid reference raster physically lives only in `sfincs_skeleton/`, both call sites needed a new `skeleton_root` param; without this fix they would have silently fallen back to the coarser cell/mesh-resolution bed level instead of raising.

Verified via `snakemake -n` with two scenarios (`coast_100`, `river_100`): `build_sfincs_skeleton`/`run_spinup`/`sanity_checks` each appear exactly once in the job stats, while `build_sfincs`/`run_event`/`compute_flood_metrics` appear once per scenario -- confirming the decoupling actually works, not just in theory.

# 2026-08-04: reorganized results/{basin_id}/ folder structure (- JS)

Preprocessing visuals lived in a separate top-level `visuals/input_data/` tree instead of next to the `inputs/` they document, calibration lived in a bare `sfincs_calibration/` instead of being grouped with the other preprocessing inputs, and spin-up's own inputs/outputs/visuals were split across two different subtrees nested inside each scenario's own `sfincs/`/`visuals/` folders. Reorganized to:

```
results/{basin_id}/
├── preprocessing_inputs/               (renamed from inputs/)
│   ├── domain/                         (unchanged)
│   ├── forcing/                        (unchanged)
│   ├── visuals/                        (moved from top-level visuals/input_data/, "input_data" segment dropped)
│   └── depth_crest_calibration/        (renamed+moved from top-level sfincs_calibration/)
└── runs/{scenario}/                    (renamed from scenarios/{scenario}/)
    ├── sfincs/                         (build outputs -- unchanged, except rstfile now points sideways to ../spinup/)
    ├── spinup/                         (NEW sibling of sfincs/ -- spin-up's own sfincs.inp, referencing
    │                                     ../sfincs/<file> instead of today's "../<file>"; its own
    │                                     rst/map.nc/his.nc outputs; and its own visuals, all in one
    │                                     place instead of split across sfincs/spinup/ and visuals/spinup/)
    ├── visuals/                        (unchanged, except no nested spinup/ subfolder anymore)
    └── metrics/
```

Existing on-disk results are NOT migrated -- old folders are left as-is (or deleted manually later); everything rebuilds fresh under the new layout on the next run.

**`sfincs_grid/` empty-folder fix**: `rule build_sfincs_grid` (08c) used to instantiate a throwaway `SfincsModel(root=..., mode="w+")` purely to call `create_from_region()` and read back the grid's transform/shape -- `sf.write()` was never called, but HydroMT still created the root directory on init, leaving a permanently empty `{basin_id}/sfincs_grid/` folder. Investigated whether the rule could be removed entirely (its only consumer, rule `enforce_river_monotonicity`/09, deliberately has no hydromt import -- a plain rasterio/Affine consumer per 08c's own docstring, so inlining would add a new dependency there). Kept the rule, but rewrote its implementation to call `hydromt.model.processes.create_grid_from_region()` directly -- the same standalone function `SfincsModel.grid.create_from_region()` delegates to internally -- instead of instantiating a `SfincsModel`. No Model root directory is ever created now, not just cleaned up after the fact.

Every `.smk` rule file, the `Snakefile`'s own output lists, several script docstrings, two standalone `tests/*.py` dev scripts, and `Reference_memory.txt`'s folder-tree documentation were updated to match. Three folders (`visuals/model_runs/`, `sfincs/validation_higher_rp/`, `sfincs/validation_protection_level/`) are confirmed stale leftovers from rule 13b (removed 2026-08-02) that no code regenerates -- left for manual deletion whenever convenient.

# 2026-08-03c: updated surge diagnostic plots to stop showing protection as part of the boundary correction chain (- JS)

Follow-up to the previous entry's `surge.py` fix (protection level no longer subtracted from the boundary water level): two diagnostic plots still described/displayed that subtraction as if it still happened, which would now be actively misleading.

`plot_forcing_timeseries` (`src/plots.py`): the surge (left) panel's dead `surge_corrected` branch (nothing ever set `water_level_uncorrected` on `surge_ds`, confirmed by grep -- always took the `else` path) drew a "Protection level" reference line and an original-vs-corrected legend that could never actually appear; removed entirely, left panel now always plots the single effective series. The per-station correction table dropped its `−prot`/`final_peak` columns and the `baseline_m` row's label, both of which never matched the netCDF's own `baseline_m` (that was always `mean(−MDT+SLR)`, no protection term, even before the `surge.py` fix). River-side `modify_hydrograph` discharge-correction plotting (a real, still-active, opt-in feature, unrelated to the coastal fix) is untouched.

`plot_surge_corrections` (`src/plots.py`, the bar-chart diagnostic): dropped the `protection_level_raw` parameter and its `−protection` bar entirely; `net_peak` is now `rp_raw − MDT + SLR` (was `− prot` too). Updated `07_get_boundary_forcings.py`'s call site to match (no longer passes `protection_level_raw`).

Also fixed a stale comment in `13_build_sfincs.py` (`baseline_m significantly negative... after protection-level correction`) -- `baseline_m` never included a protection term, even before this session's fixes.

# 2026-08-03b: fixed the coastal boundary double-counting FLOPROS protection (subtracted from water level AND used as weir crest) (- JS)

`src/surge.py`'s `build_design_surge_matrix` (called from `13_build_sfincs.py` to build the actual `.bzs` water-level boundary for every scenario build) subtracted `surge_ds["protection_level"]` from the wave timeseries. That `protection_level` is the SAME `mean_prot_raw` value (RP41.2 FLOPROS coastal standard, pre-MDT-shift) that `07_get_boundary_forcings.py` also uses, one line later, to derive `coastal_protection_crest_m` -- the weir crest baked into the model at rule 13. One computed value, two independent consumers: the boundary forcing was reduced by the same protection standard the weir was already floored at, suppressing the flood signal twice for the same defense.

This directly contradicted `07_get_boundary_forcings.py`'s own design comment at the point `protection_level` is computed ("water_level itself is never touched here ... a weir provides a real barrier, unlike subtracting a scalar protection height directly from the water_level boundary forcing"): rule 07 already got this right for its OWN diagnostic `water_level` field (`build_surge_dataset` never subtracts it); the bug was that `build_design_surge_matrix`, called later at rule 13's actual build time for the scenario's real design RP, re-implemented the subtraction anyway.

**Fixed**: removed the subtraction from `build_design_surge_matrix` entirely. `protection_level` is still stored on `surge_forcing.nc` (used by `coastal_protection_crest_m` and the diagnostic plot) -- it's just no longer subtracted from the boundary a second time. Every coastal/compound scenario's actual `.bzs` water-level boundary will now sit `~mean_prot_raw` higher than before (e.g. +0.4467 m at basin 2433835) -- a real, intentional change in forcing magnitude, not just a bugfix nuance; expect more coastal flooding across the board on any basin's next rebuild.

Not yet re-run anywhere -- this changes the actual boundary forcing for every basin using `depth_method` regardless of coastal/compound/river-only mode split (any scenario with a non-null `surge_rp`), so every affected basin's `build_sfincs`/scenario run needs a rebuild to pick this up, not just basin 2433835.

# 2026-08-03: fixed _rasterize_nearest's unbounded propagation, the actual cause of anomalously high coastal/river-boundary crest (- JS)

Colleague reported basin `2433835` (Ebro Delta) showing no visible difference in flooding between increasingly severe coastal scenarios. Investigation of the basin's own `sfincs_build` weir visuals found calibrated coastal weir crest anomalously high (median ~4.8 m, up to ~7-13 m) across much of the open coast, far from any river influence -- clearly wrong for a flat, low-lying delta coast.

**First fix (real bug, but NOT the cause of the reported symptom)**: `10_depth_estimation_modelled.py`'s one-shot "snap" step (the final tightening once a round converges) directly overwrote `coastal_crest_current`/`river_boundary_crest_current` with `np.maximum(period_max_zs + freeboard_m, coastal_protection_crest_m)`, with no NaN guard -- unlike the regular per-round update just above it (which already correctly preserves the existing tracked value via `np.where` when a probe's water level is NaN that round). A probe cell that happened to be dry in the specific round the snap fired got permanently poisoned to NaN, with no later round ever able to recover it. Fixed the same way the regular update already does it (`np.where(np.isfinite(...), target, current)`), for both coastal and river-boundary probes. Also restricted coastal probe cell *selection* to the model's own active mask (`grid.valid_mask`) -- 5.7% of the exact probe cells fell outside the active domain and were therefore permanently unsimulated/NaN by construction.

Verified via an offline replay against basin `2433835`'s own already-existing round1-3 `sfincs_map.nc` files (no new SFINCS runs) that this fix, on its own, produces a BYTE-IDENTICAL final weir gpkg to the unfixed code for this basin -- the specific probe cells this bug poisons happen to sit where `river_crest_on_grid` already dominates via `max()`. Real bug, worth fixing, but not the explanation for the reported symptom.

**Second fix (the actual cause)**: `_rasterize_nearest` (used to paint both `coastal_crest_current` and `river_boundary_crest_current` onto the full grid) had NO distance cutoff at all -- every cell in the entire domain took the value of its nearest probe, however far away. `river_boundary_probe`'s own probes sit right next to the channel/discharge points by construction, and one of them legitimately computed a high crest (up to ~12.6 m in the replay) near what is very likely a real hydraulic bottleneck at a discharge injection point (a known, documented scenario -- see the probe setup's own docstring). With no cutoff, that single local reading propagated across the ENTIRE coastline: checking cells more than 50 grid cells from any river channel cell in the replay showed the SAME inflated crest (min 3.0 m, median 5.5 m, max 8.0 m) purely from unbounded nearest-neighbour propagation, not any genuine local water level.

**Fixed**: `_rasterize_nearest` now takes a required `max_distance_cells` argument; cells beyond that distance get NaN instead of inheriting a possibly-kilometres-away probe's value, and `build_coastal_protection_weir`'s own existing NaN fallback (to the flat `coastal_protection_crest_m` floor) takes over from there -- mirroring how `river_crest_on_grid` already uses a *bounded* `grid.dilate_values(...)` rather than an unbounded fill. Capped at `river_crest_dilation_cells` (same radius already used for the river crest's own reach onto land), at all four call sites (per-round build, final re-trace).

Verified via the same offline replay: combining this with the NaN-guard fix drops the reconstructed weir's median elevation from 5.5 m to 0.5 m (the flat floor) and its max from 12.6 m to 7.0 m -- the snap-guard fix alone changed nothing, confirming the distance cutoff is what actually resolves the reported symptom.

Not yet done: basin `2433835`'s production model has not been re-run end-to-end with this fix (or the discharge ramp / crest redesign fixes from 2026-07-29) -- the replay above is an offline reconstruction from existing round1-3 data (and a simplified river-boundary probe set, discharge-buffer probes omitted), not a full re-simulation. A fresh `modelled_depth_estimation` + `build_sfincs` re-run is still needed to confirm end-to-end.

Separately flagged, not fixed: `src/surge.py`'s `build_design_surge_matrix` subtracts `protection_level` from the surge boundary water-level timeseries, contradicting its own documented invariant and rule 07's explicit design comment that this subtraction should NOT happen (a weir is a real modelled barrier; subtracting a scalar from the boundary assumes a uniform wall with no SFINCS-modelled barrier at all) -- also double-counts protection, since the same FLOPROS number becomes both the boundary offset and the weir crest floor. Unrelated to the crest bug above; needs its own decision.

# 2026-08-02b: removed rule 13b (validate_protection_level) entirely (- JS)

Follow-up to the scenario-rerun investigation below, which flagged that `13b_validate_protection_level.smk` hard-coded `scenarios/default/...` in its own inputs (even though its own outputs are basin-level), pulling an extra full `build_sfincs` + simulation for the `default` scenario into the DAG on every `build` request, regardless of which scenario was actually being built. Rather than scope the rule to whichever scenario is actually requested, the decision was to remove the rule entirely.

Removed: `workflow/rules/13b_validate_protection_level.smk`, `workflow/scripts/13b_validate_protection_level.py`, the `include:` line and `_BUILD_OUTPUTS` block in `workflow/Snakefile`, `sfincs.protection_validation.*` in `config/config.yml`, and `src.river_depth_calibration.check_convergence()` (a windowed-flatness convergence check written specifically for this rule -- it had no other caller; rule `modelled_depth_estimation`'s own calibration deliberately never used a windowed convergence check, it always used the period-maximum water level instead, see that rule's own module docstring). The basin-level `visuals/model_runs/` directory no longer exists at all, since this rule was its only user.

Verified via `snakemake -n`: job count for a single-scenario build dropped from 14 to 12 (removing both the validation job itself and the extra `default`-scenario `build_sfincs` job it was forcing).

# 2026-08-02: scenario switch was re-triggering the entire preprocessing chain, including depth calibration (- JS)

User reported that running a different scenario (`target_scenarios=['coast_100']`) after other scenarios had already been built re-ran the WHOLE preprocessing pipeline for the basin, including the expensive SFINCS-based depth/crest calibration (rule `modelled_depth_estimation`) -- even though no input data had changed, only the requested scenario. Investigated via `snakemake -n` dry runs comparing job stats/reasons across different `target_scenarios` values.

**Root cause**: `workflow/rules/07_boundary_forcings.smk` (rule `get_boundary_forcings`, a BASIN-level rule with no `{scenario}` wildcard -- it runs once per basin, before the scenario axis branches) had a `params:` entry `design_rp_river_yr = SCENARIO_DEFS[SCENARIOS[0]]["river_rp"]` -- i.e. it read *the first entry of whatever `target_scenarios` list was passed on the command line*. Snakemake's default rerun-triggers include `params`, so this single line meant rule 07's own recorded metadata (and therefore its own "needs rerun?" status) depended on which scenario(s) were requested and even their LIST ORDER -- confirmed empirically: `target_scenarios=['default','coast_100']` did not rerun rule 07, but the reversed `target_scenarios=['coast_100','default']` did, with identical code and data. Once rule 07 is marked dirty, everything downstream cascades: 08 -> 08b -> 08c -> 09 -> **10 (`modelled_depth_estimation`)** -> 13 and on.

The value itself was only ever used for a *diagnostic preview* inside `07_get_boundary_forcings.py` (a "how big is this crossing" plot annotation and the EVA return-value used for the `has_glofas`/`ok` gate) -- the actual production `discharge_rp_table` (consumed by rules 08/10/13) is computed at every standard return period regardless of this value, and rule 13 builds each scenario's own REAL forcing from its own actual `design_rp_river_yr` (via `scenario_params()`), never from this diagnostic value.

**Fixed**: this diagnostic RP is now a fixed, scenario-independent config value (`boundary_forcings.river.eva.rp_fl`, default 100.0) instead of being derived from the requested scenario list. `design_rp_river_yr` param removed entirely from rule 07; `07_get_boundary_forcings.py` now just reads `rp_fl` straight from `params.eva` (already scenario-independent) instead of overriding it. Verified via dry run: rule 07's own recorded "now" params are now byte-identical across `coast_100`, `river_100`, and reversed scenario-list orderings. One transitional rerun of the whole preprocessing chain is still unavoidable the next time ANY scenario is built (the on-disk metadata reflects the old, scenario-dependent param structure) -- but every subsequent scenario switch after that will no longer touch preprocessing.

**Side benefit**: this also fixes a latent correctness bug, not just a performance one -- `has_glofas`/EVA "ok" gating (which crossings get modelled at all) previously could silently differ for the SAME basin depending on which scenario happened to be requested first, since it was gated on `isfinite(q_rp100)` computed at the scenario-derived RP. It's now a stable, basin-level computation.

## Also fixed while investigating: latent crash building `coast_100`/`river_100` scenarios

`13_build_sfincs.py` unconditionally did `design_rp_river_yr = float(snakemake.params.design_rp_river_yr)` and the same for `design_rp_surge_yr`. For scenarios with a `null` RP on one side (`coast_100`: `river_rp=null` -> `forcing_mode="coastal_only"`; `river_100`: `surge_rp=null` -> `forcing_mode="river_only"`), this is `float(None)`, which raises `TypeError` -- would have crashed the very first real (non-dry-run) build of either scenario. Not caught by `snakemake -n` since it's a runtime error inside the script, not a DAG-building one. Fixed: both params now stay `None` when the underlying scenario value is `None`, matching what their consumers already expect -- `src.river_forcing.build_design_discharge_matrix` already accepts `design_rp_yr: float | None` natively (falls back to a constant bankfull hydrograph), and `design_rp_surge_yr` is only ever dereferenced inside the `forcing_mode != "river_only"` branch, i.e. exactly when it's guaranteed non-None.

## Flagged, not fixed -- needs a decision

`13b_validate_protection_level.smk` hard-codes `scenarios/default/...` in its own inputs even though its outputs are basin-level. This pulls an EXTRA full `build_sfincs` + simulation for the `default` scenario into the DAG on every `build` request, regardless of which scenario was actually asked for (visible in dry-run job stats: `build_sfincs 2` even when only requesting `coast_100`). May be an intentional design choice (validate protection level against one canonical reference scenario rather than per-event) -- left untouched pending a decision on whether it should be scoped differently.

# 2026-07-29d: per-round diagnostics genuinely skipped instead of empty-touched, filenames renamed for cross-round comparison (- JS)

Two refinements to the per-round diagnostic plots added earlier the same day:

- **Genuinely skipped, not empty-touched.** Rounds skipped by early-stopping used to get an empty (0-byte) placeholder file for each of the 5 visual outputs, since they were declared Snakemake outputs and Snakemake requires every declared output to exist. They're no longer declared Snakemake outputs at all (written directly under `calib_root`, same convention `calibration_state.csv` already used) -- a skipped round now gets NO file whatsoever. Only the FINAL round slot (`round{n_correction_iterations}`) still gets a copy of the accepted round's own real diagnostics, since the canonical (non-indexed) outputs are copied from exactly that slot.
- **Round number moved to the end of the filename.** `round4_max_inundation.png` -> `max_inundation_round4.png` (and the same for the other 4 kinds). A directory listing sorted alphabetically now groups by PLOT KIND first, so comparing the same diagnostic across rounds (e.g. every `max_inundation_round*.png`) means looking at consecutive files instead of picking them out of a listing interleaved by round.

# 2026-07-29c: calibration discharge now ramps from bankfull instead of stepping instantly to the full value (- JS)

Investigating why a live run on basin 2433835 showed wild, physically-implausible water-level oscillation (multi-metre swings hour-to-hour, under CONSTANT discharge forcing) right at the seed reach's own discharge-injection cell: `10_depth_estimation_modelled.py`'s own discharge forcing was a flat step function -- the full calibration discharge (here, 3276 m³/s, a 50.8-year return period peak, vs. 974.8 m³/s bankfull) applied from t=0 with no ramp at all, into a channel that starts near-dry. Production's own forcing (`src.river_forcing.build_design_discharge_matrix`/`sinusoidal_wave`, `14_run_spinup.py`) never does this -- it always starts at a bankfull baseline for a lead period before ramping to the event peak, specifically to avoid this kind of startup shock.

Fixed: the calibration discharge now ramps LINEARLY from each crossing's own `bankfull_discharge` up to the full calibration discharge over a new `river_processing.river_depth_modelling.discharge_ramp_hours` (default 6.0), then holds flat for the remainder of the run -- simpler than production's sinusoidal hydrograph since calibration only needs to reach and hold the peak, not simulate a full event recession. A crossing with a missing/NaN bankfull value (shouldn't happen, but defensively) ramps from 0 instead of skipping the ramp. Verified with a standalone test of the ramp math (starts exactly at bankfull, reaches the target discharge exactly at `discharge_ramp_hours`, holds flat afterward, NaN-bankfull fallback works).

Not yet re-verified against a live SFINCS run at time of writing -- next step is re-running basin 2433835's calibration to confirm the seed-cell oscillation is actually resolved.

# 2026-07-29b: small dikerings pinched onto the main boundary removed in vector space (- JS)

Found inspecting the Mississippi basin's traced weir gpkg: `discard_small_components` (raster level) only ever drops a feature that is its OWN separate connected component. A small feature attached to a larger, kept component at a single diagonal-pinch pixel — exactly the geometry the earlier 8-connectivity fix correctly keeps as "part of the larger component" from a masking standpoint — still traces its own tiny closed ring in the final VECTOR output, meeting the main boundary at one shared 4-way vertex (two segments continuing the main boundary through that point, two entering/leaving the small ring). `discard_small_components` never sees this case, since at the raster level the small feature is already merged into one large component.

New `protection_weir._remove_small_dikerings()`, called at the end of `build_coastal_protection_weir()` right after `weir_gdf` is assembled: builds a vertex→incident-segment graph from `weir_gdf`'s own segment endpoints, and at every vertex where exactly four segments meet, traces each incident direction through a chain of ordinary degree-2 vertices to see if it closes back into a small loop at that same vertex. If the loop's own enclosed area (in grid cells, via the loop's polygon area divided by `cell_size_m²`) is under `min_component_cells`, every segment forming that loop is dropped — the two "through" segments at the pinch vertex are always kept, so the main boundary passes straight through with no gap, exactly mirroring `discard_small_components`'s own "no ring around a too-small feature" outcome, just reached in vector space. A generous trace-length cap avoids walking the entire remaining network for every pinch point on a coastline with tens of thousands of segments. Verified with a synthetic test: a small (0.5-cell) diamond ring pinched onto a 20-segment main chain is fully dropped with the main chain left intact, while a large (100-cell) ring at an identical pinch topology is correctly left untouched.

# 2026-07-29: calibration crest redesign -- cross-section zs, direct per-cell target, no interpolation (- JS)

Six related changes to `10_depth_estimation_modelled.py`'s correction-round crest logic, found while investigating why basin 2433835's round-6 snap verification failed (round 5's snap tightened the crest to `zs + freeboard_m`, but the SMOOTHED (interpolated) painted crest ended up below the actual simulated water level at 2 cells once run).

## New: per-centerline-cell zs sampled from its own channel CROSS-SECTION, not the single intersected cell

A single SFINCS grid cell's own water level can be a noisy, non-representative sample of "the water level at this point along the river" -- the real cross-section at that point is usually several cells wide, and the centerline only intersects one of them. Every centerline cell's own period-max water level (driving every depth/crest calibration decision) is now the MAX across the full cross-section: the UNION of the contiguous `channel_mask` run through the cell along its own grid ROW AND along its own grid COLUMN (each extended by one cell to also reach the adjacent land cell the weir itself sits on). New `_read_cross_section_period_max_zs`; `_read_zs_and_resolve` (single intersected cell) is kept unchanged, now used ONLY for the water-level-timeseries diagnostic plot's own representative-cell indexing, a visualization concern separate from calibration.

**Investigated same day**, after a live run on basin 2433835 exposed a real consequence: round 4 converged and the one-shot snap tightened the crest, but round 5's verification overtopped 2 cells by -0.144 m. Root-cause investigation (reusing round 4/5's own already-existing `sfincs_map.nc`/`calibration_state.csv`, no new SFINCS run) found the column-run (4 cells, chosen since shorter than the 7-cell row-run) pulled in a cell whose own reading (6.985 m) was substantially higher than the 2 cells the crest was actually being verified against (6.53/6.55 m). A union-of-both-directions variant was tried and reverted -- confirmed degenerate for any reach running straight along one grid axis (the OTHER axis's own run is then the reach's entire length, giving every cell on that whole reach the same single global maximum). Further investigation (real-world along-reach projection, natural and burned DEM, `channel_mask`'s own footprint) confirmed the pulled-in cell is genuinely part of the same excavated, connected corridor -- just a fringe cell included via `all_touched=True` rasterization slightly beyond the reach's own declared half-width, not a selection bug. Kept the shorter-run-wins mechanism (with the one-cell land-side extension added this session); the round-5 snap failure stands as a real, valid finding that the existing snap-verify-revert safety net correctly caught, not something requiring a further code fix.

## Changed: correction-round crest update is now a direct per-cell target, no smoothing, no two-case branching

Replaced the old `badly_overtopped` (close the full gap) / `near_zero` (flat increment) two-case update with a single unconditional formula applied to every cell: `weir_crest_current = period_max_zs + min_crest_increment_per_round_m`. This can raise OR lower a cell's crest relative to its current value (previously crest was raise-only until the one-shot snap). Once a round's own crest already exceeds that round's own period-max water level everywhere, the existing one-shot snap-and-verify step (unchanged: tighten to `zs + freeboard_m`, run one more round, revert on failure) still applies.

## New: `build_nearest_weir_crest_regular` -- no-interpolation weir painting

The correction-round crest is now painted onto the grid with a NEW function (`river_burn.build_nearest_weir_crest_regular`) that assigns every raster cell its NEAREST centerline anchor's crest value directly (cKDTree nearest-neighbour, any reach), instead of `build_smoothed_weir_crest_regular`'s along-reach interpolation + junction blending. Since the per-cell targets are now already exact requirements, interpolating between them reintroduced the same under/over-shoot smoothing was meant to avoid -- this was the direct cause of round 6's snap failure on basin 2433835. `build_smoothed_weir_crest_regular` itself is untouched and still used by rule 13's quadtree fallback; rule `modelled_depth_estimation` no longer passes it `weir_crest_junction_blend_m` at all (removed from that rule's own `.smk` params -- still used by rule 13's own quadtree fallback param passing, unaffected).

## Fix: diagnostic backfill was overwriting a round that actually ran

When the one-shot snap FAILED, `converged_round_idx = round_idx - 1`, but the backfill loop's range (`converged_round_idx+1 .. n_correction_iterations`) included `round_idx` itself -- the just-simulated (rejected) verification round -- overwriting its own genuine `calibration_state.csv`/plots/animation with copies of the earlier accepted round's files. Confirmed via byte-identical MD5 hashes of what should have been two different rounds' `max_inundation.png`. Fixed: rounds that never actually ran get an honest empty placeholder instead of a misleading copy (their `calibration_state.csv` still gets a harmless copy, since no genuine data ever existed there to misrepresent, and `gather_calibration_round_profile` reads every round index unconditionally); only the FINAL slot (`round{n_correction_iterations}`) gets a full copy of the accepted round's own files, since the canonical-output copy step reads from exactly that slot. (Originally an empty `.touch()`'d file for the 4 visual outputs -- superseded the same day by 2026-07-29d below, which un-declares these as Snakemake outputs entirely so a skipped round gets no file at all.)

## Fix: exported weir gpkg could reflect a rejected (failed-snap) crest

On a failed snap, `weir_crest_current`/`coastal_crest_current`/`river_boundary_crest_current` were reverted to their pre-snap values, but the `weir_gdf` object actually written to `coastal_protection_weir.gpkg` was never rebuilt -- it stayed whatever the FAILED, over-tightened snap round had traced. Fixed: on a reverted snap, `weir_gdf` is re-traced once, after the loop, from the now-reverted (accepted) crest arrays via `build_nearest_weir_crest_regular` + `build_coastal_protection_weir`, before being written.

## Fix: diagnostic plot showed the seed reach's own line-start, not the real discharge point

The (now-superseded) ad hoc diagnostic script plotted `seed_reaches.geometry.coords[0]` as "the discharge point" -- the seed reach's own raw line-start vertex, not where discharge is actually injected, and it visibly sat outside the embankments. New per-round diagnostic (`plots.plot_crest_gap_map`, wired into the main calibration loop as a 5th per-round output, `crest_gap_map_round{i}.png` / canonical `crest_gap_map.png`) instead plots `crossings_utm` -- the same snapped discharge locations `sf.discharge_points.create()` is actually forced with. The plot also auto-detects imshow orientation from the grid transform's own sign convention (a SFINCS grid commonly has a positive y-scale, which a plain `imshow()` silently flips), and overlays the weir line + river network on both panels.

# 2026-07-28: four calibration/build fixes found investigating basin 4267691/2433835 (- JS)

Four independent, previously-validated fixes, reimplemented after an unrelated same-day redesign attempt (per-segment weir-crest tracking) was reverted for producing a regression; these four are unaffected by that revert and stand on their own.

## Fix: `compute_max_inundation`/`compute_flood_timeseries_stats` skipped memory bounding for regular grids

`_coarsen_for_memory()` — the safety net that bounds the subgrid reference raster (`get_bed_level()`'s `dep_subgrid.tif`) to a sane size before use — was only ever invoked `if isinstance(da_zsmax, xu.UgridDataArray)`, i.e. quadtree grids only. Rule `modelled_depth_estimation` always builds a REGULAR grid (it has its own `NotImplementedError` guard against quadtree), so this condition was always false there, and the full-extent subgrid raster (basin 4267691: ~700M pixels / ~2.8 GB uncompressed) was used completely unbounded, crashing round 0's own diagnostics with no traceback (memory exhaustion). Fixed in both `compute_max_inundation()` and `compute_flood_timeseries_stats()` by dropping the quadtree-only gate — `_coarsen_for_memory()` already has its own internal size check and is a no-op below `max_bytes`, so calling it unconditionally is safe for both grid types and was never actually quadtree-specific. Affects rule 16's flood-timeseries stats too for any sufficiently large regular-grid basin.

## New: discharge points snapped onto the network centerline, not just the active region

Neither hydromt_sfincs's own `discharge_points.create()` nor this codebase's existing point-wrangling (`geometry.snap_points_into_region`, which only nudges a point back inside the model's active region) ever checked that a discharge point's resolved SFINCS grid cell actually sits on the modelled channel. A crossing's domain-entry point is geometrically exact (computed directly from the reach's own line geometry in rule 07), but nothing guaranteed the grid cell it rasterizes onto was part of `channel_mask` — on a coarse enough grid it could land on a neighbouring floodplain cell with no real conveyance instead. This is very likely what produced basin 4267691's round-0 calibration water-level spike (369 m at one location): a large constant discharge injected into a cell with no channel depth to carry it.

- New `river_burn.snap_points_to_centerline_cells()`: snaps each point onto the nearest cell that `build_centerline_cells_regular()` says the reach's own RAW centerline actually intersects (not just the buffered `channel_mask` corridor). When the point's own `inside_reach_id` is known (river_forcing.nc), the search is restricted to that reach's own cells first — avoids snapping to a *different* nearby reach's cell at a confluence/bifurcation — falling back to a search across all reaches otherwise. Logs a warning if any point snaps implausibly far (>3 grid cells), which usually means `inside_reach_id` resolution failed rather than a genuinely distant channel.
- Wired into both `10_depth_estimation_modelled.py` (reuses its own already-computed `cell_gdf`, zero extra cost) and `13_build_sfincs.py`'s regular-grid discharge-forcing path, right before the existing region-boundary snap.
- **Known gap, scoped out for now:** regular grid only. There is no quadtree equivalent of `build_centerline_cells_regular` yet (mesh faces vs. a simple affine raster transform is a different algorithm), so quadtree production builds keep the previous unsnapped behaviour until that's written.

## New: seed reaches get a flush channel-buffer cap, not a rounded bulge

Every per-reach channel buffer in `src/river_burn.py` (`channel_mask`, the burn excavation corridor, the weir-smoothing corridor) is built via a plain `line.buffer(width / 2.0)`, which defaults to a ROUND end cap at both ends of every reach. That's harmless at an internal junction (a neighbouring reach's own buffer already overlaps and covers the join regardless of angle), but wrong at a network SEED reach (`is_seed=True`, no upstream neighbour): the round cap bulges out in an arc beyond the line's own true start vertex, enclosing extra channel cells that `build_centerline_cells_regular` never samples (it only follows the raw line, not the buffer) — invisible to per-cell calibration tracking, yet inside the same confined pocket as the actual discharge-injection cell, and potentially feeling worse pileup given the tapering rounded shape.

- New `river_burn._flush_capped_buffer()` (+ `_half_plane_beyond()` helper): same `line.buffer(width/2)`, but clips the round cap at the requested end(s) back to a flat cut exactly at that endpoint, perpendicular to the line's own local tangent there. Degenerate first/last segments fall back to the unclipped round cap rather than raising.
- Wired into all four existing `line.buffer(...)` call sites (`burn_river_channel`, `_channel_buffer_polygons` → `build_channel_mask_regular`, `build_smoothed_weir_crest_regular`, `build_smoothed_weir_crest_quadtree`) with `clip_start=bool(row.is_seed)` — every other reach keeps its plain round-capped buffer unchanged.
- **Scoped out for now:** terminal/mouth reaches (no downstream neighbour) have the same rounded-cap bulge, but a mouth's downstream end transitions into the coastal weir/`ocean_mask` handling through a different mechanism than "another reach's buffer covers the round cap" — flush-capping there isn't confirmed correct yet, so `clip_end` is left `False` everywhere pending its own verification.

## New: weir topology guaranteed continuous — no more dangling gaps

Found by directly inspecting `2433835_coastal_protection_weir.gpkg`: connectivity analysis showed 38 dangling endpoints out of 3547 segments — real breaks in the traced coastline/riverbank, not just a rendering artifact. Requirement: every weir segment's endpoint must either connect to another segment, or lie on the delta polygon's own boundary — the result must resolve into continuous boundary-to-boundary chains or fully closed loops, never a gap in the middle.

Root cause, in `protection_weir.py`'s edge-tracing functions (`_seaward_edges_regular_with_values` / `_seaward_edges_quadtree_with_values`, shared by both regular and quadtree grids via `seaward_edges_with_values`): a land/water_like transition is detected purely geometrically, but the segment is then silently DROPPED if that cell's crest value (`crest_surface`) is `NaN`. `crest_surface` is `max(elsewhere_crest, river_crest_on_grid)`, and while `river_crest_on_grid` legitimately has NaN gaps beyond its own dilation radius, `elsewhere_crest` (`coastal_crest_on_grid`, rule modelled_depth_estimation's own per-cell probe-derived array) can ALSO have NaN holes beyond its own probe/dilation coverage — e.g. a land cell next to a small isolated water patch that's neither a modelled river reach nor near a coastal probe. Wherever both are NaN at once, the segment silently vanished, breaking an otherwise continuous boundary.

Fixed in `build_coastal_protection_weir()`: `elsewhere_crest` now falls back to the flat `crest_elevation_m` scalar wherever `coastal_crest_on_grid` itself is NaN — exactly what "no per-cell override available" already means everywhere else that array doesn't cover. This guarantees `crest_surface` is finite at every land cell, so the edge tracer's NaN-drop branch never actually triggers for this call path — every geometrically-real land/water_like transition now gets a segment, unconditionally. Verified with a synthetic unit test (a straight 10-cell coastline with a deliberate NaN hole at one cell — now produces exactly 10 segments, none dropped, with the NaN cell correctly falling back to the flat scalar crest).

## Fix: weir topology gaps at a diagonal-only coastline pinch (4-connectivity artifact in `discard_small_components`)

Testing the four fixes above by tracing basin 2433835's weir geometry directly (no SFINCS run needed — weir line positioning depends only on the grid/`channel_mask`/land classification, not on any calibrated crest) still showed 4 dangling endpoints, even with the NaN-drop fix above already in place. Investigation (dumping `land_mask`/`water_like` around each dangling point) found 2 of the 4 traced back to a second, distinct bug: `GridArrays.connected_components()` (the only caller of `discard_small_components`, which drops land/water patches smaller than `min_component_cells`) used `scipy.ndimage.label()`'s default 4-connectivity (only edge-sharing neighbours count as connected). A real, physically continuous coastline commonly narrows to a single DIAGONAL-only pixel-to-pixel connection at some point (an ordinary raster-discretization artifact for a jagged coastline, not a genuine break) — under 4-connectivity that diagonal touch doesn't count as "connected," so a large mainland and a small diagonally-attached tail get classified as two separate components, and the small tail (confirmed: ~7 cells, well under `min_component_cells: 30`) gets dropped as if it were an isolated island. The dropped cells become neither `land_mask` nor `water_like`, and the edge tracer draws no segment against either side of them — the boundary just stops dead at the pinch point instead of continuing along what is, physically, the same landform.

Fixed by switching `connected_components()`'s regular-grid branch to 8-connectivity (`generate_binary_structure(2, 2)`, treating a diagonal touch as connected) — confirmed via a synthetic unit test (a 25-cell block + a 4-cell tail joined only diagonally: previously the tail was dropped, now both are kept as one 29-cell component) and via re-tracing basin 2433835's actual weir (4 dangling endpoints → 2; the remaining 2 are a distinct, minor issue in far corners of the rectangular grid bounding box with no land or channel nearby at all, not this bug).

## Fix: mouth crest was the raw seabed elevation, never verified against the real coupled water level there

Requested after reviewing how `10_depth_estimation_modelled.py`'s final crest (`zs + freeboard_m <= crest`) holds up along the whole river: it works well wherever the centerline actually tracks a cell, but the mouth reach's own last cell was a special case that bypassed verification entirely. Every round (round 0, every correction round, and even the final exact-tightening snap) unconditionally set `weir_crest_current[is_last_mouth_cell] = dem_at_cell[is_last_mouth_cell]` — the raw seabed elevation, only ever floored afterward by the flat `coastal_protection_crest_m` scalar. Unlike literally every other tracked cell (and even the coastal/river-boundary *probe* cells), the mouth's own crest was never checked against its own round's actual simulated water level at all.

Fixed: the mouth's own crest is now `max(period-max water level at the nearest OCEAN-classified cell + freeboard_m, coastal_protection_crest_m)` (`_mouth_crest_target`, sampled via a new small "mouth ocean probe" — one nearest-ocean-cell per mouth reach, same `_resolve_map_cell_idx`/`_read_map_zs_at_cells` machinery every other probe already uses). Sampling the OCEAN side specifically (not the mouth's own river-side channel cell) was a deliberate choice — that channel cell sits right at the coast/river transition and its own reading isn't necessarily representative of the open water the crest there actually has to hold back, mirroring the existing river-boundary probe's own "look across the dike" logic. Bed/depth at the mouth is unchanged (still hard-forced to natural bathymetry, a real physical constraint, not a calibration target) — only the crest formula changed, at all three places it used to be hard-forced.

## New: discharge-buffer land cells sample the worst (max) water level in their own radius, not just the nearest channel cell

Related follow-up: near a seed/head reach, the discharge injection cell's own water level is not necessarily the local peak (a narrow/bottlenecked head can push the true peak a cell or two away — see this module's own long-standing "sharp local spike" caveat about the injection cell). The existing river-boundary probe mechanism sampled every probe cell (including ones inside a discharge point's own 5-cell buffer) at a single nearest-channel-cell reading, which could miss that off-injection-cell peak.

Fixed: `river_boundary_probe` cells that fall inside a discharge point's own buffer zone (`_discharge_buffer_land`) now sample the MAX water level across every channel cell within that same radius of their nearest discharge point, instead of one nearest-cell reading (falls back to the nearest-cell reading if that local neighbourhood is somehow empty). Ordinary dike-adjacent probes elsewhere (not near any discharge point) are unaffected. Since the existing weir-build combines the centerline's own per-cell crest and this probe correction via `np.maximum`, the centerline's own (more precise, round-verified) value still wins wherever it's higher — this change only ever raises protection further where the centerline is silent or lower, never suppresses a real local peak with a too-low single-point reading. Verified with a synthetic test of the new index/aggregation logic (ordinary probe reads its own nearest cell; discharge probes both correctly pick up an off-injection-cell peak; empty-neighbourhood fallback works).

---

# 2026-07-29: weir topology gaps from discarded small islands/patches reclassified instead of left as holes (- JS)

Testing the weir generation process standalone for basin 4267691 (much bigger/more complex coastline than 2433835) via the same SFINCS-free geometry-only trace used earlier found 22 dangling endpoints. 6 of them traced back to a THIRD distinct weir-topology-gap mechanism, on top of the NaN-drop fix and the diagonal-4-connectivity fix already shipped: `discard_small_components()` (called on both `land_mask` and `water_like` separately, to drop small islands/patches below `min_component_cells`) leaves every discarded cell as neither `land_mask` nor `water_like` — invisible to the edge tracer (`h_break`/`v_break` require one side True and the other True; a cell reading False on both gets no segment drawn against it from either direction). Where a discarded small feature happens to sit at the true edge of a larger, still-kept feature, this doesn't just skip a ring around the excluded feature itself (the intended behaviour) — it also breaks the LARGER feature's own boundary trace at that exact point, leaving a dangling gap in what should still be a continuous coastline.

Fixed in `build_coastal_protection_weir()`: a cell discarded from `land_mask` is now reclassified into `water_like` instead of being left as a hole, and vice versa for a discarded `water_like` cell reclassified into `land_mask` — a too-small island dissolves into its surrounding water, a too-small pond dissolves into its surrounding land, either way producing a genuine, continuous transition at the larger feature's own true edge (or no segment at all, where the discarded feature was fully isolated), achieving the original "no ring around a small excluded feature" intent without leaving an untraceable gap behind. `land_mask_raw`/`water_like_raw` are mutually exclusive by construction, so the two reclassified sets can never collide with each other or with the surviving mask on the opposite side (proven via a synthetic exclusivity/coverage test, not just asserted).

Verified empirically on both basins: 2433835 unaffected (4010 segments now vs. 3988 before — the extra segments are newly-traced boundaries around dissolved small features — still exactly the same 2 pre-existing, distinct array-edge dangling points, no regression). 4267691: 22 → 16 dangling endpoints — every single one of the 6 resolved was a genuine coastline small-feature case; the remaining 16 are now *exclusively* the array-bounding-box-edge case (all sitting at the grid's own exact left/right raster edge coordinates, 14–36 km from any river or channel) — a separate, lower-priority, not-yet-investigated mechanism, unrelated to this fix.

---

# 2026-07-26: merge `main`, consolidate depth-estimation rules, and get modelled river-depth calibration fully working (- JS)

Everything below covers `improve_base_model` since the "improve_base_model
(merged as PR #1)" entry further down — a large amount of work (some of it
already committed in "Renumber depth-estimation/testing rules, restructure
config, and clean up narrative comments", the rest still uncommitted at the
time of writing) that hasn't been written up until now. Several items below
supersede parts of the PR #1 entry (most notably "River DEM burning (new
feature)", which described a `burn_river_dem` rule that no longer exists in
this form — see "Depth-estimation rules consolidated" below).

Merged `origin/main` (PR #2, "scenario assessment + flood metrics table",
see the 2026-07-20 entry below for what it introduced) into
`improve_base_model`. Both branches had evolved independently since PR #1 —
`improve_base_model` had renumbered/restructured several rules and config
sections in the meantime (see the immediately-preceding commit,
"Renumber depth-estimation/testing rules, restructure config, and clean up
narrative comments") — so this was a real merge with real conflicts, not a
fast-forward.

## Conflict resolution highlights

- `sfincs.simulation.sfincs_exe` (`config.yml`): git auto-merged this to the
  colleague's own personal machine path with **no conflict marker** at all
  (only one side had touched that specific line) — reverted to the local
  path. A machine-specific value like this should go through the
  `GCFM_SFINCS_EXE` env-var override (`00_common.smk`) rather than being
  hand-edited in a shared, tracked file; worth double-checking after any
  future merge since git will not flag this kind of collision.
- Restored `postprocessing.WATER_LANDUSE_CODES = (0, 2000)`. Main's PR
  "corrected" this to `(80, 200)` (see the 2026-07-20 entry's own Fixes
  section) but that reverts a deliberate earlier fix: `(0, 2000)`
  intentionally matches no real land-use class so rivers/ocean stay
  unmasked in these diagnostics — confirmed intentional in this session's
  own project notes, not the bug the "fix" assumed it was.
- Rule `build_sfincs`'s output list (main's scenario refactor) had dropped
  `sfincs_weir`/`weir_gpkg`/`plot_coastal_protection_weir` from `output:`,
  and the `river_only_flat_level_m` param entirely, from both
  `13_build_sfincs.smk` and the `Snakefile`'s own `_BUILD_OUTPUTS` list —
  all three still actively used by `13_build_sfincs.py`'s script body (the
  weir outputs would have stopped being tracked by Snakemake; the missing
  param would have raised `AttributeError` the moment `forcing_mode ==
  "river_only"`). Restored, moved under `scenarios/{scenario}/` like
  everything else in that rule.
- `13b_validate_protection_level.smk` (untouched by main's own PR) still
  pointed at the pre-scenario flat `{basin_id}/sfincs/` path, now dead
  since rule 13 writes under `{basin_id}/scenarios/{scenario}/sfincs/`.
  Repointed at the `default` scenario's own build specifically — protection
  validation is about the standard/default configuration, not an
  exploratory scenario. Confirmed safe to do: grid/elevation/mask/weir/
  roughness/subgrid are byte-identical across every scenario for a given
  basin (only `sfincs.inp`'s own timing and the `sfincs.dis`/`sfincs.bzs`
  forcing files vary) — `design_rp_river_yr`/`design_rp_surge_yr` are
  consumed strictly downstream of weir/grid/mask construction in
  `13_build_sfincs.py` (sections 9–10, after the weir is built in 4c).
- `river_forcing.build_design_discharge_matrix`: merged main's new
  `design_rp_yr=None` → constant-bankfull ("mean conditions") branch with
  the pre-existing `apply_protection_floor` gating, which main's own
  version had silently dropped — keeping the floor disabled under
  `depth_method="modelled"` avoids double-counting protection already
  represented by the calibrated weir. Also replaced main's inline
  duplicate of the log-RP interpolation with the existing
  `interpolate_discharge_at_rp` helper rather than carrying two copies of
  the same lookup forward.

## Forcing-mode derivation redesign

Main's PR left `mode` a step short of actually being scenario-driven: named
scenarios always hardcoded `"compound"` regardless of their own RPs (a
`null` RP fed a "mean conditions" hydrograph/tide rather than the
`river_only`/`coastal_only` *isolation* its absence was presumably meant to
signal), and the `default` scenario's own RPs still lived in `config.yml`'s
old `boundary_setup` keys rather than the new scenario mechanism.

- New `derive_forcing_mode(river_rp, surge_rp)` (`src/river_forcing.py`):
  both RPs set → `"compound"`; exactly one set → `"river_only"`/
  `"coastal_only"`; neither → `ValueError` (a scenario needs at least one
  real driver to build a model at all). Shared by `00_common.smk`'s
  `scenario_params()` and any standalone script that needs to replicate a
  scenario's own mode outside Snakemake, so the derivation logic exists in
  exactly one place.
- Removed `sfincs.boundary_setup.mode` and
  `sfincs.boundary_setup.design_rp_river_yr` from `config.yml` entirely —
  mode is always derived now, never configured directly. `default` is now
  a real entry in `config/scenarios.yml` (`river_rp: 150`, `surge_rp: 100`
  — the old values, preserved) instead of a hardcoded special case reading
  `config.yml`'s old `boundary_setup` keys.
- Removed the `baseline` scenario (`surge_rp: null, river_rp: null`) from
  `scenarios.yml` — under the new derivation rule this is invalid (no
  driver at all) rather than a usable "mean conditions everywhere" case.
- New `testing.upstream_boundary_check.surge_rp: 100` (must be a COAST-RP
  tabulated value) — rule 11's own wave-propagation sanity check now looks
  this RP up directly from `surge_forcing.nc`'s full `storm_tide_rp_table`
  via new `surge.lookup_storm_tide_at_rp()` (factored out of the existing
  `build_design_surge_matrix`), decoupled from both rule 07's own
  station-selection RP and any scenario's own design RP.
- Rule 07's diagnostic discharge-preview plot and three test scripts
  (`test_discharge_sensitivity.py`, `test_discharge_return_period_
  response.py`, `test_grid_resolution_benchmark.py`) now resolve
  `config.get("target_scenarios", ["default"])[0]` for their own RP/mode
  references (mirroring `00_common.smk`'s own `SCENARIOS` resolution),
  instead of hardcoding `"default"` regardless of what's actually targeted.
  `test_discharge_return_period_response.py` also had its own,
  independent break from the scenario path move (still reading production
  build files from the old flat `results/{basin_id}/sfincs/` path) fixed
  at the same time.

## Also removed in this pass

`tests/test_grid_resolution_benchmark.py` and its exclusively-used helper
`tests/_snakemake_script_runner.py` (confirmed via repo-wide search: no
other consumer), plus their output directories
(`figs/grid_resolution_benchmark/` and
`D:/GCFM_UU/experiments/grid_resolution_benchmark/`, ~7.5 GB). The
benchmark's own hand-mocked `snakemake.params`/`snakemake.output` for
`13_build_sfincs.py` had drifted out of sync with that script's evolving
interface (missing the `active_mask_enabled`/`active_mask_elevation_
buffer_m` params and `river_elevation_max` input added earlier this
branch, on top of the scenario-mechanism params above) and was no longer
being kept current.

## Depth-estimation rules consolidated: `empirical`/`modelled` as sibling rules, everything else made unconditional

The old `09a_river_depth → 09b_estuarine_depth → 10_condition_elevation →
11_river_preburn → 11b_burn_river_dem → 12_testing` five-rule chain (all
individually opt-in via `river_processing.conditioning.enabled` /
`burn_rivers.enabled`) is gone. Current shape:

- **`condition_elevation` (rule 09, was rule "10") now ALWAYS runs** —
  `river_processing.conditioning.enabled` was removed entirely, there is no
  toggle anymore. It only needs rule 08's cleaned network topology (not
  discharge/depth), so it now runs *before* depth estimation instead of
  after, and additionally writes a second output resampled onto a new
  shared SFINCS grid (see "New rules `08b`/`08c`" below) so every later
  consumer of the conditioned elevation uses the byte-identical raster.
- **New `river_processing.depth_method: "empirical" | "modelled"`** selects
  which of two SIBLING rules is *defined at all* — `empirical_depth_
  estimation` or `modelled_depth_estimation` (both numbered rule 10) —
  guarded by a module-level `if` in each `.smk` file (not a runtime
  branch), since both would otherwise declare the same output filenames and
  Snakemake would raise `AmbiguousRuleException`. Every downstream
  consumer (rule 11, rule 13) reads the same unified output filenames
  regardless of which one ran.
- **River-bed burning is now ALWAYS produced by whichever rule-10 sibling
  ran** — `river_processing.burn_rivers.enabled` was removed entirely.
  There is no more standalone `zbed_anchors.gpkg` file: each sibling calls
  `compute_river_bed_points()` (`src/river_preburn.py`) immediately followed
  by `burn_river_channel()` (`src/river_burn.py`) in the same script,
  writing `river_burned_dem.tif` (native resolution, for subgrid) AND a new
  `river_burned_dem_sfincs_grid.tif` (SFINCS-grid resolution, for the main
  "dep" layer) directly — no separate preburn/burn-DEM rule, and no more
  `hydromt_sfincs` `gdf_zb`/`burn_river_rect` path in rule 13 at all.
- The empirical sibling keeps the Leopold-Maddock power-law depth (now
  `depth = c · Q^f` directly against `bankfull_discharge_acc`, simplified
  from the old 4-parameter `a/b/c/f` form) and the optional Nienhuis/O'Brien
  estuarine blend, both now nested under `river_processing.
  empirical_estimation` and only relevant when `depth_method == "empirical"`.
- `testing` (rule "12") is now rule 11 (`11_testing.smk`, containing both
  `test_upstream_boundary` and `test_bifurcation_calibration_options`) —
  closing the numbering gap left by the consolidation above.

## New rules `08b`/`08c`: per-basin grid resolution + one shared SFINCS grid

Previously every basin used one fixed `sfincs.grid.resolution`, and rule 09
(conditioning), rule 10-modelled (calibration), and rule 13 (production
build) each independently let HydroMT resample onto their own grid.

- `08b_optimize_grid_resolution` (`src/grid_resolution.py`,
  `compute_optimal_resolution()`): resolution = `max(preferred_target,
  sqrt(domain_area / max_active_cells))` — preferred_target is either a
  flat default or, when `sfincs.grid.optimize_resolution.enabled` (default
  on), derived from the 20th-percentile channel width among
  discharge-thresholded reaches (`target_cells_per_width`). The
  `max_active_cells` cell-budget cap always applies as a safety net.
- `08c_build_sfincs_grid` builds the SFINCS regular grid once from that
  resolution and persists its transform/shape/CRS
  (`{basin_id}_sfincs_grid.json`) so rules 09/10-modelled/13 all target the
  identical grid instead of three independently-resampled, potentially
  pixel-misaligned copies.
- New `sfincs.grid.active_mask` (`enabled`, `elevation_buffer_m`): excludes
  cells far above anything the river ever reaches — ceiling = rule 09's own
  `river_elevation_max.json` + the buffer. Used by both rule 10-modelled's
  calibration and rule 13's production build.

## Modelled river-depth calibration: now confirmed working end-to-end

`river_processing.depth_method: "modelled"` (`src/river_depth_calibration.py`,
`10_depth_estimation_modelled.py`) runs a disposable, confined SFINCS
calibration model — round 0 isolates every reach behind an artificially
high (1000 m) wall to split the simulated water rise into channel
excavation + weir crest, then `n_correction_iterations` further rounds
re-run the model with the CURRENT excavation + real per-reach crest,
raising the crest wherever the model's own simulated water level still
overtops it, until convergence. Earlier this session this had several real
gaps; all are now fixed and verified (basin 2433835):

- Weir domain-edge/inactive-cell gaps, a native-burn-vs-`channel_mask`
  consistency constraint, and a subgrid phase-lock issue (the burn was
  landing on the wrong fine-pixel phase relative to the subgrid's own
  reference grid) — all three confirmed fixed via direct inspection of
  `dep_subgrid.tif` (leak reduced to a negligible 11/7671 residual pixels)
  and the network endpoint-degree graph (only 2 legitimate open-ocean
  boundary ends remain).
- **Convergence was only ever checked at centerline cells** — the seed
  reach's own array-edge/domain-boundary cells (and, structurally, the
  exact same blind spot already existed for the coastal probe mechanism,
  which updated its own crest every round but was never actually checked
  for convergence) could flood well beyond their nominal crest without the
  loop ever noticing, since the crest there comes only from dilation, never
  independently verified. Fixed by adding a new **river-boundary land probe
  set** (land cells within the dilation radius of the channel, mirroring
  the existing coastal-probe pattern exactly: same
  `_rasterize_nearest`/`_resolve_map_cell_idx`/`_read_map_zs_at_cells`
  machinery, same two-case crest-update formula) and requiring **all three**
  probe sets (centerline, coastal, river-boundary) to be genuinely
  contained before declaring convergence or accepting the final
  crest-tightening snap — not just the centerline gap as before. Any
  basin/reach whose buffered corridor reaches land beyond where its
  centerline was actually sampled (a clipped reach start, a sharp bend, a
  narrow headwater) is now protected the same way the coastal boundary
  already was.
- `check_convergence()` (the same windowed-flatness check) is now also
  reused, unmodified, by new rule 13b (below) — one shared convergence
  definition for both subsystems.

## New rule `13b_validate_protection_level`

Independent side check, not gating rules 14/16 and not gated by them:
re-simulates two short, steady discharge scenarios (protection-level design
discharge, and that discharge × `higher_rp_factor`) against the
ALREADY-BUILT scenario `default` production model — grid/elevation/
roughness/subgrid/weir referenced via relative paths, not rebuilt (same
technique `run_spinup` already uses) — to confirm the built model actually
holds at its own design protection standard rather than merely assuming
the calibration/weir stack produces one. New config section
`sfincs.protection_validation`.

## Performance fix: `05a_get_elevation`'s hard-merge fillnodata

Found while investigating why a basin 4267691 preprocessing run appeared
stalled for ~3 hours: the step-4 hard-merge's "defensive" `fillnodata()`
call (meant only for the rare case where neither FathomDEM nor GEBCO has
data for a pixel) was searching with `max_search_distance =
max(merged.shape)` — effectively the whole raster — because its target
mask (`np.isnan(merged)`) is computed *before* the `outside_domain` mask is
applied, and both sources are already NaN everywhere outside the delta
polygon. For a polygon that doesn't fill its own bounding box (the normal
case), that made the "rare" fallback run across most of the raster with an
unbounded search radius, only to have every one of those pixels discarded
one line later by `merged[outside_domain] = np.nan`. Fixed by capping
`max_search_distance` to a small constant (100 px) instead of the full
raster dimension — genuine small interior gaps still fill correctly from
nearby real data; the outside-domain area now costs a cheap bounded search
instead of an unbounded one. (Rejected alternative: assigning outside-
domain pixels a numeric sentinel instead of NaN before the fill — this
would make `fillnodata` treat them as valid *source* data and risks
blending a nonsense value into a genuine nearby gap's fill; NaN reliably
propagates instead.)

## Config renames / relocations

- `protection_levels` (top-level config section) renamed to
  `flopros_range` — the old name collided in spirit with the unrelated
  `protection_levels.json` rule-04 output and the `boundary_setup`
  section's own protection-adjacent keys. There is no `enabled` key on
  this section (never was one that did anything independent of the
  riverine/coastal netting logic already in rule 07).
- `boundary_setup` moved from a config.yml top-level section to
  `sfincs.boundary_setup` — it configures how rule 13 (a `sfincs`-family
  rule) consumes forcing, so it belongs alongside the rest of `sfincs.*`.

---

# 2026-07-20: scenario assessment + flood metrics table (- KL)

## Scenario axis ({scenario} wildcard, rules 13–17)

The pipeline can now run the same basin under multiple named flood-event
scenarios without re-running preprocessing (rules 01–12 stay scenario-free).

- New `config/scenarios.yml` (path set by new config key `scenarios_file`)
  defines named scenarios as (surge_rp, river_rp) pairs; a null RP uses the mean
  conditions for that driver. Example scenarios: baseline (no design event, mean conditions),
  coast_100 (100-yr RP coast, mean river discharge), river_100 (100-yr RP river discharge, mean coast),
  compound_100 (100-yr river discharge and coast).
- 00_common.smk loads and validates the scenario definitions (surge RPs must
  be COAST-RP tabulated values; river RPs in [2, 1000] yr), exposes
  `scenario_params(name)` and a `{scenario}` wildcard constraint. The
  reserved name `default` replays config.yml's own boundary_setup settings
  and is what plain `snakemake build` runs; other scenarios are selected via
  `--config target_scenarios="['baseline','coast_100']"`.
- All build-and-run outputs (rules 13–16) moved from
  `{basin_id}/sfincs|visuals/...` to
  `{basin_id}/scenarios/{scenario}/sfincs|visuals/...`.
  so that each scenario has its respective output visuals
- Rule 13 now rebuilds BOTH forcings per scenario without re-running rule 07:
  discharge via the existing `build_design_discharge_matrix()` (extended:
  `design_rp_yr=None` → constant bankfull hydrograph), and surge via new
  `surge.build_design_surge_matrix()` (`None` → flat baseline).
  To support this, rule 07's surge_forcing.nc now also stores the full
  COAST-RP table (`storm_tide_rp_table`), mirroring the `discharge_rp_table`.
  This way, RP's can simply be extracted from the corresponding tables before runs.
- The `boundary_setup.mode` enum validation in 00_common.smk was removed
  (commented out) — mode is now effectively always "compound" for named
  scenarios (i.e. always including both mean river discharge and mean coastal conditions),
  with per-driver nulls replacing coastal_only/river_only.

## New rule 17 (flood metrics calculations and tables)

Flood metrics are generated per scenario from rule 16's finished event run;
cheap postprocessing only, never re-runs SFINCS. Outputs under
`{basin_id}/scenarios/{scenario}/metrics/`: `max_flood_depth.tif` (downscaled
max-depth GeoTIFF, the input for later flood-source attribution and
adaptation measures) and `flood_metrics.csv` (one row of scalar metrics:
flooded/urban-exposed area, extent %, mean/max depth, volume — column names
match the legacy analyse.py risk_metrics.csv). New config keys:
`metrics.hmin` (0.05 m flood threshold) and `metrics.urban_landuse_code`
(50 based on landuse cover codes). Backed by new `postprocessing.compute_risk_metrics()`.

## Fixes

- `postprocessing.WATER_LANDUSE_CODES` corrected from (0, 200) to (80, 200) —
  code 80 ("Inland water") was intended all along per the adjacent comment;
  0 is the raster nodata value, so land-masking previously dropped nodata
  cells instead of permanent inland water.

---

# improve_base_model (merged as PR #1) (- JS)

Summary of functional changes on `improve_base_model` relative to the last
committed state (`5efcf4e`, "major updates"). This covers a large amount of
uncommitted work accumulated across many development sessions. Organized by
theme, not chronologically.

## River discharge design: return-period table instead of a single fixed value

Previously, EVA (rule 07) fit a POT/GPD curve and immediately extracted one
scalar flood discharge (`eva.rp_fl`) that got baked into the SFINCS discharge
timeseries at forcing-build time. Changing which return period to design
against meant re-running the whole EVA fit.

- Rule 07 now writes a full discharge table (`discharge_rp_table`, dims
  `crossing × return_period`) to `river_forcing.nc`, evaluated at a standard
  set of return periods (`STANDARD_RETURN_PERIODS_YR`: 1, 1.5, 2, then 5-yr
  steps to 1000, then 1000-yr steps to 10000) via new
  `gpd_return_value_table()` (`src/extreme_values.py`), a vectorized sibling
  of the existing `gpd_return_value()` — same fit, no re-fitting.
- The actual design discharge is now looked up **at SFINCS build time**
  (rule 13) via new `build_design_discharge_matrix()`
  (`src/river_forcing.py`): log-RP-interpolates from the table, applies the
  protection-discharge floor, and reconstructs the sinusoidal hydrograph.
  **Changing `boundary_setup.design_rp_river_yr` no longer requires
  re-running EVA — only rebuilding.**
- New config key `boundary_setup.design_rp_river_yr: 150` replaces
  `boundary_forcings.river.eva.rp_fl` as the production driver; `rp_fl` is
  still read internally but now only as a diagnostic RP for the EVA plot/CI.
- Three test scripts (`test_discharge_sensitivity.py`,
  `test_discharge_return_period_response.py`,
  `test_river_burning_methods.py`) now share `build_design_discharge_matrix`
  instead of each duplicating GPD-reconstruction logic.
- Step 4 (`visible_on_grid`, width-vs-grid-resolution check) in rule 07 is
  now informational only — it no longer gates GloFAS matching/EVA, so a
  narrow crossing at fine resolution can no longer strand and silently drop
  an entire downstream branch.
- The EVA diagnostic plot now picks the crossing with the highest `q_rp100`
  (previously: widest crossing by raw SWORD width, which didn't reliably
  track actual discharge magnitude) and reuses the actual (possibly
  bias-corrected) series instead of re-fetching raw GloFAS.
- Surge MDT vertical correction is now mandatory (the
  `vertical_correction.enabled` toggle was removed).
- `glofas_variable` config key removed — hardcoded to `"dis24"` (the sole
  variable in the catalogue's GloFAS v4 source).

## River DEM burning (new feature)

New optional step (`river_processing.burn_rivers.enabled`, requires
`conditioning.enabled`) that burns the river-bed profile directly into a
channel-only, native-resolution DEM, upstream of the SFINCS build:

- New `src/river_burn.py` (`burn_river_channel()`): processes each reach
  independently using only that reach's own `zbed_anchors` points and own
  full centerline. This works around a real hydromt_sfincs bug: its own
  `burn_river_rect` (subgrid `river_list=`) matches each subgrid tile
  against the *global, unclipped* `zbed_anchors` with no distance cutoff,
  causing cross-tile contamination (confirmed on basin 4267691's Mississippi
  headwater: a flat ~11.68 m profile became a wavy 12.6–14.8 m burned
  level).
- Junction-value blending (`_junction_value`): a synthetic boundary anchor
  at each reach's start/end, valued from the immediate up/downstream
  neighbour(s)' own nearest anchor (averaged at confluences/bifurcations),
  removing the old flat-clamp discontinuity where two reaches met.
  Extrapolation beyond a reach's own anchor range is clamped, not linear, to
  avoid overshoot.
- New rule `burn_river_dem` (`11b_burn_river_dem.smk` /
  `11b_burn_river_dem.py`), scheduled between `river_preburn` (11) and
  `testing` (12). Output `{basin_id}_river_burned_dem.tif` is registered in
  rule 13 as a higher-priority elevation source ahead of
  `elevation_merged`/`elevation_conditioned` (gaps fall back as before), and
  `burn_river_rect` is skipped entirely when this is enabled (no
  double-burning).

## River network processing overhaul

- **Bifurcation discharge splitting is now pure width-proportional.** The
  previous angle-weighted splitting (`_angle_factor`, `_end_direction_vec`)
  was removed entirely — it was never sensitivity-tested and added
  complexity without validated benefit.
- New `identify_delta_outflow_points()`: flags reaches that cross the delta
  polygon's *outline* (not filled interior) and aren't already a seed/mouth/
  bifurcation, returning their outline-crossing points. These become genuine
  SFINCS outflow boundary points (mask=3) via
  `mask_component.create_boundary(btype="outflow", ...)` in rule 13, instead
  of being silently discarded.
- New `remove_reaches_with_missing_width()`: must run *before* the
  width-order fix (else nodata sentinels get swapped into a real column);
  fills whichever of width/max_width is present from the other, and removes
  reaches where both are missing (plus their unbranched neighbour chain).
- New `enforce_mouth_width_monotonic()`: raises a river mouth's width to
  match its widest upstream neighbour if SWORD reports it narrower
  (treated as an imagery artifact, not real channel narrowing).
- `clip_anomalous_max_width()` (the `max_width_to_width_ratio` clip) was
  removed entirely from `normalize_channel_widths()`.
- New `enforce_mouth_depth_monotonic()` (`src/estuarine_depth.py`), applied
  unconditionally in rule 09b (even with the estuarine model disabled):
  floors a mouth's final depth at `max(own power-law estimate, upstream
  neighbour's depth)`. Motivated by basin 2433835 (Ebro), where the O'Brien
  mouth-depth estimate came out ~0.24 m vs ~2.3 m immediately upstream — a
  1.6 m sill sitting right at the model boundary.
- Rule 06 (`get_river_network`) no longer samples DEM elevation or enforces
  monotone downstream elevation on the raw network attribute — it is now
  just clip-to-domain + write. (Downstream monotonicity is still enforced,
  just later and more correctly — see rule 10's DEM conditioning, unchanged.)
- **Domain mode simplification**: the `"basins"` domain mode (bbox around
  intersecting HydroBASINS) was removed entirely. Domain is now always the
  delta polygon itself, reprojected to auto-detected UTM. Config keys
  `domain.mode`/`domain.buffer_m`/`domain.target_crs` are gone; rule 02
  still writes an `{basin_id}_intersecting_basins.gpkg` output (kept for
  schema compatibility) but it's now just a copy of the domain polygon with
  `n_intersecting_basins` hardcoded to 0.
- `terrain.work_res_m` config key removed — DEM/GEBCO merge working
  resolution is now auto-derived from FathomDEM's own native pixel size.
- New `river_network` data catalogue entry now points at the
  **manually-corrected** SWORD v17c export
  (`SWORD_global_v17c_unpublished_modified.gpkg`, layer `global_edges`) —
  width/main_side values hand-adjusted per-reach for bifurcation behavior.
  New sibling entry `river_network_original` (unmodified v17c) is used only
  by the new bifurcation-calibration test/rule (below), not by production.

## Upstream boundary check redesign (rule 12)

- Distance metric changed from a single kinematic formula to
  `min(kinematic_distance, attenuation_distance)`. New attenuation distance:
  friction-damped amplitude decay marching upstream reach-by-reach along the
  mainstem, `A(x) = A0·exp(-μx)` with reference velocity fixed at the mouth
  value (re-deriving it from locally-decaying amplitude would make the decay
  non-convergent). New config keys `channel_manning_n`,
  `amplitude_threshold_fraction` replace the removed
  `min_depth_at_mouth_m`/`min_river_velocity_ms` floors — depth/velocity are
  now used exactly as calculated; a mouth with no usable value is skipped
  and logged, not clamped.
- Each mouth now uses its own nearest CoastRP station's `rp_level` instead
  of the domain-wide max surge amplitude (stations can vary 5–10x across
  one basin).
- Now reads `river_network_estuarine.gpkg` (final hybrid depth) instead of
  `river_network_processed.gpkg` (power-law only) — fixes a bug where mouth
  depths varied wildly (1.89–17.80 m across 5 mouths of the same delta,
  should be ~5.04 m uniformly).
- New rule `test_bifurcation_calibration_options`
  (`12_testing.smk` / `12b_bifurcation_calibration_options.py`): rebuilds
  the cleaned network from raw SWORD for both `river_network_original` and
  `river_network` (the corrected version) and compares discharge
  partitioning at every bifurcation, one figure per bifurcation, in
  `visuals/bifurcation_calibration_options/`.

## Config/env-var portability for collaborators

- New environment-variable overrides in `00_common.smk`:
  `GCFM_RESULTS_DIR`, `GCFM_RAW_DATA_ROOT`, `GCFM_SFINCS_EXE` — override
  `results_dir`, the data-catalogue root, and the SFINCS executable path
  respectively, so a second machine/collaborator's local paths don't need
  hand-edits to tracked YAML after every `git pull`. Documented in a new
  "Local machine paths" section in `CONTRIBUTING.md`.
- New validation in `00_common.smk`: `burn_rivers.enabled` requires
  `conditioning.enabled` (raises `ValueError` otherwise).

## Config cleanup (`config/config.yml`)

- Removed dead/superseded keys: `river_processing.width_column` (canonical
  width is now always `"width"`), `river_processing.cleaning` (`snapping_
  tolerance_m` — confirmed unused; `max_width_to_width_ratio` — function
  removed), `domain.mode`/`buffer_m`/`target_crs`, `terrain.work_res_m`,
  `datum_correction.mdt_variable`, `boundary_forcings.surge.
  vertical_correction` (now mandatory), `boundary_forcings.river.
  glofas_variable`, `boundary_forcings.river.eva.rp_fl` (replaced by
  `design_rp_river_yr`), `sfincs.sanity_checks.velocity_animation` (feature
  removed, see below).
- Unified `boundary_forcings.surge.lead_days`/`dt_hr` and
  `boundary_forcings.river.lead_days`/`dt_hr` into a single top-level
  `boundary_forcings.lead_days`/`dt_hr`, shared by both.
- Unified `sfincs.spinup.timeout_s` (68400s) and `sfincs.event.timeout_s`
  (43200s) into a single `sfincs.simulation.timeout_s: 68400` (19h, the
  larger of the two), shared by both the spin-up and main event subprocess
  calls.
- Relocated `grdc_search_radius_km` from `boundary_forcings.river` to
  `boundary_forcings.river.bias_correction.grdc_search_radius_km` (it drives
  GRDC station matching, which is used both by the always-on correlation
  diagnostic and by the opt-in bias correction).
- Added `boundary_setup.design_rp_river_yr: 150`,
  `river_processing.burn_rivers.enabled: true`,
  `testing.upstream_boundary_check.channel_manning_n`/
  `amplitude_threshold_fraction`.
- A number of working/experiment value changes worth double-checking before
  treating as final production defaults: `sfincs.grid.resolution` 500→120,
  `sfincs.grid.quadtree.enabled` true→false, `sfincs.subgrid.
  nr_subgrid_pixels` 20→4, `sfincs.subgrid.nr_levels` 30→20,
  `boundary_forcings.surge.return_period` 100→25, `eva.peaks_per_year_min`
  3→1.0, `bias_correction.enabled` true→false, `profiling.enabled` true→false.

## Velocity animation feature removed

Out of scope for this project — removed entirely: `plots.animate_velocity`,
`postprocessing.compute_velocity_timeseries`, the `_ANALYSES` dispatch dict
and `postprocess_sfincs_output()` wrapper, the `animation_velocity` rule
outputs, and `sfincs.sanity_checks.velocity_animation` config. `storevel` is
now hardcoded to 0 in both rule 13 and rule 14 — nothing needs instantaneous
u/v output.

## Quadtree / big-domain memory fixes (`postprocessing.py`)

Several rounds of fixes to make big-domain quadtree postprocessing memory-
safe (all confirmed against real `MemoryError`/`ArrayMemoryError` crashes on
basin 4267691):

- `_mosaic_quadtree_dep_levels` now reads each per-level tif via a rasterio
  **decimated read** (`out_shape` + `Resampling.average`) at a shared,
  memory-bounded resolution, instead of reading every level at native
  resolution first.
- `_coarsen_for_memory` (renamed from `_coarsen_for_timeseries`) now chunks
  the array before `.coarsen().mean()` — an unchunked coarsen needed a
  comparably-sized temporary bookkeeping array on top of the already-huge
  source array.
- `write_crs`/`write_transform` calls switched to `inplace=True` (they
  deep-copy the whole array by default even though they only touch
  metadata).
- Animation no longer rasterizes quadtree runs at all — mesh data is
  rendered directly via `xugrid`'s own `.ugrid.plot()`/`PolyCollection`
  (memory scales with cell count, not a dense raster). `_rasterize_like()`
  was removed as dead code.
- New `compute_flood_timeseries_stats()` processes one timestep at a time
  (via `hydromt_sfincs.utils.downscale_floodmap`, discarding each frame
  before the next), decoupling memory cost from timestep count and allowing
  a more generous per-frame memory budget than the old animation-oriented
  shared budget.
- Fixed a real subprocess-timeout bug in `14_run_spinup.py`/`16_run_event.py`:
  `t_out.join()`/`t_err.join()` were called *before* `proc.wait(timeout=...)`,
  which blocks until SFINCS's stdout/stderr pipes close (i.e. until it has
  already exited) — silently making the configured timeout unreachable.
  Reordered so `proc.wait(timeout=...)` runs first.
- **Known discrepancy, not yet resolved**: `WATER_LANDUSE_CODES` changed
  from `(80, 200)` to `(0, 200)` at some point in this branch's history, but
  the surrounding comment/docstring still say `80 = Inland water` — this
  looks like it may be an unintentional edit rather than a deliberate
  change, since code `0` is not the documented "inland water" class in the
  Copernicus LC100 scheme this pipeline otherwise uses. Flagged for
  developer follow-up; left as-is for now.

## `plots.py` additions

- New `plot_global_protection_map()`: world choropleths (riverine/coastal
  FLOPROS protection RP by country), used by new standalone
  `tests/plot_global_protection_levels.py`.
- `_downsample_wgs_dataarray` replaced by `reproject_max_for_plot()`:
  reprojects directly at a coarse target resolution (avoiding a huge
  intermediate allocation) using max-resampling (avoiding aliasing away
  isolated peak values — important for a max-inundation map).

## Other SFINCS build fixes (rule 13)

- Fixed a real hydromt_sfincs quadtree bug: the spatially-varying initial
  water level (zsini) was silently never written for a quadtree build
  (`create()` sets config key `"ncinifile"`, but `SfincsQuadtreeGrid.write()`
  actually checks `"inifile"`). Worked around by setting both keys around
  the write call.
- Fixed `discharge_points.create()`'s region-membership check: its
  `buffer=` parameter does not expand the acceptance region outward
  (confirmed by reading hydromt_sfincs source). Crossings that fall just
  outside the exact unbuffered region are now explicitly snapped onto the
  boundary.

## Testing infrastructure

New: `tests/_snakemake_script_runner.py` (executes one `workflow/scripts/*.py`
"script:"-style file standalone with a mocked `snakemake` object, for
benchmark/sweep tests that reuse production build/run scripts verbatim
across many parameter combinations), `tests/test_bank_elevation_check.py` /
`test_bank_elevation_check_sfincs.py`, `tests/test_bifurcation_calibration_
options.py`, `tests/test_discharge_return_period_response.py`,
`tests/test_grid_resolution_benchmark.py`, `tests/test_river_burning_
methods.py`, `tests/plot_global_protection_levels.py`.

Removed: `tests/test_river_depth_sensitivity.py`,
`tests/plot_width_max_width_heatmap.py` (tied to the now-removed
`clip_anomalous_max_width`) — superseded in spirit by the new
benchmark/burning-methods tests.

## Reorganization

- `tools/` is a new directory for one-off/manual scripts (as opposed to
  pipeline tests): `download_fathomdem.py`, `download_glofas.py` (moved
  unchanged from `tests/`), `prepare_modified_sword_dataset.py` (moved from
  repo root).
- `Leuven_et_al/` (new, untracked): vendored reference material backing
  `src/estuarine_depth.py`'s O'Brien-relation implementation — not pipeline
  code.
- `hydromt_sfincs_subgrid_dtype_bugfix.py` (new, repo root): write-up +
  minimal repro of a memory bug in hydromt_sfincs's own
  `SubgridTable.write_netcdf()` (three `np.zeros()` calls default to
  float64 instead of matching the float32 arrays they're derived from,
  doubling peak memory) — intended for reporting upstream, not wired into
  the pipeline.
- Removed stale generated artifacts: `figs/dem_coverage/*`,
  `environment_diff.yml`, `updated_environment.yml`.

## GitHub collaboration tooling

`CONTRIBUTING.md`, `.github/workflows/ci.yml`,
`.github/pull_request_template.md`, and `tests/check_code_health.py`
(syntax + src-import check, no raw data needed) added for two-person GitHub
collaboration. `tools/sync_environment.py` + a local pre-commit hook keep
`environment.yml` in sync with the live `hmt_sfincs_dev` conda environment
automatically.
