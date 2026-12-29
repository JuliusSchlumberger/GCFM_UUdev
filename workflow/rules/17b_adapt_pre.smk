# Rules for the preprocessing adaptation method (adapted SFINCS rerun).

rule adapt_apply_pre:
    # Applies the strategy's measures to a copy of the basin skeleton. Scoped
    # basin x scenario x strategy because `retreat` needs the scenario's
    # baseline flood map. Never reruns spin-up.
    input:
        skeleton_inp       = results_path("{basin_id}/sfincs_skeleton/sfincs.inp"),
        baseline_flood_map = results_path("{basin_id}/runs/{scenario}/visuals/max_flood_depth.tif"),
        landuse            = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_channels.tif"),
        roughness_native   = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_roughness.tif"),
        lu_roughness_lookup = raw_input("lu_to_roughness_lookup"),
        sea_mask           = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_zsini_sea_cells_on_grid.tif"),
        baseline_excess_volume = water_retention_excess_volume_input,
        measure_data       = lambda wildcards: strategy_measure_input_paths(wildcards.strategy, wildcards.basin_id),
        # Basin spin-up restart, copied into adapted_root (patched for
        # water_retention, whose zs was computed on the original terrain).
        rstart = lambda wildcards: spinup_path(wildcards.basin_id, wildcards.scenario, RST_FNAME),
        # For run-time-derived strategy params (src.adaptation_scaling): baseline
        # forcing (sfincs.bzs/.dis sit next to the declared sfincs.inp), baseline
        # zsmax, and the current-protection weir.
        baseline_sfincs_inp    = results_path("{basin_id}/runs/{scenario}/sfincs/sfincs.inp"),
        baseline_sfincs_map_nc = results_path("{basin_id}/runs/{scenario}/sfincs/sfincs_map.nc"),
        skeleton_weir          = results_path("{basin_id}/sfincs_skeleton/sfincs.weir"),
        # The regular frame of the mesh, and the sources of the skeleton's table
        # (rule 11), which subgrid measures rebuild with their changes on top.
        sfincs_grid            = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_sfincs_grid.json"),
        subgrid_sources        = results_path("{basin_id}/preprocessing_inputs/depth_crest_calibration/production/subgrid_sources.json"),
    output:
        sfincs_inp = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/sfincs.inp"),
        retreat_landuse = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/retreat_landuse.tif"),
        sea_mask   = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/sea_mask.tif"),
        # As rule land_bed_level, for the adapted skeleton and sea mask.
        land_bed_level = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/land_bed_level.nc"),
        rstart     = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/" + RST_FNAME),
    params:
        strategy_def       = basin_strategy_def,
        measures_def       = MEASURES_DEFS,
        # Subgrid measures rebuild the tables with the baseline's settings.
        subgrid_table      = {k: config["sfincs"]["subgrid"][k] for k in ("nr_levels", "nrmax")},
        subgrid_pixel_max_m = config["sfincs"]["subgrid"]["pixel_max_m"],
        baseline_sfincs_root = lambda wildcards: results_path(f"{wildcards.basin_id}/runs/{wildcards.scenario}/sfincs"),
        adaptation_root    = lambda wildcards: adaptation_data_root(),
        skeleton_root      = lambda wildcards: results_path(f"{wildcards.basin_id}/sfincs_skeleton"),
        adapted_root       = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs_skeleton"),
    threads: rule_threads("adapt_apply_pre")
    log: results_path("{basin_id}/logs/runs/{scenario}/adaptation/pre/{strategy}/17b_adapt_pre.log")
    script: "../scripts/17b_adapt_pre.py"


rule adapt_build_forcing_pre:
    # Reuses 14_build_sfincs.py, which reads only params, never wildcards.
    input:
        skeleton_inp    = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/sfincs.inp"),
        river_network   = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_depth_estimated.gpkg"),
        event_timing    = results_path("{basin_id}/runs/{scenario}/event_timing.csv"),
        surge_forcing   = results_path("{basin_id}/preprocessing_inputs/forcing/surge_forcing.nc"),
        river_forcing   = results_path("{basin_id}/preprocessing_inputs/forcing/river_forcing.nc"),
        protection_levels = results_path("{basin_id}/preprocessing_inputs/domain/protection_levels.json"),
        river_exit_rating = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_exit_rating.csv"),
        # The regular frame of the mesh, and the sea for the discharge source cells.
        sfincs_grid     = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_sfincs_grid.json"),
        landuse_on_grid = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_on_grid.tif"),
        # Strategy-local restart, so water_retention's adjusted water level is used.
        rstart          = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/" + RST_FNAME),
        # The restart time (spinup_hr) of the spin-up that restart was copied from.
        spinup_stability = spinup_stability_input,
    output:
        sfincs_inp = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/sfincs.inp"),
        plot_forcing = figure_path("20_forcing_timeseries__{scenario}__pre_{strategy}.png"),
    params:
        # Same as rule build_sfincs's params except the roots below.
        **build_sfincs_params(),
        run_label          = lambda wildcards: run_label(wildcards.scenario, "pre", wildcards.strategy),
        skeleton_root = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs_skeleton"),
        sfincs_root   = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs"),
        # Holds the strategy-local restart written by adapt_apply_pre.
        spin_up_root  = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs_skeleton"),
    threads: rule_threads("adapt_build_forcing_pre")
    log: results_path("{basin_id}/logs/runs/{scenario}/adaptation/pre/{strategy}/14_build_sfincs.log")
    script: "../scripts/14_build_sfincs.py"


rule adapt_run_event_pre:
    input:
        sfincs_inp          = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/sfincs.inp"),
        # Dependency tracking only; rstfile is set in sfincs.inp.
        rstart              = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/" + RST_FNAME),
        # Plot background.
        land_mask_on_grid   = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_land_mask_on_grid.gpkg"),
        sea_mask            = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/sea_mask.tif"),
        land_bed_level      = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/land_bed_level.nc"),
        domain_gpkg         = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_domain.gpkg"),
        clean_river_network = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_clean.gpkg"),
        obs_points          = results_path("{basin_id}/sfincs_skeleton/{basin_id}_obs_points.gpkg"),
    output:
        sfincs_map_nc            = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/sfincs_map.nc"),
        stability                = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/stability.csv"),
        plot_inundation_ratio    = figure_path("62_adapt_inundation_ratio__{scenario}__pre_{strategy}.png"),
        # Diagnostics (analysis only), as in rule run_event.
        **({
            "animation_flood_progress": figure_path("63_adapt_flood_progression__{scenario}__pre_{strategy}.mp4"),
            "flood_timeseries_csv": results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/flood_timeseries.csv"),
            "plot_water_level": figure_path("52_run_water_level__{scenario}__pre_{strategy}.png"),
            "caption_water_level": figure_path("52_run_water_level__{scenario}__pre_{strategy}.txt"),
        } if ANALYSIS else {}),
    params:
        sfincs_root   = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs"),
        **run_event_params(),
        run_label     = lambda wildcards: run_label(wildcards.scenario, "pre", wildcards.strategy),
    threads: rule_threads("adapt_run_event_pre")
    log: results_path("{basin_id}/logs/runs/{scenario}/adaptation/pre/{strategy}/15_run_event.log")
    script: "../scripts/15_run_event.py"


rule adapt_flood_metrics_pre:
    input:
        sfincs_map_nc = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/sfincs_map.nc"),
        stability     = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs/stability.csv"),
        landuse       = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/retreat_landuse.tif"),
        land_bed_level = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/sfincs_skeleton/land_bed_level.nc"),
        # Baseline land footprint: the metrics leave out land reclaimed from the sea.
        baseline_land_bed_level = results_path("{basin_id}/sfincs_skeleton/land_bed_level.nc"),
        **map_figure_inputs(),
        delta_polygon = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_delta_polygon.gpkg"),
    output:
        flood_map_tif = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/max_flood_depth.tif"),
        metrics_csv   = results_path("{basin_id}/runs/{scenario}/adaptation/pre/{strategy}/flood_metrics.csv"),
        plot_max_depth = figure_path("40_run_max_flood_depth__{scenario}__pre_{strategy}.png"),
    params:
        sfincs_root   = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{wildcards.scenario}/adaptation/pre/{wildcards.strategy}/sfincs"),
        hmin = config["metrics"]["hmin"], urban_code = config["metrics"]["urban_landuse_code"],
        run_label     = lambda wildcards: run_label(wildcards.scenario, "pre", wildcards.strategy),
        # Lets 16_flood_metrics.py exclude a water_retention zone from the metrics.
        strategy_def    = basin_strategy_def,
        adaptation_root = lambda wildcards: adaptation_data_root(),
    threads: rule_threads("adapt_flood_metrics_pre")
    log: results_path("{basin_id}/logs/runs/{scenario}/adaptation/pre/{strategy}/16_flood_metrics.log")
    script: "../scripts/16_flood_metrics.py"
