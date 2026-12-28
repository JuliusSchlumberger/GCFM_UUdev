# Rule for the postprocessing adaptation method (no SFINCS rerun).
#
# Measures are SIZED on the design scenario (adapt_design_scenario(): the
# strategy's own design_slr_m if it has one, else the scenario's design_scenario
# from scenarios.yml, the scenario itself unless slr_series set one) and
# EVALUATED on {scenario}'s own flood map, attribution mask and forcing. So a
# strategy designed for coast_100_03SLR can be applied to coast_100_1SLR.

def _design(wildcards):
    return adapt_design_scenario(wildcards.strategy, wildcards.scenario)


def _design_path(pattern):
    """Return an input function for `pattern` under the design scenario's run folder."""
    return lambda wildcards: results_path(
        pattern.format(basin_id=wildcards.basin_id, design=_design(wildcards))
    )


rule adapt_metrics_post:
    input:
        baseline_sfincs_map_nc = results_path("{basin_id}/runs/{scenario}/sfincs/sfincs_map.nc"),
        baseline_flood_map_tif = results_path("{basin_id}/runs/{scenario}/visuals/max_flood_depth.tif"),
        attribution_mask_tif = results_path("{basin_id}/runs/{scenario}/attribution_mask.tif"),
        # Design scenario: crests/capacities (src.adaptation_scaling), the cells
        # retreat/urban_raising pick, and the water_retention storage volume.
        design_sfincs_inp      = _design_path("{basin_id}/runs/{design}/sfincs/sfincs.inp"),
        design_sfincs_map_nc   = _design_path("{basin_id}/runs/{design}/sfincs/sfincs_map.nc"),
        design_flood_map_tif   = _design_path("{basin_id}/runs/{design}/visuals/max_flood_depth.tif"),
        baseline_excess_volume = _design_path("{basin_id}/runs/{design}/baseline_excess_volume.json"),
        landuse        = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_channels.tif"),
        land_bed_level = results_path("{basin_id}/sfincs_skeleton/land_bed_level.nc"),
        delta_polygon  = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_delta_polygon.gpkg"),
        **map_figure_inputs(),
        measure_data   = lambda wildcards: strategy_measure_input_paths(wildcards.strategy, wildcards.basin_id),
        # For run-time-derived strategy params, as in rule adapt_apply_pre.
        baseline_sfincs_inp = results_path("{basin_id}/runs/{scenario}/sfincs/sfincs.inp"),
        skeleton_weir       = results_path("{basin_id}/sfincs_skeleton/sfincs.weir"),
        # Mean river discharge (mean_discharge, feasibility class): its folder's sfincs.dis.
        spinup_rst          = spinup_input,
    output:
        flood_map_tif = results_path("{basin_id}/runs/{scenario}/adaptation/post/{strategy}/max_flood_depth.tif"),
        metrics_csv   = results_path("{basin_id}/runs/{scenario}/adaptation/post/{strategy}/flood_metrics.csv"),
        plot_inundation_ratio    = figure_path("62_adapt_inundation_ratio__{scenario}__post_{strategy}.png"),
        plot_max_depth           = figure_path("40_run_max_flood_depth__{scenario}__post_{strategy}.png"),
    params:
        strategy_def         = basin_strategy_def,
        measures_def         = MEASURES_DEFS,
        adaptation_root      = lambda wildcards: adaptation_data_root(),
        baseline_sfincs_root = lambda wildcards: results_path(f"{wildcards.basin_id}/runs/{wildcards.scenario}/sfincs"),
        design_scenario      = _design,
        design_sfincs_root   = lambda wildcards: results_path(
            f"{wildcards.basin_id}/runs/{_design(wildcards)}/sfincs"),
        hmin                 = config["metrics"]["hmin"],
        urban_code           = config["metrics"]["urban_landuse_code"],
        run_label            = lambda wildcards: run_label(wildcards.scenario, "post", wildcards.strategy),
    threads: rule_threads("adapt_metrics_post")
    log: "logs/{basin_id}/runs/{scenario}/adaptation/post/{strategy}/17c_adapt_post.log"
    script: "../scripts/17c_adapt_post.py"
