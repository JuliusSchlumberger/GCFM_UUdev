# Rule: write a scenario's forcing (sfincs.bzs/.bnd/.dis/.src) and sfincs.inp on
# top of the basin skeleton. Depends on the skeleton's sfincs.inp so geometry
# changes rerun it; changing a scenario's RP reruns neither the skeleton nor
# run_spinup.

rule build_sfincs:
    input:
        skeleton_inp      = results_path("{basin_id}/sfincs_skeleton/sfincs.inp"),
        river_exit_rating = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_exit_rating.csv"),
        # The regular frame of the mesh, and the sea for the discharge source cells.
        sfincs_grid          = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_sfincs_grid.json"),
        landuse_on_grid      = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_on_grid.tif"),
        river_network     = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_depth_estimated.gpkg"),
        event_timing    = results_path("{basin_id}/runs/{scenario}/event_timing.csv"),
        surge_forcing     = results_path("{basin_id}/preprocessing_inputs/forcing/surge_forcing.nc"),
        river_forcing     = results_path("{basin_id}/preprocessing_inputs/forcing/river_forcing.nc"),
        # River protection RP: its discharge starts a big river event's window.
        protection_levels = results_path("{basin_id}/preprocessing_inputs/domain/protection_levels.json"),
        # Only when spin-up is enabled: the restart of the spin-up with the
        # scenario's slr_m, and its stability.csv (the restart time, spinup_hr).
        rstart = lambda wildcards: (
            spinup_path(wildcards.basin_id, wildcards.scenario, RST_FNAME)
            if config["sfincs"]["spinup"]["enabled"] else []
        ),
        spinup_stability = spinup_stability_input,
    output:
        sfincs_inp = results_path("{basin_id}/runs/{scenario}/sfincs/sfincs.inp"),
        plot_forcing = figure_path("20_forcing_timeseries__{scenario}.png"),
    params:
        **build_sfincs_params(),
        run_label        = lambda wildcards: run_label(wildcards.scenario),
        skeleton_root      = lambda wildcards: results_path(f"{wildcards.basin_id}/sfincs_skeleton"),
        sfincs_root        = lambda wildcards: results_path(f"{wildcards.basin_id}/runs/{wildcards.scenario}/sfincs"),
        spin_up_root       = lambda wildcards: os.path.dirname(spinup_path(wildcards.basin_id, wildcards.scenario, RST_FNAME)),
    threads: rule_threads("build_sfincs")
    log:
        results_path("{basin_id}/logs/runs/{scenario}/14_build_sfincs.log")
    script:
        "../scripts/14_build_sfincs.py"
