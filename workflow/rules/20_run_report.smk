# Rules: the end-of-run report of each basin (targets build and all). Rule
# upstream_boundary_check runs analysis/upstream_boundary.py's verdicts; rule
# run_report collects them with the checks rules 11-16 wrote and the warnings
# in the basin's logs; the Snakefile's onsuccess prints the reports.

import glob as _glob
import itertools as _it


def _numeric_surge(name):
    rp = SCENARIO_DEFS[name].get("surge_rp_yr")
    return isinstance(rp, (int, float)) and not isinstance(rp, bool)


# GVF event levels: every target scenario with a numeric surge RP. SFINCS event
# reach: only those with the river at mean discharge, so the rise over the
# spin-up (also at mean discharge) is the sea's alone.
_REPORT_GVF = [s for s in SCENARIOS if _numeric_surge(s)]
_REPORT_SFINCS = [
    s for s in _REPORT_GVF
    if str(SCENARIO_DEFS[s].get("river_rp_yr")).strip().lower() == "mean"
]
_RDM = config["river_processing"]["river_depth_modelling"]


def _report_counterparts():
    out = {}
    for s in SCENARIOS:
        if scenario_params(s)["mode"] != "compound":
            continue
        try:
            out[s] = list(attribution_counterparts(s))
        except ValueError:
            continue
    return out


def _report_logs(wildcards):
    """Return the basin's existing log files of the current rules, for the target scenarios."""
    values = {"basin_id": [wildcards.basin_id], "scenario": SCENARIOS, "slr": SPINUP_SLR_TAGS}
    files = set()
    for r in workflow.rules:
        for pattern in r.log:
            pattern = str(pattern)
            if (not pattern.startswith(results_path("{basin_id}/logs/")) or "{strategy}" in pattern
                    or r.name in ("upstream_boundary_check", "run_report")):
                continue
            fields = sorted(set(_re.findall(r"{(\w+)}", pattern)))
            known = [f for f in fields if f in values]
            for combo in _it.product(*(values[f] for f in known)):
                filled = pattern
                for f, v in zip(known, combo):
                    filled = filled.replace("{" + f + "}", str(v))
                files.update(_glob.glob(_re.sub(r"{\w+}", "*", filled)))
    return sorted(files)


rule upstream_boundary_check:
    input:
        clean_river_network = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_clean.gpkg"),
        river_forcing       = results_path("{basin_id}/preprocessing_inputs/forcing/river_forcing.nc"),
        surge_forcing       = results_path("{basin_id}/preprocessing_inputs/forcing/surge_forcing.nc"),
        elevation_merged    = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_elevation_merged.tif"),
        landuse_channels    = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_landuse_channels.tif"),
        water_surface       = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_water_surface.gpkg"),
        sfincs_grid         = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_sfincs_grid.json"),
        event_maps          = expand(results_path("{{basin_id}}/runs/{scenario}/sfincs/sfincs_map.nc"), scenario=_REPORT_SFINCS),
        spinup_maps         = lambda wildcards: [spinup_path(wildcards.basin_id, s, "sfincs_map.nc") for s in _REPORT_SFINCS],
    output:
        results_path("{basin_id}/run_report/upstream_boundary.csv"),
    params:
        gvf    = " ".join(_REPORT_GVF),
        sfincs = " ".join(_REPORT_SFINCS),
    log:
        results_path("{basin_id}/logs/20_upstream_boundary_check.log")
    shell:
        "python analysis/upstream_boundary.py {wildcards.basin_id} --report-csv {output} "
        "--gvf-scenarios {params.gvf} --sfincs-scenarios {params.sfincs} > {log} 2>&1"


rule run_report:
    input:
        depth_network = results_path("{basin_id}/preprocessing_inputs/domain/{basin_id}_river_network_depth_estimated.gpkg"),
        spinup_stability = (
            expand(results_path("{{basin_id}}/spin_up/slr_{slr}/stability.csv"), slr=SPINUP_SLR_TAGS)
            if config["sfincs"]["spinup"]["enabled"] else []
        ),
        event_stability = expand(results_path("{{basin_id}}/runs/{scenario}/sfincs/stability.csv"), scenario=SCENARIOS),
        metrics = expand(results_path("{{basin_id}}/runs/{scenario}/metrics/flood_metrics.csv"), scenario=SCENARIOS),
        upstream_boundary = results_path("{basin_id}/run_report/upstream_boundary.csv"),
    output:
        report_txt = results_path("{basin_id}/run_report/run_report.txt"),
        report_csv = results_path("{basin_id}/run_report/run_report.csv"),
    params:
        calib_root       = lambda wildcards: results_path(f"{wildcards.basin_id}/preprocessing_inputs/depth_crest_calibration"),
        round1_run       = 1 in CALIB_ROUNDS,
        logs_root        = lambda wildcards: results_path(f"{wildcards.basin_id}/logs"),
        runs_root        = lambda wildcards: results_path(f"{wildcards.basin_id}/runs"),
        scenarios        = SCENARIOS,
        slr_tags         = SPINUP_SLR_TAGS if config["sfincs"]["spinup"]["enabled"] else [],
        scenario_defs    = {s: SCENARIO_DEFS[s] for s in SCENARIOS},
        counterparts     = _report_counterparts(),
        swing_max_m      = config["sfincs"]["alpha_reversal_max_m"],
        steady_tol_m     = _RDM["steady_check"]["tol_m"],
        spinup_max_days  = config["sfincs"]["spinup"]["max_days"],
        forcing_checks   = config["sfincs"]["forcing_checks"],
        margin_km        = config["testing"]["upstream_boundary_check"]["margin_km"],
        report           = config["run_report"],
        log_files        = _report_logs,
    log:
        results_path("{basin_id}/logs/20_run_report.log")
    script:
        "../scripts/20_run_report.py"
