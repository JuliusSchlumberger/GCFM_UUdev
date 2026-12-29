"""Write a basin's end-of-run report: every check against its limit, and the log warnings.

Run by rule run_report; reads only files earlier rules wrote. Never fails on a
check: the checks that must stop the pipeline stop their own rules.
"""

from pathlib import Path

import pandas as pd
from src.log import setup_logging
from src.run_report import (
    bifurcation_rows,
    calibration_steady_rows,
    check_table,
    event_rows,
    flood_rows,
    forcing_rows,
    format_report,
    gvf_pass_rows,
    log_warnings,
    spinup_rows,
    upstream_rows,
)
from src.sfincs_run import check_forcing_smoothness

log = setup_logging(snakemake.log[0])
inp, out, params = snakemake.input, snakemake.output, snakemake.params
basin_id = snakemake.wildcards.basin_id
near = float(params.report["near_fraction"])
calib_root = Path(params.calib_root)
runs_root = Path(params.runs_root)
swing_max_m = float(params.swing_max_m)

rows = gvf_pass_rows(calib_root / "round1" / "gvf_passes.csv")
# crest_source gvf without verify_crests runs no SFINCS round 1: no split, no steady test.
if params.round1_run:
    rows += bifurcation_rows(calib_root / "round1" / "bifurcation_split.csv")
    rows += calibration_steady_rows(calib_root / "round1" / "steady_check.csv", near)
for tag, path in zip(params.slr_tags, inp.spinup_stability):
    rows += spinup_rows(
        Path(path), tag, swing_max_m, float(params.steady_tol_m),
        float(params.spinup_max_days), near,
    )
    rows += forcing_rows(
        check_forcing_smoothness(Path(path).parent, params.forcing_checks),
        f"spin-up slr {tag}",
    )
for scenario, path in zip(params.scenarios, inp.event_stability):
    rows += event_rows(Path(path), scenario, swing_max_m, near)
    rows += forcing_rows(
        check_forcing_smoothness(runs_root / scenario / "sfincs", params.forcing_checks),
        scenario,
    )

# Counterpart runs outside the targets are read when they exist on disk.
metrics = {}
for name in sorted(set(params.scenarios) | {s for p in params.counterparts.values() for s in p}):
    path = runs_root / name / "metrics" / "flood_metrics.csv"
    if path.exists():
        metrics[name] = pd.read_csv(path).iloc[0]
rows += flood_rows(
    metrics,
    list(params.scenarios),
    {k: tuple(v) for k, v in params.counterparts.items()},
    params.scenario_defs,
)
rows += upstream_rows(
    pd.read_csv(inp.upstream_boundary, dtype={"reach_id": str, "scenario": str}),
    float(params.margin_km),
    near,
)

table = check_table(rows)
logs_root = Path(params.logs_root)
warnings = log_warnings(params.log_files, params.report["log_ignore"], logs_root)
table.to_csv(out.report_csv, index=False, float_format="%.4g")
text = format_report(basin_id, table, warnings)
Path(out.report_txt).write_text(text + "\n", encoding="utf-8")
log.info(text)
