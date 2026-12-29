# Running the pipeline

All commands run from the repository root inside `<env>` (see
[install.md](install.md)), with `config/site.yml` in place. Outputs go to
`<results_dir>/{basin_id}/`, for example:

```
/data/gcfm/results/2433835/
```

## Targets

Without a target Snakemake runs `all`.

| target | rules | runs | needs |
|---|---|---|---|
| `preprocess` | 01-11 | domain, river network, protection levels, model grid, land use, terrain, forcing, land surface, water surface, river depth and crest calibration | input data under `<raw_data_root>`, SFINCS (rule 11 reads its build revision and runs it only with `crest_source: round1` or `verify_crests: true`) |
| `build` | 12-16, 20 | SFINCS skeleton, spin-up, per-scenario forcing, event runs, flood metrics, run report | `preprocess` outputs, SFINCS |
| `all` | 01-16, 20 | `preprocess` and `build` | as above |
| `adapt` | 12c, 17a-18 | adaptation lines, adaptation strategies and their comparison | `build` outputs, adaptation geometries, `target_strategies` |

```bash
snakemake preprocess --cores 4 --config target_basins="[2433835]" target_scenarios="['compound_100_0SLR']"
snakemake build      --cores 4 --config target_basins="[2433835]" target_scenarios="['compound_100_0SLR']"
```

Preview any run with `-n` (dry run). For basin `2433835` and scenario
`compound_100_0SLR`, on an empty `<results_dir>`, `preprocess` has 15 jobs, `build` 24 and
`all` 24. Threads per rule are set under `resources.threads` in
`config/config.yml`. Rule 11, the spin-up and rule 17b take the whole
`--cores` budget: the event runs of a basin or strategy wait for them. Event runs (`run_event`,
`adapt_run_event_pre`) take 4 threads each, so several run side by side; give
`--cores` in multiples of 4 (`--cores 12` runs a basin's three scenarios
together).

### SFINCS threads and run time

SFINCS stops scaling at about 6 threads: the extra threads mostly speed up the
momentum step, and continuity and structures do not scale. Measured on basin
1248635 (640k active cells, 498k at 50 m, mean time step 1.67 s), 3 h simulated
from rule 11's round-1 restart, on a laptop CPU with 2 performance and 10
efficiency cores (14 threads):

| threads | simulation (s) | momentum (s) | continuity (s) | structures (s) |
|---|---|---|---|---|
| 2 | 86.8 | 69.8 | 13.3 | 3.3 |
| 4 | 64.3 | 49.7 | 10.7 | 3.4 |
| 6 | 56.2 | 41.4 | 10.4 | 3.7 |
| 8 | 54.2 | 38.3 | 10.7 | 4.6 |
| 14 | 52.2 | 34.0 | 12.1 | 5.1 |

Reading the input adds 16-18 s per run whatever the thread count; 10 and 12
threads match 8 (54.2 and 53.6 s). Concurrent runs slow each other down
(shared memory bandwidth is the likely limit):

| runs x threads | simulation per run (s) | three scenarios (s) |
|---|---|---|
| 1 x 8, one after another | 54.2 | 163 |
| 2 x 6, then 1 x 8 | 85.7 | 140 |
| 3 x 4, together | 134.4 | 135 |

Three scenarios side by side at 4 threads finish about 17 % sooner than one
after another at 8. On this basin's 20-day event (about 5.2 h at 8 threads)
that is about 13 h instead of 15.6 h. A single run on the whole budget is
still slightly faster (52.2 s at 14 threads), which is why the runs every
event waits for take `all`.

Subgrid tables (rules 11 and 17b) are built block by block. On one thread one
production table for 1248635 takes 432-489 s with the pipeline's patches:

| step | time (s) |
|---|---|
| merge and reproject the elevation and roughness sources per block | 231 |
| gap filling (GDAL IDW 88 s, distance transform 24 s) | 119 |
| u/v-point tables (`process_block_uv_points`, numba) | 104 |
| cell tables and the rest | 35 |

`patch_quadtree_subgrid(pixel_max_m, n_workers)` runs the blocks of each level
pass on the rule's threads, with an identical table (1248635: all 11 variables
bit-identical at 1, 4, 8 and 14 workers and to rule 11's serial table).
rasterio holds the GIL through the GDAL IDW fill, so during a threaded pass
`fill_nodata` sends that call to as many worker processes. Spawned workers
start with the main script hidden, so they do not re-run a Snakemake
`script:`. Builds of the same table in one process, sources in the disk cache:

| workers | threads only (s) | threads + fill processes (s) |
|---|---|---|
| 8 | 412-488 | 228-260 |
| 4 | 478 | 324 |

One thread took 453 s, and 1,058 s in a run where the laptop's cores were
slower (CPU time 451 against 1,044 s). Read from a cold cache the one-thread
build took 1,137 s, so disk speed matters as much as workers. Memory grows
with the workers (about 6 GB at 14 on 1248635).

After the table, the regular `dep_subgrid.tif` (and in production
`manning_subgrid.tif`) is merged again from the sources in tiles of 2048 px
(1248635: 50 tiles, about 4.6 min on one thread). The tiles run on the same
threads and fill processes and are written in order, so the file is identical.
2433835, 6 tiles, against the production files on disk: 37-40 s per file on one
thread, 14-16 s on 4.

Rules that read large raw inputs (resource `raw_io` in their rule file) claim
one unit of the `raw_io` resource. The workflow profile `workflow/profiles/default/config.yaml` limits it
to 1, so these reads do not compete for one disk; on a parallel file system
raise it, for example `--resources raw_io=4`.

Useful Snakemake flags: `--forceall` (rerun every job of the target),
`--forcerun <rule>` (rerun a rule and everything downstream), `--until <rule>`,
`--unlock` (after a killed run). The workflow profile sets `keep-going`: a failed
job stops only the jobs that depend on it, other basins go on, and Snakemake exits
non-zero at the end and names the failed jobs and their logs.

## `--config` keys

These keys are set on the command line only, never in `config/config.yml`. Values
are parsed as YAML.

| key | default | example | effect |
|---|---|---|---|
| `target_basins` | every `BasinID2` in the delta-polygon dataset | `target_basins="[2433835]"` | basins to run; an unknown id stops the run before the DAG is built |
| `target_scenarios` | `default_scenarios` (config.yml: `compound_100_0SLR` and its counterparts) | `target_scenarios="['compound_100_0SLR','coast_100_03SLR']"` | scenarios from `config/scenarios.yml`; an unknown name stops the run |
| `target_strategies` | `[]` (no adaptation runs) | `target_strategies="['advance_1','retreat']"` | strategy names or families from `config/adaptation_strategies.yml`; a family selects all its scales |
| `target_method` | `['pre','post']` | `target_method="['post']"` | adaptation methods to run |

A top-level `config/config.yml` key can be overridden the same way; a boolean must be
written `True` or `False` (`analysis=True`), as `false` arrives as a string.

## Scenarios

`config/scenarios.yml` defines named scenarios; the name is the `{scenario}`
wildcard. Without `target_scenarios`, `default_scenarios` (`config/config.yml`) runs:
the present-day 100-year compound event `compound_100_0SLR` and its attribution
counterparts `river_100_0SLR` and `coast_100_0SLR`.

| key | required | values |
|---|---|---|
| `surge_rp_yr` | yes | COAST-RP return period (1, 2, 5, 10, 25, 50, 100, 250, 500, 1000), `Tide` (average tide, needs `boundary_forcings.surge.hydrograph.enabled`), or null (no surge forcing) |
| `river_rp_yr` | yes | return period in [2, 1000] years, `Mean` (mean discharge), or null (no discharge) |
| `slr_m` | yes | global-mean sea-level rise (m), scaled per station by its AR6 fingerprint; 0 = none |
| `event` | adaptation runs only | `coastal`, `river` or `compound`: picks the per-event parameter values of a strategy; every scenario in `config/scenarios.yml` sets it |

The forcing mode follows from the two return periods: both set (including `Tide`
or `Mean`) is `compound`, one set is `coastal_only` or `river_only`, both null is
an error. Return periods and `slr_m` are applied when the
scenario is built (rule 14), so adding or changing a scenario reruns only that
scenario's build, event run and metrics, never preprocessing; a new `slr_m`
also adds its spin-up.

## Spin-up

`sfincs.spinup.enabled` (default `true`) runs one spin-up (rule 13a) per basin
and `slr_m` of the requested scenarios, at constant mean discharge and calm sea
plus that `slr_m`, in 48 h chunks until the river network has settled (at most
14 days); every event run starts from the restart of its `slr_m` at the
spin-up's end. It needs `boundary_forcings.surge.hydrograph.enabled`. With
`enabled: false`, rules 13a and 13b are skipped and each event run starts at
`tref` from the skeleton's initial water level (sea cells at the calm-sea level,
land dry). The `adapt` target requires `enabled: true`: its rules read the
spin-up restart and the spin-up map.

## Adaptation runs

`adapt` needs, for every selected basin and scenario:

- `sfincs.spinup.enabled: true` (with `target_strategies` set and the spin-up
  off, the workflow stops at DAG construction) and the `build` outputs,
  including the spin-up restart and spin-up map;
- for strategies whose measures have `locations:`, the geometry files under
  `<adaptation_data_root>` listed in [data.md](data.md#adaptation-geometries),
  drawn per basin: `{basin_id}` in a path is the basin id (for example `advance`
  on basin 2433835 needs `2433835/offshore_island.geojson`), and a
  missing file stops the workflow at DAG construction;
  `accommodate` and `retreat` need none;
- nothing extra for `locations: auto/<name>` (`grey_protect_open`,
  `protect_closed`): rule `build_adaptation_lines` (12c) derives these lines from
  the basin's skeleton into `<adaptation_data_root>/{basin_id}/auto/`, apart from the
  hand-drawn files (`<results_dir>/{basin_id}/adaptation_lines/` when
  `adaptation_data_root` is not set), and reruns with the skeleton. Review `figures/60_adapt_lines.png`. The rule fails if
  a mouth closure does not seal its river; `--keep-incomplete` keeps the figure
  for inspection;
- an `event` key on each scenario;
- a SFINCS calibration round as the attribution mask's reference flood:
  `crest_source: round1` or `verify_crests: true`;
- for the attribution mask (rule 17a, used by `post` and by water-retention
  measures): a river counterpart with the same `river_rp_yr` and
  `surge_rp_yr: Tide`, and a coastal counterpart with the same `surge_rp_yr`
  and `river_rp_yr: Mean`, both with the same `slr_m`. A scenario that already
  has that form is its own counterpart.

```bash
snakemake adapt --cores 4 --config target_basins="[2433835]" target_scenarios="['compound_100_03SLR']" target_strategies="['advance_1']"
```

`advance_1`, the smallest adaptation case, reads
`<adaptation_data_root>/2433835/offshore_island.geojson`, and
`compound_100_03SLR` has the counterparts `river_100_03SLR` and
`coast_100_03SLR`. On an empty `<results_dir>` the dry run (`-n`) of this
command lists 34 jobs, including `preprocess` and the `build` of all three
scenarios.

| method | rule | what it does |
|---|---|---|
| `pre` | 17b | edits a copy of the skeleton (weirs, drainage structures, subgrid) and reruns SFINCS for the scenario |
| `post` | 17c | applies the measures to the baseline `max_flood_depth.tif` without SFINCS (cheap, approximate) |

With both methods, rule 18 writes `runs/metrics_comparison.csv` from every
`flood_metrics.csv` under the basin's `runs/`. Methods and strategies:
[methods.md](methods.md#adaptation).

## Reruns

Snakemake reruns a job when an input is newer than its outputs, or when the
rule's code, parameters or input set changed since the last run. Parameters are
scoped so that a scenario change reruns only scenario-level rules. To ignore
code edits (for example a comment change in a script):

```bash
snakemake build --cores 4 --rerun-triggers mtime params input --config target_basins="[2433835]"
```

`snakemake --cleanup-metadata <file>` forgets the provenance of one output
without touching the file.

When a job fails, Snakemake deletes all its declared outputs, including SFINCS
results the solver already finished writing (for example `sfincs_map.nc` or the
restart file). The failed rule must be rerun; upstream outputs are kept.

## Outputs

The output layout under `<results_dir>/{basin_id}/` is listed in the
[README](../README.md#what-it-produces). The depth and crest calibration keeps
its disposable model and per-round state in
`preprocessing_inputs/depth_crest_calibration/`.

### Run report

`build` and `all` end with a report per basin, printed to the terminal when the
run finishes (also when everything was up to date) and kept in
`<results_dir>/{basin_id}/run_report/` (`run_report.txt`, `run_report.csv`).
One line per check, worst first: FAIL beyond its limit, NEAR within
`run_report.near_fraction` of it, PASS, or INFO (no limit). The checks:

| stage | check | limit (config) |
|---|---|---|
| calibration | bifurcation split: worst \|SFINCS - routed share\| per bifurcation, round 1 (both calibration rows only with `crest_source: round1`) | none (INFO) |
| calibration | round 1 steady: largest rise of a centreline cell still to come at the run end, extrapolated from the last three window means | `steady_check.tol_m` |
| spin-up | level swing, steady (level change), length | `alpha_reversal_max_m`, `steady_check.tol_m`, `spinup.max_days` |
| event | level swing on the river network, per scenario | `alpha_reversal_max_m` |
| forcing | discharge kinks and water-level jumps of each run | `sfincs.forcing_checks` |
| boundary | upstream distance: forcing point beyond the sea's influence, per forcing point; GVF at SWL_ext, GVF at each target's storm tide, and the SFINCS event of each target with the river at Mean (`analysis/upstream_boundary.py`) | `testing.upstream_boundary_check` |
| metrics | flood extent per scenario; compound volume >= its river and coastal counterparts; more SLR >= less SLR | none |

Below the checks, every distinct warning in the basin's logs
(`<results_dir>/{basin_id}/logs/`), with library
noise matching `run_report.log_ignore` left out. Rules that must stop on a
failed check (unstable or unsettled runs) still stop on their own; the
report never fails.

### Figures

Every figure of a basin is in `<results_dir>/{basin_id}/figures/`, named
`NN_stage_quantity[__run].ext`; the number orders the folder as the pipeline
runs, and the run label is the same in file names and titles:

| run | label |
|---|---|
| calibration round 1 (`crest_source: round1`), round 2 (`verify_crests: true`) | `calib_r1`, `calib_r2` |
| spin-up | `spinup_slr{slr_m}` |
| event run | `{scenario}` |
| adaptation run | `{scenario}__pre_{strategy}`, `{scenario}__post_{strategy}` |

| prefix | figures |
|---|---|
| `11`-`15` | SFINCS build: elevation, mask, roughness, zsini, coastal weir |
| `20` | boundary forcing per run: water level (top), river discharge (bottom) |
| `30` | DEM, river bed and dike crest along each seed-to-mouth path |
| `40` | maximum flood depth per run |
| `50` | flood progression animation per scenario |
| `52` | water level at the observation points per run |
| `60`-`63` | adaptation: lines, attribution mask, inundation ratio, flood progression |

`analysis: true` (config) also draws the diagnostic figures into
`figures/analysis/`, prefixed with the rule number (datum corrections,
forcing diagnostics, river network, calibration maps and water levels, spin-up
and inundation-ratio checks). Plot-only rules draw them (rule 19:
`analysis_preprocess`, `analysis_calibration`, `analysis_run_event`; rule 13b
for the spin-up) from finished outputs and the small diagnostic files the
production rules always write to `preprocessing_inputs/diagnostics/`, so
switching `analysis` on or off never reruns a production rule. The
`analysis/` scripts write there too, as `90_<script>_*`, and outputs spanning
several basins go to `<results_dir>/figures/analysis/`.

## Rule graphs

`plot_dag.py` renders the rule graph and job DAG of each target with Graphviz
`dot` to `figs/dag/`:

```bash
python plot_dag.py --targets preprocess build
python plot_dag.py --targets adapt --format png --no-dag --config target_basins="[2433835]" target_strategies="['advance_1']"
```

The rule graph (`<target>_rulegraph.<fmt>`, with a `.txt` caption) groups the
rules into pipeline stages by their rule-file number (`plot_dag.STAGES`), labels
each with that number, outlines the rules that run SFINCS twice, and leaves out
the target rule and every arrow a longer path already implies, so an arrow means
"directly after". `--columns 2` puts model set-up, simulation, flood metrics
and adaptation in a second column next to the first three stages, with
right-angled arrows (for slides). The job DAG (`<target>_dag.<fmt>`) is
Snakemake's own, one node per job.

Options: `--targets` (default `preprocess build`), `--out-dir` (default
`figs/dag`), `--format` (`svg`, `png` or `pdf`), `--no-dag` (rule graph only),
`--columns` (`1` or `2`, default `1`), `--config` (passed to `snakemake --config`); `python plot_dag.py --help` lists
them. Without `--config` the graphs cover the defaults: every basin in the
delta-polygon dataset and the `default_scenarios`. The rule graph does not
depend on the basin count; the job DAG grows with it, so give one basin for a
quick look:

```bash
python plot_dag.py --targets preprocess --config target_basins="[2433835]"
```

## Analysis scripts

`analysis/` holds stand-alone figures and checks that read finished results.
Most take the basin id as an argument (`python analysis/<script>.py --help`),
for example `python analysis/plot_river_network.py 2433835`. They read `config/site.yml` through
`analysis/_common.py` (`site_path`) and save their outputs to
`<results_dir>/{basin_id}/figures/analysis/` as `90_<script>_*`, or to
`<results_dir>/figures/analysis/` when they span several basins
(`analysis_path`); Snakemake does not track them.
