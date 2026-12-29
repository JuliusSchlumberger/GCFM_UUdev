# Install

Four things are needed: the conda environment, the input data
([data.md](data.md)), a SFINCS executable and the site settings.

## Conda environment

`environment.yml` lists the direct dependencies with major.minor pins
(conda-forge, Python 3.11, Snakemake 9.21, HydroMT 1.4). It creates the
environment `<env>`, named in its `name:` line, for example:

```
gcfm
```

```bash
conda env create -f environment.yml
conda activate gcfm
```

Creating the environment takes about 12 minutes (conda solve, then the pip
phase). Update an existing environment with
`conda env update -f environment.yml --prune`. `mamba` works in place of
`conda`.

To create the environment at a path `<prefix>` instead of by name, use `-p`:

```bash
conda env create -p /opt/envs/gcfm -f environment.yml
```

When `conda` is not on `PATH`, call it by its full path (for example
`~/miniforge3/bin/conda` or `%USERPROFILE%\miniforge3\Scripts\conda.exe`), and
prefix pipeline commands with `conda run -n gcfm` or `conda run -p <prefix>`:

```bash
conda run -p /opt/envs/gcfm snakemake -n preprocess --cores 1
```

| file | use |
|---|---|
| `environment.yml` | portable environment, any OS |
| `environment.win-64.lock.yml` | full `conda env export` of the reference Windows environment (exact builds); reproduces it on Windows only |

```bash
conda env create -f environment.win-64.lock.yml
```

`tools/sync_environment.py` regenerates the lock file from the live
environment; the `sync-environment-lock` pre-commit hook runs it when the lock
file is staged (see [CONTRIBUTING.md](../CONTRIBUTING.md#environment-management-conda)).

### hydromt-sfincs

`hydromt-sfincs` is pinned to `2.0.0` and installed by pip from the `pip:`
section of both files; no source clone is needed. The same section installs
`pyshtools` (geoid synthesis), `cdsapi` (download tools) and `line-profiler`.
hydromt-sfincs imports IPython when loaded without declaring it, so both files
also list `ipython`.

`workflow/src/hydromt_sfincs_patch.py` changes that release at run time:
`SfincsSubgridTable.write_netcdf` writes the subgrid table uncompressed, and the
patched writer zlib-compresses it (lossless). The scripts that write a SFINCS
model (rules 11, 12a and 17b) call `patch_subgrid_write()` first. The patch
applies only to `2.0.0`; any other installed version logs a warning and runs
unpatched.

## SFINCS executable

The pipeline calls a SFINCS binary; it is not part of the conda environment or
this repository and is licensed and obtained separately.

| | |
|---|---|
| needed by | rules that run the solver: `modelled_depth_estimation` (11, only with `crest_source: round1` or `verify_crests: true`), `run_spinup` (13), `run_event` (15), `adapt_run_event_pre` (17b) |
| not needed by | every other rule, including `build_sfincs`, which only writes input files |
| version | SFINCS v2.5.0 ("Hautacam" release), multithreaded build; the restart files follow the `sfincs.YYYYMMDD.HHMMSS.rst` naming |
| reruns | the solver rules take the binary's build revision (its `$Rev:` strings) as a param: a binary of another release reruns them, the same binary at another path does not |
| source | Deltares SFINCS releases, https://github.com/Deltares/SFINCS/releases |
| licence | see the SFINCS repository |
| threads | each solver rule sets `OMP_NUM_THREADS` to its threads (`resources.threads`): rule 11 and the spin-up take the whole `--cores` budget, event runs 4 each |

Point `sfincs_exe` in the site settings at the binary. Every run, dry runs
included, needs it: the solver rules read its build revision while the DAG is
built.

## Site settings

Four machine-specific paths live in `config/site.yml` (gitignored). Create it
from the template and fill in the keys:

```bash
cp config/site.example.yml config/site.yml
```

| key | environment variable | points to | needed by |
|---|---|---|---|
| `results_dir` | `GCFM_RESULTS_DIR` | `<results_dir>`, where outputs are written | every run |
| `raw_data_root` | `GCFM_RAW_DATA_ROOT` | `<raw_data_root>`, root of every `file_path` in `config/data_catalogue.yml` | every run |
| `sfincs_exe` | `GCFM_SFINCS_EXE` | `<sfincs_exe>`, the SFINCS binary | every run, dry runs included |
| `adaptation_data_root` | `GCFM_ADAPTATION_DATA_ROOT` | `<adaptation_data_root>`, root of the per-basin measure files in `config/adaptation_strategies.yml` | the `adapt` target |

For example:

```yaml
results_dir: /data/gcfm/results
raw_data_root: /data/gcfm/raw_data
sfincs_exe: /opt/sfincs/bin/sfincs
adaptation_data_root: /data/gcfm/adaptation_inputs
```

Quote Windows paths with single quotes or use forward slashes. All code reads
the keys through `src.io.site_setting`; `analysis/` scripts use
`_common.site_path`. There is no fallback: a missing key stops the run with a
message naming the key and its variable.

An environment variable, when set and non-empty, overrides its key:

```bash
export GCFM_RAW_DATA_ROOT=/data/gcfm/raw_data
```

```powershell
$env:GCFM_RAW_DATA_ROOT = "D:\gcfm\raw_data"
```

Because the `GCFM_*` variables win over the file, check for leftovers from an
earlier setup before the first run, and unset any you do not intend:

```bash
env | grep GCFM_
unset GCFM_RESULTS_DIR GCFM_RAW_DATA_ROOT GCFM_SFINCS_EXE GCFM_ADAPTATION_DATA_ROOT
```

```powershell
Get-ChildItem env:GCFM_*
Remove-Item env:GCFM_RESULTS_DIR                                           # this session
[Environment]::SetEnvironmentVariable("GCFM_RESULTS_DIR", $null, "User")   # for good
```

## Updating an existing install

An environment or binary from an earlier setup keeps running the old versions
without warning. When the pins in `environment.yml` or the SFINCS release above
change, bring each machine up to date:

1. Compare the installed versions with the pins:

   ```bash
   conda list -n gcfm "^hydromt"
   ```

   The reference is `hydromt` 1.4.1 and `hydromt-sfincs` 2.0.0.

2. If they differ, rebuild the environment next to the old one, check it, then
   swap it in. This keeps the old environment until the new one passes:

   ```bash
   conda env create -n gcfm_new -f environment.win-64.lock.yml   # Windows; elsewhere environment.yml
   conda run -n gcfm_new pytest -q
   conda env remove -n gcfm
   conda rename -n gcfm_new gcfm
   ```

3. Point `sfincs_exe` in `config/site.yml` at the SFINCS release named above.
   Then check that no `GCFM_SFINCS_EXE` variable still names an older binary,
   since it overrides the file (see [Site settings](#site-settings)):

   ```powershell
   [Environment]::GetEnvironmentVariable("GCFM_SFINCS_EXE", "User")
   [Environment]::SetEnvironmentVariable("GCFM_SFINCS_EXE", $null, "User")   # remove it
   ```

   Open shells and editors keep the old value until they are restarted.

4. Run the checks under [Verifying the install](#verifying-the-install).

A new SFINCS binary reruns the solver rules by itself (see the `reruns` row
above). A new hydromt-sfincs version needs a manual check of
`workflow/src/hydromt_sfincs_patch.py`, which patches release `2.0.0` only.

## Verifying the install

From the repository root, inside `<env>`:

```bash
pytest -q                            # synthetic unit and smoke tests, no data needed
python tests/check_code_health.py    # syntax and src-import check
pre-commit run --all-files           # ruff, pyright, pydocstyle, lock-file sync
snakemake -n preprocess --cores 1 --config target_basins="[2433835]" target_scenarios="['compound_100_0SLR']"
```

`pytest -q` runs in a few minutes. `pre-commit` needs a git
clone and the one-time `pre-commit install` under [Pre-commit](#pre-commit).
The tests and the health check need no input data. Quick-look figure titles carry the git
commit hash; outside a git clone (for example an unpacked ZIP) they show `nogit`
and the tests still pass. The dry run needs the site
settings and the delta polygons under `<raw_data_root>`; for basin `2433835`
(Ebro) and scenario `compound_100_0SLR` it lists 15 jobs for `preprocess` on an empty
`<results_dir>` (24 for `build`). Tests that need real data carry the
`needs_data` marker and are excluded by default.

## Pre-commit

Contributors install the git hooks once per clone (ruff, pyright, pydocstyle,
lock-file sync):

```bash
pre-commit install
```

Details: [CONTRIBUTING.md](../CONTRIBUTING.md#setting-up-pre-commit-one-time-after-cloning).
