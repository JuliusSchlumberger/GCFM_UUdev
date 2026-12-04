"""Compare dike representations on finished basins: all or coastal dikes, each with and without check valves, or none.

The pipeline's dike is a line of SFINCS weirs. Water that overtops it flows
back only over the crest, so water below the crest stays on the land side.
A SFINCS check valve (drainage type 3) on each weir face, from the land cell
to the water cell, lets that water drain back whenever the land level is above
the river level, while inflow still follows the weir. This script reruns each
event scenario with check valves on all dikes, with the coastal dike only
(with and without check valves on it) and without any dike, against the
production run (all dikes, weirs only), and reports flood extent, volume,
duration and drainage.

`run`: builds and runs the variants in <runs_root>/<basin_id>/ (default
<results_dir>/../dike_drainage_runs): a spin-up each for the coastal-dike-only
(with and without valves) and no-dike models (48 h chunks until the pipeline's
steady test passes) and, per scenario, `check_valves_c<c>`,
`coastal_dike_only`, `coastal_dike_only_check_valves_c<c>` and `no_dikes` from
the production event's own inputs. Production results are not touched.
`summary`: flood metrics (pipeline definition), hourly flooded area and volume,
flood duration and river stage of every run, to
<results_dir>/<basin_id>/figures/analysis/dike_drainage/.
`figures`: the figures of all --basins and their captions, from their
summaries, to <results_dir>/figures/analysis/dike_drainage/.
`report`: methods and results of one basin's extended runs, to
<results_dir>/figures/analysis/dike_drainage/dike_drainage_report_<delta>.md
beside the figures.

Usage:
    python analysis/dike_drainage.py run 2433835 --threads 8
    python analysis/dike_drainage.py summary 2433835
    python analysis/dike_drainage.py figures --basins 2433835 3279946
    python analysis/dike_drainage.py report 2433835
"""

import json
import logging
import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import xarray as xr
from _basin_inputs import (
    DEFAULT_BASINS,
    add_land,
    basin_paths,
    git_hash,
    load_config,
)
from _common import (
    REPO_ROOT,
    add_basin_id_argument,
    analysis_dir,
    script_parser,
    site_path,
)

sys.path.insert(0, str(REPO_ROOT / "workflow"))
from src.figure_style import (  # noqa: E402
    FIGURE_WIDTH_MM,
    OKABE_ITO,
    add_scale_bar,
    figure_size,
    panel_letters,
    save_figure,
    style_context,
    write_caption,
)
from src.postprocessing import (  # noqa: E402
    compute_risk_metrics,
    load_sfincs_output,
    read_land_bed_level,
)
from src.sfincs_run import (  # noqa: E402
    observation_levels,
    parse_sfincs_inp,
    river_network_stability,
    river_network_steady,
    run_sfincs_subprocess,
)

log = logging.getLogger("dike_drainage")

SCENARIOS = ["river_100_0SLR", "compound_100_0SLR", "coast_100_0SLR"]
MAIN_COEF = (
    100.0  # m^2.5/s: an open 100 m face at about 0.5 m of water on land (Manning 0.04)
)
SENSITIVITY_COEFS = {20.0: ["river_100_0SLR"], 1000.0: SCENARIOS}
CHECK_VALVE_TYPE = (
    3  # SFINCS drainage type: Q = c sqrt(z_in - z_out), intake to outfall only
)
WEIRS, VALVES, NO_DIKES = "weirs", f"check_valves_c{MAIN_COEF:g}", "no_dikes"
COASTAL = "coastal_dike_only"
COASTAL_VALVES = f"coastal_dike_only_check_valves_c{MAIN_COEF:g}"
SPUN_UP_SEPARATELY = (COASTAL, COASTAL_VALVES, NO_DIKES)
CONFIG_STYLE = {
    WEIRS: ("All dikes", OKABE_ITO[6], "-", "o"),
    VALVES: ("All dikes + check valves", OKABE_ITO[5], "--", "s"),
    COASTAL: ("Coastal dike only", OKABE_ITO[7], "-.", "D"),
    COASTAL_VALVES: (
        "Coastal dike + check valves",
        OKABE_ITO[1],
        (0, (5, 1, 1, 1)),
        "v",
    ),
    NO_DIKES: ("No dikes", OKABE_ITO[0], ":", "^"),
}
COEF_STYLE = {20.0: (OKABE_ITO[2], "-."), 1000.0: (OKABE_ITO[3], ":")}


def valves_config(coef: float) -> str:
    return f"check_valves_c{coef:g}"


SCENARIO_LABEL = {
    "river_100_0SLR": "River 100-yr",
    "compound_100_0SLR": "Compound 100-yr",
    "coast_100_0SLR": "Coastal 100-yr",
}
RUN_TIMEOUT_S = 24 * 3600
EXTENDED = "extended"  # runs continued EXTEND_HR after the event, for the recession
EXTEND_HR = 168
CALM_SEA_RAMP_HR = 6.0
TIDE_SMOOTH_HR = (
    13  # running mean that removes the semi-diurnal tide from recession series
)


def runs_root(basin_id: str, path: str | None) -> Path:
    return (
        Path(path) if path else site_path("results_dir").parent / "dike_drainage_runs"
    ) / basin_id


def out_dir(basin_id: str) -> Path:
    d = analysis_dir(basin_id) / "dike_drainage"
    d.mkdir(parents=True, exist_ok=True)
    return d


def production_run(basin_id: str, scenario: str) -> Path:
    return site_path("results_dir") / basin_id / "runs" / scenario / "sfincs"


def production_spinup(basin_id: str) -> Path:
    return site_path("results_dir") / basin_id / "spin_up" / "slr_0"


# ── building the variants ──


def _read_inp(path: Path) -> list[tuple[str, str]]:
    rows = []
    for line in path.read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            rows.append((k.strip(), v.strip()))
    return rows


def _write_inp(path: Path, rows: list[tuple[str, str]]) -> None:
    path.write_text("".join(f"{k:<20} = {v}\n" for k, v in rows))


def copy_model(
    src: Path, dst: Path, restart: Path | None, drop: tuple[str, ...] = ()
) -> list[tuple[str, str]]:
    """Copy a SFINCS run's inputs into dst with every referenced file local; return its inp rows."""
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    rows = []
    for k, v in _read_inp(src / "sfincs.inp"):
        if k in drop:
            continue
        if k == "rstfile":
            if restart is None:
                continue
            shutil.copy2(restart, dst / restart.name)
            v = restart.name
        elif k.endswith("file") and v.lower() != "none":
            f = (src / v.replace("\\", "/")).resolve()
            shutil.copy2(f, dst / f.name)
            v = f.name
        rows.append((k, v))
    return rows


def _weir_polylines(weir_file: Path) -> list[tuple[list[str], list[list[float]]]]:
    """Return each polyline of a sfincs.weir file as (its text lines, its points)."""
    out = []
    lines = weir_file.read_text().split("\n")
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s and s[0].isalpha():
            nrow = int(lines[i + 1].split()[0])
            block = lines[i : i + 2 + nrow]
            out.append((block, [list(map(float, ln.split()[:2])) for ln in block[2:]]))
            i += 2 + nrow
        else:
            i += 1
    return out


def _polyline_faces(
    pts: list[list[float]], x0: float, y0: float, dx: float, shape: tuple[int, int]
) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    faces = []
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        if abs(xa - xb) < 1e-6:
            n0, m = int((min(ya, yb) - y0) // dx), round((xa - x0) / dx)
            pairs = [
                ((n0 + k, m - 1), (n0 + k, m)) for k in range(round(abs(yb - ya) / dx))
            ]
        else:
            n, m0 = round((ya - y0) / dx), int((min(xa, xb) - x0) // dx)
            pairs = [
                ((n - 1, m0 + k), (n, m0 + k)) for k in range(round(abs(xb - xa) / dx))
            ]
        faces += [
            p
            for p in pairs
            if all(0 <= c[0] < shape[0] and 0 <= c[1] < shape[1] for c in p)
        ]
    return faces


def weir_faces(
    weir_file: Path, x0: float, y0: float, dx: float, shape: tuple[int, int]
) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return the two cells (n, m) beside every 100 m weir segment of a sfincs.weir file."""
    return [
        f
        for _, pts in _weir_polylines(weir_file)
        for f in _polyline_faces(pts, x0, y0, dx, shape)
    ]


def coastal_weir(
    weir_file: Path,
    dst: Path,
    sea: np.ndarray,
    x0: float,
    y0: float,
    dx: float,
) -> dict:
    """Write the polylines of weir_file with a sea cell beside any of their faces to dst.

    sea: boolean (n, m) mask of open-sea cells on the model grid.
    """
    kept, dropped = [], 0
    for block, pts in _weir_polylines(weir_file):
        if any(
            sea[a] or sea[b] for a, b in _polyline_faces(pts, x0, y0, dx, sea.shape)
        ):
            kept.append("\n".join(block))
        else:
            dropped += 1
    dst.write_text("\n".join(kept) + "\n")
    return {"coastal_polylines": len(kept), "river_polylines_removed": dropped}


def write_coastal_weir(basin_id: str, dst: Path) -> dict:
    """Write dst/sfincs.weir with only the coastal faces of the production weir (sea cell on one side)."""
    inp = parse_sfincs_inp(production_spinup(basin_id) / "sfincs.inp")
    x0, y0, dx = float(inp["x0"]), float(inp["y0"]), float(inp["dx"])
    sea_tif = (
        basin_paths(basin_id)["prep"]
        / "domain"
        / f"{basin_id}_zsini_sea_cells_on_grid.tif"
    )
    with rasterio.open(sea_tif) as src:
        t = src.transform
        if (t.c, t.f, t.a, t.e) != (x0, y0, dx, dx):
            raise ValueError(f"{sea_tif} is not on the model grid: {t}")
        sea = src.read(1) == 1
    return coastal_weir(
        site_path("results_dir") / basin_id / "sfincs_skeleton" / "sfincs.weir",
        dst / "sfincs.weir",
        sea,
        x0,
        y0,
        dx,
    )


def write_valve_file(
    path: Path,
    faces: list[tuple[tuple[int, int], tuple[int, int]]],
    wet: np.ndarray,
    active: np.ndarray,
    x0: float,
    y0: float,
    dx: float,
    coef: float,
) -> dict:
    """Write one check valve per face from its dry to its wet cell; faces without that pair get none."""
    valves, skipped = [], 0
    for a, b in faces:
        if not (active[a] and active[b]) or wet[a] == wet[b]:
            skipped += 1
            continue
        land, water = (a, b) if wet[b] else (b, a)
        valves.append((land, water))

    def xy(c):
        return x0 + (c[1] + 0.5) * dx, y0 + (c[0] + 0.5) * dx

    with open(path, "w") as fh:
        for land, water in valves:
            (xl, yl), (xw, yw) = xy(land), xy(water)
            fh.write(
                f"{xl:.1f} {yl:.1f} {xw:.1f} {yw:.1f} {CHECK_VALVE_TYPE} {coef:g}\n"
            )
    return {"valves": len(valves), "faces": len(faces), "faces_without_valve": skipped}


def write_check_valves(
    basin_id: str, dst: Path, coef: float, weir_file: Path | None = None
) -> dict:
    """Write sfincs.drn: one check valve per face of weir_file, from its land cell to its water cell.

    weir_file defaults to the production weir (all dikes). The water side is
    the cell with water at the end of the production spin-up (river, sea); the
    land side the active cell without. Faces with water or no water on both
    sides get no valve.
    """
    sp = production_spinup(basin_id)
    inp = parse_sfincs_inp(sp / "sfincs.inp")
    x0, y0, dx = float(inp["x0"]), float(inp["y0"]), float(inp["dx"])
    with xr.open_dataset(sp / "sfincs_map.nc") as ds:
        wet = np.isfinite(ds["zs"].values[-1])
        active = np.isfinite(ds["zb"].values)
    faces = weir_faces(
        weir_file
        or site_path("results_dir") / basin_id / "sfincs_skeleton" / "sfincs.weir",
        x0,
        y0,
        dx,
        wet.shape,
    )
    return write_valve_file(dst / "sfincs.drn", faces, wet, active, x0, y0, dx, coef)


def _extend_forcing(path: Path, t_end_s: float) -> None:
    data = np.loadtxt(path, ndmin=2)
    if data[-1, 0] < t_end_s:
        data = np.vstack([data, np.r_[t_end_s, data[-1, 1:]]])
        np.savetxt(path, data, fmt="%.3f")


def _set_dikes(basin_id: str, src: Path, dst: Path, config: str, restart: Path | None):
    """Copy a run to dst with the dikes of config; return its inp rows and metadata."""
    rows = copy_model(
        src, dst, restart, drop=("weirfile",) if config == NO_DIKES else ()
    )
    meta = {}
    if config in (COASTAL, COASTAL_VALVES):
        meta = write_coastal_weir(basin_id, dst)
    if config == COASTAL_VALVES:
        meta |= write_check_valves(basin_id, dst, MAIN_COEF, dst / "sfincs.weir")
        meta |= {"coef": MAIN_COEF}
        rows.append(("drnfile", "sfincs.drn"))
    return rows, meta


def run_spinup(basin_id: str, root: Path, threads: int, config: str) -> dict:
    """Spin the model up with the dikes of config, as rule 13a does, until the river network is steady."""
    cfg = load_config()
    chunk_hr = float(cfg["sfincs"]["spinup"]["chunk_hr"])
    max_hr = 24.0 * float(cfg["sfincs"]["spinup"]["max_days"])
    steady_cfg = cfg["river_processing"]["river_depth_modelling"]["steady_check"]
    rivers = gpd.read_file(basin_paths(basin_id)["rivers_clean"])
    exe = site_path("sfincs_exe")
    dst = root / f"spin_up_{config}"
    rows, meta = _set_dikes(
        basin_id, production_spinup(basin_id), dst, config, restart=None
    )
    rows = [(k, v) for k, v in rows if k not in ("trstout", "dtrstout", "rstfile")]
    tref = pd.Timestamp(dict(rows)["tref"].replace(" ", "T"))
    tstart_s = (
        pd.Timestamp(dict(rows)["tstart"].replace(" ", "T")) - tref
    ).total_seconds()
    total, chunk, steady = 0.0, 0, {}
    while True:
        chunk += 1
        chunk_dir = dst / f"chunk{chunk}"
        if chunk_dir.exists():
            shutil.rmtree(chunk_dir)
        chunk_dir.mkdir()
        for f in dst.iterdir():
            if f.is_file():
                shutil.copy2(f, chunk_dir / f.name)
        t_end = tstart_s + chunk_hr * 3600.0
        crow = [
            (
                k,
                _model_time(tref, tstart_s)
                if k == "tstart"
                else _model_time(tref, t_end)
                if k == "tstop"
                else v,
            )
            for k, v in rows
        ]
        crow += [("trstout", f"{t_end:g}"), ("dtrstout", "0")]
        if chunk > 1:
            prev = dst / f"chunk{chunk - 1}" / "sfincs.rst"
            shutil.copy2(prev, chunk_dir / "sfincs.prev.rst")
            crow = [(k, v) for k, v in crow if k not in ("inifile", "zsini")] + [
                ("rstfile", "sfincs.prev.rst")
            ]
        for k, v in crow:
            if k in ("disfile", "bzsfile"):
                _extend_forcing(chunk_dir / v, t_end)
        _write_inp(chunk_dir / "sfincs.inp", crow)
        run_sfincs_subprocess(
            exe,
            chunk_dir,
            RUN_TIMEOUT_S,
            log,
            label=f"{config} spin-up chunk {chunk}",
            n_threads=threads,
        )
        rst = sorted(chunk_dir.glob("sfincs.*.rst")) or sorted(
            chunk_dir.glob("sfincs.rst")
        )
        shutil.move(rst[-1], chunk_dir / "sfincs.rst")
        total += chunk_hr
        steady = river_network_steady(
            chunk_dir,
            rivers,
            float(steady_cfg["window_hr"]),
            float(steady_cfg["tol_m"]),
        )
        if steady["steady"] or total >= max_hr:
            break
        tstart_s = t_end
    shutil.copy2(chunk_dir / "sfincs.rst", root / f"spin_up_{config}.rst")
    stab = river_network_stability(
        chunk_dir, rivers, float(cfg["sfincs"]["alpha_reversal_max_m"])
    )
    info = {
        **meta,
        "spinup_hr": total,
        "chunks": chunk,
        **steady,
        "max_swing_m": stab["max_swing_m"],
        "unstable": stab["unstable"],
    }
    (dst / "spinup.json").write_text(json.dumps(info, indent=1))
    if not steady["steady"]:
        raise RuntimeError(f"{config} spin-up not steady after {total:g} h: {steady}")
    return info


def _model_time(tref: pd.Timestamp, seconds: float) -> str:
    return (tref + pd.Timedelta(seconds=seconds)).strftime("%Y%m%d %H%M%S")


def extend_event(dst: Path, rows: list[tuple[str, str]], basin_id: str) -> list:
    """Continue a copied event run by EXTEND_HR after its end; return the updated inp rows.

    Discharge falls from its last value to the spin-up's mean along the event's
    own rising limb mirrored (half-cosine over the time the main inflow took to
    rise from the mean to that value), then holds the mean. The sea level
    blends linearly to the spin-up's calm level over CALM_SEA_RAMP_HR.
    """
    r = dict(rows)
    tref = pd.Timestamp(r["tref"].replace(" ", "T"))
    t_end = (pd.Timestamp(r["tstop"].replace(" ", "T")) - tref).total_seconds()
    t_new = np.arange(t_end + 3600.0, t_end + EXTEND_HR * 3600.0 + 1.0, 3600.0)
    sp = production_spinup(basin_id)

    dis = np.loadtxt(dst / r["disfile"], ndmin=2)
    q_mean = np.loadtxt(sp / "sfincs.dis", ndmin=2)[-1, 1:]
    q_last = dis[-1, 1:]
    main = int(np.argmax(dis[:, 1:].max(axis=0) - q_mean))
    q = dis[:, 1 + main]
    rise_s = 0.0
    if q_last[main] > 1.01 * q_mean[main]:
        reach = int(np.argmax(q >= q_last[main]))
        below = np.flatnonzero(q[:reach] <= 1.01 * q_mean[main])
        rise_s = dis[reach, 0] - (dis[below[-1], 0] if below.size else dis[0, 0])
    tau = t_new - t_end
    f = np.where(tau < rise_s, 0.5 * (1 + np.cos(np.pi * tau / max(rise_s, 1.0))), 0.0)
    q_ext = q_mean + np.outer(f, q_last - q_mean)
    np.savetxt(
        dst / r["disfile"],
        np.vstack([dis, np.column_stack([t_new, q_ext])]),
        fmt="%.3f",
    )

    bzs = np.loadtxt(dst / r["bzsfile"], ndmin=2)
    z_calm = np.loadtxt(sp / "sfincs.bzs", ndmin=2)[-1, 1:]
    w = np.clip(tau / (CALM_SEA_RAMP_HR * 3600.0), 0.0, 1.0)[:, None]
    z_ext = (1 - w) * bzs[-1, 1:] + w * z_calm
    np.savetxt(
        dst / r["bzsfile"],
        np.vstack([bzs, np.column_stack([t_new, z_ext])]),
        fmt="%.3f",
    )
    stop = _model_time(tref, t_new[-1])
    return [(k, stop if k == "tstop" else v) for k, v in rows]


def run_variants(
    basin_id: str,
    root_arg: str | None,
    threads: int,
    scenarios: list[str],
    extended: bool = False,
) -> None:
    cfg = load_config()
    rivers = gpd.read_file(basin_paths(basin_id)["rivers_clean"])
    exe = site_path("sfincs_exe")
    root = runs_root(basin_id, root_arg)
    root.mkdir(parents=True, exist_ok=True)
    # Finished steps (spinup.json, variant.json) are kept, so a rerun resumes.
    for config in SPUN_UP_SEPARATELY:
        spin_json = root / f"spin_up_{config}" / "spinup.json"
        if spin_json.exists() and (root / f"spin_up_{config}.rst").exists():
            spin = json.loads(spin_json.read_text())
        else:
            spin = run_spinup(basin_id, root, threads, config)
        log.info(f"{config} spin-up: {spin}")
    if extended:
        jobs = [
            (s, c, MAIN_COEF if c == VALVES else None)
            for s in scenarios
            for c in CONFIG_STYLE
        ]
    else:
        jobs = [(s, VALVES, MAIN_COEF) for s in scenarios]
        jobs += [(s, c, None) for c in SPUN_UP_SEPARATELY for s in scenarios]
    jobs += [
        (s, valves_config(coef), coef)
        for coef, sc in SENSITIVITY_COEFS.items()
        for s in sc
        if s in scenarios
    ]
    for scenario, config, coef in jobs:
        prod = production_run(basin_id, scenario)
        dst = (root / EXTENDED if extended else root) / scenario / config
        if (dst / "variant.json").exists():
            log.info(f"{scenario} {config}: done, kept")
            continue
        restart = (
            root / f"spin_up_{config}.rst"
            if config in SPUN_UP_SEPARATELY
            else production_spinup(basin_id) / "sfincs.spinup.rst"
        )
        rows, meta = _set_dikes(basin_id, prod, dst, config, restart)
        meta |= {"scenario": scenario, "config": config, "restart": str(restart)}
        if coef is not None:
            meta |= write_check_valves(basin_id, dst, coef) | {"coef": coef}
            rows.append(("drnfile", "sfincs.drn"))
        if extended:
            rows = extend_event(dst, rows, basin_id)
            meta |= {"extended_hr": EXTEND_HR}
        _write_inp(dst / "sfincs.inp", rows)
        run_sfincs_subprocess(
            exe,
            dst,
            RUN_TIMEOUT_S,
            log,
            label=f"{scenario} {config}",
            n_threads=threads,
        )
        stab = river_network_stability(
            dst, rivers, float(cfg["sfincs"]["alpha_reversal_max_m"])
        )
        pd.DataFrame([stab]).to_csv(dst / "stability.csv", index=False)
        meta |= {"max_swing_m": stab["max_swing_m"], "unstable": stab["unstable"]}
        (dst / "variant.json").write_text(json.dumps(meta, indent=1))
        log.info(f"{scenario} {config}: {meta}")


# ── summary ──


def run_dirs(
    basin_id: str, root: Path, extended: bool = False
) -> list[tuple[str, str, Path]]:
    """List (scenario, config, run) with the no-dike run first in each scenario."""
    out = []
    for s in SCENARIOS:
        runs = [] if extended else [(s, WEIRS, production_run(basin_id, s))]
        for d in sorted((root / s).glob("*")) if (root / s).exists() else []:
            if (d / "sfincs_map.nc").exists():
                runs.append((s, d.name, d))
        out += sorted(runs, key=lambda r: r[1] != NO_DIKES)
    return out


def protected_land_mask(basin_id: str, da_dep: xr.DataArray) -> np.ndarray:
    """Return, on the flood-depth grid, the land pixels whose model cell is dry at the end of the diked spin-up."""
    sp = production_spinup(basin_id)
    inp = parse_sfincs_inp(sp / "sfincs.inp")
    x0, y0, dx, dy = (float(inp[k]) for k in ("x0", "y0", "dx", "dy"))
    with xr.open_dataset(sp / "sfincs_map.nc") as ds:
        dry_cell = ~np.isfinite(ds["zs"].values[-1]) & np.isfinite(ds["zb"].values)
    xs, ys = da_dep[da_dep.raster.x_dim].values, da_dep[da_dep.raster.y_dim].values
    m = np.floor((xs - x0) / dx).astype(int)
    n = np.floor((ys - y0) / dy).astype(int)
    ok_m = (m >= 0) & (m < dry_cell.shape[1])
    ok_n = (n >= 0) & (n < dry_cell.shape[0])
    mask = np.zeros(da_dep.shape, bool)
    sub = dry_cell[
        np.ix_(
            np.clip(n, 0, dry_cell.shape[0] - 1), np.clip(m, 0, dry_cell.shape[1] - 1)
        )
    ]
    mask[np.ix_(ok_n, ok_m)] = sub[np.ix_(ok_n, ok_m)]
    return mask & da_dep.notnull().values


PEAK_VS_END = {
    # metric: (peak column of metrics, end column of metrics or None, hourly series column or None)
    "flooded_land_km2": ("flooded_area_km2", "flooded_end_km2", "flooded_land_km2"),
    "volume_land_m3": (None, None, "volume_land_m3"),
    "flooded_protected_km2": (
        "flooded_protected_km2",
        "flooded_protected_end_km2",
        "flooded_protected_km2",
    ),
    "volume_protected_m3": (None, None, "volume_protected_m3"),
    "urban_exposed_km2": ("urban_exposed_km2", "urban_exposed_end_km2", None),
}


def peak_vs_end(m: pd.DataFrame, ts: pd.DataFrame) -> pd.DataFrame:
    """Return start, peak and end of each flood metric per run, and the end as a share of the peak.

    Areas peak as the maximum envelope (land flooded at any hour), volumes as
    the largest hourly volume. added_left_share = (end - start) / (peak -
    start): the part of what the event added that is still there at the end.
    """
    out = []
    for r in m.itertuples():
        d = ts[(ts["scenario"] == r.scenario) & (ts["config"] == r.config)]
        d = d.sort_values("hour")
        for metric, (peak_col, end_col, series_col) in PEAK_VS_END.items():
            s = d[series_col].to_numpy() if series_col else None
            peak = getattr(r, peak_col) if peak_col else float(s.max())
            end = getattr(r, end_col) if end_col else float(s[-1])
            start = float(s[0]) if s is not None else r.urban_exposed_start_km2
            out.append(
                {
                    "scenario": r.scenario,
                    "config": r.config,
                    "metric": metric,
                    "start": start,
                    "peak": peak,
                    "end": end,
                    "end_share": end / peak if peak > 0 else np.nan,
                    "added_left_share": (end - start) / (peak - start)
                    if peak > start
                    else np.nan,
                    "unstable": bool(r.unstable),
                }
            )
    return pd.DataFrame(out)


def depth_downscaler(
    template: xr.DataArray, da_dep: xr.DataArray, hmin: float
) -> Callable[[np.ndarray], np.ndarray]:
    """Return a function giving subgrid depth from one model-grid water level map.

    Same result as hydromt_sfincs.utils.downscale_floodmap with nearest
    reprojection (depth > hmin, else NaN), but the pixel-to-cell lookup is
    reprojected once instead of once per map.
    """
    cell = template.copy(
        data=np.arange(template.size, dtype="float64").reshape(template.shape)
    )
    cell.raster.set_nodata(np.nan)
    idx = cell.raster.reproject_like(da_dep, method="nearest").values
    inside = np.isfinite(idx)
    flat = idx[inside].astype(np.int64)
    dep = da_dep.values[inside]

    def depth(zs: np.ndarray) -> np.ndarray:
        h = np.full(da_dep.shape, np.nan, "float32")
        h[inside] = zs.ravel()[flat] - dep
        return np.where(h > hmin, h, np.nan)

    return depth


def comparable_land(
    no_dike_run: Path, da_dep: xr.DataArray, prot: np.ndarray, hmin: float
) -> np.ndarray | None:
    """Return the protected land that is dry in the first hour of the no-dike run.

    Land already wet then lies below the open water level without dikes, so it
    would hold water with or without the event; leaving it out compares the
    representations on land that every one of them starts dry.
    """
    from hydromt_sfincs.workflows import downscale_floodmap

    if not (no_dike_run / "sfincs_map.nc").exists():
        return None
    zsmax = load_sfincs_output(no_dike_run).output.data["zsmax"]
    h = downscale_floodmap(
        zsmax=zsmax.transpose("timemax", ...).isel(timemax=0), dep=da_dep, hmin=hmin
    ).values
    return prot & ~np.isfinite(h)


def summarise(
    basin_id: str, root_arg: str | None, recompute: bool = False, extended: bool = False
) -> None:
    cfg = load_config()
    hmin = float(cfg["metrics"]["hmin"])
    urban_code = int(cfg["metrics"]["urban_landuse_code"])
    p = basin_paths(basin_id)
    dom = p["prep"] / "domain"
    da_dep = read_land_bed_level(p["skeleton"] / "land_bed_level.nc")
    land = da_dep.notnull().values
    prot = protected_land_mask(basin_id, da_dep)
    px_m2 = abs(da_dep.raster.res[0] * da_dep.raster.res[1])
    obs = gpd.read_file(p["skeleton"] / f"{basin_id}_obs_points.gpkg")
    river_obs = obs[obs["kind"] == "river"].sort_values("dist_from_mouth_m")
    stations = {
        "inflow": int(obs.index[obs["kind"] == "inflow"][0]),
        "mid_river": int(river_obs.index[len(river_obs) // 2]),
        "mouth": int(obs.index[obs["kind"] == "mouth"][0]),
    }
    out = out_dir(basin_id) / EXTENDED if extended else out_dir(basin_id)
    out.mkdir(exist_ok=True)
    root = runs_root(basin_id, root_arg)
    root = root / EXTENDED if extended else root
    rows, series, stage = [], [], []
    comparable = {}
    # Runs already in the summary and not rerun since are kept as they are.
    old = {}
    metrics_csv = out / "dike_drainage_metrics.csv"
    if metrics_csv.exists() and not recompute:
        old = {
            k: pd.read_csv(out / f"dike_drainage_{k}.csv")
            for k in ("metrics", "timeseries", "stage")
        }
        summarised_at = metrics_csv.stat().st_mtime
    for scenario, config, run in run_dirs(basin_id, root, extended):
        if old:
            prev = {
                k: d[(d["scenario"] == scenario) & (d["config"] == config)]
                for k, d in old.items()
            }
            maps_kept = all(
                (out / "maps" / f"{scenario}__{config}__{n}.tif").exists()
                for n in ("max_depth", "duration_hr", "end_depth")
            )
            if (
                not prev["metrics"].empty
                and maps_kept
                and (run / "sfincs_map.nc").stat().st_mtime < summarised_at
            ):
                log.info(f"summary: {scenario} {config}: kept")
                rows += prev["metrics"].to_dict("records")
                series += prev["timeseries"].to_dict("records")
                stage += prev["stage"].to_dict("records")
                continue
        log.info(f"summary: {scenario} {config}")
        if scenario not in comparable:
            comparable[scenario] = comparable_land(
                root / scenario / NO_DIKES, da_dep, prot, hmin
            )
        ref = comparable[scenario]
        zsmax = load_sfincs_output(run).output.data["zsmax"]
        hourly = zsmax.transpose("timemax", ...)
        depth = depth_downscaler(hourly.isel(timemax=0), da_dep, hmin)
        zs_all = hourly.raster.mask_nodata().values
        t0 = pd.Timestamp(hourly["timemax"].values[0])
        duration = np.zeros(da_dep.shape, np.int16)
        peak = None
        for k in range(hourly.sizes["timemax"]):
            h = depth(zs_all[k])
            wet = np.isfinite(h)
            duration += wet
            peak = h if peak is None else np.fmax(peak, h)
            hz = np.nan_to_num(h)
            series.append(
                {
                    "scenario": scenario,
                    "config": config,
                    "hour": (pd.Timestamp(hourly["timemax"].values[k]) - t0)
                    / pd.Timedelta(hours=1)
                    + 1,
                    "flooded_land_km2": wet[land].sum() * px_m2 / 1e6,
                    "flooded_protected_km2": wet[prot].sum() * px_m2 / 1e6,
                    "volume_land_m3": hz[land].sum() * px_m2,
                    "volume_protected_m3": hz[prot].sum() * px_m2,
                    "flooded_comparable_km2": wet[ref].sum() * px_m2 / 1e6
                    if ref is not None
                    else np.nan,
                    "volume_comparable_m3": hz[ref].sum() * px_m2
                    if ref is not None
                    else np.nan,
                }
            )
            if k == 0:
                first = h
            last = h

        def risk(depth: np.ndarray) -> dict:
            return compute_risk_metrics(
                da_dep.copy(data=depth),
                da_dep,
                dom / f"{basin_id}_landuse_channels.tif",
                dom / f"{basin_id}_delta_polygon.gpkg",
                urban_code=urban_code,
            )

        metrics = risk(peak)
        urban_start = risk(first)["urban_exposed_km2"]
        urban_end = risk(last)["urban_exposed_km2"]
        stab = river_network_stability(
            run,
            gpd.read_file(p["rivers_clean"]),
            float(cfg["sfincs"]["alpha_reversal_max_m"]),
        )
        flooded = np.isfinite(peak)
        ts = pd.DataFrame(
            [r for r in series if r["scenario"] == scenario and r["config"] == config]
        )
        v = ts["volume_protected_m3"].to_numpy()
        kpk = int(np.argmax(v))
        after = np.where(v[kpk:] <= 0.5 * v[kpk])[0]
        rows.append(
            {
                "scenario": scenario,
                "config": config,
                **metrics,
                "flooded_protected_km2": flooded[prot].sum() * px_m2 / 1e6,
                "volume_protected_peak_m3": float(v.max()),
                "volume_protected_end_m3": float(v[-1]),
                "retained_share_end": float(v[-1] / v.max()) if v.max() > 0 else np.nan,
                "half_drain_hr": float(after[0]) if after.size else np.nan,
                "urban_exposed_start_km2": urban_start,
                "urban_exposed_end_km2": urban_end,
                "flooded_end_km2": np.isfinite(last)[land].sum() * px_m2 / 1e6,
                "flooded_protected_end_km2": np.isfinite(last)[prot].sum()
                * px_m2
                / 1e6,
                "mean_duration_hr": float(duration[flooded].mean())
                if flooded.any()
                else 0.0,
                "area_over_24h_km2": (duration >= 24)[land].sum() * px_m2 / 1e6,
                "area_over_72h_km2": (duration >= 72)[land].sum() * px_m2 / 1e6,
                "run_hr": float(ts["hour"].max()),
                "max_swing_m": float(stab["max_swing_m"]),
                "unstable": bool(stab["unstable"]),
                "alpha": float(parse_sfincs_inp(run / "sfincs.inp")["alpha"]),
            }
        )
        tif_dir = out / "maps"
        tif_dir.mkdir(exist_ok=True)
        for name, arr in (
            ("max_depth", peak),
            ("duration_hr", np.where(flooded, duration, np.nan)),
            ("end_depth", last),
        ):
            da_dep.copy(data=arr.astype(np.float32)).raster.to_raster(
                str(tif_dir / f"{scenario}__{config}__{name}.tif"), nodata=-9999.0
            )
        with xr.open_dataset(run / "sfincs_his.nc") as his:
            t = (his["time"].values - his["time"].values[0]) / np.timedelta64(1, "h")
            for name, idx in stations.items():
                for tt, z in zip(t, observation_levels(his).isel(stations=idx).values):
                    stage.append(
                        {
                            "scenario": scenario,
                            "config": config,
                            "station": name,
                            "hour": float(tt),
                            "zs_m": float(z),
                        }
                    )
    pd.DataFrame(rows).to_csv(out / "dike_drainage_metrics.csv", index=False)
    pd.DataFrame(series).to_csv(out / "dike_drainage_timeseries.csv", index=False)
    peak_vs_end(pd.DataFrame(rows), pd.DataFrame(series)).to_csv(
        out / "dike_drainage_peak_vs_end.csv", index=False
    )
    pd.DataFrame(stage).to_csv(out / "dike_drainage_stage.csv", index=False)
    if extended:
        log.info(f"Written to {out}")
        return
    prod = []
    for s in SCENARIOS:
        f = production_run(basin_id, s).parent / "metrics" / "flood_metrics.csv"
        a = pd.read_csv(f).iloc[0]
        b = pd.DataFrame(rows).query("scenario == @s and config == @WEIRS").iloc[0]
        prod.append(
            {
                "scenario": s,
                "flooded_area_km2_pipeline": a["flooded_area_km2"],
                "flooded_area_km2_here": b["flooded_area_km2"],
                "volume_m3_pipeline": a["volume_m3"],
                "volume_m3_here": b["volume_m3"],
            }
        )
    pd.DataFrame(prod).to_csv(out / "dike_drainage_parity.csv", index=False)
    log.info(f"Written to {out}")


# ── figures ──


def delta_name(basin_id: str) -> str:
    p = basin_paths(basin_id)["prep"] / "domain" / f"{basin_id}_delta_polygon.gpkg"
    return str(gpd.read_file(p)["delta_name"].iloc[0])


def _load(basin_id: str) -> dict[str, pd.DataFrame]:
    out = out_dir(basin_id) / EXTENDED
    return {
        k: pd.read_csv(out / f"dike_drainage_{k}.csv")
        for k in ("metrics", "timeseries", "stage")
    }


def _row(m: pd.DataFrame, s: str, c: str):
    d = m.query("scenario == @s and config == @c")
    return None if d.empty else d.iloc[0]


def _usable(m: pd.DataFrame, s: str, c: str) -> bool:
    row = m.query("scenario == @s and config == @c")
    return not row.empty and not row["unstable"].any()


def _caption_message(path: Path) -> str:
    """Return the main-message sentence of an existing caption, kept across reruns."""
    txt = path.with_suffix(".txt")
    return txt.read_text(encoding="utf-8").split("\n")[0] if txt.exists() else ""


def figures(basin_ids: list[str]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import rioxarray as rxr

    out = analysis_dir(None) / "dike_drainage"
    out.mkdir(parents=True, exist_ok=True)
    data = {b: _load(b) for b in basin_ids}
    names = {b: delta_name(b) for b in basin_ids}
    configs = list(CONFIG_STYLE)
    tag = git_hash()
    deltas = ", ".join(f"{names[b]} (basin {b})" for b in basin_ids)
    styles = (
        "Vermillion solid: all dikes as weirs (production run); blue dashed: all dikes plus a SFINCS check valve "
        f"from the land to the water cell of every weir face (c = {MAIN_COEF:g} m^2.5/s); purple dash-dot: coastal "
        "dike only (riverbank weirs removed); orange dash-dot-dot: coastal dike only with check valves on its faces; "
        "black dotted: no dikes. The last three each from their own spin-up."
    )
    nb = len(basin_ids)

    with style_context():
        # Figure 1: maps of the river scenario, one figure per delta; rows variables, columns representations.
        s = "river_100_0SLR"
        variables = [
            ("max_depth", "Max. depth", "Max. depth (m)", "Blues", 0, 4),
            ("duration_hr", "Duration", "Flood duration (h)", "viridis", 0, None),
            ("end_depth", "Depth at end", "Depth at end (m)", "Blues", 0, 4),
        ]
        for b in basin_ids:
            maps = out_dir(b) / EXTENDED / "maps"
            cfgs = [c for c in configs if (maps / f"{s}__{c}__max_depth.tif").exists()]
            rasters = {
                (c, var): rxr.open_rasterio(
                    maps / f"{s}__{c}__{var}.tif", masked=True
                ).squeeze()
                for c in cfgs
                for var, *_ in variables
            }
            dur_max = float(
                np.nanpercentile(
                    np.concatenate(
                        [rasters[c, "duration_hr"].values.ravel() for c in cfgs]
                    ),
                    99,
                )
            )
            left, bottom, right, top = rasters[cfgs[0], "max_depth"].rio.bounds()
            # Layout in mm: panels as wide as the figure allows, gaps only for letters and headers.
            ml, mr, mt, mb, gx, gy, cbw = 7.0, 17.0, 14.0, 2.0, 1.5, 4.5, 2.5
            pw = (FIGURE_WIDTH_MM - ml - mr - (len(cfgs) - 1) * gx) / len(cfgs)
            ph = pw * (top - bottom) / (right - left)
            height = mt + len(variables) * ph + (len(variables) - 1) * gy + mb
            fig = plt.figure(figsize=figure_size(height))
            axes = np.empty((len(variables), len(cfgs)), dtype=object)
            for i, (var, row_lab, cb_lab, cmap, vmin, vmax) in enumerate(variables):
                y = height - mt - (i + 1) * ph - i * gy
                for j, c in enumerate(cfgs):
                    ax = fig.add_axes(
                        (
                            (ml + j * (pw + gx)) / FIGURE_WIDTH_MM,
                            y / height,
                            pw / FIGURE_WIDTH_MM,
                            ph / height,
                        )
                    )
                    axes[i, j] = ax
                    da = rasters[c, var]
                    add_land(ax, b)
                    im = ax.imshow(
                        da.values,
                        extent=(left, right, bottom, top),
                        origin="upper" if da.y.values[0] > da.y.values[-1] else "lower",
                        cmap=cmap,
                        vmin=vmin,
                        vmax=vmax if vmax else dur_max,
                        interpolation="nearest",
                        rasterized=True,
                    )
                    ax.set_xlim(left, right)
                    ax.set_ylim(bottom, top)
                    ax.set_xticks([])
                    ax.set_yticks([])
                    for sp in ax.spines.values():
                        sp.set_visible(True)
                    if i == 0:
                        ax.set_title(
                            CONFIG_STYLE[c][0].replace(" + ", "\n+ "),
                            fontsize=8,
                            pad=13,  # above the panel letter
                        )
                    if j == 0:
                        ax.set_ylabel(row_lab, fontsize=8)
                cax = fig.add_axes(
                    (
                        (FIGURE_WIDTH_MM - mr + 1.5) / FIGURE_WIDTH_MM,
                        y / height,
                        cbw / FIGURE_WIDTH_MM,
                        ph / height,
                    )
                )
                fig.colorbar(im, cax=cax, extend="max").set_label(cb_lab)
            add_scale_bar(axes[0, 0])
            panel_letters(axes.ravel())
            path = out / f"fig1_river_maps_{names[b].lower().replace(' ', '_')}.png"
            save_figure(fig, path)
            plt.close(fig)
            write_caption(
                path,
                (
                    f"{_caption_message(path)}\n"
                    f"Columns: {', '.join(CONFIG_STYLE[c][0].lower() for c in cfgs)}. Rows: maximum flood "
                    "depth, flood duration (hours with depth > 0.05 m, from hourly maximum levels downscaled to the "
                    f"subgrid bed) over the whole run and depth at its end, {EXTEND_HR} h after the event end "
                    "(discharge back to the mean), for the 100-year river event of the "
                    f"{names[b]} (basin {b}). Light grey: land; open sea and dry land not coloured. Model grid CRS. "
                    f"git {tag}."
                ),
            )

        # Figure S1: valve coefficient sensitivity and river stage, one row per delta.
        s = "river_100_0SLR"
        legend_mm = 14.0
        height = 60 * nb + legend_mm
        fig, axes = plt.subplots(nb, 3, figsize=figure_size(height), squeeze=False)
        left_out = []
        for i, b in enumerate(basin_ids):
            ts, st, m = (data[b][k] for k in ("timeseries", "stage", "metrics"))
            for c, lab, colr, ls in [
                (WEIRS, *CONFIG_STYLE[WEIRS][:3]),
                (VALVES, *CONFIG_STYLE[VALVES][:3]),
                *[
                    (
                        valves_config(k),
                        f"{CONFIG_STYLE[VALVES][0]}, c = {k:g}",
                        *COEF_STYLE[k],
                    )
                    for k in sorted(SENSITIVITY_COEFS)
                ],
            ]:
                if not _usable(m, s, c):
                    left_out.append(f"{names[b]} {c.replace('_', ' ')}")
                    continue
                d = ts.query("scenario == @s and config == @c")
                axes[i, 0].plot(
                    d["hour"],
                    d["volume_protected_m3"] / 1e6,
                    color=colr,
                    ls=ls,
                    label=lab,
                )
            axes[i, 0].set_ylabel(f"{names[b]}\nwater on protected\nland (Mm$^3$)")
            for ax, station in zip(axes[i, 1:], ["inflow", "mouth"]):
                for c in configs:
                    if not _usable(m, s, c):
                        continue
                    d = st.query(
                        "scenario == @s and config == @c and station == @station"
                    )
                    name, colr, ls, _ = CONFIG_STYLE[c]
                    ax.plot(d["hour"], d["zs_m"], color=colr, ls=ls, label=name)
                ax.set_ylabel(
                    f"Water level at the {'inflow' if station == 'inflow' else 'river mouth'} (m)"
                )
            if i == nb - 1:
                for ax in axes[i]:
                    ax.set_xlabel("Time since event start (h)")
        legend = {}
        for ax in axes[0]:
            for h, lab in zip(*ax.get_legend_handles_labels()):
                legend.setdefault(lab, h)
        fig.legend(
            legend.values(),
            legend.keys(),
            loc="lower center",
            ncol=3,
            frameon=False,
            fontsize=7,
        )
        panel_letters(axes.ravel())
        fig.tight_layout(rect=(0, legend_mm / height, 1, 1))
        path = out / "figS1_coefficient_and_stage.png"
        save_figure(fig, path)
        plt.close(fig)
        write_caption(
            path,
            (
                f"{_caption_message(path)}\n"
                f"100-year river event continued {EXTEND_HR} h after the event end, one row per delta. Left: water "
                "on the protected land with weirs only and with "
                f"check valves of c = {', '.join(f'{k:g}' for k in sorted([MAIN_COEF, *SENSITIVITY_COEFS]))} "
                "m^2.5/s. Middle and right: water level at the upstream inflow and at the river mouth. "
                f"{styles} "
                + (f"Left out as unstable: {'; '.join(left_out)}. " if left_out else "")
                + f"{deltas}; git {tag}."
            ),
        )
    log.info(f"Figures written to {out}")


# ── report ──


def report(basin_id: str, root_arg: str | None) -> None:
    out = out_dir(basin_id) / EXTENDED
    m = pd.read_csv(out / "dike_drainage_metrics.csv")
    ts = pd.read_csv(out / "dike_drainage_timeseries.csv")
    rel = pd.read_csv(out / "dike_drainage_peak_vs_end.csv")
    parity = pd.read_csv(out_dir(basin_id) / "dike_drainage_parity.csv")
    root = runs_root(basin_id, root_arg)
    fpk = {s: forcing_peak_hour(root / EXTENDED / s / NO_DIKES) for s in SCENARIOS}
    rec = recession_table(ts, fpk).set_index(["scenario", "config", "variable"])
    rec_order = [
        NO_DIKES,
        VALVES,
        WEIRS,
        COASTAL_VALVES,
        COASTAL,
        *[valves_config(k) for k in sorted(SENSITIVITY_COEFS)],
    ]
    stable = {(r.scenario, r.config) for r in m.itertuples() if not r.unstable}
    # Protected land relative to the event start: without dikes it is partly under the calm sea before the event.
    start, added_left = {}, {}
    for (s, c), d in ts.groupby(["scenario", "config"]):
        v = d.sort_values("hour")["volume_protected_m3"].to_numpy()
        start[(s, c)] = d.sort_values("hour")["flooded_protected_km2"].iloc[0]
        added_left[(s, c)] = (
            (v[-1] - v[0]) / (v.max() - v[0]) if v.max() > v[0] else np.nan
        )
    spin = json.loads((root / "spin_up_no_dikes" / "spinup.json").read_text())
    meta = json.loads((root / SCENARIOS[0] / VALVES / "variant.json").read_text())
    coastal = json.loads((root / f"spin_up_{COASTAL}" / "spinup.json").read_text())
    cv_json = root / f"spin_up_{COASTAL_VALVES}" / "spinup.json"
    coastal_v = json.loads(cv_json.read_text()) if cv_json.exists() else {}
    cfg = load_config()

    def val(s, c, col):
        return m.query("scenario == @s and config == @c")[col].iloc[0]

    lines = [
        "# Draining overtopped water behind dikes: check valves against weirs only, coastal dike only and no dikes "
        f"({delta_name(basin_id)}, basin {basin_id})",
        "",
        f"Generated by `python analysis/dike_drainage.py report {basin_id}` (git {git_hash()}) from the summaries of "
        f"the extended runs in `{out}`. Figures and captions (`fig1`, `fig2`, `figS1`) are in this folder.",
        "",
        "## Methods",
        "",
        "**Model.** SFINCS v2.3.0 (subgrid, local inertia without advection, alpha "
        f"{val(SCENARIOS[0], WEIRS, 'alpha'):g}) as built by the pipeline: 100 m grid, 10 m subgrid, burned river bed, "
        "pocket cells beside the dike capped at their crest. Dikes run along both river banks and the coast as a "
        "continuous line of SFINCS weirs on the grid edges between land and water, with crests calibrated to the "
        "walled water level at the protection discharge and storm tide (Cd 0.6).",
        "",
        "**Dike representations.**",
        "",
        "1. *Weirs only* (production run). Flow over a weir face follows the broad-crested weir formula in both "
        "directions, so overtopped water above the crest can flow back, but water below the crest stays on the land "
        "side.",
        "2. *Weirs + check valves.* As 1, plus a SFINCS check valve (drainage structure type 3) on every weir face "
        "from the land cell to the water cell: Q = c sqrt(z_land - z_water) when the land level is higher, zero "
        "otherwise. SFINCS relaxes the valve discharge over `structure_relax` (10 s) and limits it to the water the "
        "land cell holds. Inflow still follows the weir; outflow can pass below the crest, as if the dike were not "
        f"there. c = {MAIN_COEF:g} m^2.5/s per 100 m face, about the discharge of an open face at 0.5 m of water on land "
        "with Manning n 0.04; "
        + "; ".join(
            f"c = {k:g} on the {', '.join(SCENARIO_LABEL[s].split()[0].lower() for s in sc)} event(s)"
            for k, sc in sorted(SENSITIVITY_COEFS.items())
        )
        + " as sensitivity runs. The water side of a face is the cell with "
        f"water at the end of the diked spin-up: {meta['valves']:,} of {meta['faces']:,} weir faces get a valve; "
        f"{meta['faces_without_valve']:,} have water or no water on both sides.",
        "3. *Coastal dike only.* The riverbank weirs removed, the coastal weirs kept: a weir face stays if an "
        "open-sea cell (the pipeline's calm-sea mask, zsini_sea_cells_on_grid) lies on one side "
        f"({coastal['coastal_polylines']:,} faces kept, {coastal['river_polylines_removed']:,} riverbank faces "
        f"removed). Spun up separately ({coastal['spinup_hr']:g} h in {coastal['chunks']} chunk(s)).",
        "4. *Coastal dike + check valves.* As 3, with the valves of 2 on the kept faces "
        + (
            f"({coastal_v['valves']:,} valves on {coastal_v['faces']:,} faces). Spun up separately with the valves "
            f"({coastal_v['spinup_hr']:g} h in {coastal_v['chunks']} chunk(s))."
            if coastal_v
            else "(not run)."
        ),
        "5. *No dikes.* The weir file removed; spun up separately without dikes "
        f"({spin['spinup_hr']:g} h in {spin['chunks']} chunk(s)).",
        "",
        "Separate spin-ups run at mean discharge and calm sea until the river levels change by less than "
        f"{cfg['river_processing']['river_depth_modelling']['steady_check']['tol_m']} m over "
        f"{cfg['river_processing']['river_depth_modelling']['steady_check']['window_hr']} h, as rule 13a does.",
        "",
        "**Events.** The three 100-year scenarios of the pipeline at present sea level (river, compound, coastal), "
        "each with its own forcing, restarting from the spin-up of its dike representation and continued "
        f"{EXTEND_HR} h beyond the pipeline's event end: discharge returns to the mean along the mirrored rising "
        f"limb, the sea level to the calm level over {CALM_SEA_RAMP_HR:g} h. A run is stable if no river-network "
        f"cell's hourly level step is undone by more than {cfg['sfincs']['alpha_reversal_max_m']} m (the pipeline's "
        "check); unstable runs are left out.",
        "",
        "**Metrics.** Flood maps follow the pipeline: hourly maximum water levels downscaled to the subgrid bed, "
        f"depth > {cfg['metrics']['hmin']} m on the land domain (all but open sea, so including river channels). "
        "*Protected land* is the subset whose model cell is dry at the end of the diked spin-up. *Comparable land* "
        "is the protected land that is dry in the first hour of the scenario's no-dike run; the rest lies below the "
        "open water level without dikes and would hold water in any case. Flood duration counts the hours a pixel "
        "is flooded. The weirs-only metrics of the event runs recomputed here match the pipeline's "
        "flood_metrics.csv (`dike_drainage_parity.csv`).",
        "",
        "**Recession.** Hourly flooded area and water volume, smoothed with a "
        f"{TIDE_SMOOTH_HR} h centred running mean against the tide, as the share of what the event added that is "
        "still there, (x − start) / (peak − start), with the start the first hour and the peak the run's own "
        "maximum. Times count from the forcing peak (river and compound: peak discharge; coastal: peak sea level), "
        "the same moment for every representation: hours until 75, 50 and 25 % is left after the run's own peak, "
        "and the share left 48, 96 and 168 h after the forcing peak (`dike_drainage_recession.csv`).",
        "",
        "## Results",
        "",
        "### Key results",
        "",
    ]

    def pct(x):
        return f"{100 * x:.0f} %" if np.isfinite(x) else "–"

    def hrs(x):
        return f"{x:.0f} h" if np.isfinite(x) else "not reached"

    for s in SCENARIOS:
        runs = [c for c in rec_order[:5] if (s, c) in stable]
        r = {c: rec.loc[(s, c, "volume_comparable_m3")] for c in runs}
        lines.append(
            f"- **{SCENARIO_LABEL[s]}, comparable land** (forcing peak at hour {fpk[s]:g}). Half the added water "
            "volume is gone "
            + ", ".join(
                f"{hrs(r[c].t50_hr)} after the forcing peak with {CONFIG_STYLE[c][0].lower()}"
                for c in runs
            )
            + f"; {EXTEND_HR} h after the forcing peak, "
            + ", ".join(f"{pct(r[c].left_168h)}" for c in runs)
            + " is left (same order). Added volume at the peak: "
            + ", ".join(f"{(r[c].peak - r[c].start) / 1e6:.2f}" for c in runs)
            + " Mm³."
        )
    lines.append(
        "- **All protected land.** Water left 168 h after the forcing peak, as a share of the added volume: "
        + "; ".join(
            f"{SCENARIO_LABEL[s]} "
            + ", ".join(
                f"{CONFIG_STYLE[c][0].lower()} {pct(rec.loc[(s, c, 'volume_protected_m3')].left_168h)}"
                for c in rec_order[:5]
                if (s, c) in stable
            )
            for s in SCENARIOS
        )
        + ". With all dikes the water left lies largely on land that is wet without dikes from the start."
    )
    for k, sc in sorted(SENSITIVITY_COEFS.items()):
        for s in sc:
            c = valves_config(k)
            if (s, c) not in stable:
                continue
            end = {
                cc: ts[(ts["scenario"] == s) & (ts["config"] == cc)]
                .sort_values("hour")
                .iloc[-1]
                for cc in (c, VALVES, WEIRS)
            }
            lines.append(
                f"- **Valve coefficient, {SCENARIO_LABEL[s]}.** Water left at the end of the run with c = {k:g}, "
                f"c = {MAIN_COEF:g} and weirs only: "
                + ", ".join(
                    f"{end[cc].volume_comparable_m3 / 1e6:.2f}"
                    for cc in (c, VALVES, WEIRS)
                )
                + " Mm³ on comparable land, "
                + ", ".join(
                    f"{end[cc].volume_protected_m3 / 1e6:.1f}"
                    for cc in (c, VALVES, WEIRS)
                )
                + " Mm³ on all protected land."
            )
    lines += ["", "### Every run at the peak and at the end", ""]
    for s in SCENARIOS:
        w, v, k, n = (
            m[(m["scenario"] == s) & (m["config"] == c)].iloc[0]
            for c in (WEIRS, VALVES, COASTAL, NO_DIKES)
        )
        lines.append(
            f"- **{SCENARIO_LABEL[s]}.** Check valves change the peak flooded area from {w.flooded_area_km2:.1f} to "
            f"{v.flooded_area_km2:.1f} km² and the area still flooded at the end of the run from {w.flooded_end_km2:.1f} to "
            f"{v.flooded_end_km2:.1f} km² ({100 * (v.flooded_end_km2 / w.flooded_end_km2 - 1):+.0f} %). Of the water the "
            f"event put on the protected land, {100 * added_left[(s, WEIRS)]:.0f} % is left at the end with weirs only and "
            f"{100 * added_left[(s, VALVES)]:.0f} % with check valves. Mean flood duration: {w.mean_duration_hr:.0f} h and "
            f"{v.mean_duration_hr:.0f} h. Without dikes {n.flooded_area_km2:.1f} km² floods at the peak "
            f"({n.flooded_area_km2 / w.flooded_area_km2:.1f} times weirs only), of which {start[(s, NO_DIKES)]:.0f} km² of "
            "protected land is already under the calm sea and tide at the event start. With the coastal dike only, "
            f"{k.flooded_area_km2:.1f} km² floods at the peak and {k.flooded_end_km2:.1f} km² at the end "
            f"({start[(s, COASTAL)]:.0f} km² of protected land flooded at the event start; "
            f"{100 * added_left[(s, COASTAL)]:.0f} % of the added water left at the end)."
            + (
                f" With check valves on the coastal dike: {kv.flooded_area_km2:.1f} km² at the peak, "
                f"{kv.flooded_end_km2:.1f} km² at the end ({100 * added_left[(s, COASTAL_VALVES)]:.0f} % left)."
                if (kv := _row(m, s, COASTAL_VALVES)) is not None and not kv.unstable
                else ""
            )
        )
    unstable = m[m["unstable"]]
    if not unstable.empty:
        lines.append(
            "- **Unstable runs, not used:** "
            + "; ".join(
                f"{SCENARIO_LABEL[r.scenario]}, {r.config.replace('_', ' ')} "
                f"(largest hourly level swing on the river network {r.max_swing_m:.1f} m)"
                for r in unstable.itertuples()
            )
            + "."
        )
    lines += [
        "",
        "### All runs",
        "",
        "| scenario | representation | peak flooded area (km²) | flooded at end (km²) | protected land flooded at start (km²) | protected land: peak water (Mm³) | added water left at end | mean duration (h) | area flooded ≥ 72 h (km²) | urban exposed (km²) | max swing (m) |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for s in SCENARIOS:
        for c in [
            WEIRS,
            VALVES,
            *[valves_config(k) for k in sorted(SENSITIVITY_COEFS)],
            COASTAL,
            COASTAL_VALVES,
            NO_DIKES,
        ]:
            if m.query("scenario == @s and config == @c").empty:
                continue
            r = m.query("scenario == @s and config == @c").iloc[0]
            if r.unstable:
                lines.append(
                    f"| {SCENARIO_LABEL[s]} | {c.replace('_', ' ')} | unstable | – | – | – | – | – | – | – | "
                    f"{r.max_swing_m:.3f} |"
                )
                continue
            lines.append(
                f"| {SCENARIO_LABEL[s]} | {c.replace('_', ' ')} | {r.flooded_area_km2:.1f} | {r.flooded_end_km2:.1f} | "
                f"{start[(s, c)]:.1f} | {r.volume_protected_peak_m3 / 1e6:.1f} | {100 * added_left[(s, c)]:.0f} % | "
                f"{r.mean_duration_hr:.0f} | {r.area_over_72h_km2:.1f} | {r.urban_exposed_km2:.2f} | {r.max_swing_m:.3f} |"
            )
    for var, lab in RECESSION_VARS.items():
        unit, k = ("Mm³", 1e6) if var.startswith("volume") else ("km²", 1.0)
        lines += [
            "",
            f"### Recession: {lab.lower()}"
            + ("" if "protected" in var else ", comparable land"),
            "",
            f"| scenario | representation | added at peak ({unit}) | own peak after forcing peak (h) | "
            "75 % left (h) | 50 % left (h) | 25 % left (h) | left at 48 h | left at 96 h | left at 168 h |",
            "|---|---|---|---|---|---|---|---|---|---|",
        ]
        for s in SCENARIOS:
            for c in rec_order:
                if (s, c) not in stable:
                    continue
                r = rec.loc[(s, c, var)]
                lines.append(
                    f"| {SCENARIO_LABEL[s]} | {c.replace('_', ' ')} | {(r.peak - r.start) / k:.2f} | "
                    f"{r.peak_lag_hr:.0f} | "
                    + " | ".join(
                        f"{x:.0f}" if np.isfinite(x) else "–"
                        for x in (r.t75_hr, r.t50_hr, r.t25_hr)
                    )
                    + " | "
                    + " | ".join(pct(x) for x in (r.left_48h, r.left_96h, r.left_168h))
                    + " |"
                )
    scale = {"volume_land_m3": 1e6, "volume_protected_m3": 1e6}
    lines += [
        "",
        "### Peak against end of the run",
        "",
        "Each cell: peak → end, and in brackets the share of what the event added that is left at the end, "
        "(end − start) / (peak − start). Areas peak as land flooded at any hour, volumes as the largest hourly "
        "volume (`dike_drainage_peak_vs_end.csv`).",
        "",
        "| scenario | representation | flooded land (km²) | water on land (Mm³) | flooded protected land (km²) | "
        "water on protected land (Mm³) | urban area flooded (km²) |",
        "|---|---|---|---|---|---|---|",
    ]
    for s in SCENARIOS:
        for c in [WEIRS, VALVES, COASTAL, COASTAL_VALVES, NO_DIKES]:
            d = rel.query("scenario == @s and config == @c").set_index("metric")
            if d.empty or d["unstable"].any():
                continue
            cells = []
            for metric in PEAK_VS_END:
                r = d.loc[metric]
                k = scale.get(metric, 1.0)
                left = (
                    f"{100 * r.added_left_share:.0f} %"
                    if np.isfinite(r.added_left_share)
                    else "–"
                )
                cells.append(f"{r.peak / k:.1f} → {r.end / k:.1f} ({left})")
            lines.append(
                f"| {SCENARIO_LABEL[s]} | {c.replace('_', ' ')} | "
                + " | ".join(cells)
                + " |"
            )
    lines += [
        "",
        "Parity of the recomputed weirs-only metrics with the pipeline (event runs, before the extension):",
        "",
        "| scenario | flooded area, pipeline (km²) | recomputed | volume, pipeline (m³) | recomputed |",
        "|---|---|---|---|---|",
        *[
            f"| {r.scenario} | {r.flooded_area_km2_pipeline:.2f} | {r.flooded_area_km2_here:.2f} | {r.volume_m3_pipeline:,.0f} | {r.volume_m3_here:,.0f} |"
            for r in parity.itertuples()
        ],
        "",
        "## Limitations",
        "",
        "- One basin and one return period. The extension after the event is idealised (mirrored rising limb, "
        "calm sea without tide), so the recession times are for that forcing.",
        "- Where the added amount at the peak is small (see the recession tables), the shares carry little weight.",
        "- The check valve is a point-to-point link between the two cells beside a face, with a fixed coefficient; "
        "it stands in for the dike being absent on the way out, not for a real outlet structure.",
        "- The water side of a face comes from the diked spin-up; faces with water or no water on both sides at "
        "mean flow get no valve.",
    ]
    fig_dir = analysis_dir(None) / "dike_drainage"
    fig_dir.mkdir(parents=True, exist_ok=True)
    path = (
        fig_dir
        / f"dike_drainage_report_{delta_name(basin_id).lower().replace(' ', '_')}.md"
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    log.info(f"Written: {path}")


# ── recession ──

RECESSION_COLUMNS = ["river_100_0SLR", "coast_100_0SLR", "compound_100_0SLR"]
RECESSION_VARS = {
    "flooded_comparable_km2": "Flooded area",
    "volume_comparable_m3": "Water volume",
    "flooded_protected_km2": "Flooded area, all protected land",
    "volume_protected_m3": "Water volume, all protected land",
}


def forcing_peak_hour(run: Path) -> float:
    """Return the run hour of the forcing peak: total discharge, or sea level if discharge is constant.

    Run hours count from tstart, as the hour column of the timeseries.
    """
    inp = parse_sfincs_inp(run / "sfincs.inp")
    offset_s = (pd.Timestamp(inp["tstart"]) - pd.Timestamp(inp["tref"])).total_seconds()
    q = np.loadtxt(run / "sfincs.dis", ndmin=2)
    total = q[:, 1:].sum(axis=1)
    if total.max() > 1.01 * total.min():
        t = q[np.argmax(total), 0]
    else:
        z = np.loadtxt(run / "sfincs.bzs", ndmin=2)
        t = z[np.argmax(z[:, 1:].max(axis=1)), 0]
    return (t - offset_s) / 3600.0


def recession_table(ts: pd.DataFrame, forcing_peak: dict[str, float]) -> pd.DataFrame:
    """Recession after the forcing peak per run and variable, as the share of what the event added.

    Each series is smoothed with a centred TIDE_SMOOTH_HR running mean (tide
    on land without a dike in front), then measured against its own first hour
    (start) and maximum (peak). Times count from the forcing peak of the
    scenario (forcing_peak, run hours), the same moment for every
    representation. t50 etc.: hours from the forcing peak until, after the
    run's own peak, that share of the added amount is left; NaN if not
    reached in the run. left_48h etc.: share left that long after the forcing peak.
    """
    out = []
    for (s, c), d in ts.groupby(["scenario", "config"]):
        d = d.sort_values("hour")
        h = d["hour"].to_numpy()
        after = h - forcing_peak[s]
        for var in RECESSION_VARS:
            x = (
                d[var]
                .rolling(TIDE_SMOOTH_HR, center=True, min_periods=1)
                .mean()
                .to_numpy()
            )
            k = int(np.argmax(x))
            added = x[k] - x[0]
            rel = (x - x[0]) / added if added > 0 else np.full(len(x), np.nan)

            def hours_to(f):
                i = k + np.flatnonzero(rel[k:] <= f)
                return float(after[i[0]]) if i.size else np.nan

            def left_at(hr):
                return float(rel[after <= hr][-1]) if after[-1] >= hr else np.nan

            out.append(
                {
                    "scenario": s,
                    "config": c,
                    "variable": var,
                    "start": x[0],
                    "peak": x[k],
                    "forcing_peak_hour": forcing_peak[s],
                    "peak_hour": h[k],
                    "peak_lag_hr": h[k] - forcing_peak[s],
                    "hours_after_forcing_peak": after[-1],
                    "t75_hr": hours_to(0.75),
                    "t50_hr": hours_to(0.5),
                    "t25_hr": hours_to(0.25),
                    "left_48h": left_at(48),
                    "left_96h": left_at(96),
                    "left_168h": left_at(168),
                }
            )
    return pd.DataFrame(out)


def recession(basin_ids: list[str], root_arg: str | None = None) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = analysis_dir(None) / "dike_drainage"
    fig_dir.mkdir(parents=True, exist_ok=True)
    rows = [
        ("flooded_protected_km2", "flooded area (km²)", 1.0),
        ("volume_protected_m3", "water volume\n(million m³)", 1e-6),
    ]
    nb = len(basin_ids)
    with style_context():
        fig, axes = plt.subplots(
            2 * nb,
            3,
            figsize=figure_size(55 * 2 * nb),
            sharex=True,
            sharey="row",
            squeeze=False,
        )
        for i, b in enumerate(basin_ids):
            out = out_dir(b) / EXTENDED
            ts = pd.read_csv(out / "dike_drainage_timeseries.csv")
            m = pd.read_csv(out / "dike_drainage_metrics.csv")
            root = runs_root(b, root_arg) / EXTENDED
            fpk = {s: forcing_peak_hour(root / s / NO_DIKES) for s in SCENARIOS}
            recession_table(ts, fpk).to_csv(
                out / "dike_drainage_recession.csv", index=False
            )
            for j, s in enumerate(RECESSION_COLUMNS):
                for c in CONFIG_STYLE:
                    if not _usable(m, s, c):
                        continue
                    d = ts.query("scenario == @s and config == @c").sort_values("hour")
                    lab, col, ls, _ = CONFIG_STYLE[c]
                    for r, (var, _, factor) in enumerate(rows):
                        x = (
                            d[var]
                            .rolling(TIDE_SMOOTH_HR, center=True, min_periods=1)
                            .mean()
                            .to_numpy()
                        )
                        axes[2 * i + r, j].plot(
                            d["hour"].to_numpy(),
                            factor * x,
                            color=col,
                            ls=ls,
                            label=lab,
                        )
                if i == 0:
                    axes[0, j].set_title(SCENARIO_LABEL[s], fontsize=9)
                axes[-1, j].set_xlabel("Time since event start (h)")
                for r in range(2):
                    axes[2 * i + r, j].axvline(fpk[s], color="0.6", lw=0.5, ls="--")
            for r, (_, lab, _) in enumerate(rows):
                axes[2 * i + r, 0].set_ylabel(f"{delta_name(b)}\n{lab}")
        for ax in axes[:, 0]:
            ax.set_ylim(bottom=0)
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=7
        )
        panel_letters(axes.ravel())
        fig.tight_layout(rect=(0, 0.06, 1, 1))
        path = fig_dir / "fig2_recession.png"
        save_figure(fig, path)
        plt.close(fig)
        write_caption(
            path,
            (
                f"{_caption_message(path)}\n"
                "Flooding and recession over the whole run of the 100-year events; grey dashed line: forcing peak "
                "(river and compound: peak discharge; coastal: peak sea level). Events continued "
                f"{EXTEND_HR} h beyond the pipeline's event end (discharge back to the mean along the mirrored rising "
                f"limb, sea level to the calm level over {CALM_SEA_RAMP_HR:g} h). Absolute flooded area (top) and water volume "
                "(bottom) on all protected land (land whose model cell is dry at the end of the diked spin-up), "
                "including the land that already holds water at the event start without dikes or with the coastal "
                "dike only; the y axis is shared along a row. Series smoothed with "
                f"a {TIDE_SMOOTH_HR} h centred running mean to remove the tide. "
                "Vermillion solid: all dikes; blue dashed: all dikes + check valves; purple dash-dot: coastal dike "
                "only; orange: coastal dike + check valves; black dotted: no dikes. "
                f"{', '.join(f'{delta_name(b)} (basin {b})' for b in basin_ids)}; git {git_hash()}."
            ),
        )
    log.info(f"Recession figure: {path}")


def main() -> None:
    parser = script_parser(__doc__)
    parser.add_argument(
        "action", choices=["run", "summary", "figures", "report", "recession"]
    )
    add_basin_id_argument(parser)
    parser.add_argument(
        "--runs-root",
        default=None,
        help="variant runs folder (default <results_dir>/../dike_drainage_runs)",
    )
    parser.add_argument("--threads", type=int, default=8, help="SFINCS OpenMP threads")
    parser.add_argument("--scenarios", nargs="+", default=SCENARIOS)
    parser.add_argument(
        "--basins",
        nargs="+",
        default=DEFAULT_BASINS,
        help="basins drawn by `figures` (default: %(default)s)",
    )
    parser.add_argument(
        "--recompute",
        action="store_true",
        help="summary: recompute every run, not only runs new or rerun since the last summary",
    )
    parser.add_argument(
        "--extended",
        action="store_true",
        help=f"run/summary: every representation with the event continued {EXTEND_HR} h, for `recession`",
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    if args.action == "run":
        run_variants(
            args.basin_id, args.runs_root, args.threads, args.scenarios, args.extended
        )
    elif args.action == "summary":
        summarise(args.basin_id, args.runs_root, args.recompute, args.extended)
    elif args.action == "figures":
        figures(args.basins)
    elif args.action == "recession":
        recession(args.basins, args.runs_root)
    else:
        report(args.basin_id, args.runs_root)


if __name__ == "__main__":
    main()
