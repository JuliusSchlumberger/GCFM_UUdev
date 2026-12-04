"""Test check valves in dikes on synthetic deltas: land sloping to the coast, and a bathtub.

Both deltas share the grid, the sea, the river channel, the dike crests (the
confined level at the protection discharge, at least the coastal crest) and
the forcing; only the land differs. Each is run with all dikes, coastal dike
only (each with and without a check valve on every 100 m face) and no dikes,
for a river, a coastal and a compound event, then followed for 14 days.
Sensitivities: bathtub floor, low ground away from the river, ditches, valve
capacity and spacing, tide. No rain, infiltration, evaporation or pumps.

`verify`: valve in a tank against the analytic solution.
`run`: builds and runs the models in <results_dir>/../valve_test_case_runs;
finished runs are kept. `summary`: hourly water on the protected land, valve
discharge and the gravity floor. `figures`: figures and captions. Outputs go to
<results_dir>/figures/analysis/valve_test_case/. Settings:
config/valve_test_case.yml.

Usage:
    python analysis/valve_test_case.py all --threads 3 --parallel 4
    python analysis/valve_test_case.py {verify,run,summary,figures}
"""

import copy
import json
import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import _valve_models as vm
import numpy as np
import pandas as pd
import xarray as xr
from _basin_inputs import load_config
from _common import analysis_dir, script_parser, site_path
from dike_drainage import (
    COASTAL,
    COASTAL_VALVES,
    CONFIG_STYLE,
    NO_DIKES,
    VALVES,
    WEIRS,
    valves_config,
)
from src.sfincs_run import level_reversal_m

log = logging.getLogger("valve_test_case")

EVENTS = {"river": (True, False), "coast": (False, True), "compound": (True, True)}
CORE = ("slope", "bathtub")
SLUICES, SMALL_TIDE = "sluices", "small_tide"
TIDE_WINDOW_HR = 25  # two tides, for the outside level after the event


def runs_root() -> Path:
    return site_path("results_dir").parent / "valve_test_case_runs"


def out_dir() -> Path:
    d = analysis_dir(None) / "valve_test_case"
    d.mkdir(parents=True, exist_ok=True)
    return d


def terrain_params(case: dict, terrain_id: str) -> dict:
    if terrain_id in CORE:
        return {"terrain": terrain_id}
    return dict(case["terrains"][terrain_id])


# ── runs ──


def jobs(case: dict) -> list[tuple[str, str, str]]:
    """Return (terrain id, event, config) of every run."""
    out = [(t, e, c) for t in CORE for e in EVENTS for c in CONFIG_STYLE]
    main = (WEIRS, VALVES, NO_DIKES)
    for t in case["terrains"]:
        events = ("river", "coast") if "floor" in t else ("river",)
        configs = (WEIRS, VALVES) if "ditches" in t else main
        out += [(t, e, c) for e in events for c in configs]
    coefs = [valves_config(c) for c in case["valves"]["coefs"]]
    out += [(t, "river", c) for t in CORE for c in (*coefs, SLUICES)]
    out += [
        (t, e, f"{c}_{SMALL_TIDE}")
        for t in CORE
        for e in ("river", "coast")
        for c in (WEIRS, VALVES)
    ]
    return out


def run_dir(terrain_id: str, event: str, config: str) -> Path:
    return runs_root() / terrain_id / f"{event}__{config}"


def xy_of(case: dict, n: float, m: float) -> tuple[float, float]:
    g = case["grid"]
    return g["x0"] + (m + 0.5) * g["dx_m"], g["y0"] + (n + 0.5) * g["dx_m"]


def river_rows(case: dict) -> np.ndarray:
    _, y = vm.axes_m(case, 1)
    return np.flatnonzero(np.abs(y) < case["river"]["width_m"] / 2)


def subgrid_bed(case: dict, terrain_id: str) -> np.ndarray:
    per_cell = int(load_config()["sfincs"]["subgrid"]["nr_subgrid_pixels"])
    return vm.bed_level(case, per_cell=per_cell, **terrain_params(case, terrain_id))


def channel_manning(cfg: dict) -> float:
    """Return config.yml's channel_manning_n."""
    found = [
        float(block["channel_manning_n"])
        for block in cfg.values()
        if isinstance(block, dict) and "channel_manning_n" in block
    ]
    if len(found) != 1:
        raise KeyError(f"channel_manning_n: {len(found)} values in config.yml")
    return found[0]


def build_terrain(case: dict, terrain_id: str) -> Path:
    root = runs_root() / terrain_id / "skeleton"
    if (root / "sfincs_subgrid.nc").exists():
        return root
    cfg = load_config()
    per_cell = int(cfg["sfincs"]["subgrid"]["nr_subgrid_pixels"])
    bed = subgrid_bed(case, terrain_id)
    wet, sea = vm.water_mask(case), vm.sea_mask(case)
    channel_n = channel_manning(cfg)
    man = np.where(sea, case["sea_manning_n"], case["land_manning_n"])
    man = np.where(wet & ~sea, channel_n, man)
    boundary = np.zeros(wet.shape, bool)
    boundary[:, 0] = True
    cell_bed = bed[per_cell // 2 :: per_cell, per_cell // 2 :: per_cell]
    r = case["river"]
    depth = (r["mean_m3s"] / r["width_m"] * channel_n / np.sqrt(r["slope"])) ** 0.6
    ini = np.where(wet, np.maximum(0.0, cell_bed + depth), np.nan)
    man = np.kron(man, np.ones((per_cell, per_cell)))
    vm.build_skeleton(root, bed, man, boundary, ini, case["grid"])
    return root


def forcing_tables(case: dict, t_hr: np.ndarray, q: np.ndarray, z: np.ndarray) -> dict:
    """Return run_model's forcing arguments: sea level at both corners, inflow over the river's cells."""
    rows = river_rows(case)
    nmax, mmax = vm.grid_shape(case)
    share = np.repeat(q[:, None] / rows.size, rows.size, axis=1)
    return {
        "sea": np.column_stack([t_hr * 3600, z, z]),
        "sea_xy": (xy_of(case, 0, 0), xy_of(case, nmax - 1, 0)),
        "inflow": np.column_stack([t_hr * 3600, share]),
        "inflow_xy": tuple(xy_of(case, n, mmax - 1) for n in rows),
        "obs_xy": tuple(
            xy_of(case, rows[rows.size // 2], m)
            for m in range(0, mmax, round(1000 / case["grid"]["dx_m"]))
        ),
    }


def crests(case: dict, threads: int) -> tuple[list, list[float]]:
    """Return the dike faces and their crests from the confined run at the protection discharge."""
    faces = vm.dike_faces(case)
    skeleton = build_terrain(case, "slope")
    dst = runs_root() / "slope" / "confined"
    if not (dst / "done.json").exists():
        hours = case["time"]["confined_hr"]
        t = np.array([0.0, hours])
        q = np.full(2, float(case["river"]["protection_m3s"]))
        vm.run_model(
            skeleton,
            dst,
            hours,
            faces=faces,
            crests_m=[vm.CONFINED_CREST_M] * len(faces),
            threads=threads,
            **forcing_tables(case, t, q, np.zeros(2)),
        )
        (dst / "done.json").write_text("{}")
    with xr.open_dataset(dst / "sfincs_map.nc") as ds:
        zs = ds["zs"].values
    drift = float(np.nanmax(np.abs(zs[-1] - zs[-13])))
    log.info(f"Confined run: largest level change over the last 12 h {drift:.3f} m")
    level = np.where(vm.sea_mask(case), 0.0, np.nan_to_num(zs[-1], nan=-99.0))
    return faces, vm.river_crests(level, faces, case["sea"]["coastal_crest_m"])


def pick_sluices(case: dict, faces: list) -> list:
    """Return one face per sluice spacing along each stretch of dike."""
    step = round(case["valves"]["sluice"]["spacing_m"] / case["grid"]["dx_m"])
    sea = vm.sea_mask(case)
    out = []
    for land, water in faces:
        along = land[0] if sea[water] else land[1]
        if along % step == step // 2:
            out.append((land, water))
    return out


def base_config(config: str) -> str:
    return config.removesuffix(f"_{SMALL_TIDE}")


def case_of(case: dict, config: str) -> dict:
    """Return the case with the tide of a config."""
    c = copy.deepcopy(case)
    if config.endswith(SMALL_TIDE):
        c["sea"]["tide_amplitude_m"] = case["small_tide_amplitude_m"]
    return c


def dikes_of(case: dict, config: str, faces: list) -> tuple[list[int], list, float]:
    """Return (indices of the faces with a weir, faces with a valve, valve coefficient)."""
    base = base_config(config)
    sea = vm.sea_mask(case)
    if base == NO_DIKES:
        return [], [], 0.0
    sel = [
        k
        for k, (_, w) in enumerate(faces)
        if base not in (COASTAL, COASTAL_VALVES) or sea[w]
    ]
    weirs = [faces[k] for k in sel]
    if base in (VALVES, COASTAL_VALVES):
        return sel, weirs, float(case["valves"]["main_coef"])
    if base == SLUICES:
        return sel, pick_sluices(case, weirs), float(case["valves"]["sluice"]["coef"])
    if base.startswith("check_valves_c"):
        return sel, weirs, float(base.removeprefix("check_valves_c"))
    return sel, [], 0.0


def run_one(case, terrain_id, event, config, faces, crest_m, threads) -> None:
    dst = run_dir(terrain_id, event, config)
    if (dst / "done.json").exists():
        return
    c = case_of(case, config)
    sel, valve_faces, coef = dikes_of(case, config, faces)
    hours = vm.duration_hr(case)
    t = np.arange(0.0, hours + 0.01, 0.5)
    river, surge = EVENTS[event]
    q, z = vm.discharge_m3s(c, t, river), vm.sea_level_m(c, t, surge)
    vm.run_model(
        build_terrain(case, terrain_id),
        dst,
        hours,
        faces=[faces[k] for k in sel],
        crests_m=[crest_m[k] for k in sel],
        valve_faces=valve_faces,
        valve_coef=coef,
        threads=threads,
        **forcing_tables(c, t, q, z),
    )
    meta = {"valves": len(valve_faces), "coef": coef, "weirs": len(sel)}
    (dst / "done.json").write_text(json.dumps(meta))


def run(case: dict, threads: int, parallel: int, only: str | None) -> None:
    cfg = load_config()["sfincs"]
    log.info(f"Effective: alpha {cfg['alpha']}, advection {cfg['advection']}")
    faces, crest_m = crests(case, threads)
    todo = [j for j in jobs(case) if only is None or only in "/".join(j)]
    for terrain_id in dict.fromkeys(j[0] for j in todo):
        build_terrain(case, terrain_id)

    def one(job):
        run_one(case, *job, faces, crest_m, threads)
        log.info(f"Done: {' '.join(job)}")

    with ThreadPoolExecutor(parallel) as pool:
        list(pool.map(one, todo))


# ── valve verification ──

TANK_COEF, TANK_CELLS_N, TANK_CELLS_M = 1.0, 10, 6
TANK_START_M, TANK_OUTSIDE_M = 2.0, 0.5
TANK_TOLERANCE_M = 0.02


def tank_solution_m(t_s: np.ndarray) -> np.ndarray:
    """Return the level of a tank emptying through N valves Q = c sqrt(dz) to a constant level."""
    area = TANK_CELLS_N * TANK_CELLS_M * 100.0**2
    rate = TANK_CELLS_N * TANK_COEF / (2.0 * area)
    root = np.sqrt(TANK_START_M - TANK_OUTSIDE_M) - rate * np.asarray(t_s)
    return TANK_OUTSIDE_M + np.maximum(root, 0.0) ** 2


def verify(threads: int) -> pd.DataFrame:
    """Run the tank with valves, without, and with reversed valves; compare with the solution."""
    root = runs_root() / "tank"
    n, m = TANK_CELLS_N, TANK_CELLS_M
    grid = dict(dx_m=100, x0=300000, y0=4500000, epsg=32631)
    per_cell = int(load_config()["sfincs"]["subgrid"]["nr_subgrid_pixels"])
    bed = np.zeros((n, 2 * m))
    bed[:, m:] = -5.0
    is_tank = np.arange(2 * m) < m
    ini = np.where(is_tank, TANK_START_M, TANK_OUTSIDE_M) * np.ones((n, 1))
    boundary = np.zeros(bed.shape, bool)
    boundary[:, -1] = True
    if not (root / "skeleton" / "sfincs_subgrid.nc").exists():
        fine = np.kron(bed, np.ones((per_cell, per_cell)))
        vm.build_skeleton(
            root / "skeleton", fine, np.full(fine.shape, 0.03), boundary, ini, grid
        )
    faces = [((k, m - 1), (k, m)) for k in range(n)]
    hours = 48
    sea = np.array(
        [[0.0, *[TANK_OUTSIDE_M] * 2], [hours * 3600, *[TANK_OUTSIDE_M] * 2]]
    )
    x_sea = grid["x0"] + (2 * m - 0.5) * 100
    rows = []
    for name, valves in (
        ("valves", faces),
        ("weir only", []),
        ("reversed valves", [(w, d) for d, w in faces]),
    ):
        dst = root / name.replace(" ", "_")
        vm.run_model(
            root / "skeleton",
            dst,
            hours,
            sea,
            None,
            faces=faces,
            crests_m=[5.0] * n,
            valve_faces=valves,
            valve_coef=TANK_COEF,
            threads=threads,
            sea_xy=(
                (x_sea, grid["y0"] + 50),
                (x_sea, grid["y0"] + n * 100 - 50),
            ),
            obs_xy=((x_sea, grid["y0"] + 450),),
        )
        with xr.open_dataset(dst / "sfincs_map.nc") as ds:
            z = ds["zs"].values[:, :, :m].mean(axis=(1, 2))
        q = np.nan
        if valves:
            with xr.open_dataset(dst / "sfincs_his.nc") as his:
                # SFINCS: positive from intake to outfall
                q = float(his["drainage_discharge"].values[3].sum())
        hour = np.arange(z.size)
        expected = (
            tank_solution_m(hour * 3600.0)
            if name == "valves"
            else np.full(z.size, TANK_START_M)
        )
        rows.append(
            pd.DataFrame(
                {
                    "setup": name,
                    "hour": hour,
                    "level_m": z,
                    "expected_m": expected,
                    "valve_discharge_30min_m3s": q,
                }
            )
        )
        err = float(np.abs(z - expected).max())
        log.info(
            f"Tank, {name}: largest error {err:.4f} m, valve discharge at 30 min {q:.2f} m3/s"
        )
        if err > TANK_TOLERANCE_M:
            raise RuntimeError(f"Tank, {name}: {err:.3f} m off the expected level")
    out = pd.concat(rows)
    out.to_csv(out_dir() / "tank_verification.csv", index=False)
    return out


# ── summary ──


def outlet_levels(
    case: dict, config: str, faces: list, crest_m: list, outside: np.ndarray
) -> dict:
    """Return the lowest level at which water can leave each land cell beside a dike face."""
    sel, valve_faces, _ = dikes_of(case, config, faces)
    weir = {faces[k]: crest_m[k] for k in sel}
    valve = set(valve_faces)
    out: dict = {}
    for f in faces:
        land, water = f
        z = outside[water]
        if f in weir and f not in valve:
            z = max(weir[f], z)
        out[land] = min(out.get(land, np.inf), float(z))
    return out


def elevation_classes(px: np.ndarray, n: int) -> np.ndarray:
    """Return the mean of n equal-sized classes of each cell's sorted pixel levels (last axis)."""
    return np.sort(px, axis=-1).reshape(*px.shape[:-1], n, -1).mean(axis=-1)


def summarise_run(case, terrain_id, event, config, faces, crest_m, hmin) -> tuple:
    """Return (metrics, hourly series, maps) of one run on the protected land.

    Volumes count pixels deeper than hmin (m), as the pipeline's flood metrics.
    below_floor: the part of it under the gravity floor of the run's outlets
    (lowest outside level of the last two tides; crest where there is no valve).
    """
    dst = run_dir(terrain_id, event, config)
    wet = vm.water_mask(case)
    land = ~wet
    nmax, mmax = wet.shape
    bed = subgrid_bed(case, terrain_id)
    per = bed.shape[0] // nmax
    px = bed.reshape(nmax, per, mmax, per).transpose(0, 2, 1, 3).reshape(nmax, mmax, -1)
    cell_min = px.min(axis=2)
    px = elevation_classes(px, per)
    px_m2 = case["grid"]["dx_m"] ** 2 / per
    with xr.open_dataset(dst / "sfincs_map.nc") as ds:
        zs = ds["zs"].values
    outside = np.nan_to_num(zs[-TIDE_WINDOW_HR:], nan=99.0).min(axis=0)
    outside = np.where(outside > 90, cell_min, outside)
    levels = outlet_levels(case, config, faces, crest_m, outside)
    floor = vm.gravity_floor(cell_min, land, levels)
    q = None
    if (dst / "sfincs.drn").exists():
        with xr.open_dataset(dst / "sfincs_his.nc") as his:
            q = np.abs(np.nan_to_num(his["drainage_discharge"].values)).sum(axis=1)
            t = his["time"].values
            q_hr = (t - t[0]) / np.timedelta64(1, "h")
    peak_hr = int(case["time"]["spinup_hr"] + case["time"]["lead_hr"])
    p, fl = px[land], floor[land][:, None]
    duration, dmax = np.zeros(p.shape, np.int16), np.zeros(p.shape, "float32")
    series = []
    for k in range(zs.shape[0]):
        z = zs[k][land][:, None]
        d = np.nan_to_num(z - p, nan=0.0)
        flooded = d > hmin
        below = np.where(flooded, np.clip(np.minimum(z, fl) - p, 0, None), 0.0)
        duration += flooded
        dmax = np.fmax(dmax, np.where(flooded, d, 0.0))
        series.append(
            {
                "terrain": terrain_id,
                "event": event,
                "config": config,
                "hour": k,
                "flooded_km2": flooded.sum() * px_m2 / 1e6,
                "volume_mm3": d[flooded].sum() * px_m2 / 1e6,
                "volume_with_film_mm3": np.clip(d, 0, None).sum() * px_m2 / 1e6,
                "below_floor_mm3": float(np.nansum(below)) * px_m2 / 1e6,
                "valve_m3s": float(np.interp(k, q_hr, q)) if q is not None else 0.0,
            }
        )
    ts = pd.DataFrame(series)
    v, a = ts["volume_mm3"].to_numpy(), ts["flooded_km2"].to_numpy()
    start = int(peak_hr - case["river"]["rise_hr"]) - 1
    kpk = start + int(np.argmax(v[start:]))
    half = np.flatnonzero(v[kpk:] <= 0.5 * v[kpk])
    days = (3, 5, 7, 10, 14)
    end_depth = np.where(flooded, d, 0.0)
    metrics = {
        "terrain": terrain_id,
        "event": event,
        "config": config,
        "pre_event_volume_mm3": v[start],
        "peak_volume_mm3": v[kpk],
        "peak_area_km2": a[start:].max(),
        "peak_hour": kpk,
        **{f"volume_day{d_}_mm3": v[peak_hr + 24 * d_] for d_ in days},
        **{f"area_day{d_}_km2": a[peak_hr + 24 * d_] for d_ in days},
        "half_time_hr": float(half[0]) if half.size else np.nan,
        "below_floor_end_mm3": ts["below_floor_mm3"].iloc[-1],
        "film_end_mm3": ts["volume_with_film_mm3"].iloc[-1] - v[-1],
        "mean_duration_hr": float(duration[dmax > 0].mean()) if dmax.any() else 0.0,
        "valve_volume_mm3": float(ts["valve_m3s"].sum() * 3600 / 1e6),
        "valves": json.loads((dst / "done.json").read_text())["valves"],
        "max_swing_m": float(level_reversal_m(zs[:, wet]).max()),
    }
    maps = {}
    for name, arr in (
        ("max_depth", dmax),
        ("duration_hr", duration),
        ("end_depth", end_depth),
    ):
        full = np.full(wet.shape, np.nan, "float32")
        full[land] = arr.mean(axis=1)
        maps[name] = full
    return metrics, ts, maps


def summarise(case: dict, threads: int) -> None:
    hmin = float(load_config()["metrics"]["hmin"])
    faces, crest_m = crests(case, threads)
    (out_dir() / "maps").mkdir(exist_ok=True)
    rows, series = [], []
    for job in jobs(case):
        if not (run_dir(*job) / "done.json").exists():
            log.warning(f"Not run: {' '.join(job)}")
            continue
        metrics, ts, maps = summarise_run(case, *job, faces, crest_m, hmin)
        rows.append(metrics)
        series.append(ts)
        np.savez_compressed(out_dir() / "maps" / ("__".join(job) + ".npz"), **maps)
        log.info(f"Summary: {' '.join(job)}")
    pd.DataFrame(rows).to_csv(out_dir() / "valve_test_metrics.csv", index=False)
    pd.concat(series).to_csv(out_dir() / "valve_test_timeseries.csv", index=False)


# ── figures ──


def figures(case: dict, threads: int) -> None:
    import _valve_figures as vf

    out = out_dir()
    faces, crest_m = crests(case, threads)
    sea = vm.sea_mask(case)
    n_bank = river_rows(case).min() - 1
    bank = {
        f[0][1]: z
        for f, z in zip(faces, crest_m)
        if f[0][0] == n_bank and not sea[f[1]]
    }
    crest_line = np.array([bank[m] for m in sorted(bank)])
    axis = river_rows(case)[1]
    with xr.open_dataset(run_dir("slope", "river", WEIRS) / "sfincs_map.nc") as ds:
        zs = ds["zs"].values[:, axis]
    before = int(case["time"]["spinup_hr"])
    levels = zs[before - TIDE_WINDOW_HR : before].mean(axis=0), zs[before:].max(axis=0)
    ts = pd.read_csv(out / "valve_test_timeseries.csv")
    m = pd.read_csv(out / "valve_test_metrics.csv")
    tank = pd.read_csv(out / "tank_verification.csv")
    vf.draw_all(
        case,
        crest_line,
        levels,
        ts,
        m,
        tank,
        lambda t, e, c: np.load(out / "maps" / f"{t}__{e}__{c}.npz"),
        EVENTS,
        out,
    )


def main() -> int:
    parser = script_parser(__doc__)
    parser.add_argument("step", choices=["verify", "run", "summary", "figures", "all"])
    parser.add_argument("--threads", type=int, default=3, help="per run")
    parser.add_argument("--parallel", type=int, default=4, help="runs at a time")
    parser.add_argument(
        "--only", help="run only jobs whose terrain/event/config contains this"
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    case = vm.load_case()
    if args.step in ("verify", "all"):
        verify(args.threads)
    if args.step in ("run", "all"):
        run(case, args.threads, args.parallel, args.only)
    if args.step in ("summary", "all"):
        summarise(case, args.threads)
    if args.step in ("figures", "all"):
        figures(case, args.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
