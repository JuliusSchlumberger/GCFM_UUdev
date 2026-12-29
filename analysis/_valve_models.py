"""Synthetic SFINCS models of the check-valve test: terrain, forcing, dikes and gravity floor."""

import heapq
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml
from _basin_inputs import load_config
from _common import REPO_ROOT, site_path
from rasterio.transform import from_origin
from scipy.interpolate import PchipInterpolator
from src.check_valves import write_valve_file
from src.figure_style import OKABE_ITO
from src.hydromt_sfincs_patch import patch_subgrid_write
from src.sfincs_run import run_sfincs_subprocess
from src.surge import ceil_crest

log = logging.getLogger("valve_test_case")

CASE_FILE = REPO_ROOT / "config" / "valve_test_case.yml"
WEIR_COEF = 0.6  # par1 of the production sfincs.weir
CONFINED_CREST_M = 1000.0
TREF = "20000101 000000"
RUN_TIMEOUT_S = 3 * 3600

MAIN_COEF = (
    100.0  # m^2.5/s: an open 100 m face at about 0.5 m of water on land (Manning 0.04)
)
WEIRS, VALVES, NO_DIKES = "weirs", f"check_valves_c{MAIN_COEF:g}", "no_dikes"
COASTAL = "coastal_dike_only"
COASTAL_VALVES = f"coastal_dike_only_check_valves_c{MAIN_COEF:g}"
# Dike configuration: (label, colour, line style, marker).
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


def valves_config(coef: float) -> str:
    return f"check_valves_c{coef:g}"


def _read_inp(path: Path) -> list[tuple[str, str]]:
    rows = []
    for line in path.read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            rows.append((k.strip(), v.strip()))
    return rows


def _write_inp(path: Path, rows: list[tuple[str, str]]) -> None:
    path.write_text("".join(f"{k:<20} = {v}\n" for k, v in rows))


def _model_time(tref: pd.Timestamp, seconds: float) -> str:
    return (tref + pd.Timedelta(seconds=seconds)).strftime("%Y%m%d %H%M%S")


Cell = tuple[int, int]


def load_case(path: Path = CASE_FILE) -> dict:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def grid_shape(case: dict) -> tuple[int, int]:
    """Return (nmax, mmax): n along the coast, m inland from the sea boundary."""
    g = case["grid"]
    return (
        round(g["width_km"] * 1000 / g["dx_m"]),
        round((g["sea_km"] + g["land_km"]) * 1000 / g["dx_m"]),
    )


def axes_m(case: dict, per_cell: int) -> tuple[np.ndarray, np.ndarray]:
    """Return inland distance from the coast and offset from the river axis (m) of pixel centres."""
    g = case["grid"]
    nmax, mmax = grid_shape(case)
    px = g["dx_m"] / per_cell
    x = (np.arange(mmax * per_cell) + 0.5) * px - g["sea_km"] * 1000
    y = (np.arange(nmax * per_cell) + 0.5) * px - nmax * g["dx_m"] / 2
    return x, y


def land_profile(case: dict, terrain: str, floor_m: float | None, x_m: np.ndarray):
    """Return the land level (m) along the delta; floor_m replaces the bathtub's lowest level."""
    pts = np.array(case[terrain], float)
    if floor_m is not None:
        pts[np.isclose(pts[:, 1], case["bathtub_floor_m"]), 1] = floor_m
    return PchipInterpolator(pts[:, 0] * 1000, pts[:, 1])(
        np.clip(x_m, pts[0, 0] * 1000, pts[-1, 0] * 1000)
    )


def bed_level(
    case: dict,
    terrain: str,
    per_cell: int,
    floor_m: float | None = None,
    lateral_drop_m: float = 0.0,
    ditch_depth_m: float = 0.0,
) -> np.ndarray:
    """Return the bed (m +MSL) of a terrain, rows n along the coast, columns m inland.

    lateral_drop_m lowers the land away from the river, linearly to its full
    value 3 km from the bank and fading to 0 over the last 3 km to the coast,
    so that the low ground has no contact with a dike. ditch_depth_m cuts one-pixel
    wide ditches every 500 m in both directions.
    """
    x, y = axes_m(case, per_cell)
    r, s = case["river"], case["sea"]
    land = np.broadcast_to(
        land_profile(case, terrain, floor_m, x), (y.size, x.size)
    ).copy()
    away = np.clip((np.abs(y) - r["width_m"] / 2) / 3000.0, 0, 1)[:, None]
    land -= lateral_drop_m * away * np.clip(x / 3000.0, 0, 1)[None, :]
    if ditch_depth_m:
        k = np.arange(max(x.size, y.size))
        line = ((k // per_cell) % 5 == 2) & (k % per_cell == per_cell // 2)
        ditch = line[: y.size, None] | line[None, : x.size]
        land[ditch] -= ditch_depth_m
    sea = s["bed_at_coast_m"] + s["bed_slope"] * np.minimum(x, 0.0)
    z = np.where(x[None, :] < 0, sea[None, :], land)
    channel = r["bed_at_coast_m"] + r["slope"] * np.maximum(x, 0.0)
    in_river = np.abs(y) < r["width_m"] / 2
    z[in_river] = np.minimum(z[in_river], channel[None, :])
    return z.astype("float32")


def water_mask(case: dict) -> np.ndarray:
    """Return the sea and river cells of the model grid."""
    x, y = axes_m(case, 1)
    return (x[None, :] < 0) | (np.abs(y)[:, None] < case["river"]["width_m"] / 2)


def sea_mask(case: dict) -> np.ndarray:
    x, y = axes_m(case, 1)
    return np.broadcast_to(x[None, :] < 0, (y.size, x.size))


def dike_faces(case: dict) -> list[tuple[Cell, Cell]]:
    """Return (land cell, water cell) of every face between land and sea or river."""
    wet = water_mask(case)
    out = []
    for dn, dm in ((0, 1), (1, 0)):
        a = wet[: wet.shape[0] - dn, : wet.shape[1] - dm]
        b = wet[dn:, dm:]
        for n, m in np.argwhere(a != b):
            p, q = (int(n), int(m)), (int(n) + dn, int(m) + dm)
            out.append((q, p) if wet[p] else (p, q))
    return out


def face_line(a: Cell, b: Cell, x0: float, y0: float, dx: float):
    """Return the end points of the edge between two neighbouring cells."""
    if a[0] == b[0]:
        x, y = x0 + max(a[1], b[1]) * dx, y0 + a[0] * dx
        return (x, y), (x, y + dx)
    x, y = x0 + a[1] * dx, y0 + max(a[0], b[0]) * dx
    return (x, y), (x + dx, y)


def write_weir(path: Path, faces, crests_m, x0: float, y0: float, dx: float) -> None:
    """Write one two-point weir per face, as rule 12a's sfincs.weir."""
    with open(path, "w") as fh:
        for k, ((a, b), z) in enumerate(zip(faces, crests_m)):
            fh.write(f"weir{k + 1:05d}\n2 4\n")
            for px, py in face_line(a, b, x0, y0, dx):
                fh.write(f"   {px:.1f}   {py:.1f} {z:.2f} {WEIR_COEF:.2f}\n")


def build_skeleton(
    root: Path,
    bed: np.ndarray,
    manning: np.ndarray,
    boundary: np.ndarray,
    ini: np.ndarray,
    grid: dict,
) -> None:
    """Build a forcing-free SFINCS model on a synthetic bed with the production settings.

    bed and manning are on subgrid pixels, boundary (water-level cells) and ini
    (initial level, NaN dry) on cells; rows run north.
    """
    import xarray as xr
    from hydromt_sfincs import SfincsModel

    patch_subgrid_write()
    cfg = load_config()["sfincs"]
    per_cell = int(cfg["subgrid"]["nr_subgrid_pixels"])
    dx, (nmax, mmax) = grid["dx_m"], boundary.shape
    root.mkdir(parents=True, exist_ok=True)
    top = grid["y0"] + nmax * dx

    def tif(name, a, px):
        path = root / name
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            height=a.shape[0],
            width=a.shape[1],
            count=1,
            dtype="float32",
            crs=f"EPSG:{grid['epsg']}",
            transform=from_origin(grid["x0"], top, px, px),
            nodata=-9999.0,
        ) as dst:
            dst.write(a[::-1].astype("float32"), 1)
        return str(path)

    cells = bed.reshape(nmax, per_cell, mmax, per_cell).mean(axis=(1, 3))
    sf = SfincsModel(root=str(root), mode="w+", write_gis=False)
    sf.grid.create(
        x0=grid["x0"],
        y0=grid["y0"],
        dx=dx,
        dy=dx,
        nmax=nmax,
        mmax=mmax,
        rotation=0.0,
        epsg=grid["epsg"],
    )
    sf.elevation.create(elevation_list=[{"elevation": tif("bed_cell.tif", cells, dx)}])
    sf.mask.create_active(include_zmin=-9998.0)
    y = sf.grid.data["dep"].raster.ycoords.values

    def on_grid(a):
        return a if y[1] > y[0] else a[::-1]

    sf.grid.data["mask"].values[:] = np.where(on_grid(boundary), 2, 1)
    da_ini = xr.DataArray(
        on_grid(ini).astype("float32"),
        dims=sf.grid.data["dep"].dims,
        coords=sf.grid.data["dep"].coords,
    )
    da_ini.raster.set_crs(grid["epsg"])
    da_ini.raster.set_nodata(np.nan)
    sf.initial_conditions.create(zsini=da_ini, reproj_method="nearest")
    px = dx / per_cell
    man = tif("manning.tif", manning, px)
    sf.roughness.create(roughness_list=[{"manning": man}])
    sf.config.set("sbgfile", "sfincs_subgrid.nc")
    sf.config.set("advection", int(cfg["advection"]))
    sf.config.set("alpha", float(cfg["alpha"]))
    sf.subgrid.create(
        elevation_list=[{"elevation": tif("bed.tif", bed, px)}],
        roughness_list=[{"manning": man}],
        nr_subgrid_pixels=per_cell,
        nr_levels=int(cfg["subgrid"]["nr_levels"]),
        nrmax=int(cfg["subgrid"]["nrmax"]),
    )
    sf.write()


def run_model(
    skeleton: Path,
    dst: Path,
    hours: float,
    sea: np.ndarray | None,
    inflow: np.ndarray | None,
    faces=(),
    crests_m=(),
    valve_faces=(),
    valve_coef: float = 0.0,
    threads: int = 8,
    sea_xy: tuple = (),
    inflow_xy: tuple = (),
    obs_xy: tuple = (),
) -> None:
    """Run the skeleton in dst; sea and inflow are (time_s, value per point) tables.

    faces and valve_faces are (land cell, water cell) pairs.
    """

    dst.mkdir(parents=True, exist_ok=True)
    rows = []
    skip = {"tref", "tstart", "tstop", "dtmapout", "dtmaxout", "dthisout"}
    skip |= {"baro", "zsini"}
    for k, v in _read_inp(skeleton / "sfincs.inp"):
        if k in skip:
            continue
        if k.endswith("file"):
            v = f"../{skeleton.name}/{v}" if dst.parent == skeleton.parent else v
            f = (dst / v).resolve()
            if not f.exists():
                raise FileNotFoundError(f"{k}: {f}")
        rows.append((k, v))
    inp = dict(_read_inp(skeleton / "sfincs.inp"))
    x0, y0, dx = float(inp["x0"]), float(inp["y0"]), float(inp["dx"])
    shape = (int(inp["nmax"]), int(inp["mmax"]))
    t0 = pd.Timestamp("2000-01-01")
    rows += [
        ("tref", TREF),
        ("tstart", TREF),
        ("tstop", _model_time(t0, hours * 3600.0)),
        ("dtmapout", "3600"),
        ("dtmaxout", "0"),
        ("dthisout", "600"),
        ("baro", "0"),
        ("zsini", "-9999.0"),
    ]
    for name, table, xy in (("bnd", sea, sea_xy), ("src", inflow, inflow_xy)):
        if table is None:
            continue
        series = {"bnd": "bzs", "src": "dis"}[name]
        np.savetxt(dst / f"sfincs.{name}", np.array(xy), fmt="%.1f")
        np.savetxt(dst / f"sfincs.{series}", table, fmt="%.3f")
        rows += [
            (f"{name}file", f"sfincs.{name}"),
            (f"{series}file", f"sfincs.{series}"),
        ]
    if len(obs_xy):  # SFINCS writes sfincs_his.nc (valve discharge) only with points
        lines = [f"{x:.1f} {y:.1f} 'obs{k}'" for k, (x, y) in enumerate(obs_xy)]
        (dst / "sfincs.obs").write_text("\n".join(lines) + "\n")
        rows.append(("obsfile", "sfincs.obs"))
    if len(faces):
        write_weir(dst / "sfincs.weir", faces, crests_m, x0, y0, dx)
        rows.append(("weirfile", "sfincs.weir"))
    if len(valve_faces):
        wet = np.zeros(shape, bool)
        for _, w in valve_faces:
            wet[w] = True
        write_valve_file(
            dst / "sfincs.drn",
            valve_faces,
            wet,
            np.ones(shape, bool),
            lambda c: (x0 + (c[1] + 0.5) * dx, y0 + (c[0] + 0.5) * dx),
            valve_coef,
        )
        rows.append(("drnfile", "sfincs.drn"))
    _write_inp(dst / "sfincs.inp", rows)
    run_sfincs_subprocess(
        site_path("sfincs_exe"), dst, RUN_TIMEOUT_S, log, dst.name, n_threads=threads
    )
    if not (dst / "sfincs_map.nc").exists():
        raise RuntimeError(f"{dst}: no sfincs_map.nc")


# ── forcing ──


def discharge_m3s(case: dict, t_hr: np.ndarray, river_event: bool) -> np.ndarray:
    r, t = case["river"], case["time"]
    q = np.full(t_hr.shape, float(r["mean_m3s"]))
    if not river_event:
        return q
    tau = t_hr - (t["spinup_hr"] + t["lead_hr"])
    limb = np.where(tau < 0, r["rise_hr"], r["fall_hr"])
    f = np.where(np.abs(tau) < limb, 0.5 * (1 + np.cos(np.pi * tau / limb)), 0.0)
    return q + f * (r["peak_m3s"] - r["mean_m3s"])


def sea_level_m(case: dict, t_hr: np.ndarray, surge_event: bool) -> np.ndarray:
    s, t = case["sea"], case["time"]
    tau = t_hr - (t["spinup_hr"] + t["lead_hr"])
    z = s["tide_amplitude_m"] * np.cos(2 * np.pi * tau / s["tide_period_hr"])
    if surge_event:
        w = s["surge_half_window_hr"]
        f = np.where(np.abs(tau) < w, np.cos(0.5 * np.pi * tau / w) ** 2, 0.0)
        z = z + f * (s["peak_m"] - s["tide_amplitude_m"])
    return z


def duration_hr(case: dict) -> float:
    t = case["time"]
    return t["spinup_hr"] + t["lead_hr"] + t["after_hr"]


# ── gravity floor ──


def gravity_floor(
    bed: np.ndarray, protected: np.ndarray, outlet_level: dict[Cell, float]
) -> np.ndarray:
    """Return per protected cell the lowest level gravity can drain it to (priority flood).

    outlet_level: lowest level (m) at which water leaves each outlet cell
    (valve: the outside water level; weir: its crest). A cell's floor is the
    lowest over all paths to an outlet of the highest bed or outlet level on
    the path; cells without a path get inf.
    """
    out = np.full(bed.shape, np.inf)
    heap = [(max(z, float(bed[c])), c) for c, z in outlet_level.items() if protected[c]]
    heapq.heapify(heap)
    while heap:
        z, (n, m) = heapq.heappop(heap)
        if z >= out[n, m]:
            continue
        out[n, m] = z
        for c in ((n + 1, m), (n - 1, m), (n, m + 1), (n, m - 1)):
            if (
                0 <= c[0] < bed.shape[0]
                and 0 <= c[1] < bed.shape[1]
                and protected[c]
                and max(z, float(bed[c])) < out[c]
            ):
                heapq.heappush(heap, (max(z, float(bed[c])), c))
    return out


def river_crests(level_on_river: np.ndarray, faces, coastal_crest_m: float):
    """Return each face's crest: the confined level of its water cell, at least the coastal crest."""
    return [
        float(ceil_crest(max(coastal_crest_m, float(level_on_river[w]))))
        for _, w in faces
    ]
