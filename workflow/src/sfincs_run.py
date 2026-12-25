"""Run the SFINCS binary, hand-write sfincs.inp files and place discharge points.

Used by every rule that executes SFINCS. sfincs.inp files that borrow geometry
from another model directory (14_build_sfincs.py, 13a_run_spinup.py) are written
by hand because HydroMT's get_set_file_variable absolutizes any file reference
outside the model root instead of keeping a relative ../ path.
"""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
import sys
import threading
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, NoReturn

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import LineString
from src.geometry import snap_points_into_region
from src.raster import restrict_water_level_boundary_to_sea
from src.river_burn import channel_cells_on_mesh, snap_points_to_centerline_cells
from src.river_exit import sea_bnd_indices
from src.river_network import _as_linestring, normalize_reach_id

if TYPE_CHECKING:
    import xarray as xr
    from src.grid import Mesh

logger = logging.getLogger(__name__)


def event_timeline(
    start_hr: float,
    surge_ramp_hr: float,
    surge_before_hr: float,
    surge_after_hr: float,
    surge_travel_hr: float,
    river_lead_hr: float,
    river_tail_hr: float,
    lag_hr: float,
    surge_event: bool,
    river_event: bool,
) -> tuple[float, float, float]:
    """Return (surge peak, river peak, end) in hours of an event run's forcing.

    start_hr: the restart. Surge part: the boundary blends from the calm level
    over surge_ramp_hr, then surge_before_hr to the peak and surge_after_hr
    after it (src.surge.surge_event_window), then surge_travel_hr for that
    peak to reach the main mouth. River part:
    river_lead_hr from the start of its ramp from the mean to its peak at the
    inflow, river_tail_hr from that peak until the event has passed the mouth
    (falling limb + travel). With both events lag_hr = river peak - surge peak,
    so both peaks reach the main mouth together; the part that needs more time
    before its peak starts at the restart, the other is padded with mean
    conditions (mean discharge; tide). The run ends when the later part ends.
    Without either event the surge part's timing holds (tide, mean discharge).
    """
    surge_lead_hr = surge_ramp_hr + surge_before_hr
    if surge_event and river_event:
        surge_hr = start_hr + max(surge_lead_hr, river_lead_hr - lag_hr)
        river_hr = surge_hr + lag_hr
    elif river_event:
        river_hr = surge_hr = start_hr + river_lead_hr
    else:
        river_hr = surge_hr = start_hr + surge_lead_hr
    end_hr = start_hr
    if surge_event or not river_event:
        end_hr = surge_hr + surge_after_hr + surge_travel_hr
    if river_event:
        end_hr = max(end_hr, river_hr + river_tail_hr)
    return surge_hr, river_hr, end_hr


def parse_sfincs_inp(path: str | Path) -> dict[str, str]:
    """Parse a sfincs.inp file into a lowercased {key: value} dict.

    The format is plain ``key = value`` lines; comments start with ``!``.
    """
    cfg: dict[str, str] = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if "=" in line and not line.startswith("!"):
                key, _, val = line.partition("=")
                cfg[key.strip().lower()] = val.strip()
    return cfg


def read_boundary_forcing(sfincs_root: str | Path) -> dict:
    """Return the water-level and discharge boundary timeseries a SFINCS run reads.

    Keys: wl_times, wl_m (open-sea point, time; river exits left out), q_times, q_m3s (crossing, time;
    read_discharge_by_crossing), tstart, tstop. Times are datetimes counted
    from tref; a run without a bzsfile or disfile gets empty arrays for it. The files may run past tstop (the
    spin-up writes its whole series once and runs it in chunks).
    """
    root = Path(sfincs_root)
    cfg = parse_sfincs_inp(root / "sfincs.inp")
    tref = pd.to_datetime(cfg["tref"], format="%Y%m%d %H%M%S")

    def _series(key: str) -> tuple[pd.DatetimeIndex, np.ndarray]:
        if not cfg.get(key):
            return pd.DatetimeIndex([]), np.empty((0, 0))
        table = np.loadtxt(root / cfg[key], ndmin=2)
        return tref + pd.to_timedelta(table[:, 0], unit="s"), table[:, 1:].T

    wl_times, wl_m = _series("bzsfile")
    wl_m = wl_m[sea_bnd_indices(root, wl_m.shape[0])]
    if cfg.get("disfile"):
        q_s, q_m3s = read_discharge_by_crossing(root)
        q_times = tref + pd.to_timedelta(q_s, unit="s")
    else:
        q_times, q_m3s = pd.DatetimeIndex([]), np.empty((0, 0))
    return {
        "wl_times": wl_times,
        "wl_m": wl_m,
        "q_times": q_times,
        "q_m3s": q_m3s,
        "tstart": pd.to_datetime(cfg["tstart"], format="%Y%m%d %H%M%S"),
        "tstop": pd.to_datetime(cfg["tstop"], format="%Y%m%d %H%M%S"),
    }


def forward_geometry_files(
    cfg: dict[str, str],
    source_root: str | Path,
    dest_root: str | Path,
    exclude: frozenset[str] = frozenset(),
) -> list[str]:
    """Build ``"key = <relative path>"`` lines forwarding ``cfg``'s ``*file`` entries.

    ``cfg`` is ``source_root``'s parsed sfincs.inp; paths are made relative to
    ``dest_root`` with os.path.relpath. Skips keys in ``exclude`` (typically
    {"rstfile"}) and entries whose target is missing or a 0-byte placeholder
    (e.g. sfincs_subgrid.nc/sfincs.weir when that feature is disabled).
    """
    source_root = Path(source_root)
    dest_root = Path(dest_root)
    lines = []
    for key, value in cfg.items():
        if not key.endswith("file") or key in exclude:
            continue
        fpath = source_root / value
        if fpath.exists() and fpath.stat().st_size > 0:
            rel = os.path.relpath(fpath, start=dest_root)
            lines.append(f"{key:<20} = {rel}")
    return lines


FORCING_FILE_KEYS = ("bndfile", "bzsfile", "srcfile", "disfile", "netsrcdisfile")
# SFINCS writes sfincs.toml.drn beside the sfincs.drn it reads, so every run gets
# its own copy instead of a reference into a shared skeleton.
COPIED_FILE_KEYS = ("drnfile",)


def copy_geometry_files(
    cfg: dict[str, str],
    source_root: str | Path,
    dest_root: str | Path,
    keys: Sequence[str],
) -> list[str]:
    """Copy ``cfg``'s ``keys`` files into ``dest_root``; return their sfincs.inp lines.

    Missing and 0-byte targets are skipped, as in forward_geometry_files.
    """
    dest_root = Path(dest_root)
    lines = []
    for key in keys:
        if key not in cfg:
            continue
        src = Path(source_root) / cfg[key]
        if not src.exists() or src.stat().st_size == 0:
            continue
        dst = dest_root / src.name
        if src.resolve() != dst.resolve():
            shutil.copy2(src, dst)
        lines.append(f"{key:<20} = {src.name}")
    return lines


def write_sfincs_inp(
    path: str | Path,
    skeleton_cfg: dict[str, str],
    skeleton_root: str | Path,
    settings: dict[str, object],
    files: dict[str, object],
    exclude_files: frozenset[str] = frozenset(),
) -> Path:
    """Write sfincs.inp: skeleton scalars, skeleton geometry files, ``settings``, ``files``.

    Hand-written because HydroMT makes paths outside the model root absolute.
    Skeleton scalars are copied unless ``settings`` sets them; skeleton ``*file``
    entries are re-pointed relative to ``path``'s directory, except rstfile, the
    forcing files and ``exclude_files``, and the COPIED_FILE_KEYS files are copied
    next to ``path``. ``files`` holds the file entries the caller wrote next to
    ``path`` (forcing, adapted components); falsy values are skipped.
    """
    path = Path(path)
    exclude = (
        frozenset({"rstfile", *FORCING_FILE_KEYS, *COPIED_FILE_KEYS}) | exclude_files
    )
    lines = [
        f"{k:<20} = {v}"
        for k, v in skeleton_cfg.items()
        if not k.endswith("file") and k not in settings
    ]
    lines += forward_geometry_files(
        skeleton_cfg, skeleton_root, path.parent, exclude=exclude
    )
    lines += copy_geometry_files(
        skeleton_cfg,
        skeleton_root,
        path.parent,
        [k for k in COPIED_FILE_KEYS if k not in exclude_files],
    )
    lines += [f"{k:<20} = {v}" for k, v in settings.items()]
    lines += [f"{k:<20} = {v}" for k, v in files.items() if v]
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


# Farthest a crossing's sources move along its reach to find a cross-section
# whose full channel width lies in active cells.
MAX_SOURCE_SHIFT_M = 2000.0


def _cross_section_cells(
    line: LineString,
    along_m: float,
    width_m: float,
    transform,
    shape: tuple[int, int],
    resolution_m: float,
) -> tuple[shapely.Point, np.ndarray]:
    # Grid cells (row, col) under the channel-normal segment of length width_m
    # centred on the reach at along_m; at least the centre cell.
    half_step = min(resolution_m / 2.0, line.length / 2.0)
    a = line.interpolate(max(along_m - half_step, 0.0))
    b = line.interpolate(min(along_m + half_step, line.length))
    centre = line.interpolate(along_m)
    tangent = np.array([b.x - a.x, b.y - a.y])
    norm = np.hypot(*tangent)
    normal = np.array([-tangent[1], tangent[0]]) / norm if norm > 0 else np.zeros(2)
    half = width_m / 2.0
    n_samples = max(2, int(np.ceil(2.0 * half / (resolution_m / 4.0))) + 1)
    offsets = np.linspace(-half, half, n_samples)
    xs = centre.x + offsets * normal[0]
    ys = centre.y + offsets * normal[1]
    cols, rows = ~transform * (xs, ys)
    rc = np.column_stack([np.floor(rows), np.floor(cols)]).astype(int)
    inside = (
        (rc[:, 0] >= 0)
        & (rc[:, 0] < shape[0])
        & (rc[:, 1] >= 0)
        & (rc[:, 1] < shape[1])
    )
    if not inside.all():
        # A cell outside the grid is never active: keep it as (-1, -1).
        rc[~inside] = -1
    return centre, np.unique(rc, axis=0)


def full_width_source_cells(
    line: LineString,
    start_m: float,
    width_m: float,
    active: np.ndarray,
    transform,
    resolution_m: float,
    max_shift_m: float = MAX_SOURCE_SHIFT_M,
) -> tuple[shapely.Point, np.ndarray, float, bool]:
    """Nearest cross-section of a reach whose full channel width lies in active cells.

    Searches the reach line from start_m in both directions in steps of one
    cell, nearest first, up to max_shift_m. A source cell with inactive faces
    and the whole discharge in one cell pile water up: basin 1248635's Rhine
    inflow (17,417 m3/s) held 43-66 m over a -6 m bed. Returns (centre point,
    active cells (row, col), shift along the reach (m), full); without a full
    cross-section within max_shift_m, the one with the most active cells
    (nearest on ties) and full=False.
    """
    steps = int(np.floor(max_shift_m / resolution_m))
    best = None
    for k in range(steps + 1):
        for sign in (1,) if k == 0 else (1, -1):
            s = start_m + sign * k * resolution_m
            if s < 0.0 or s > line.length:
                continue
            centre, rc = _cross_section_cells(
                line, s, width_m, transform, active.shape, resolution_m
            )
            ok = (rc[:, 0] >= 0) & active[
                np.maximum(rc[:, 0], 0), np.maximum(rc[:, 1], 0)
            ]
            if ok.all():
                return centre, rc, s - start_m, True
            if ok.any() and (best is None or ok.sum() > best[1][:, 0].size):
                best = (centre, rc[ok], s - start_m)
    if best is None:
        raise RuntimeError(
            f"no active cell within {max_shift_m:g} m of the source along its reach"
        )
    return best[0], best[1], best[2], False


def source_water_cells(
    mesh: Mesh, rivers: gpd.GeoDataFrame, landuse_on_grid: str | Path
) -> np.ndarray:
    """Per mesh cell: channel (any pixel under a ``rivers`` 'width' buffer) or sea (most frequent land use).

    The cells a crossing's discharge may enter (``place_discharge_points``'s mesh_water).
    """
    from src.landuse import LANDUSE_SEA_CODE
    from src.mesh_paint import PaintGrid

    paint = PaintGrid(mesh)
    sea = paint.sample_raster(landuse_on_grid, "mode") == LANDUSE_SEA_CODE
    return channel_cells_on_mesh(rivers, "width", paint) | sea


def _mesh_source_cells(
    mesh: Mesh,
    water: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    cell_m: float,
    index: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    half = 0.5 * cell_m
    inside = np.zeros(mesh.n_cells, dtype=bool)
    for x, y in zip(xs, ys):
        inside |= (np.abs(mesh.x - x) < half) & (np.abs(mesh.y - y) < half)
    cells = np.flatnonzero(inside & water & mesh.active)
    if cells.size == 0:
        raise RuntimeError(
            f"crossing {index}: no water cell of the mesh under its source cells"
        )
    area = mesh.size[cells] ** 2
    return mesh.x[cells], mesh.y[cells], area / area.sum()


def place_discharge_points(
    sf,
    crossings: gpd.GeoDataFrame,
    discharge: pd.DataFrame,
    centerline_cells: gpd.GeoDataFrame,
    reach_ids: Sequence[str | None],
    resolution_m: float,
    rivers: gpd.GeoDataFrame,
    mesh_water: tuple[Mesh, np.ndarray] | None = None,
) -> gpd.GeoDataFrame:
    """Spread each river crossing's discharge over a full channel cross-section; add to ``sf``.

    ``crossings`` is EPSG:4326 with an 'index' column; ``discharge`` (m3/s) has
    one column per crossing row, in row order. Each crossing snaps to a
    centreline cell of its own reach (``centerline_cells`` from
    river_burn.build_centerline_cells_regular on the model grid); crossings
    farther than one cell outside the active region are dropped. A kept
    crossing's discharge is split evenly over the active cells under the
    nearest channel-normal cross-section of ``width`` (``rivers``: model CRS,
    'reach_id', 'width' in m) that lies wholly in active cells
    (full_width_source_cells). Its sources are named ``src{index}_{k}``;
    read_discharge_by_crossing sums them back. Returns the kept crossings
    (EPSG:4326) at their cross-section centre, with 'n_source_cells' and
    'source_shift_m'; raises RuntimeError when none remain.
    mesh_water (mesh, water flag per mesh cell): the crossing's discharge goes
    instead to every water cell whose centre lies in one of its regular cells,
    in proportion to cell area, so a refined channel gets the same footprint and
    inflow per area and no source sits in a bank cell.
    """
    snapped = snap_points_to_centerline_cells(
        crossings.to_crs(sf.crs),
        centerline_cells,
        reach_ids=reach_ids,
        resolution_m=resolution_m,
    )
    region_wgs84 = sf.grid.region.to_crs("EPSG:4326").geometry.union_all()
    _, keep_mask = snap_points_into_region(
        snapped.to_crs("EPSG:4326"), region_wgs84, float(resolution_m) / 111_000.0
    )
    n_outside = int((~keep_mask).sum())
    if n_outside:
        logger.warning(
            f"{n_outside}/{len(crossings)} discharge crossing(s) outside the active SFINCS region -- skipped"
        )
    if not keep_mask.any():
        raise RuntimeError(
            "All discharge crossings fall outside the active SFINCS region"
        )

    reaches = rivers.assign(
        _rid=[normalize_reach_id(r) for r in rivers["reach_id"]]
    ).set_index("_rid")
    mask_da = sf.grid.data["mask"]
    active = mask_da.values == 1
    transform = mask_da.raster.transform
    q_all = discharge.to_numpy()
    used: set[tuple[int, int]] = set()
    loc_rows, series, kept_rows = [], [], []
    for i in np.flatnonzero(keep_mask):
        crossing = snapped.iloc[i]
        reach = reaches.loc[crossing["snapped_reach_id"]]
        if isinstance(reach, pd.DataFrame):
            reach = reach.iloc[0]
        line = _as_linestring(reach.geometry)
        width_m = float(reach["width"])
        centre, cells, shift_m, full = full_width_source_cells(
            line,
            float(line.project(crossing.geometry)),
            width_m,
            active,
            transform,
            float(resolution_m),
        )
        cells = np.array([rc for rc in map(tuple, cells) if rc not in used])
        if cells.size == 0:
            raise RuntimeError(
                f"crossing {crossing['index']}: every source cell is taken by another crossing"
            )
        used.update(map(tuple, cells))
        if not full:
            logger.warning(
                f"crossing {crossing['index']} (reach {crossing['snapped_reach_id']}): no cross-section "
                f"of the full {width_m:.0f} m width in active cells within {MAX_SOURCE_SHIFT_M:g} m; "
                f"{len(cells)} active cell(s) at {shift_m:+.0f} m along the reach"
            )
        xs, ys = transform * (cells[:, 1] + 0.5, cells[:, 0] + 0.5)
        weights = np.full(len(xs), 1.0 / len(xs))
        if mesh_water is not None:
            xs, ys, weights = _mesh_source_cells(
                *mesh_water,
                np.asarray(xs),
                np.asarray(ys),
                float(resolution_m),
                int(crossing["index"]),
            )
        for k, (x, y, w) in enumerate(zip(xs, ys, weights)):
            loc_rows.append(
                {
                    "name": f"src{int(crossing['index'])}_{k}",
                    "geometry": shapely.Point(x, y),
                }
            )
            series.append(q_all[:, i] * w)
        kept_rows.append(
            {
                **crossing.drop(["geometry", "row", "col"]).to_dict(),
                "n_source_cells": len(cells),
                "source_shift_m": shift_m,
                "geometry": centre,
            }
        )
    locations = gpd.GeoDataFrame(loc_rows, crs=sf.crs)
    locations["index"] = np.arange(len(locations))
    timeseries = pd.DataFrame(
        np.column_stack(series), index=discharge.index, columns=locations["index"]
    )
    # SFINCS v2.5.0 splits sfincs.src lines on whitespace and stops on
    # hydromt's default point names ("Point 001").
    sf.discharge_points.create(timeseries=timeseries, locations=locations)
    kept = gpd.GeoDataFrame(kept_rows, crs=sf.crs).to_crs("EPSG:4326")
    logger.info(
        "Discharge sources per crossing (index: cells, shift m): "
        f"{ {int(r['index']): (int(r['n_source_cells']), round(float(r['source_shift_m']))) for _, r in kept.iterrows()} }"
    )
    return kept


def crossing_of_source(name: str) -> str:
    """Crossing a source name belongs to: 'src3_2' -> 'src3'; any other name is its own."""
    head, sep, tail = name.rpartition("_")
    return head if sep and tail.isdigit() else name


def read_discharge_by_crossing(
    sfincs_root: str | Path,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (time s, discharge m3/s (crossing, time)) of a run, summed per river crossing.

    Columns of sfincs.dis are grouped by their sfincs.src names
    (crossing_of_source), in order of first appearance; without a srcfile,
    each column is a crossing.
    """
    root = Path(sfincs_root)
    cfg = parse_sfincs_inp(root / "sfincs.inp")
    table = np.loadtxt(root / cfg["disfile"], ndmin=2)
    src_path = root / cfg["srcfile"] if cfg.get("srcfile") else None
    if src_path is None or not src_path.exists():
        return table[:, 0], table[:, 1:].T
    rows = [line.split() for line in src_path.read_text().splitlines() if line.strip()]
    # An unnamed source is a crossing of its own.
    names = [
        r[2].strip('"') if len(r) > 2 else f"unnamed{i}" for i, r in enumerate(rows)
    ]
    if len(names) != table.shape[1] - 1:
        raise ValueError(
            f"{root}: {len(names)} source(s) in {cfg['srcfile']} but "
            f"{table.shape[1] - 1} discharge column(s) in {cfg['disfile']}"
        )
    groups = list(dict.fromkeys(crossing_of_source(n) for n in names))
    q = np.zeros((len(groups), table.shape[0]))
    for col, n in enumerate(names):
        q[groups.index(crossing_of_source(n))] += table[:, col + 1]
    return table[:, 0], q


# Crest (and par1) format of sfincs.weir: 1 cm, the precision every crest is
# rounded to (src.surge.ceil_crest).
WEIR_Z_FMT = "%.2f"


def read_weir_file(path: str | Path) -> gpd.GeoDataFrame:
    """Read an ASCII sfincs.weir into one row per segment; `elevation` = highest crest.

    Every segment this repo writes has the same crest on both vertices.
    No CRS is set; the caller sets it.
    """
    lines = [ln for ln in Path(path).read_text().splitlines() if ln.strip()]
    geoms, crests, i = [], [], 0
    while i < len(lines):
        n_pts = int(lines[i + 1].split()[0])
        pts = np.array(
            [[float(v) for v in ln.split()] for ln in lines[i + 2 : i + 2 + n_pts]]
        )
        geoms.append(LineString(pts[:, :2]))
        crests.append(float(pts[:, 2].max()))
        i += 2 + n_pts
    return gpd.GeoDataFrame({"elevation": crests}, geometry=geoms)


def read_face_zmin(subgrid_path: str | Path, mesh: Mesh) -> np.ndarray:
    """Return SFINCS's subgrid face minimum level (uv_zmin) per mesh face, NaN next to inactive cells.

    Reads a quadtree table, whose uv points are the mesh faces in ``Mesh`` order;
    ``PaintGrid.paint_faces`` puts them on a raster.
    """
    import xarray as xr

    with xr.open_dataset(subgrid_path) as ds:
        uv_zmin = ds["uv_zmin"].values.ravel().astype(np.float32)
    if uv_zmin.size != mesh.n_faces:
        raise ValueError(
            f"{subgrid_path}: {uv_zmin.size} faces, the mesh {mesh.n_faces}"
        )
    both = mesh.active[mesh.face_a] & mesh.active[mesh.face_b]
    return np.where(both, uv_zmin, np.float32(np.nan))


def write_weir_file(sf) -> Path | None:
    """Rewrite ``sf``'s sfincs.weir with crests rounded to 1 cm.

    ``sf.weirs.write()`` writes them to the millimetre (``fmt_z`` "%.3f").
    SFINCS honours crests to the millimetre (one weir in a flat basin: crests of
    0.430 and 0.437 m start overtopping 7 mm of water level apart). Call AFTER
    ``sf.write()`` / ``sf.weirs.write()``; overwrites their file with the same
    writer and x/y format. Returns None when the model has no weirs.
    """
    from hydromt_sfincs import utils, writers

    if sf.weirs.data is None or sf.weirs.data.empty:
        return None
    path = sf.config.get_set_file_variable(
        key="weirfile", value=None, default="sfincs.weir"
    )
    fmt_xy = "%11.6f" if sf.crs.is_geographic else "%11.1f"
    writers.write_geoms(
        path,
        utils.gdf2linestring(sf.weirs.data),
        stype="weir",
        fmt=fmt_xy,
        fmt_z=WEIR_Z_FMT,
    )
    return Path(path)


def create_active_mask(
    sf,
    include_polygon: gpd.GeoDataFrame,
    river_elevation_max_m: float | None,
    elevation_buffer_m: float,
) -> None:
    """Set the active mask to cells inside include_polygon, optionally below a ceiling.

    With river_elevation_max_m given, cells above river_elevation_max_m +
    elevation_buffer_m (m, same datum as the model elevation) stay inactive.
    """
    active_mask_kwargs = {}
    if river_elevation_max_m is not None:
        clip_elevation_m = river_elevation_max_m + elevation_buffer_m
        active_mask_kwargs = {"include_zmax": clip_elevation_m}
    sf.mask.create_active(include_polygon=include_polygon, **active_mask_kwargs)
    logger.info(
        "Active mask created: cells within delta polygon"
        + (
            f" AND below {clip_elevation_m:.1f} m (river max {river_elevation_max_m:.1f} m + "
            f"{elevation_buffer_m:.1f} m buffer)"
            if active_mask_kwargs
            else ""
        )
    )


def set_sea_and_outflow_boundaries(
    sf,
    landuse_on_grid: np.ndarray,
    n_outflow_points: int,
    outflow_buffer_m: float,
) -> None:
    """Set water-level boundary cells on open sea, then the delta outflow boundary.

    Water-level cells (mask=2) are kept only where landuse_on_grid == 200;
    raises ValueError when none remain. With n_outflow_points > 0, cells within
    outflow_buffer_m (m) of the data-catalogue source
    "local_delta_outflow_points" become water-level boundary cells (mask=2) too,
    held at a river exit's rating level (src.river_exit.add_exit_levels).
    """
    # reset_bounds=False: create_active just built a fresh 0/1 mask, and hydromt's
    # create_boundary with reset_bounds=True and no polygon/elevation filter only
    # resets and returns -- it would set no boundary cells at all.
    sf.mask.create_boundary(btype="waterlevel", reset_bounds=False)
    bnd_mask, n_bnd_on_land = restrict_water_level_boundary_to_sea(
        sf.grid.data["mask"].values, landuse_on_grid
    )
    if not (bnd_mask == 2).any():
        raise ValueError(
            "No water-level boundary cell on open sea (landuse_on_grid == 200) at the "
            "active-domain edge -- check the active mask and landuse_on_grid.tif."
        )
    sf.grid.data["mask"].values[:] = bnd_mask
    logger.info(
        f"Waterlevel boundary set: {int((bnd_mask == 2).sum())} edge cell(s) on open sea -> mask=2 "
        f"({n_bnd_on_land} edge cell(s) on land use != 200 left as normal active cells)"
    )

    # reset_bounds=False overrides cells the water-level step claimed: an inland
    # truncation must not be forced to the coastal baseline. The buffer makes each
    # point capture at least one cell.
    if n_outflow_points:
        sf.mask.create_boundary(
            btype="waterlevel",
            include_polygon="local_delta_outflow_points",
            include_polygon_buffer=outflow_buffer_m,
            reset_bounds=False,
        )
        logger.info(
            f"Outflow boundary set: {n_outflow_points} delta-outline "
            f"crossing(s), {outflow_buffer_m:.0f} m buffer -> mask=2 (river exit level)"
        )


def run_sfincs_subprocess(
    sfincs_exe: str | Path,
    cwd: str | Path,
    timeout_s: float,
    log,
    label: str = "SFINCS run",
    n_threads: int | None = None,
) -> None:
    """Run the SFINCS binary in ``cwd`` with a wall-clock timeout, streaming its output.

    stdout/stderr go line by line to ``log`` (info/warning) and the terminal.
    ``cwd`` is where SFINCS resolves its relative file references. ``label`` is
    used only in error messages. ``n_threads`` sets OMP_NUM_THREADS for the
    subprocess only; SFINCS defaults to 1 thread when it is unset, so pass
    ``snakemake.threads`` (rule threads from config ``resources``).
    None/0 leaves the environment unchanged.
    Raises RuntimeError on timeout or non-zero exit code.
    """
    sfincs_exe = Path(sfincs_exe).resolve()
    log.info(f"Running {label}: {sfincs_exe}")

    env = None
    if n_threads:
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(int(n_threads))
        log.info(f"{label}: OMP_NUM_THREADS={n_threads}")

    proc = subprocess.Popen(
        [str(sfincs_exe)],
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,  # line-buffered
        env=env,
    )

    def _forward(pipe, log_fn):
        for line in pipe:
            line = line.rstrip()
            if line:
                log_fn(f"[sfincs] {line}")
                print(f"[sfincs] {line}", file=sys.stderr, flush=True)

    t_out = threading.Thread(target=_forward, args=(proc.stdout, log.info))
    t_err = threading.Thread(target=_forward, args=(proc.stderr, log.warning))
    t_out.start()
    t_err.start()

    # Wait before joining the reader threads: join() blocks until SFINCS closes
    # its pipes, which would make the timeout unreachable. Killing the process
    # closes its pipes, so the threads finish and join() returns.
    try:
        proc.wait(timeout=timeout_s)
    except subprocess.TimeoutExpired:
        proc.kill()
        t_out.join()
        t_err.join()
        raise RuntimeError(f"{label} exceeded {timeout_s}s timeout")

    t_out.join()
    t_err.join()

    if proc.returncode != 0:
        raise RuntimeError(f"{label} failed with exit code {proc.returncode}")


def level_reversal_m(zs: np.ndarray) -> np.ndarray:
    """Return per cell the largest back-and-forth swing of its water level (m).

    zs is (time, cell). Three consecutive output steps that alternate in sign
    (up-down-up or down-up-down) count with the smallest of the three. A
    steady rise or fall, such as a flood front filling the channel, and a
    single dip or overshoot that then recovers count 0. A cell whose level
    turns non-finite after a finite start gets inf.
    """
    zs = np.asarray(zs, dtype=float)
    d = np.diff(zs, axis=0)
    sgn = np.sign(d)
    flip = (sgn[1:-1] * sgn[:-2] < 0) & (sgn[2:] * sgn[1:-1] < 0)
    step = np.minimum(np.minimum(np.abs(d[:-2]), np.abs(d[1:-1])), np.abs(d[2:]))
    rev = np.where(flip, step, 0.0)
    out = np.nanmax(rev, axis=0, initial=0.0)
    broke = np.isfinite(zs[0]) & ~np.isfinite(zs).all(axis=0)
    return np.where(broke, np.inf, out)


def river_cells(mesh: Mesh, rivers: gpd.GeoDataFrame, spacing_m: float) -> np.ndarray:
    """Return the mesh cells the river lines run through, ascending.

    ``rivers`` is in the mesh's CRS; lines are sampled every ``spacing_m``
    and samples outside the mesh are dropped.
    """
    pts = np.array(
        [
            line.interpolate(d).coords[0]
            for line in rivers.geometry
            if line is not None and not line.is_empty
            for d in np.arange(0.0, line.length, spacing_m)
        ]
    )
    cells = (
        mesh.locate(pts[:, 0], pts[:, 1]) if len(pts) else np.empty(0, dtype=np.int64)
    )
    cells = np.unique(cells[cells >= 0])
    if not cells.size:
        raise ValueError("river_cells: no river line inside the mesh")
    return cells


def _river_zs(run_dir: Path, rivers: gpd.GeoDataFrame, spacing_m: float, inp: dict):
    """Hourly zs (time, cell) on the river-network cells, their mesh and cells, and time."""
    import xarray as xr
    from src.sfincs_map import MapCells, model_mesh

    mesh = model_mesh(run_dir)
    cells = river_cells(mesh, rivers.to_crs(epsg=int(inp["epsg"])), spacing_m)
    with xr.open_dataset(run_dir / "sfincs_map.nc") as ds:
        zs = MapCells(ds, mesh).read(ds, "zs", cells)
        return zs.values, mesh, cells, zs["time"].values


def river_network_stability(
    run_dir: str | Path,
    rivers: gpd.GeoDataFrame,
    reversal_max_m: float,
    spacing_m: float = 50.0,
) -> dict:
    """Return the hourly level-swing check of one finished run on the river-network cells.

    Keys: alpha (from the run's sfincs.inp), max_swing_m, cells_over (cells
    whose swing exceeds reversal_max_m), cells, x/y of the worst cell (model
    CRS), unstable. Reads only the river cells of sfincs_map.nc, which must
    hold hourly maps (sfincs.simulation.dtmapout 3600).
    """
    run_dir = Path(run_dir)
    inp = parse_sfincs_inp(run_dir / "sfincs.inp")
    zs, mesh, cells, _ = _river_zs(run_dir, rivers, spacing_m, inp)
    reversal = level_reversal_m(zs)
    worst = int(np.argmax(np.nan_to_num(reversal, nan=-1.0)))
    cells_over = int((reversal > reversal_max_m).sum())
    return {
        "alpha": float(inp["alpha"]),
        "max_swing_m": float(reversal[worst]),
        "cells_over": cells_over,
        "cells": int(reversal.size),
        "x": float(mesh.x[cells[worst]]),
        "y": float(mesh.y[cells[worst]]),
        "unstable": bool(cells_over > 0),
    }


def remaining_rise_m(window_means_m: np.ndarray, ratio_max: float) -> np.ndarray:
    """Return per cell the rise still to come after the last of three window means.

    window_means_m: (3, cells), means over consecutive equal windows, oldest
    first. The rise is taken to shrink geometrically: with the last two
    increments d1, d2 and ratio r = d2 / d1, the rest is max(d2, 0) r / (1 - r).
    r is clipped to [0, ratio_max], and set to ratio_max where d1 <= 0, so a
    cell whose rise does not shrink counts at most ratio_max / (1 - ratio_max)
    times its last increment. Falling cells give 0.
    """
    d2, r = _rise_ratio(window_means_m, ratio_max)
    return np.where(np.isfinite(d2), np.maximum(d2, 0.0) * r / (1.0 - r), np.nan)


def _rise_ratio(
    window_means_m: np.ndarray, ratio_max: float
) -> tuple[np.ndarray, np.ndarray]:
    if not 0.0 < ratio_max < 1.0:
        raise ValueError(f"ratio_max must lie in (0, 1), got {ratio_max}")
    m = np.asarray(window_means_m, dtype=float)
    if m.shape[0] != 3:
        raise ValueError(f"expected 3 window means, got {m.shape[0]}")
    d1, d2 = m[1] - m[0], m[2] - m[1]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(d1 > 0, d2 / d1, ratio_max)
    return d2, np.clip(r, 0.0, ratio_max)


def update_sfincs_inp(
    path: str | Path, updates: dict[str, object], drop: Sequence[str] = ()
) -> None:
    """Set keys of an existing sfincs.inp in place, remove those in drop, append new ones."""
    path = Path(path)
    todo = {k.lower(): v for k, v in updates.items()}
    gone = {k.lower() for k in drop}
    lines = []
    for line in path.read_text().splitlines():
        key = (
            line.partition("=")[0].strip().lower()
            if "=" in line and not line.lstrip().startswith("!")
            else None
        )
        if key in gone:
            continue
        if key in todo:
            line = f"{key:<21}= {todo.pop(key)}"
        lines.append(line)
    lines += [f"{k:<21}= {v}" for k, v in todo.items()]
    path.write_text("\n".join(lines) + "\n")


def river_network_steady(
    run_dir: str | Path,
    rivers: gpd.GeoDataFrame,
    window_hr: float,
    tol_m: float,
    spacing_m: float = 50.0,
) -> dict:
    """Return whether the river-network levels of a finished run have settled at its end.

    Per river-network cell the window_hr mean level at the run's end is
    compared with the window_hr mean just before it (rule 11's steady_check,
    in both directions); a change above tol_m in any cell is not steady.
    Keys: max_level_change_m, cells_changing, steady. The map must span at
    least 2 x window_hr.
    """
    run_dir = Path(run_dir)
    inp = parse_sfincs_inp(run_dir / "sfincs.inp")
    zs, _, _, time = _river_zs(run_dir, rivers, spacing_m, inp)
    t_hr = (time - time[0]) / np.timedelta64(1, "h")
    end = t_hr[-1]
    last = t_hr > end - window_hr
    before = (t_hr > end - 2 * window_hr) & ~last
    if not before.any():
        raise ValueError(
            f"river_network_steady: run of {end:g} h is shorter than 2 x window_hr ({window_hr:g} h)"
        )
    change = np.abs(np.nanmean(zs[last], axis=0) - np.nanmean(zs[before], axis=0))
    cells = int(np.nansum(change > tol_m))
    return {
        "max_level_change_m": float(np.nanmax(change)),
        "cells_changing": cells,
        "steady": cells == 0,
    }


def stability_note(row: dict) -> str | None:
    """Return the one-line warning stamped on figures of an unstable run, None if stable.

    row: a stability.csv row (river_network_stability), optionally with
    spinup_unstable, the verdict of the spin-up the run restarts from.
    """
    notes = []
    if row.get("unstable", True):
        notes.append(
            f"hourly level swing {row['max_swing_m']:.2f} m on the river network "
            f"({row['cells_over']} cells, alpha {row['alpha']:g})"
        )
    if not row.get("steady", True):
        notes.append(f"spin-up not steady after {row['spinup_hr']:.0f} h")
    if row.get("spinup_unstable", False):
        notes.append("spin-up unstable or not steady")
    return "Check stability: " + " | ".join(notes) if notes else None


def read_stability(path: str | Path) -> dict:
    """Return the single row of a run's stability.csv (river_network_stability)."""
    df = pd.read_csv(path)
    if len(df) != 1:
        raise ValueError(f"{path}: expected one row, found {len(df)}")
    row = df.iloc[0].to_dict()
    for key in ("unstable", "steady", "spinup_unstable"):
        if key in row:
            row[key] = bool(row[key])
    return row


def stability_metrics(path: str | Path) -> dict:
    """Return the flood_metrics.csv columns of a run's stability.csv.

    unstable is true when the run or the spin-up it restarts from is unstable.
    """
    row = read_stability(path)
    spinup = bool(row.get("spinup_unstable", False))
    return {
        "unstable": bool(row["unstable"]) or spinup,
        "spinup_unstable": spinup,
        "max_swing_m": float(row["max_swing_m"]),
        "alpha": float(row["alpha"]),
    }


def observation_levels(his: xr.Dataset) -> xr.DataArray:
    """Return ``his``'s point_zs, completely dry points at their bed level point_zb.

    SFINCS writes fill (read as NaN) where a point holds at most 0.1 mm of water;
    point_zb is where a dry cell's water surface sits (its lowest subgrid level).
    """
    return his["point_zs"].fillna(his["point_zb"])


def read_observation_levels(run_dir: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Return (hours since tref, water level (n_time, n_points)) of a run's sfincs_his.nc."""
    import xarray as xr

    run_dir = Path(run_dir)
    tref = pd.to_datetime(
        parse_sfincs_inp(run_dir / "sfincs.inp")["tref"], format="%Y%m%d %H%M%S"
    )
    with xr.open_dataset(run_dir / "sfincs_his.nc") as ds:
        t_hr = (pd.to_datetime(ds["time"].values) - tref) / pd.Timedelta(hours=1)
        zs = observation_levels(ds).transpose("time", ...).values
    return np.asarray(t_hr, dtype=float), zs.reshape(len(t_hr), -1)


UNSTABLE_MAP_NAME = "sfincs_map.unstable.nc"


def stop_failed_run(run_dir: str | Path, problem: str, remedy: str) -> NoReturn:
    """Keep the run's map as sfincs_map.unstable.nc and raise RuntimeError.

    Snakemake deletes a failed job's declared outputs; the renamed map stays
    for inspection.
    """
    run_dir = Path(run_dir)
    map_path = run_dir / "sfincs_map.nc"
    kept = run_dir / UNSTABLE_MAP_NAME
    if map_path.exists():
        os.replace(map_path, kept)
    raise RuntimeError(f"{problem} Map kept as {kept}. {remedy}")


def alpha_remedy(basin_id: str, alpha: float) -> str:
    """Return the advice for an unstable run of a basin at alpha."""
    return (
        "Fix the cause at that location (river bed, network geometry, forcing); "
        f"if it cannot be fixed, set sfincs.alpha_overrides: {{{basin_id}: <alpha "
        f"below {alpha:g}>}} in config/config.yml."
    )


def _hourly_forcing(path: Path) -> tuple[np.ndarray, np.ndarray]:
    table = np.loadtxt(path, ndmin=2)
    t_hr, values = table[:, 0] / 3600.0, table[:, 1:]
    hours = np.arange(t_hr[0], t_hr[-1] + 1e-9, 1.0)
    return hours, np.column_stack(
        [np.interp(hours, t_hr, values[:, j]) for j in range(values.shape[1])]
    )


def discharge_kinks(
    hours: np.ndarray, q: np.ndarray, kink_ratio_max: float
) -> list[str]:
    """Return a line per discharge point whose hourly slope changes too abruptly.

    Kink ratio = largest hour-to-hour change of the slope over the largest hourly
    change: 1 at a step or at the corner of a straight ramp, about 2 pi / T for a
    smooth curve of time scale T hours (0.46 for a 6 h half-cosine ramp). Constant
    series pass.
    """
    lines = []
    if q.shape[0] < 3:
        return lines
    d1, d2 = np.abs(np.diff(q, axis=0)), np.abs(np.diff(q, n=2, axis=0))
    for j in range(q.shape[1]):
        if d1[:, j].max() <= 0.0:
            continue
        ratio = d2[:, j].max() / d1[:, j].max()
        if ratio > kink_ratio_max:
            k = int(np.argmax(d2[:, j]))
            lines.append(
                f"discharge point {j + 1}: kink ratio {ratio:.2f} > {kink_ratio_max:g} "
                f"at {hours[k + 1]:g} h (q {q[k, j]:.1f} -> {q[k + 1, j]:.1f} -> {q[k + 2, j]:.1f} m3/s)"
            )
    return lines


def water_level_jumps(
    hours: np.ndarray, zs: np.ndarray, jump_ratio_max: float, jump_min_m: float
) -> list[str]:
    """Return a line per boundary point with an hourly step out of line with its neighbours.

    A step larger than jump_min_m counts when it exceeds jump_ratio_max times
    the larger of the steps before and after it. Tidal turns stay below 2;
    a step from a flat sea is unbounded.
    """
    lines = []
    if zs.shape[0] < 2:
        return lines
    d = np.diff(zs, axis=0)
    pad = np.vstack([np.zeros((1, d.shape[1])), d, np.zeros((1, d.shape[1]))])
    neighbour = np.maximum(np.abs(pad[:-2]), np.abs(pad[2:]))
    big = np.abs(d) > jump_min_m
    ratio = np.where(big, np.abs(d) / np.maximum(neighbour, 1e-12), 0.0)
    for j in range(zs.shape[1]):
        if ratio[:, j].max() > jump_ratio_max:
            k = int(np.argmax(ratio[:, j]))
            lines.append(
                f"water-level point {j + 1}: step {d[k, j]:+.3f} m from {hours[k]:g} to "
                f"{hours[k + 1]:g} h, {min(ratio[k, j], 1e6):.1f} x its neighbours "
                f"(max {jump_ratio_max:g})"
            )
    return lines


def check_forcing_smoothness(run_dir: str | Path, checks: dict) -> list[str]:
    """Log a warning and return a line per discharge kink or water-level jump of a run.

    Reads the disfile and bzsfile of the run's sfincs.inp, interpolated hourly as
    SFINCS interpolates them. checks: sfincs.forcing_checks
    (discharge_kink_ratio_max, water_level_jump_ratio_max, water_level_jump_min_m).
    """
    run_dir = Path(run_dir)
    inp = parse_sfincs_inp(run_dir / "sfincs.inp")
    problems = []
    if "disfile" in inp:
        hours, q = _hourly_forcing(run_dir / inp["disfile"])
        problems += discharge_kinks(hours, q, float(checks["discharge_kink_ratio_max"]))
    if "bzsfile" in inp:
        hours, zs = _hourly_forcing(run_dir / inp["bzsfile"])
        problems += water_level_jumps(
            hours,
            zs,
            float(checks["water_level_jump_ratio_max"]),
            float(checks["water_level_jump_min_m"]),
        )
    if problems:
        logger.warning(
            f"Forcing of {run_dir} is not smooth (hours after tref; "
            "sfincs.forcing_checks):\n  " + "\n  ".join(problems)
        )
    return problems
