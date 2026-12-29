"""Workarounds for the pinned hydromt_sfincs subgrid table: zlib write, fast gap fill, block search, chunked sources, reuse."""

from __future__ import annotations

import functools
import hashlib
import inspect
import logging
import math
import shutil
import textwrap
from importlib.metadata import version
from pathlib import Path

import numpy as np
import xarray as xr

log = logging.getLogger(__name__)

PATCHED_VERSION = "2.0.0"
PATCHED_HYDROMT_VERSION = "1.4.1"
# Lossless; SFINCS v2.3.0 reads it with identical results and about 40% less disk.
SUBGRID_ZLIB_LEVEL = 4
# Dask chunk edge (px) of catalog rasters. Unchunked, every subgrid block's
# clip-and-load decompresses the whole file (3279946: ~10 s of a block's merge,
# ~1.5 s chunked, identical values).
RASTER_CHUNK_PX = 2048


def raster_catalog_entry(path: str | Path) -> dict:
    """Return a data-catalog entry that opens the GeoTIFF at ``path`` in dask chunks."""
    return {
        "data_type": "RasterDataset",
        "uri": str(path),
        "driver": {
            "name": "rasterio",
            "options": {"chunks": {"x": RASTER_CHUNK_PX, "y": RASTER_CHUNK_PX}},
        },
    }


class _ZlibDataset(xr.Dataset):
    """Dataset whose ``to_netcdf`` zlib-compresses every data variable by default."""

    __slots__ = ()

    def to_netcdf(self, *args, **kwargs):
        kwargs.setdefault(
            "encoding",
            {
                v: {"zlib": True, "complevel": SUBGRID_ZLIB_LEVEL}
                for v in self.data_vars
            },
        )
        return super().to_netcdf(*args, **kwargs)


class _ZlibXarray:
    """xarray stand-in whose ``Dataset`` is a _ZlibDataset; everything else is forwarded."""

    def __init__(self, xarray_module):
        self._xr = xarray_module
        self.Dataset = _ZlibDataset

    def __getattr__(self, name):
        return getattr(self._xr, name)


def patch_subgrid_write() -> bool:
    """Make the subgrid netCDF writer zlib-compress every variable.

    hydromt_sfincs 2.0.0 ``SfincsSubgridTable.write_netcdf`` writes the table
    uncompressed. The written values are identical. Applied only to the pinned
    version, since a later release may change the method. Returns whether the
    fix is active.
    """
    from hydromt_sfincs.components.grid import subgrid as subgrid_module

    table = subgrid_module.SfincsSubgridTable
    if getattr(table.write_netcdf, "_zlib_patch", False):
        return True
    installed = version("hydromt_sfincs")
    if installed != PATCHED_VERSION:
        log.warning(
            "hydromt_sfincs %s is not %s: zlib subgrid-write patch not applied; "
            "check whether the release compresses write_netcdf's output",
            installed,
            PATCHED_VERSION,
        )
        return False

    upstream_write = table.write_netcdf

    @functools.wraps(upstream_write)
    def write_netcdf(self, filename=None):
        real_xr = subgrid_module.xr
        subgrid_module.xr = _ZlibXarray(real_xr)
        try:
            return upstream_write(self, filename)
        finally:
            subgrid_module.xr = real_xr

    write_netcdf._zlib_patch = True
    table.write_netcdf = write_netcdf
    log.info("hydromt_sfincs %s: subgrid netCDF written zlib-compressed", installed)
    return True


def patch_nearest_extrapolation() -> bool:
    """Fill the subgrid builder's remaining gaps with a distance transform instead of griddata.

    hydromt_sfincs builds every subgrid block with
    ``interpolate_na(method="rio_idw", extrapolate=True)``; hydromt 1.4.1 then
    fills every pixel left empty, mostly the inactive area outside the delta
    polygon, by ``scipy.interpolate.griddata(method="nearest")`` over all valid
    pixels of the block, about 17 s per block (2433835: 96 of 146 s). On a
    regular raster the nearest valid pixel is
    ``scipy.ndimage.distance_transform_edt(return_indices=True)``: the same
    values (equidistant ties aside; 2433835 subgrid table identical to 1 mm)
    in under a second. The inverse-distance fill before it goes through
    ``fill_nodata``. Applied only to the pinned hydromt; returns whether the
    fix is active.
    """
    from hydromt.gis import raster as raster_module
    from scipy import ndimage

    accessor = raster_module.RasterDataArray
    if getattr(accessor._interpolate_na, "_nearest_patch", False):
        return True
    installed = version("hydromt")
    if installed != PATCHED_HYDROMT_VERSION:
        log.warning(
            "hydromt %s is not %s: fast nearest extrapolation not applied; check "
            "whether RasterDataArray._interpolate_na still extrapolates with griddata",
            installed,
            PATCHED_HYDROMT_VERSION,
        )
        return False

    upstream = accessor._interpolate_na

    @functools.wraps(upstream)
    def _interpolate_na(self, src_data, method="nearest", extrapolate=False, **kwargs):
        if not (method == "rio_idw" and extrapolate):
            return upstream(
                self, src_data, method=method, extrapolate=extrapolate, **kwargs
            )
        nodata_is_nan = self.nodata is None or np.isnan(self.nodata)
        valid = ~np.isnan(src_data) if nodata_is_nan else src_data != self.nodata
        if not valid.any() or valid.all():
            out = src_data
        else:
            out = fill_nodata(src_data.copy(), valid, **kwargs)
        missing = np.isnan(out) if nodata_is_nan else out == self.nodata
        if missing.any() and not missing.all():
            nearest = ndimage.distance_transform_edt(
                missing, return_distances=False, return_indices=True
            )
            out = out[tuple(nearest)]
        return out

    _interpolate_na._nearest_patch = True
    accessor._interpolate_na = _interpolate_na
    log.info("hydromt %s: subgrid gaps extrapolated by distance transform", installed)
    return True


class ReusableSubgrid:
    """Build a subgrid table with ``builder``, reusing the last build when no input changed.

    ``create`` compares its keyword arguments (by ``repr``), the grid mask and
    the size and mtime of ``input_paths`` with the previous call. When all match
    and ``builder.table`` is still that table, the build is skipped: the table
    stays in memory for the next ``sf.write`` and the ``subgrid/`` geotiffs are
    copied to the current model root, where ``create`` would rewrite them
    identically.
    """

    _TIFS = {"write_dep_tif": "dep_subgrid.tif", "write_man_tif": "manning_subgrid.tif"}

    def __init__(self, sf, builder):
        self._sf = sf
        self._builder = builder
        self._key = None
        self._table = None
        self._tif_dir: Path | None = None

    def _input_key(self, input_paths: list[Path], create_kwargs: dict) -> tuple:
        mask = self._sf.grid.mask
        mask_digest = hashlib.sha256(np.ascontiguousarray(mask.values).tobytes())
        mask_digest.update(repr((mask.shape, tuple(mask.raster.transform))).encode())
        files = []
        for path in input_paths:
            stat = Path(path).stat()
            files.append((str(path), stat.st_size, stat.st_mtime_ns))
        return (
            repr(sorted(create_kwargs.items())),
            mask_digest.hexdigest(),
            tuple(files),
        )

    def create(self, input_paths: list[Path], **create_kwargs) -> bool:
        """Build the subgrid table with ``create_kwargs`` unless it repeats the last build.

        ``input_paths`` are the files read by the catalog sources named in
        ``create_kwargs``. Returns whether the table was built.
        """
        key = self._input_key(input_paths, create_kwargs)
        tif_dir = Path(self._sf.root.path) / "subgrid"
        if key == self._key and self._builder.table is self._table:
            for flag, name in self._TIFS.items():
                if create_kwargs.get(flag) and tif_dir != self._tif_dir:
                    tif_dir.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(self._tif_dir / name, tif_dir / name)
            log.info(
                "Subgrid inputs unchanged: table and geotiffs reused from %s",
                self._tif_dir,
            )
            return False
        self._builder.create_subgrid(**create_kwargs)
        self._key, self._table, self._tif_dir = key, self._builder.table, tif_dir
        return True


_CELL_LOOP = """\
                    nr_cells_in_block = 0
                    for ic in range(nr_cells_in_level):
                        indx = cell_indices_in_level[ic]  # index of the whole quadtree
                        if (
                            n[indx] >= bn0
                            and n[indx] < bn1
                            and m[indx] >= bm0
                            and m[indx] < bm1
                        ):
                            # Cell falls inside block
                            index_cells_in_block[nr_cells_in_block] = indx
                            nr_cells_in_block += 1
"""
_CELL_FAST = """\
                    _nl = n[cell_indices_in_level]
                    _ml = m[cell_indices_in_level]
                    _sel = cell_indices_in_level[(_nl >= bn0) & (_nl < bn1) & (_ml >= bm0) & (_ml < bm1)]
                    nr_cells_in_block = _sel.size
                    index_cells_in_block[:nr_cells_in_block] = _sel
"""
_UV_START = (
    "                    iuv = 0\n\n                    for ip in range(npuv):\n"
)
_UV_END = "                        z_zmin_nmu[iuv] = self.z_zmin[nmu]\n                        iuv += 1\n"
_UV_POINTS = "            # UV Points\n"
_UV_LEVEL = """\
            _uv_ip = np.flatnonzero(uv_flags_level == ilev)
            _uv_c = np.where(uv_flags_type[_uv_ip] <= 0, uv_index_z_nm[_uv_ip], uv_index_z_nmu[_uv_ip])
            _uv_n, _uv_m = n[_uv_c], m[_uv_c]
"""
_UV_FAST = """\
                    _ip = _uv_ip[(_uv_n >= bn0) & (_uv_n < bn1) & (_uv_m >= bm0) & (_uv_m < bm1)]
                    iuv = _ip.size
                    _nm = uv_index_z_nm[_ip]
                    _nmu = uv_index_z_nmu[_ip]
                    index_uv_points_in_block[:iuv] = _ip
                    n_nm[:iuv] = n[_nm]
                    m_nm[:iuv] = m[_nm]
                    n_nmu[:iuv] = n[_nmu]
                    m_nmu[:iuv] = m[_nmu]
                    z_zmin_nm[:iuv] = self.z_zmin[_nm]
                    z_zmin_nmu[:iuv] = self.z_zmin[_nmu]
"""
_BLOCK_LOOP = """\
            # Loop through blocks
            ib = -1
            for ii in range(nrbm):
                for jj in range(nrbn):
                    # Count
                    ib += 1
"""
_BLOCK_JOB = "            def _block_job(ii, jj, ib):\n"
_BLOCK_RUN = "            _run_blocks(_block_job, nrbm, nrbn)\n"
_BODY_INDENT = " " * 20
_START = "        time_start = time.time()\n"
_NO_PROGRESS_BAR = (
    "        if progress_bar is not None:\n"
    '            raise ValueError("patch_quadtree_subgrid: progress_bar is not supported")\n'
)
_TIF_OPENS = tuple(
    f'                        with rasterio.open(fn_{k}_tif, "r+") as {k}_tif:\n'
    for k in ("dep", "man")
)
# Geotiff blocks are placed with the level's own pixel count, not nr_subgrid_pixels.
_TIF_WINDOW = "                        bm0 * nr_subgrid_pixels,\n                        bn0 * nr_subgrid_pixels,\n"
_TIF_WINDOW_REFI = (
    "                        bm0 * refi,\n                        bn0 * refi,\n"
)
_PIXEL_LINE = "            dxp = dx / refi  # size of subgrid pixel\n"
_PIXEL_PER_LEVEL = (
    "            refi = _pixels_per_side(dx, _pixel_max_m)\n"
    '            log_info(f"Subgrid pixels per cell side: {refi} ({dx / refi:g} m)", logger, quiet)\n'
) + _PIXEL_LINE


def pixels_per_side(cell_m: float, pixel_max_m: float) -> int:
    """Fewest even subgrid pixels per cell side (hydromt needs even) no larger than ``pixel_max_m``."""
    return max(2, 2 * math.ceil(cell_m / pixel_max_m / 2 - 1e-9))


def _replace_once(src: str, old: str, new: str, what: str) -> str:
    if src.count(old) != 1:
        raise RuntimeError(
            f"patch_quadtree_subgrid: expected one {what} in SubgridTableQuadtree.build, found {src.count(old)}"
        )
    return src.replace(old, new)


def _blocks_as_jobs(src: str) -> str:
    """Turn each block loop of a level into a ``_block_job`` run by ``_run_blocks``."""
    if src.count(_BLOCK_LOOP) != 2:
        raise RuntimeError(
            f"patch_quadtree_subgrid: expected two block loops in SubgridTableQuadtree.build, found {src.count(_BLOCK_LOOP)}"
        )
    for _ in range(2):
        head = src.index(_BLOCK_LOOP)
        lines = src[head + len(_BLOCK_LOOP) :].splitlines(keepends=True)
        n_body = next(
            i
            for i, line in enumerate(lines)
            if line.strip() and not line.startswith(_BODY_INDENT)
        )
        body = lines[:n_body]
        for i, line in enumerate(body):
            if line.strip() != "continue":
                continue
            depth = len(line) - len(line.lstrip())
            for outer in reversed(body[:i]):
                outer_depth = len(outer) - len(outer.lstrip())
                if outer.strip() and outer_depth < depth:
                    if outer.lstrip().startswith(("for ", "while ")):
                        raise RuntimeError(
                            "patch_quadtree_subgrid: a block body has an inner loop with continue"
                        )
                    depth = outer_depth
            body[i] = line.replace("continue", "return")
        job = "".join(line[4:] if line.strip() else line for line in body)
        src = src[:head] + _BLOCK_JOB + job + _BLOCK_RUN + "".join(lines[n_body:])
    return src


def fill_nodata(image: np.ndarray, mask: np.ndarray, **kwargs) -> np.ndarray:
    """Run ``rasterio.fill.fillnodata``, in a worker process during a threaded block pass.

    rasterio holds the GIL for the whole GDAL fill (~20 % of a serial subgrid
    build), so block threads would queue on it; a worker process runs the same
    call on the same arrays.
    """
    import rasterio.fill

    pool = _FILL_POOL["active"]
    if pool is None:
        return rasterio.fill.fillnodata(image, mask, **kwargs)
    return pool.submit(rasterio.fill.fillnodata, image, mask, **kwargs).result()


def _fill_pool(n_workers: int):
    if _FILL_POOL["n"] == n_workers:
        return _FILL_POOL["pool"]
    if _FILL_POOL["pool"] is not None:
        _FILL_POOL["pool"].shutdown()
    _FILL_POOL.update(pool=_start_fill_pool(n_workers), n=n_workers)
    return _FILL_POOL["pool"]


def _start_fill_pool(n_workers: int):
    """Start ``n_workers`` spawn processes that do not re-run the main script.

    A spawned child re-imports ``__main__`` from its ``__file__`` or
    ``__spec__``; a Snakemake ``script:`` runs at top level, so the child would
    re-run the rule. Both are hidden while the processes start, all of them
    during the first submits (a child cannot finish a task before every submit
    has spawned). The executor never respawns: a crashed worker raises
    ``BrokenProcessPool``.
    """
    import multiprocessing
    import os
    import sys
    from concurrent.futures import ProcessPoolExecutor

    main = sys.modules["__main__"]
    hidden = {k: main.__dict__.pop(k) for k in ("__file__",) if k in main.__dict__}
    spec = getattr(main, "__spec__", None)
    main.__spec__ = None
    try:
        pool = ProcessPoolExecutor(
            n_workers, mp_context=multiprocessing.get_context("spawn")
        )
        warmup = [pool.submit(os.getpid) for _ in range(n_workers)]
        n_started = len(pool._processes)
        for future in warmup:
            future.result()
    finally:
        main.__dict__.update(hidden)
        main.__spec__ = spec
    if n_started != n_workers:
        pool.shutdown()
        raise RuntimeError(
            f"fill pool started {n_started} of {n_workers} worker processes"
        )
    return pool


def _commit_available_bytes() -> int | None:
    import ctypes
    import sys

    if sys.platform != "win32":
        return None

    class _Status(ctypes.Structure):
        _fields_ = [
            ("dwLength", ctypes.c_ulong),
            ("dwMemoryLoad", ctypes.c_ulong),
            ("ullTotalPhys", ctypes.c_ulonglong),
            ("ullAvailPhys", ctypes.c_ulonglong),
            ("ullTotalPageFile", ctypes.c_ulonglong),
            ("ullAvailPageFile", ctypes.c_ulonglong),
            ("ullTotalVirtual", ctypes.c_ulonglong),
            ("ullAvailVirtual", ctypes.c_ulonglong),
            ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
        ]

    status = _Status(dwLength=ctypes.sizeof(_Status))
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
        raise OSError("GlobalMemoryStatusEx failed")
    return int(status.ullAvailPageFile)


def _available_memory_bytes() -> int:
    """Return free physical memory, or the free commit charge if that is smaller.

    Windows refuses an allocation once the commit charge (RAM + page file) is
    used up, however much physical memory is free.
    """
    import psutil

    free = int(psutil.virtual_memory().available)
    commit = _commit_available_bytes()
    return free if commit is None else min(free, commit)


def _tree_rss_bytes() -> int:
    import psutil

    proc = psutil.Process()
    total = proc.memory_info().rss
    for child in proc.children(recursive=True):
        try:
            total += child.memory_info().rss
        except psutil.NoSuchProcess:
            pass
    return total


def _own_memory_bytes() -> int:
    import psutil

    info = psutil.Process().memory_info()
    return int(getattr(info, "private", info.rss))  # Windows: committed bytes


def memory_status() -> str:
    """Return this process's memory and the free memory, for a log line."""
    return (
        f"this process {_own_memory_bytes() / 2**30:.1f} GB, "
        f"free {_available_memory_bytes() / 2**30:.1f} GB"
    )


class _MemoryGate:
    """Start a task only while free memory holds its peak on top of the running tasks'.

    The peak of one task is the largest rise of this process tree's resident memory
    while the first tasks of a pass run alone (until one exceeds ``PROBE_MIN_BYTES``,
    at most ``PROBE_MAX`` tasks), times ``MARGIN``, and at least ``PROBE_MIN_BYTES``.
    Running tasks are charged that peak less the memory the tree has gained since
    the pass started; ``reserve_bytes`` is always left free.
    """

    PROBE_MAX = 8
    PROBE_MIN_BYTES = 256 * 2**20
    MARGIN = 1.5
    SAMPLE_S = 0.05

    def __init__(self, n_workers: int):
        self.n_workers = n_workers
        self.reserve = _MEMORY["reserve_bytes"]
        self.peak = 0
        self.n_probed = 0
        self.n_waits = 0
        self.max_running = 0
        self.rss_base = 0
        self.free_at_start = _available_memory_bytes()

    def probing(self) -> bool:
        return self.n_probed < self.PROBE_MAX and self.peak < self.PROBE_MIN_BYTES

    def probe(self, fn, *args):
        import threading

        base = _tree_rss_bytes()
        top = [base]
        stop = threading.Event()

        def sample():
            while not stop.wait(self.SAMPLE_S):
                top[0] = max(top[0], _tree_rss_bytes())

        sampler = threading.Thread(target=sample, daemon=True)
        sampler.start()
        try:
            result = fn(*args)
        finally:
            stop.set()
            sampler.join()
        self.peak = max(self.peak, max(top[0], _tree_rss_bytes()) - base)
        self.n_probed += 1
        if not self.probing():
            self.peak = max(self.PROBE_MIN_BYTES, int(self.MARGIN * self.peak))
            self.rss_base = _tree_rss_bytes()
        return result

    def _fits(self, n_busy: int) -> bool:
        if n_busy == 0:
            return True
        if n_busy >= self.n_workers:
            return False
        gained = max(0, _tree_rss_bytes() - self.rss_base)
        still_to_come = max(0, n_busy * self.peak - gained)
        return _available_memory_bytes() - still_to_come - self.reserve >= self.peak

    def wait_for_room(self, futures) -> None:
        from concurrent.futures import FIRST_COMPLETED, wait

        busy = [f for f in futures if not f.done()]
        while not self._fits(len(busy)):
            if len(busy) < self.n_workers:
                self.n_waits += 1
            wait(busy, return_when=FIRST_COMPLETED)
            busy = [f for f in busy if not f.done()]
        self.max_running = max(self.max_running, len(busy) + 1)

    def report(self, what: str) -> None:
        if self.n_waits:
            log.info(
                f"{what}: {self.n_waits} start(s) held back for memory, at most "
                f"{self.max_running} of {self.n_workers} threads at once (task peak "
                f"{self.peak / 2**30:.2f} GB, reserve {self.reserve / 2**30:.1f} GB, "
                f"free {self.free_at_start / 2**30:.1f} GB at the start, this process "
                f"{_own_memory_bytes() / 2**30:.1f} GB)"
            )


def _run_blocks(job, nrbm: int, nrbn: int) -> None:
    blocks = [(ii, jj, ii * nrbn + jj) for ii in range(nrbm) for jj in range(nrbn)]
    n_workers = min(_BLOCK_WORKERS["n"], len(blocks))
    if n_workers <= 1:
        for args in blocks:
            job(*args)
        return
    from concurrent.futures import ThreadPoolExecutor

    _FILL_POOL["active"] = _fill_pool(_BLOCK_WORKERS["n"])
    gate = _MemoryGate(n_workers)
    try:
        todo = iter(blocks)
        for args in todo:
            gate.probe(job, *args)
            if not gate.probing():
                break
        futures = []
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            for args in todo:
                gate.wait_for_room(futures)
                futures.append(pool.submit(job, *args))
            for future in futures:
                future.result()
    finally:
        _FILL_POOL["active"] = None
    gate.report("Subgrid blocks")


def map_on_block_threads(func, items):
    """Yield ``func(item)`` for each item in order, on the subgrid block threads.

    Uses the ``n_workers`` of ``patch_quadtree_subgrid`` and its ``fill_nodata``
    processes; at most two results per thread are held ahead of the consumer, and
    an item starts only when free memory allows (``_MemoryGate``).
    """
    items = list(items)
    n_workers = min(_BLOCK_WORKERS["n"], len(items))
    if n_workers <= 1:
        yield from map(func, items)
        return
    from collections import deque
    from concurrent.futures import ThreadPoolExecutor

    _FILL_POOL["active"] = _fill_pool(_BLOCK_WORKERS["n"])
    gate = _MemoryGate(n_workers)
    pending: deque = deque()
    try:
        todo = iter(items)
        for item in todo:
            result = gate.probe(func, item)
            yield result
            if not gate.probing():
                break
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            for item in todo:
                gate.wait_for_room(pending)
                pending.append(pool.submit(func, item))
                if len(pending) >= 2 * n_workers:
                    break
            while pending:
                result = pending.popleft().result()
                for item in todo:
                    gate.wait_for_room(pending)
                    pending.append(pool.submit(func, item))
                    break
                yield result
    finally:
        for future in pending:
            future.cancel()
        _FILL_POOL["active"] = None
    gate.report("Subgrid tiles")


# Worker threads per level pass; set by patch_quadtree_subgrid, read at build time.
_BLOCK_WORKERS = {"n": 1}
# Free memory the threaded passes leave untouched; set by patch_quadtree_subgrid.
_MEMORY = {"reserve_bytes": 2 * 2**30}
# Processes for fill_nodata, started at the first threaded pass and kept for the
# process lifetime; "active" only while a threaded pass runs.
_FILL_POOL = {"pool": None, "n": 0, "active": None}


def patch_quadtree_subgrid(
    pixel_max_m: float, n_workers: int = 1, memory_reserve_gb: float = 2.0
) -> None:
    """Give every mesh level pixels of at most ``pixel_max_m``; search and run blocks faster.

    hydromt_sfincs uses ``nr_subgrid_pixels`` per side on every level, so pixels
    shrink with the cell; here each level gets ``pixels_per_side(cell, pixel_max_m)``
    and ``nr_subgrid_pixels`` is ignored by the table builder (its geotiffs
    place each block with the level's own pixel count). The per-block cell
    and uv-point searches loop in Python over the whole mesh once per block; numpy
    masks select the same indices in the same order.

    The blocks of a level's cell pass, then of its uv pass, run on ``n_workers``
    threads. Blocks write disjoint cells and uv points and a uv pass reads only
    zmin of levels whose cell pass is done, so the table is identical to a serial
    build; the numba block kernels are recompiled without the GIL and the geotiff
    block writes share a lock. A block starts only while free memory holds its
    peak with ``memory_reserve_gb`` to spare (``_MemoryGate``), so a large basin
    runs fewer blocks at once. Applied by source substitution, so it fails
    loudly if the installed release lacks the exact code.
    """
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod

    if n_workers < 1:
        raise ValueError(
            f"patch_quadtree_subgrid: n_workers must be >= 1, got {n_workers}"
        )
    _BLOCK_WORKERS["n"] = int(n_workers)
    _MEMORY["reserve_bytes"] = int(memory_reserve_gb * 2**30)
    cls = mod.SubgridTableQuadtree
    if getattr(cls.build, "_pixel_max_m", None) == pixel_max_m:
        return
    installed = version("hydromt_sfincs")
    if installed != PATCHED_VERSION:
        raise RuntimeError(
            f"patch_quadtree_subgrid: written for hydromt_sfincs {PATCHED_VERSION}, found {installed}"
        )
    upstream = getattr(cls.build, "_upstream", cls.build)
    src = textwrap.indent(textwrap.dedent(inspect.getsource(upstream)), "    ")
    src = _replace_once(src, _CELL_LOOP, _CELL_FAST, "cell search loop")
    i0, i1 = src.find(_UV_START), src.find(_UV_END)
    if src.count(_UV_START) != 1 or src.count(_UV_END) != 1 or i1 < i0:
        raise RuntimeError(
            "patch_quadtree_subgrid: uv search loop not found in SubgridTableQuadtree.build"
        )
    src = src[:i0] + _UV_FAST + src[i1 + len(_UV_END) :]
    src = _replace_once(src, _UV_POINTS, _UV_POINTS + _UV_LEVEL, "uv points pass")
    src = _replace_once(src, _PIXEL_LINE, _PIXEL_PER_LEVEL, "pixel size line")
    src = _replace_once(src, _TIF_WINDOW, _TIF_WINDOW_REFI, "geotiff block window")
    src = _replace_once(src, _START, _START + _NO_PROGRESS_BAR, "start time")
    for tif_open in _TIF_OPENS:
        src = _replace_once(
            src,
            tif_open,
            tif_open.replace("with rasterio.open", "with _TIF_LOCK, rasterio.open"),
            "geotiff block write",
        )
    src = _blocks_as_jobs(src)
    import threading

    from numba import njit

    namespace: dict = {}
    glb = dict(
        mod.__dict__,
        _pixel_max_m=float(pixel_max_m),
        _pixels_per_side=pixels_per_side,
        _run_blocks=_run_blocks,
        _TIF_LOCK=threading.Lock(),
        process_block_cells=njit(nogil=True)(mod.process_block_cells.py_func),
        process_block_uv_points=njit(nogil=True)(mod.process_block_uv_points.py_func),
    )
    exec(
        compile(
            textwrap.dedent(src), f"{mod.__file__} [patch_quadtree_subgrid]", "exec"
        ),
        glb,
        namespace,
    )
    fast = namespace["build"]
    fast._pixel_max_m = pixel_max_m
    fast._upstream = upstream
    cls.build = fast
