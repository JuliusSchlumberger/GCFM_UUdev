"""Unit tests for src.hydromt_sfincs_patch: netCDF writer, subgrid reuse, nearest fill, block threading."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import xarray as xr
from src import hydromt_sfincs_patch
from src.hydromt_sfincs_patch import (
    ReusableSubgrid,
    patch_subgrid_write,
)

subgrid_module = pytest.importorskip("hydromt_sfincs.components.grid.subgrid")


def test_write_netcdf_restores_xarray_after_upstream_failure(monkeypatch):
    table = subgrid_module.SfincsSubgridTable

    def fake_upstream(self, filename=None):
        raise RuntimeError("upstream failure")

    monkeypatch.setattr(table, "write_netcdf", fake_upstream)
    monkeypatch.setattr(
        hydromt_sfincs_patch, "version", lambda _: hydromt_sfincs_patch.PATCHED_VERSION
    )
    assert patch_subgrid_write()
    with pytest.raises(RuntimeError):
        table.write_netcdf(object())
    assert subgrid_module.xr is xr


def test_write_netcdf_compresses_losslessly_and_restores_xarray(monkeypatch, tmp_path):
    table = subgrid_module.SfincsSubgridTable
    values = np.linspace(0.0, 1.0, 50, dtype=np.float32)

    def fake_upstream(self, filename=None):
        ds = subgrid_module.xr.Dataset()
        ds["z_zmin"] = (("np",), values)
        ds.to_netcdf(filename)

    monkeypatch.setattr(table, "write_netcdf", fake_upstream)
    monkeypatch.setattr(
        hydromt_sfincs_patch, "version", lambda _: hydromt_sfincs_patch.PATCHED_VERSION
    )
    assert patch_subgrid_write()
    path = tmp_path / "sfincs_subgrid.nc"
    table.write_netcdf(object(), path)
    with xr.open_dataset(path) as back:
        assert back["z_zmin"].encoding["zlib"]
        np.testing.assert_array_equal(back["z_zmin"].values, values)
    assert subgrid_module.xr is xr


def test_patch_is_idempotent(monkeypatch):
    table = subgrid_module.SfincsSubgridTable
    monkeypatch.setattr(table, "write_netcdf", lambda self, filename=None: None)
    monkeypatch.setattr(
        hydromt_sfincs_patch, "version", lambda _: hydromt_sfincs_patch.PATCHED_VERSION
    )
    patch_subgrid_write()
    first = table.write_netcdf
    patch_subgrid_write()
    assert table.write_netcdf is first


def test_other_versions_are_left_unpatched(monkeypatch):
    table = subgrid_module.SfincsSubgridTable
    upstream = lambda self, filename=None: None  # noqa: E731
    monkeypatch.setattr(table, "write_netcdf", upstream)
    monkeypatch.setattr(hydromt_sfincs_patch, "version", lambda _: "9.9.9")
    assert not patch_subgrid_write()
    assert table.write_netcdf is upstream


class _StubSubgrid:
    def __init__(self, model):
        self.model = model
        self.table = None
        self.n_builds = 0

    def create_subgrid(self, **kwargs):
        self.n_builds += 1
        self.table = object()
        out = Path(self.model.root.path) / "subgrid"
        out.mkdir(parents=True, exist_ok=True)
        (out / "dep_subgrid.tif").write_bytes(b"dep%d" % self.n_builds)
        (out / "manning_subgrid.tif").write_bytes(b"man%d" % self.n_builds)


class _StubModel:
    def __init__(self, root):
        mask = np.ones((3, 4), dtype=np.uint8)
        self.grid = SimpleNamespace(
            mask=SimpleNamespace(
                values=mask,
                shape=mask.shape,
                raster=SimpleNamespace(transform=(10.0, 0.0, 0.0, 0.0, 10.0, 0.0)),
            )
        )
        self.root = SimpleNamespace(path=str(root))
        self.subgrid = _StubSubgrid(self)


_KWARGS = dict(
    elevation_list=[{"elevation": "dem"}],
    nr_levels=5,
    write_dep_tif=True,
    write_man_tif=True,
)


def _setup(tmp_path):
    source = tmp_path / "dem.tif"
    source.write_bytes(b"elevation")
    sf = _StubModel(tmp_path / "round0")
    return sf, ReusableSubgrid(sf, sf.subgrid), source


def test_unchanged_inputs_reuse_table_and_copy_tifs_to_new_root(tmp_path):
    sf, builder, source = _setup(tmp_path)
    assert builder.create([source], **_KWARGS)
    table = sf.subgrid.table
    sf.root.path = str(tmp_path / "round1")
    assert not builder.create([source], **_KWARGS)
    assert sf.subgrid.n_builds == 1
    assert sf.subgrid.table is table
    for name in ("dep_subgrid.tif", "manning_subgrid.tif"):
        assert (tmp_path / "round1" / "subgrid" / name).read_bytes() == (
            tmp_path / "round0" / "subgrid" / name
        ).read_bytes()


def test_changed_input_file_kwargs_or_mask_rebuild(tmp_path):
    sf, builder, source = _setup(tmp_path)
    builder.create([source], **_KWARGS)
    source.write_bytes(b"burned elevation")
    assert builder.create([source], **_KWARGS)
    assert builder.create([source], **{**_KWARGS, "nr_levels": 6})
    sf.grid.mask.values[0, 0] = 0
    assert builder.create([source], **{**_KWARGS, "nr_levels": 6})
    assert sf.subgrid.n_builds == 4


def test_table_replaced_outside_the_builder_is_rebuilt(tmp_path):
    sf, builder, source = _setup(tmp_path)
    builder.create([source], **_KWARGS)
    sf.subgrid.table = object()
    assert builder.create([source], **_KWARGS)


def test_nearest_extrapolation_patch_matches_griddata_nearest():
    from hydromt.gis import raster as raster_module

    rng = np.random.default_rng(0)
    data = rng.random((60, 80)) * 10.0
    data[20:45, 30:70] = np.nan  # gap beyond rio_idw's search distance
    data[:, :5] = np.nan
    da = xr.DataArray(
        data,
        dims=("y", "x"),
        coords={"y": np.arange(60)[::-1] * 10.0 + 5.0, "x": np.arange(80) * 10.0 + 5.0},
    )
    da.raster.set_nodata(np.nan)
    upstream = raster_module.RasterDataArray._interpolate_na
    expected = upstream(
        da.raster,
        data.copy(),
        method="rio_idw",
        extrapolate=True,
        max_search_distance=2,
    )
    try:
        assert hydromt_sfincs_patch.patch_nearest_extrapolation()
        got = da.raster._interpolate_na(
            data.copy(), method="rio_idw", extrapolate=True, max_search_distance=2
        )
    finally:
        raster_module.RasterDataArray._interpolate_na = upstream
    assert np.isfinite(got).all()
    # identical except where two valid pixels are exactly equidistant
    assert np.mean(np.isclose(got, expected)) > 0.98


_FILL_SCRIPT = """\
import sys
from pathlib import Path

with open(sys.argv[2], "a") as fh:
    fh.write("ran\\n")
sys.path.insert(0, sys.argv[1])
import numpy as np
from src import hydromt_sfincs_patch as p

rng = np.random.default_rng(0)
image = rng.normal(size=(300, 300)).astype("float32")
valid = rng.random((300, 300)) > 0.4
local = p.fill_nodata(image.copy(), valid)
p._FILL_POOL["active"] = p._fill_pool(2)
pooled = p.fill_nodata(image.copy(), valid)
p._FILL_POOL["pool"].shutdown()
print("IDENTICAL", np.array_equal(local, pooled))
"""


def test_fill_pool_gives_the_in_process_fill_without_rerunning_main(tmp_path):
    import subprocess
    import sys

    script, marker = tmp_path / "top_level.py", tmp_path / "runs.txt"
    script.write_text(_FILL_SCRIPT)
    workflow_dir = Path(hydromt_sfincs_patch.__file__).parents[1]
    out = subprocess.run(
        [sys.executable, str(script), str(workflow_dir), str(marker)],
        capture_output=True,
        text=True,
        timeout=300,
        check=True,
    )
    assert "IDENTICAL True" in out.stdout
    assert marker.read_text().count("ran") == 1


def _concurrency_probe(monkeypatch, free_bytes):
    import threading
    import time

    monkeypatch.setattr(hydromt_sfincs_patch, "_fill_pool", lambda n: None)
    monkeypatch.setattr(hydromt_sfincs_patch, "_tree_rss_bytes", lambda: 0)
    monkeypatch.setattr(
        hydromt_sfincs_patch, "_available_memory_bytes", lambda: free_bytes
    )
    monkeypatch.setitem(hydromt_sfincs_patch._BLOCK_WORKERS, "n", 4)
    monkeypatch.setitem(hydromt_sfincs_patch._MEMORY, "reserve_bytes", 2**30)
    lock, state = threading.Lock(), {"now": 0, "max": 0, "done": []}

    def job(ii, jj, ib):
        with lock:
            state["now"] += 1
            state["max"] = max(state["max"], state["now"])
        time.sleep(0.01)
        with lock:
            state["now"] -= 1
            state["done"].append(ib)

    return job, state


def test_blocks_run_one_at_a_time_when_memory_is_short(monkeypatch):
    job, state = _concurrency_probe(monkeypatch, 2**30 + 300 * 2**20)
    hydromt_sfincs_patch._run_blocks(job, 4, 5)
    assert sorted(state["done"]) == list(range(20))
    assert state["max"] == 1


def test_blocks_use_every_thread_when_memory_is_ample(monkeypatch):
    job, state = _concurrency_probe(monkeypatch, 100 * 2**30)
    hydromt_sfincs_patch._run_blocks(job, 4, 5)
    assert sorted(state["done"]) == list(range(20))
    assert state["max"] > 1


def test_block_thread_map_keeps_order_when_memory_is_short(monkeypatch):
    _concurrency_probe(monkeypatch, 2**30 + 300 * 2**20)
    items = list(range(30))
    assert list(hydromt_sfincs_patch.map_on_block_threads(lambda i: i * i, items)) == [
        i * i for i in items
    ]
