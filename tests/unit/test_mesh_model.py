"""Tests for src.mesh_model: the one-level quadtree twin of a regular SfincsModel."""

import numpy as np
import pytest
import rasterio
import xarray as xr
from affine import Affine
from hydromt_sfincs import SfincsModel
from src.grid import Mesh
from src.hydromt_sfincs_patch import raster_catalog_entry
from src.mesh_model import (
    QTR_FILE,
    QuadtreeTwin,
    copy_subgrid_table,
    mesh_grid_data,
    regular_mask,
    write_quadtree_inp,
)
from src.mesh_paint import PaintGrid
from src.sfincs_map import model_mesh
from src.sfincs_run import read_face_zmin

X0, Y0, DX, NMAX, MMAX, EPSG = 300000.0, 4500000.0, 100.0, 5, 6, 32631
SUBGRID = dict(
    elevation_list=[{"elevation": "dem"}],
    roughness_list=[{"manning": "man"}],
    nr_subgrid_pixels=4,
    nr_levels=5,
    write_dep_tif=True,
    write_man_tif=True,
)


def _raster(path, values):
    h, w = values.shape
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=h,
        width=w,
        count=1,
        dtype="float32",
        crs=f"EPSG:{EPSG}",
        transform=Affine(DX / 4, 0, X0 - DX, 0, -DX / 4, Y0 + (NMAX + 1) * DX),
    ) as dst:
        dst.write(values.astype("float32"), 1)


def _model(tmp_path, name="m"):
    yy, xx = np.mgrid[0 : (NMAX + 2) * 4, 0 : (MMAX + 2) * 4]
    _raster(tmp_path / "dem.tif", np.sin(xx / 3.0) + yy / 8.0)
    _raster(tmp_path / "man.tif", 0.02 + 0.001 * xx)
    sf = SfincsModel(root=str(tmp_path / name), mode="w+", write_gis=False)
    sf.data_catalog.from_dict(
        {
            "dem": raster_catalog_entry(tmp_path / "dem.tif"),
            "man": raster_catalog_entry(tmp_path / "man.tif"),
        }
    )
    sf.grid.create(
        x0=X0, y0=Y0, dx=DX, dy=DX, nmax=NMAX, mmax=MMAX, rotation=0.0, epsg=EPSG
    )
    sf.elevation.create(elevation_list=[{"elevation": "dem"}])
    mask = np.ones((NMAX, MMAX), dtype=np.uint8)
    mask[0, :2] = 0
    mask[4, 5] = 0
    mask[2, 0] = 2
    sf.grid.set(sf.grid.empty_mask.copy(data=mask), name="mask")
    sf.config.set("sbgfile", "sfincs_subgrid.nc")
    return sf, mask


def _regular_face_zmin(path, mask):
    from hydromt_sfincs import utils

    with xr.open_dataset(path) as ds:
        uv_zmin = ds["uv_zmin"].values.ravel()
    _, index_mu1, index_nu1 = utils.find_uv_indices(mask)
    faces = []
    for index in (index_mu1, index_nu1):
        out = np.full(mask.shape, np.nan, dtype=np.float32)
        active = np.flatnonzero(index > -1)
        out[np.unravel_index(active, mask.shape, order="F")] = uv_zmin[index[active]]
        faces.append(out)
    return faces


def test_twin_mesh_is_the_written_mesh(tmp_path):
    sf, _ = _model(tmp_path)
    twin = QuadtreeTwin(sf)
    twin.write_grid(tmp_path / "out")
    assert (
        twin.mesh().fingerprint()
        == Mesh.from_quadtree(tmp_path / "out" / QTR_FILE).fingerprint()
    )
    assert np.allclose(
        twin.cell_elevation(), sf.grid.data["dep"].values.ravel(order="F")
    )


def test_written_mesh_file_is_zlib_compressed(tmp_path):
    import netCDF4

    sf, _ = _model(tmp_path)
    QuadtreeTwin(sf).write_grid(tmp_path / "out")
    with netCDF4.Dataset(tmp_path / "out" / QTR_FILE) as ds:
        assert ds["z"].filters()["zlib"]


def test_twin_writes_the_regular_mask_and_elevation_as_a_one_level_mesh(tmp_path):
    sf, mask = _model(tmp_path)
    QuadtreeTwin(sf).write_grid(tmp_path / "out")
    mesh = Mesh.from_quadtree(tmp_path / "out" / QTR_FILE)
    grid_def = {"x0": X0, "y0": Y0, "dx": DX, "nmax": NMAX, "mmax": MMAX, "epsg": EPSG}
    assert mesh.fingerprint() == Mesh.from_grid_def(grid_def, mask).fingerprint()
    with xr.open_dataset(tmp_path / "out" / QTR_FILE) as ds:
        z = ds["z"].values
    assert np.allclose(z, sf.grid.data["dep"].values.ravel(order="F"))


def test_quadtree_table_and_geotiffs_match_the_regular_builder(tmp_path):
    sf, _ = _model(tmp_path)
    sf.subgrid.create(**SUBGRID)
    sf.subgrid.write()
    reg_root = tmp_path / "m"
    sf.root.set(str(tmp_path / "q"), mode="w+")
    twin = QuadtreeTwin(sf)
    twin.create_subgrid(**SUBGRID)
    twin.write_table()
    q_root = tmp_path / "q"
    paint = PaintGrid(QuadtreeTwin.of(sf).mesh())
    for a, b in zip(
        _regular_face_zmin(reg_root / "sfincs_subgrid.nc", sf.grid.mask),
        paint.paint_faces(read_face_zmin(q_root / "sfincs_subgrid.nc", paint.mesh)),
    ):
        assert np.array_equal(np.isnan(a), np.isnan(b))
        assert np.nanmax(np.abs(a - b)) < 1e-4
    for name in ("dep_subgrid.tif", "manning_subgrid.tif"):
        with (
            rasterio.open(reg_root / "subgrid" / name) as a,
            rasterio.open(q_root / "subgrid" / name) as b,
        ):
            assert a.transform == b.transform and a.shape == b.shape
            va, vb = a.read(1), b.read(1)
        assert np.array_equal(np.isnan(va), np.isnan(vb))
        assert np.nanmax(np.abs(va - vb)) < 1e-4
    assert not list((q_root / "subgrid").glob("*_lev0.tif"))


def test_quadtree_inp_drops_the_regular_grid_files(tmp_path):
    sf, mask = _model(tmp_path)
    sf.write()
    root = tmp_path / "m"
    assert (root / "sfincs.msk").exists()
    QuadtreeTwin(sf).write(root, table=False)
    inp = (root / "sfincs.inp").read_text()
    assert (
        "qtrfile" in inp
        and "mskfile" not in inp
        and "indexfile" not in inp
        and "depfile" not in inp
    )
    assert not any(
        (root / f).exists() for f in ("sfincs.msk", "sfincs.ind", "sfincs.dep")
    )
    write_quadtree_inp(root)
    assert (root / "sfincs.inp").read_text().count("qtrfile") == 1
    mesh = model_mesh(root)
    assert np.array_equal(regular_mask(mesh).values, mask)


def test_mesh_grid_data_of_a_one_level_mesh_is_its_regular_grid(tmp_path):
    sf, mask = _model(tmp_path)
    sf.write()
    QuadtreeTwin(sf).write(tmp_path / "m", table=False)
    data = mesh_grid_data(tmp_path / "m")
    assert np.array_equal(data["mask"].values, mask)
    assert data["dep"].raster.transform == sf.grid.mask.raster.transform
    active = mask > 0
    assert np.allclose(data["dep"].values[active], sf.grid.data["dep"].values[active])


def test_subgrid_table_is_copied_only_onto_the_same_mesh(tmp_path):
    sf, _ = _model(tmp_path)
    twin = QuadtreeTwin(sf)
    twin.create_subgrid(**SUBGRID)
    twin.write_table()
    twin.write_grid()
    twin.write_grid(tmp_path / "b")
    assert copy_subgrid_table(tmp_path / "m", tmp_path / "b")
    assert (tmp_path / "b" / "subgrid" / "dep_subgrid.tif").exists()
    sf.grid.mask.values[1, 1] = 0
    twin.write_grid(tmp_path / "c")
    assert not copy_subgrid_table(tmp_path / "m", tmp_path / "c")


def test_rotated_grids_are_rejected(tmp_path):
    sf, _ = _model(tmp_path)
    sf.config.set("rotation", 10.0)
    with pytest.raises(ValueError, match="rotated"):
        QuadtreeTwin(sf).write_grid(tmp_path / "out")
