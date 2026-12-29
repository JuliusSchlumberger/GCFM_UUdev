"""Smoke tests for src.mesh_build on a synthetic frame: sea in the west, one burned channel."""

import numpy as np
import pytest
import rasterio
import shapely
import xarray as xr
from affine import Affine
from src.mesh_build import MeshLevels, MeshSpec, build_mesh, burned_channel_polygons
from src.mesh_paint import PaintGrid

EPSG = 32631
X0, Y0, FRAME_M = 300000.0, 4500000.0, 100.0
NROW, NCOL = 24, 32
SPEC = MeshSpec(
    base_cell_m=400.0,
    channel_cell_m=50.0,
    channel_bank_buffer_m=25.0,
    coast_cell_m=100.0,
    coast_band_half_width_m=200.0,
    refinement_tile_m=1000.0,
    active_fraction_min=0.5,
)
GRID_DEF = {
    "x0": X0,
    "y0": Y0,
    "dx": FRAME_M,
    "nmax": NROW,
    "mmax": NCOL,
    "epsg": EPSG,
    "rotation": 0.0,
}
CHANNEL_Y = (Y0 + 1180.0, Y0 + 1220.0)  # 40 m wide, east of the coast


def _frame():
    mask = np.ones((NROW, NCOL), dtype=np.int8)
    mask[NROW - 4 :, NCOL - 4 :] = 0  # inactive north-east corner
    mask[:, 0] = 2  # water-level boundary along the west edge
    mask[11:13, NCOL - 1] = 3  # river outflow on the east edge
    landuse = np.full((NROW, NCOL), 40, dtype=np.uint8)
    landuse[:, :8] = 200  # sea west of x0 + 800 m
    return mask, landuse


def _burn_raster(path):
    px = 10.0
    h, w = int(NROW * FRAME_M / px), int(NCOL * FRAME_M / px)
    a = np.full((h, w), np.nan, dtype=np.float32)
    ys = Y0 + (np.arange(h) + 0.5) * px
    xs = X0 + (np.arange(w) + 0.5) * px
    rows = (ys > CHANNEL_Y[0]) & (ys < CHANNEL_Y[1])
    a[np.ix_(rows, xs > X0 + 800.0)] = -3.0
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=h,
        width=w,
        count=1,
        dtype="float32",
        crs=f"EPSG:{EPSG}",
        transform=Affine(px, 0, X0, 0, px, Y0),
        nodata=np.nan,
    ) as dst:
        dst.write(a, 1)
    return path


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    from hydromt_sfincs import SfincsModel

    tmp = tmp_path_factory.mktemp("mesh")
    qt = SfincsModel(root=str(tmp / "qt"), mode="w+")
    mask, landuse = _frame()
    burn = _burn_raster(tmp / "burn.tif")
    mesh, info = build_mesh(qt, GRID_DEF, mask, landuse, burn, SPEC)
    return mesh, info, burn, mask


def test_levels_follow_the_frame_cell_size():
    assert MeshLevels.resolve(SPEC, 100.0) == MeshLevels(400.0, 3, 2)
    levels = MeshLevels.resolve(SPEC, 150.0)
    assert levels.base_cell_m == 300.0 and levels.cell_m(levels.channel_level) <= 50.0
    assert levels.cell_m(levels.coast_level) <= 100.0


def test_channel_cells_are_refined_to_50_m(built):
    mesh, info, burn, _ = built
    assert info["base_cell_m"] == 400.0 and set(np.unique(mesh.size)) <= {
        50.0,
        100.0,
        200.0,
        400.0,
    }
    channel = shapely.union_all(burned_channel_polygons(burn, 0.0))
    boxes = shapely.box(
        mesh.x - mesh.size / 2,
        mesh.y - mesh.size / 2,
        mesh.x + mesh.size / 2,
        mesh.y + mesh.size / 2,
    )
    touching = shapely.intersects(boxes, channel) & ~shapely.touches(boxes, channel)
    assert touching.any() and np.all(mesh.size[touching] == 50.0)


def test_coast_is_refined_and_far_land_stays_coarse(built):
    mesh, *_ = built
    near_coast = np.abs(mesh.x - (X0 + 800.0)) < 150.0
    assert np.all(mesh.size[near_coast] <= 100.0)
    far = (mesh.x > X0 + 2000.0) & (mesh.y < Y0 + 500.0)
    assert far.any() and np.all(mesh.size[far] == 400.0)


def test_mask_is_cut_and_boundary_codes_sit_on_the_mesh_edge(built):
    mesh, info, _, frame_mask = built
    assert np.all(mesh.mask > 0) and info["cells_active"] == mesh.n_cells
    assert not np.any(
        (mesh.x > X0 + (NCOL - 4) * FRAME_M) & (mesh.y > Y0 + (NROW - 4) * FRAME_M)
    )
    west = mesh.x - mesh.size / 2 == X0
    assert np.all(mesh.mask[west] == 2) and np.all(
        mesh.mask[~west & (mesh.mask == 2)] != 2
    )
    assert info["cells_mask3"] > 0
    assert np.all(
        mesh.x[mesh.mask == 3] + mesh.size[mesh.mask == 3] / 2 == X0 + NCOL * FRAME_M
    )


def test_built_mesh_paints_back_onto_the_frame_area(built):
    mesh, *_ = built
    paint = PaintGrid(mesh)
    covered = (paint.cell >= 0).sum() * paint.dx**2
    assert np.isclose(covered, (mesh.size**2).sum())


def test_config_mesh_block_gives_every_spec_field():
    from pathlib import Path

    import yaml

    cfg = yaml.safe_load(
        (Path(__file__).resolve().parents[2] / "config" / "config.yml").read_text()
    )
    spec = MeshSpec.from_config(cfg["sfincs"]["grid"]["mesh"])
    assert spec.channel_cell_m < spec.coast_cell_m < spec.base_cell_m


# Plane DEM, so bilinear resampling is exact and every subgrid pixel can be checked.
def _plane(x, y):
    return 0.002 * (x - X0) - 0.001 * (y - Y0)


def _plane_raster(path, px=10.0, margin=4):
    h, w = int(NROW * FRAME_M / px) + 2 * margin, int(NCOL * FRAME_M / px) + 2 * margin
    xs = X0 + (np.arange(w) - margin + 0.5) * px
    ys = Y0 + (np.arange(h) - margin + 0.5) * px
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=h,
        width=w,
        count=1,
        dtype="float32",
        crs=f"EPSG:{EPSG}",
        transform=Affine(px, 0, X0 - margin * px, 0, px, Y0 - margin * px),
    ) as dst:
        dst.write(_plane(xs[None, :], ys[:, None]).astype("float32"), 1)
    return path


def _refined_twin(root, burn, dem):
    from hydromt_sfincs import SfincsModel
    from src.hydromt_sfincs_patch import raster_catalog_entry
    from src.mesh_model import QuadtreeTwin

    sf = SfincsModel(root=str(root), mode="w+", write_gis=False)
    sf.data_catalog.from_dict({"dem": raster_catalog_entry(dem)})
    sf.grid.create(
        x0=X0,
        y0=Y0,
        dx=FRAME_M,
        dy=FRAME_M,
        nmax=NROW,
        mmax=NCOL,
        rotation=0.0,
        epsg=EPSG,
    )
    mask, landuse = _frame()
    sf.grid.set(sf.grid.empty_mask.copy(data=mask.astype(np.uint8)), name="mask")
    sf.config.set("sbgfile", "sfincs_subgrid.nc")
    twin = QuadtreeTwin(sf)
    build_mesh(twin.qt, GRID_DEF, mask, landuse, burn, SPEC)
    return sf, twin, twin.adopt_built_mesh()


TABLE = dict(
    elevation_list=[{"elevation": "dem"}],
    roughness_list=[],
    nr_subgrid_pixels=10,
    nr_levels=5,
)


@pytest.fixture(scope="module")
def refined(tmp_path_factory):
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod
    from src.hydromt_sfincs_patch import patch_quadtree_subgrid

    tmp = tmp_path_factory.mktemp("refined")
    burn, dem = _burn_raster(tmp / "burn.tif"), _plane_raster(tmp / "dem.tif")
    upstream = mod.SubgridTableQuadtree.build
    try:
        patch_quadtree_subgrid(10.0)
        sf, twin, mesh = _refined_twin(tmp / "m", burn, dem)
        twin.create_subgrid(**TABLE, write_dep_tif=True, write_man_tif=True)
        twin.zsini = np.where(mesh.mask == 2, 0.0, np.nan)
        sf.write()
        twin.write()
    finally:
        mod.SubgridTableQuadtree.build = upstream
    return tmp / "m", mesh, twin


def test_subgrid_without_level_tifs_keeps_table_and_regular_tifs(refined, tmp_path):
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod
    from src.hydromt_sfincs_patch import patch_quadtree_subgrid

    ref_root, _, ref_twin = refined
    burn, dem = _burn_raster(tmp_path / "burn.tif"), _plane_raster(tmp_path / "dem.tif")
    upstream = mod.SubgridTableQuadtree.build
    try:
        patch_quadtree_subgrid(10.0)
        _, twin, _ = _refined_twin(tmp_path / "m", burn, dem)
        twin.create_subgrid(
            **TABLE, write_dep_tif=True, write_man_tif=True, write_level_tifs=False
        )
    finally:
        mod.SubgridTableQuadtree.build = upstream
    tif_dir = tmp_path / "m" / "subgrid"
    assert not list(tif_dir.glob("dep_subgrid_lev*.tif"))
    xr.testing.assert_identical(twin.table, ref_twin.table)
    for name in ("dep_subgrid.tif", "manning_subgrid.tif"):
        with (
            rasterio.open(tif_dir / name) as a,
            rasterio.open(ref_root / "subgrid" / name) as b,
        ):
            np.testing.assert_array_equal(a.read(1), b.read(1))


def test_every_level_gets_even_pixels_no_larger_than_10_m(refined):
    root, mesh, _ = refined
    for lev in np.unique(mesh.level):
        with rasterio.open(root / "subgrid" / f"dep_subgrid_lev{lev - 1}.tif") as src:
            per_side = 400.0 / 2 ** (lev - 1) / src.res[0]
        assert np.isclose(per_side, round(per_side)) and round(per_side) % 2 == 0
        assert (
            src.res[0] <= 10.0 and 400.0 / 2 ** (lev - 1) / (round(per_side) - 2) > 10.0
        )


def test_level_blocks_hold_each_cells_own_pixels(refined):
    from src.mesh_model import LevelSubgrid

    root, mesh, twin = refined
    levels = LevelSubgrid(
        root / "subgrid", mesh, lambda xs, ys: twin.subgrid_elevation(xs, ys, **TABLE)
    )
    for lev in np.unique(mesh.level):
        for i in np.flatnonzero(mesh.level == lev)[
            :: max(1, int((mesh.level == lev).sum()) // 5)
        ]:
            block = levels.block(int(i))
            n, size = block.shape[0], float(mesh.size[i])
            centres = (np.arange(n) + 0.5) * size / n - size / 2
            expected = _plane(
                mesh.x[i] + centres[None, :], mesh.y[i] + centres[:, None]
            )
            np.testing.assert_allclose(block, expected, atol=1e-3)
    assert levels.n_filled > 0
    levels.close()


def test_regular_dep_tif_is_on_the_frame_subgrid_pixels_and_nan_off_the_mesh(refined):
    root, mesh, _ = refined
    with rasterio.open(root / "subgrid" / "dep_subgrid.tif") as src:
        z, t = src.read(1), src.transform
    assert z.shape == (NROW * 10, NCOL * 10) and t.a == 10.0 and t.e == 10.0
    ys, xs = (
        Y0 + (np.arange(z.shape[0]) + 0.5) * 10.0,
        X0 + (np.arange(z.shape[1]) + 0.5) * 10.0,
    )
    on = mesh.locate(*np.meshgrid(xs, ys)) >= 0
    assert np.isnan(z[~on]).all() and (~on).any()
    np.testing.assert_allclose(z[on], _plane(*np.meshgrid(xs, ys))[on], atol=1e-3)


def test_refined_twin_writes_ini_per_cell_and_drops_the_manningfile(refined):
    from src.sfincs_run import parse_sfincs_inp

    root, mesh, _ = refined
    inp = parse_sfincs_inp(root / "sfincs.inp")
    assert inp["inifile"] == "sfincs.ini" and "manningfile" not in inp
    ini = np.fromfile(root / "sfincs.ini", dtype="<f4")
    assert ini.size == mesh.n_cells and np.all(ini[mesh.mask == 2] == 0.0)
    assert np.all(ini[mesh.mask != 2] == -9999.0)


def test_vectorised_block_search_builds_the_upstream_table(tmp_path):
    import xarray as xr
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod
    from src.hydromt_sfincs_patch import patch_quadtree_subgrid

    burn, dem = _burn_raster(tmp_path / "burn.tif"), _plane_raster(tmp_path / "dem.tif")
    upstream = mod.SubgridTableQuadtree.build
    tables = []
    try:
        for patched in (False, True):
            if patched:
                patch_quadtree_subgrid(
                    1e6
                )  # 2 pixels per side on every level, as upstream below
            _, twin, _ = _refined_twin(tmp_path / f"m{patched}", burn, dem)
            twin.create_subgrid(
                **{**TABLE, "nr_subgrid_pixels": 2},
                write_dep_tif=False,
                write_man_tif=False,
            )
            tables.append(twin.table.copy(deep=True))
    finally:
        mod.SubgridTableQuadtree.build = upstream
    xr.testing.assert_identical(*tables)


def test_threaded_blocks_build_the_serial_table_and_tifs(tmp_path, monkeypatch):
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod
    from src.hydromt_sfincs_patch import patch_quadtree_subgrid
    from src.mesh_model import QuadtreeTwin

    regular_tif = QuadtreeTwin._regular_tif_on_mesh
    monkeypatch.setattr(
        QuadtreeTwin,
        "_regular_tif_on_mesh",
        lambda self, *args: regular_tif(self, *args, tile_px=48),  # many tiles
    )

    burn, dem = _burn_raster(tmp_path / "burn.tif"), _plane_raster(tmp_path / "dem.tif")
    upstream = mod.SubgridTableQuadtree.build
    tables, roots = [], []
    try:
        for n_workers in (1, 4):
            patch_quadtree_subgrid(10.0, n_workers=n_workers)
            root = tmp_path / f"m{n_workers}"
            _, twin, _ = _refined_twin(root, burn, dem)
            # nrmax 80: 2 to 13 cells per block side, 4 to 48 blocks per level
            twin.create_subgrid(
                **{**TABLE, "nrmax": 80}, write_dep_tif=True, write_man_tif=True
            )
            tables.append(twin.table.copy(deep=True))
            roots.append(root)
    finally:
        patch_quadtree_subgrid(10.0, n_workers=1)
        mod.SubgridTableQuadtree.build = upstream
    xr.testing.assert_identical(*tables)
    level_tifs = sorted(
        p.name for p in (roots[0] / "subgrid").glob("dep_subgrid_lev*.tif")
    )
    assert level_tifs
    for name in [*level_tifs, "dep_subgrid.tif", "manning_subgrid.tif"]:
        with (
            rasterio.open(roots[0] / "subgrid" / name) as a,
            rasterio.open(roots[1] / "subgrid" / name) as b,
        ):
            np.testing.assert_array_equal(a.read(1), b.read(1))


def test_skeleton_twin_takes_a_written_mesh_and_reuses_its_table(refined, tmp_path):
    import shutil

    from hydromt_sfincs import SfincsModel
    from src.grid import Mesh
    from src.mesh_model import QTR_FILE, QuadtreeTwin, copy_subgrid_table

    root, mesh, _ = refined
    sf = SfincsModel(root=str(tmp_path / "skeleton"), mode="w+", write_gis=False)
    sf.grid.create(
        x0=X0,
        y0=Y0,
        dx=FRAME_M,
        dy=FRAME_M,
        nmax=NROW,
        mmax=NCOL,
        rotation=0.0,
        epsg=EPSG,
    )
    sf.config.set("sbgfile", "sfincs_subgrid.nc")
    twin = QuadtreeTwin(sf)
    alone = tmp_path / "production"  # as rule 11's production directory: no sfincs.inp
    alone.mkdir()
    shutil.copy2(root / QTR_FILE, alone / QTR_FILE)
    adopted = twin.adopt_mesh_file(alone / QTR_FILE)
    assert adopted.fingerprint() == mesh.fingerprint()
    sf.write()
    twin.write(tmp_path / "skeleton", table=False)
    assert (
        Mesh.from_quadtree(tmp_path / "skeleton" / QTR_FILE).fingerprint()
        == mesh.fingerprint()
    )
    assert copy_subgrid_table(root, tmp_path / "skeleton")


def test_frame_mask_is_active_where_the_mesh_covers_the_frame_cell(built):
    from hydromt_sfincs import SfincsModel
    from src.mesh_model import frame_mask, set_regular_grid

    mesh, *_ = built
    da = frame_mask(mesh, GRID_DEF)
    assert da.shape == (NROW, NCOL)
    assert not da.values[NROW - 4 :, NCOL - 4 :].any() and da.values[: NROW - 4].all()
    sf = SfincsModel(mode="w+", write_gis=False)
    with pytest.raises(ValueError, match="grid_def"):
        set_regular_grid(sf, mesh)
    set_regular_grid(sf, mesh, GRID_DEF)
    assert sf.grid.mask.shape == (NROW, NCOL)


def test_initial_levels_hold_sea_river_and_dried_pockets_per_cell(built):
    import geopandas as gpd
    from src.water_surface import initial_levels_on_mesh

    mesh, *_ = built
    paint = PaintGrid(mesh)
    ys = Y0 + (np.arange(paint.shape[0]) + 0.5) * paint.dx
    xs = X0 + (np.arange(paint.shape[1]) + 0.5) * paint.dx
    xx, yy = np.meshgrid(xs, ys)
    pocket = (
        (xx > X0 + 2000.0) & (xx < X0 + 2400.0) & (yy < Y0 + 400.0)
    )  # one 400 m cell
    sea = (xx < X0 + 800.0) | pocket
    channel = (yy > CHANNEL_Y[0]) & (yy < CHANNEL_Y[1]) & (xx > X0 + 800.0)
    bed = np.where(paint.per_cell(pocket, "any"), -1.0, 1.0).astype(np.float32)
    nodes = gpd.GeoDataFrame(
        {"level_m": [1.5]},
        geometry=gpd.points_from_xy([X0 + 1500.0], [Y0 + 1200.0]),
        crs=EPSG,
    )
    levels, n_dried, n_river = initial_levels_on_mesh(
        paint, bed, sea, -0.3, nodes, channel
    )
    assert n_dried == pocket.sum() and n_river == (channel & ~sea).sum()
    np.testing.assert_allclose(
        levels[paint.per_cell(xx < X0 + 750.0, "majority") & (mesh.x < X0 + 750.0)],
        -0.3,
    )
    np.testing.assert_allclose(levels[paint.per_cell(pocket, "any")], -1.0)
    in_channel = (np.abs(mesh.y - 1200.0 - Y0) < 20.0) & (mesh.x > X0 + 900.0)
    np.testing.assert_allclose(levels[in_channel], 1.5)
    far = (mesh.x > X0 + 2600.0) & (mesh.y < Y0 + 500.0)
    assert far.any() and np.isnan(levels[far]).all()


def test_discharge_may_enter_channel_and_sea_cells_only(built, tmp_path):
    import geopandas as gpd
    from shapely.geometry import LineString
    from src.sfincs_run import source_water_cells

    mesh, *_ = built
    _, landuse = _frame()
    path = tmp_path / "landuse.tif"
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=NROW,
        width=NCOL,
        count=1,
        dtype="uint8",
        crs=f"EPSG:{EPSG}",
        transform=Affine(FRAME_M, 0, X0, 0, FRAME_M, Y0),
    ) as dst:
        dst.write(landuse, 1)
    rivers = gpd.GeoDataFrame(
        {"reach_id": ["1"], "width": [40.0]},
        geometry=[
            LineString([(X0 + 800.0, Y0 + 1200.0), (X0 + NCOL * FRAME_M, Y0 + 1200.0)])
        ],
        crs=EPSG,
    )
    water = source_water_cells(mesh, rivers, path)
    assert water[mesh.x < X0 + 750.0].all()
    assert water[(np.abs(mesh.y - Y0 - 1200.0) < 30.0) & (mesh.x > X0 + 900.0)].all()
    assert not water[(mesh.x > X0 + 2000.0) & (mesh.y < Y0 + 500.0)].any()


def test_refined_map_is_painted_with_zs_one_frame_at_a_time(refined):
    import xarray as xr
    from src.postprocessing import _painted_map

    root, mesh, _ = refined
    zs = np.stack([np.arange(mesh.n_cells, dtype=np.float32) + t for t in range(3)])
    ds = xr.Dataset(
        {
            "zs": (("time", "nmesh2d_face"), zs),
            "zsmax": (("timemax", "nmesh2d_face"), zs[-1:]),
        },
        coords={
            "mesh2d_face_x": ("nmesh2d_face", mesh.x),
            "mesh2d_face_y": ("nmesh2d_face", mesh.y),
        },
    )
    fn = root / "sfincs_map_test.nc"
    ds.to_netcdf(fn)
    out = _painted_map(root, fn)
    assert out["zs"].chunks is not None and out["zs"].shape[0] == 3
    paint = PaintGrid(mesh)
    has = paint.cell >= 0
    frame = out["zs"].isel(time=2).values
    np.testing.assert_array_equal(frame[has], zs[2][paint.cell[has]])
    assert np.isnan(frame[~has]).all()
    np.testing.assert_array_equal(out["zsmax"].values[0][has], zs[2][paint.cell[has]])


def _constant_raster(path, value, px=10.0):
    h, w = int(NROW * FRAME_M / px), int(NCOL * FRAME_M / px)
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=h,
        width=w,
        count=1,
        dtype="float32",
        crs=f"EPSG:{EPSG}",
        transform=Affine(px, 0, X0, 0, px, Y0),
    ) as dst:
        dst.write(np.full((h, w), value, dtype="float32"), 1)
    return path


def test_measure_rebuild_keeps_untouched_cells_of_the_baseline_table(refined, tmp_path):
    from hydromt_sfincs import SfincsModel
    from hydromt_sfincs.components.quadtree import subgrid_quadtree_builder as mod
    from src.adaptation_method_pre import _rebuild_subgrid
    from src.hydromt_sfincs_patch import patch_quadtree_subgrid, raster_catalog_entry
    from src.mesh_model import QTR_FILE, QuadtreeTwin, write_subgrid_sources

    root, mesh, _ = refined
    dem = next(p for p in root.parent.glob("dem.tif"))
    man = _constant_raster(tmp_path / "man.tif", 0.03)
    sources = write_subgrid_sources(
        tmp_path,
        {"dem": raster_catalog_entry(dem)},
        [{"elevation": "dem"}],
        [{"elevation": "dem"}],
        [],
    )
    baseline_dep = root / "subgrid" / "dep_subgrid.tif"
    settings = {"nr_levels": 5, "nrmax": 2000}
    upstream = mod.SubgridTableQuadtree.build
    tables = {}
    try:
        patch_quadtree_subgrid(10.0)
        for name in ("unchanged", "changed"):
            sf = SfincsModel(root=str(tmp_path / name), mode="w+", write_gis=False)
            sf.grid.create(
                x0=X0,
                y0=Y0,
                dx=FRAME_M,
                dy=FRAME_M,
                nmax=NROW,
                mmax=NCOL,
                rotation=0.0,
                epsg=EPSG,
            )
            twin = QuadtreeTwin.of(sf)
            twin.adopt_mesh_file(root / QTR_FILE)
            twin.use_sources(sources, baseline_dep)
            dep = sf.data_catalog.get_rasterdataset(str(baseline_dep)).load()
            new = dep
            if name == "changed":
                xx, yy = np.meshgrid(
                    dep.raster.xcoords.values, dep.raster.ycoords.values
                )
                box = (
                    (xx > X0 + 2400.0) & (xx < X0 + 2800.0) & (yy < Y0 + 400.0)
                )  # one 400 m cell
                new = dep.where(~box, dep - 2.0)
            _rebuild_subgrid(sf, new, str(man), dep, None, settings)
            tables[name] = twin.table.load()
        sf = SfincsModel(root=str(tmp_path / "direct"), mode="w+", write_gis=False)
        sf.grid.create(
            x0=X0,
            y0=Y0,
            dx=FRAME_M,
            dy=FRAME_M,
            nmax=NROW,
            mmax=NCOL,
            rotation=0.0,
            epsg=EPSG,
        )
        twin = QuadtreeTwin.of(sf)
        twin.adopt_mesh_file(root / QTR_FILE)
        twin.use_sources(sources, baseline_dep)
        twin.create_subgrid(
            elevation_list=[{"elevation": "dem"}],
            roughness_list=[{"manning": str(man)}],
            nr_subgrid_pixels=10,
            nr_levels=5,
            nrmax=2000,
            write_dep_tif=False,
            write_man_tif=False,
        )
        direct = twin.table.load()
    finally:
        mod.SubgridTableQuadtree.build = upstream
    for var in direct.data_vars:
        np.testing.assert_array_equal(
            tables["unchanged"][var].values, direct[var].values
        )
    zmin = tables["changed"]["z_zmin"].values
    inside = (mesh.x > X0 + 2400.0) & (mesh.x < X0 + 2800.0) & (mesh.y < Y0 + 400.0)
    assert inside.any() and np.all(zmin[inside] < direct["z_zmin"].values[inside] - 1.9)
    np.testing.assert_array_equal(zmin[~inside], direct["z_zmin"].values[~inside])


def test_cell_min_is_the_lowest_pixel_of_each_cell(built, tmp_path):
    import xarray as xr
    from src.mesh_model import cell_min

    mesh, *_ = built
    px = 25.0
    xs = X0 + (np.arange(int(NCOL * FRAME_M / px)) + 0.5) * px
    ys = Y0 + (np.arange(int(NROW * FRAME_M / px)) + 0.5) * px
    da = xr.DataArray(
        _plane(xs[None, :], ys[:, None]), coords={"y": ys, "x": xs}, dims=("y", "x")
    )
    da.raster.set_crs(EPSG)
    got = cell_min(mesh, da)
    half = (
        mesh.size / 2 - px / 2
    )  # the lowest pixel centre: west edge (+x rises), north edge (+y falls)
    np.testing.assert_allclose(got, _plane(mesh.x - half, mesh.y + half), atol=1e-9)


def test_frame_mask_keeps_the_boundary_codes_of_the_mesh(built):
    from src.mesh_model import frame_mask

    mesh, *_ = built
    da = frame_mask(mesh, GRID_DEF)
    assert (da.values[:, 0] == 2).all() and (da.values == 3).any()


def test_mesh_grid_data_paints_mask_elevation_and_roughness_per_cell(refined):
    from src.mesh_model import mesh_grid_data

    root, mesh, _ = refined
    data = mesh_grid_data(root)
    paint = PaintGrid(mesh)
    has = paint.cell >= 0
    assert data["mask"].shape == paint.shape
    np.testing.assert_array_equal(data["mask"].values[has], mesh.mask[paint.cell[has]])
    man = data["manning"].values
    active = has & (data["mask"].values > 0)
    assert (man[active] > 0).all() and (man[~has] == -9999.0).all()
    # One value per cell: every pixel of a coarse cell holds the same n.
    coarse = int(np.flatnonzero(mesh.active & (mesh.level == 1))[0])
    assert np.unique(man[paint.cell == coarse]).size == 1


def test_read_map_reads_a_refined_map_per_cell(refined):
    import xarray as xr
    from src.sfincs_map import nearest_active_cells, read_map

    root, mesh, _ = refined
    keep = np.flatnonzero(mesh.active)
    zs = np.stack([keep.astype(np.float32) + t for t in range(2)])
    xr.Dataset(
        {"zs": (("time", "nmesh2d_face"), zs)},
        coords={
            "mesh2d_face_x": ("nmesh2d_face", mesh.x[keep]),
            "mesh2d_face_y": ("nmesh2d_face", mesh.y[keep]),
        },
    ).to_netcdf(root / "sfincs_map.nc")
    cells, _ = nearest_active_cells(mesh, mesh.x[keep[:3]], mesh.y[keep[:3]])
    np.testing.assert_array_equal(cells, keep[:3])
    np.testing.assert_array_equal(
        read_map(root / "sfincs_map.nc", "zs", cells).values[1], keep[:3] + 1.0
    )


def test_closed_boundary_cells_are_written_as_plain_active_cells(tmp_path):
    from src.grid import Mesh
    from src.mesh_model import QTR_FILE

    burn, dem = _burn_raster(tmp_path / "burn.tif"), _plane_raster(tmp_path / "dem.tif")
    sf, twin, mesh = _refined_twin(tmp_path / "m", burn, dem)
    held = np.flatnonzero(mesh.mask == 2)
    twin.close_boundary_cells(held[:2])
    twin.write_grid(tmp_path / "m")
    written = Mesh.from_quadtree(tmp_path / "m" / QTR_FILE).mask
    assert np.all(written[held[:2]] == 1) and np.all(written[held[2:]] == 2)
    assert np.array_equal(written, mesh.mask)
