"""Smoke tests for the quick-look figure renderer in quicklook.py."""

import subprocess
from pathlib import Path

import geopandas as gpd
import matplotlib.image as mpimg
import numpy as np
import pandas as pd
import pytest
import rasterio
import xarray as xr
from affine import Affine
from quicklook import STAGES, git_hash, render
from shapely.geometry import LineString, Point, box

FIGURES = Path(__file__).resolve().parents[2] / ".baseline" / "figures"
CRS = "EPSG:32631"
N = 40
DX = 100.0


def _mesh_panels(land, river_row, tmp: Path) -> dict:
    """Mesh built by src.mesh_build on the synthetic delta, painted at its finest cell."""
    from hydromt_sfincs import SfincsModel
    from src.mesh_build import MeshSpec, build_mesh
    from src.mesh_paint import PaintGrid

    px = 10.0
    burn = np.where(np.kron(river_row & land, np.ones((10, 10))), -4.0, np.nan).astype(
        "float32"
    )
    with rasterio.open(
        tmp / "burn.tif",
        "w",
        driver="GTiff",
        height=burn.shape[0],
        width=burn.shape[1],
        count=1,
        dtype="float32",
        crs=CRS,
        transform=Affine(px, 0, 0, 0, px, 0),
        nodata=np.nan,
    ) as dst:
        dst.write(burn, 1)
    frame_mask = np.ones((N, N), dtype=np.int8)
    frame_mask[:, 0] = 2
    spec = MeshSpec(400.0, 50.0, 25.0, 100.0, 300.0, 2000.0, 0.5)
    grid_def = {
        "x0": 0.0,
        "y0": 0.0,
        "dx": DX,
        "nmax": N,
        "mmax": N,
        "epsg": 32631,
        "rotation": 0.0,
    }
    landuse = np.where(land, 40, 200).astype(np.uint8)
    mesh, _ = build_mesh(
        SfincsModel(root=str(tmp / "qt"), mode="w+"),
        grid_def,
        frame_mask,
        landuse,
        tmp / "burn.tif",
        spec,
    )
    paint = PaintGrid(mesh)
    xy = (np.arange(paint.shape[0]) + 0.5) * paint.dx

    def da(values):
        return xr.DataArray(values, coords={"y": xy, "x": xy}, dims=("y", "x"))

    return {
        "cell_size_m": da(paint.paint(mesh.size, np.nan)),
        "mask": da(paint.paint(mesh.mask.astype(float), np.nan)),
    }


@pytest.fixture(scope="module")
def delta(tmp_path_factory):
    """Synthetic delta: sea in the west, land rising east, a river along the middle row."""
    x = np.arange(N) * DX + DX / 2
    y = np.arange(N) * DX + DX / 2
    xx, yy = np.meshgrid(x, y)
    elevation = -6.0 + 14.0 * xx / xx.max()
    river_row = np.abs(yy - y[N // 2]) < 1.5 * DX
    land = elevation > 0
    elevation_burned = np.where(river_row & land, elevation - 4.0, elevation)
    elevation_conditioned = np.where(
        river_row & land, np.minimum.accumulate(elevation, axis=1) - 0.5, elevation
    )
    landuse = np.where(land, 40, 80).astype(float)
    landuse[(xx > 2500) & (xx < 3200) & (yy > 2600) & (yy < 3400)] = 50
    manning_n = np.select([landuse == 80, landuse == 50], [0.02, 0.08], 0.04)
    max_depth = np.clip(1.8 - elevation, 0.0, None) * land
    max_depth_adapted = np.where(xx < 2000, 0.0, max_depth)
    attribution = np.where(max_depth > 0, np.where(xx < 2000, 1, 2), 0).astype(float)

    def da(values):
        return xr.DataArray(values, coords={"y": y, "x": x}, dims=("y", "x"))

    coast_x = float(x[np.argmax(elevation[0] > 0)])
    river = gpd.GeoDataFrame(
        {"width": [900.0, 400.0, 250.0], "depth_m": [12.0, 7.0, 4.0]},
        geometry=[
            LineString([(4000, 2000), (3000, 2000)]),
            LineString([(3000, 2000), (coast_x, 2000)]),
            LineString([(3000, 2000), (coast_x, 3000)]),
        ],
        crs=CRS,
    )
    weir = gpd.GeoDataFrame(
        {"crest_m": [2.5, 3.5]},
        geometry=[
            LineString([(coast_x, 0), (coast_x, 1900)]),
            LineString([(coast_x, 2100), (coast_x, 4000)]),
        ],
        crs=CRS,
    )
    domain = gpd.GeoDataFrame(geometry=[box(0, 0, N * DX, N * DX)], crs=CRS)
    land_poly = gpd.GeoDataFrame(geometry=[box(coast_x, 0, N * DX, N * DX)], crs=CRS)
    outflow = gpd.GeoDataFrame(
        geometry=[Point(coast_x, 2000), Point(coast_x, 3000)], crs=CRS
    )

    t = pd.date_range("2020-01-01", periods=168, freq="h")
    time_hr = np.arange(len(t))
    tide = 0.8 * np.sin(2 * np.pi * time_hr / 12.42)
    surge = 2.5 * np.exp(-(((time_hr - 84) / 10.0) ** 2))
    discharge = 900 + 3000 * np.exp(-(((time_hr - 96) / 30.0) ** 2))
    flooded_km2 = np.clip(np.cumsum(np.maximum(surge - 1.0, 0)) * 2.0, 0, None)

    return {
        "01_domain": {"delta_polygon": land_poly, "domain": domain},
        "02_river_network": {"river_network": river},
        "05_landuse_source": {
            "landuse_source": da(landuse),
            "land_polygons": land_poly,
        },
        "06_elevation": {"elevation_m": da(elevation), "landuse": da(landuse)},
        "07c_storm_tide_hydrographs": {"storm_tide": pd.Series(tide + surge, index=t)},
        "07d_boundary_forcings": {
            "river_discharge": pd.Series(discharge, index=t),
            "surge_water_level": pd.DataFrame(
                {"tide": tide, "tide + surge": tide + surge}, index=t
            ),
        },
        "08_clean_river_network": {
            "river_network_clean": river,
            "outflow_points": outflow,
        },
        "09_land_surface": {
            "landuse_channels": da(np.where(river_row, 80, landuse)),
            "manning": da(manning_n),
            "landuse_on_grid": da(landuse),
            "roughness_on_grid": da(manning_n),
        },
        "10_river_surface": {"elevation_conditioned_m": da(elevation_conditioned)},
        "11_depth_estimation": {
            "river_burned_dem_m": da(elevation_burned),
            "river_depth_m": river,
            "weir_crest_m": weir,
        },
        "11_mesh": _mesh_panels(land, river_row, tmp_path_factory.mktemp("mesh")),
        "12a_build_sfincs_skeleton": {"zsini_m": da(np.where(land, np.nan, 0.0))},
        "12b_land_bed_level": {
            "land_bed_level_m": da(np.where(land, elevation, np.nan))
        },
        "13a_run_spinup": {"max_depth_m": da(max_depth * 0.2)},
        "15_run_event": {
            "max_depth_m": da(max_depth),
            "flooded_area_km2": pd.Series(flooded_km2, index=t),
        },
        "17a_attribution_mask": {"attribution_mask": da(attribution)},
        "17b_adaptation": {"max_flood_depth_m": da(max_depth_adapted)},
    }


def test_every_stage_has_a_synthetic_case(delta):
    assert set(delta) == set(STAGES)


@pytest.mark.parametrize("stage", sorted(STAGES))
def test_render_writes_one_panel_per_variable(delta, stage):
    path = render(stage, delta[stage], scenario="synthetic", out_dir=FIGURES)
    assert path == FIGURES / f"{stage}_synthetic.png"
    height, width = mpimg.imread(path).shape[:2]
    n_panels = len(STAGES[stage])
    assert width == pytest.approx(4.2 * n_panels * 80, abs=2)
    assert height == pytest.approx(3.8 * 80, abs=2)


def test_render_rejects_missing_variable(delta, tmp_path):
    with pytest.raises(KeyError, match="missing variables"):
        render(
            "06_elevation",
            {"elevation_m": delta["06_elevation"]["elevation_m"]},
            "synthetic",
            tmp_path,
            commit="x",
        )


def test_render_rejects_unknown_stage(tmp_path):
    with pytest.raises(KeyError, match="unknown stage"):
        render("99_nope", {}, "synthetic", tmp_path, commit="x")


def test_raster_panel_requires_2d_data(tmp_path):
    with pytest.raises(ValueError, match="2D"):
        render(
            "06_elevation",
            {"elevation_m": np.zeros(5), "landuse": np.zeros(5)},
            "synthetic",
            tmp_path,
            commit="x",
        )


def test_git_hash_is_nogit_outside_a_git_checkout(monkeypatch):
    def _fail(cmd, **kwargs):
        raise subprocess.CalledProcessError(128, cmd)

    monkeypatch.setattr(subprocess, "run", _fail)
    assert git_hash() == "nogit"


def test_git_hash_is_nogit_without_git(monkeypatch):
    def _missing(cmd, **kwargs):
        raise FileNotFoundError(cmd[0])

    monkeypatch.setattr(subprocess, "run", _missing)
    assert git_hash() == "nogit"
