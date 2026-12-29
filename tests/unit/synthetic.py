"""Builders of the synthetic inputs shared by the unit tests."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from shapely.geometry import LineString
from src.gvf_solver import normal_depth

EPSG = 32631
CRS = f"EPSG:{EPSG}"
REFINED_GRID_DEF = {
    "x0": 300000.0,
    "y0": 4500000.0,
    "dx": 400.0,
    "nmax": 5,
    "mmax": 6,
    "epsg": EPSG,
}
CHANNEL_SLOPE, CHANNEL_WIDTH_M, CHANNEL_Q_M3S, CHANNEL_MANNING_N = (
    1e-4,
    200.0,
    500.0,
    0.03,
)
CHANNEL_SPACING_M = 500.0
CHANNEL_DOWNSTREAM = {"a": ["b"], "b": ["c", "side"], "c": [], "side": []}


def reach_table(reaches: dict[str, dict]) -> gpd.GeoDataFrame:
    """Build a SWORD-like reach table from {reach_id: {"dn": [...], "xy": [...], ...}}.

    ``rch_id_dn`` is written as a bracketed string, the way the cleaned SWORD
    network stores it. Optional per reach: ``width`` (m, default 100), ``wse``
    (m, default 0), ``obstr`` (SWORD obstruction type, default 0) and ``xy``
    (line vertices, m); without ``xy`` the reaches are 900 m lines in a row.
    """
    rows = []
    for k, (reach_id, spec) in enumerate(reaches.items()):
        xy = spec.get("xy", [(k * 1000.0, 0.0), (k * 1000.0 + 900.0, 0.0)])
        rows.append(
            {
                "reach_id": reach_id,
                "rch_id_dn": "[" + ", ".join(spec.get("dn", [])) + "]",
                "width": float(spec.get("width", 100.0)),
                "wse": float(spec.get("wse", 0.0)),
                "obstr_type": int(spec.get("obstr", 0)),
                "geometry": LineString(xy),
            }
        )
    return gpd.GeoDataFrame(rows, geometry="geometry", crs=CRS)


def write_tif(path: Path, values: np.ndarray, transform, crs=CRS, nodata=None) -> Path:
    """Write a 2D array as a single-band GeoTIFF of its own dtype."""
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=values.shape[0],
        width=values.shape[1],
        count=1,
        dtype=values.dtype,
        crs=crs,
        transform=transform,
        nodata=nodata,
    ) as dst:
        dst.write(values, 1)
    return path


def write_refined_quadtree(folder: Path, grid_def: dict) -> Path:
    """Write a hydromt_sfincs quadtree with a two-level patch inside a one-level patch.

    The patches sit 900 to 1700 m and 1100 to 1300 m east of ``x0`` (500 to
    1300 m and 700 to 900 m north of ``y0``), away from the domain edge.
    """
    from hydromt_sfincs import SfincsModel
    from shapely.geometry import box

    x0, y0 = grid_def["x0"], grid_def["y0"]
    polygons = gpd.GeoDataFrame(
        {"refinement_level": [1, 2]},
        geometry=[
            box(x0 + 900, y0 + 500, x0 + 1700, y0 + 1300),
            box(x0 + 1100, y0 + 700, x0 + 1300, y0 + 900),
        ],
        crs=grid_def["epsg"],
    )
    sf = SfincsModel(root=str(folder / "model"), mode="w+")
    sf.quadtree_grid.create(
        x0=x0,
        y0=y0,
        nmax=grid_def["nmax"],
        mmax=grid_def["mmax"],
        dx=grid_def["dx"],
        dy=grid_def["dx"],
        rotation=0.0,
        epsg=grid_def["epsg"],
        refinement_polygons=polygons,
    )
    path = folder / "sfincs.nc"
    sf.quadtree_grid.write(str(path))
    return path


def channel_node_table(n_nodes=201, split_at=None):
    """Straight channel along x running to the sea at x=0: reaches a (upstream), b, c (mouth)."""
    x = np.arange(n_nodes)[::-1] * CHANNEL_SPACING_M
    reach = np.where(x > 2 * x.max() / 3, "a", np.where(x > x.max() / 3, "b", "c"))
    q = np.full(n_nodes, CHANNEL_Q_M3S)
    if split_at is not None:
        q[x <= split_at] = 0.6 * CHANNEL_Q_M3S
    h_n = normal_depth(CHANNEL_Q_M3S, CHANNEL_WIDTH_M, CHANNEL_MANNING_N, CHANNEL_SLOPE)
    bed = CHANNEL_SLOPE * x - h_n
    return pd.DataFrame(
        {
            "node": np.arange(n_nodes),
            "reach_id": reach,
            "x": x,
            "y": np.zeros(n_nodes),
            "dist_to_sea_m": x,
            "width_m": CHANNEL_WIDTH_M,
            "slope": CHANNEL_SLOPE,
            "bed_m": bed,
            "level_m": bed + h_n,
            "fathom_level_m": bed + h_n,
            "informative": True,
            "bathymetry": False,
            "q_m3s": q,
        }
    ).sample(frac=1.0, random_state=0)  # the table is not in path order
