"""Shared fixtures for the unit tests (synthetic data only, no raw data).

The pipeline's own modules live under ``workflow/src`` and are imported as
``src.<module>``, as the Snakemake scripts do.
"""

import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import LineString

_REPO_ROOT = Path(__file__).resolve().parents[2]
# workflow/: `src.<module>`; analysis/: its scripts by name; repo root: plot_dag.
for _path in (_REPO_ROOT, _REPO_ROOT / "analysis", _REPO_ROOT / "workflow"):
    sys.path.insert(0, str(_path))


def _face_segments(mesh) -> np.ndarray:
    """End points (x0, y0, x1, y1) of every face; a face spans the smaller of its two cells."""
    a, b = mesh.face_a, mesh.face_b
    small = np.where(mesh.size[a] <= mesh.size[b], a, b)
    half = 0.5 * mesh.size[small]
    u = mesh.face_dir == 0
    xe = np.where(u, mesh.x[a] + 0.5 * mesh.size[a], mesh.x[small] - half)
    ye = np.where(u, mesh.y[small] - half, mesh.y[a] + 0.5 * mesh.size[a])
    x1 = np.where(u, xe, mesh.x[small] + half)
    y1 = np.where(u, mesh.y[small] + half, ye)
    return np.c_[xe, ye, x1, y1]


@pytest.fixture
def face_segments():
    return _face_segments


def _network(reaches: dict[str, dict]) -> gpd.GeoDataFrame:
    """Build a SWORD-like reach table from {reach_id: {"dn": [...], "width": w}}.

    ``rch_id_dn`` is written as a bracketed string, the way the cleaned SWORD
    network stores it. Geometries are dummy straight lines; only topology and
    width matter to the code under test.
    """
    rows = []
    for k, (reach_id, spec) in enumerate(reaches.items()):
        dn = spec.get("dn", [])
        rows.append(
            {
                "reach_id": reach_id,
                "rch_id_dn": "[" + ", ".join(dn) + "]",
                "width": float(spec.get("width", 100.0)),
                "geometry": LineString([(k * 1000.0, 0.0), (k * 1000.0 + 900.0, 0.0)]),
            }
        )
    return gpd.GeoDataFrame(rows, geometry="geometry", crs="EPSG:32631")


@pytest.fixture
def network():
    """Return the factory that builds a synthetic reach table from a dict."""
    return _network


@pytest.fixture(scope="session")
def water_surface_cfg() -> dict:
    """Return a complete ``river_processing.water_surface`` block on a coarse test grid."""
    return {
        "node_spacing_m": 500,
        "median_half_window_m": 1000,
        "smoothing_m": 3000,
        "slope_smoothing_m": 3000,
        "mouth_level_tol_m": 0.5,
        "water_body": {"min_width_m": 1000.0, "sea_class_fraction": 0.5},
        "step_threshold_m": 0.5,
        "structure_min_drop_m": 0.2,
        "use_sword_obstructions": True,
        "structures": [],
        "surface_fit": "two_scale",
        "single_smoothing_m": 20000,
    }


@pytest.fixture(scope="session")
def bed_cfg() -> dict:
    """Return a complete ``river_depth_modelling.bed`` block."""
    return {
        "design_discharge": "bankfull",
        "slope_floor": 2.0e-5,
        "width_smoothing_m": 5000.0,
        "bathymetry_handover_m": 5000.0,
        "bathymetry_margin_m": 0.1,
        "froude_cap": 0.95,
        "gvf_max_step_m": 50.0,
        "period_start": "2023-07-01",
        "bed_method": "manning",
        "slope_resolved_min": 3.0e-5,
        "inversion_width_exponent_fallback": 0.4,
        "velocity_head": False,
        "mouth_depth_zone_m": 0.0,
        "mouth_depth_growth_max_m": 0.0,
    }
