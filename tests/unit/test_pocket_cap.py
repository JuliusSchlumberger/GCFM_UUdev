"""Tests for src.protection_weir.cap_pocket_cells on a one-level and a refined mesh."""

import geopandas as gpd
import numpy as np
from shapely.geometry import LineString
from src.grid import Mesh
from src.mesh_paint import PaintGrid
from src.protection_weir import cap_pocket_cells

N_PX = 10
DX = 100.0
CREST = 11.0
# 1 x 4 mesh: river cell 0 | pocket 1 | full floodplain 2 | high slope 3
PAINT = PaintGrid(
    Mesh.from_grid_def(
        {"x0": 0.0, "y0": 0.0, "dx": DX, "nmax": 1, "mmax": 4, "epsg": 32631}
    )
)


def _elevation():
    z = np.full((N_PX, 4 * N_PX), 30.0, dtype=np.float32)
    z[:, 0:N_PX] = 5.0
    z[:, N_PX : 2 * N_PX] = 20.0
    z[:2, N_PX : N_PX + 3] = 8.0  # 6 pixels (600 m2) below the crest
    z[:, 2 * N_PX : 3 * N_PX] = 10.8
    return z


def _weirs():
    # Vertical faces between cells 0|1, 1|2 and 2|3, all at the same crest.
    lines = [LineString([(x, 0.0), (x, DX)]) for x in (DX, 2 * DX, 3 * DX)]
    return gpd.GeoDataFrame(
        {"elevation": [CREST] * 3}, geometry=lines, crs="EPSG:32631"
    )


def _cap(**kw):
    args = dict(max_wet_fraction=0.2, overtopping_m=(0.02, 0.5), below_crest_m=0.0) | kw
    z = _elevation()
    overlay, cap_m = cap_pocket_cells(
        _weirs(), lambda i: z[:, i * N_PX : (i + 1) * N_PX], PAINT, **args
    )
    full = np.full(z.shape, np.nan, dtype=np.float32)
    for i, block in overlay.items():
        full[:, i * N_PX : (i + 1) * N_PX] = block
    return full, np.isfinite(cap_m)


def test_only_the_small_wet_area_cell_is_a_pocket():
    _, pocket = _cap()
    assert pocket.tolist() == [False, True, False, False]


def test_pocket_pixels_above_the_crest_are_lowered_to_it_and_low_pixels_kept():
    overlay, _ = _cap()
    z = _elevation()
    block, orig = overlay[:, N_PX : 2 * N_PX], z[:, N_PX : 2 * N_PX]
    assert np.all(block[orig > CREST] == CREST)
    assert np.all(np.isnan(block[orig <= CREST]))
    assert np.all(np.isnan(np.delete(overlay, np.s_[N_PX : 2 * N_PX], axis=1)))


def test_overlay_never_raises_the_elevation():
    overlay, _ = _cap(below_crest_m=0.5)
    z = _elevation()
    changed = np.isfinite(overlay)
    assert changed.any() and np.all(overlay[changed] <= z[changed])
    assert np.all(overlay[changed] == CREST - 0.5)


def test_wet_fraction_at_or_above_the_maximum_is_not_a_pocket():
    _, pocket = _cap(max_wet_fraction=0.05)
    assert not pocket.any()


def test_pocket_depends_on_the_wet_fraction_not_the_cell_size():
    half = PaintGrid(
        Mesh.from_grid_def(
            {"x0": 0.0, "y0": 0.0, "dx": DX / 2, "nmax": 1, "mmax": 4, "epsg": 32631}
        )
    )
    weirs = gpd.GeoDataFrame(
        {"elevation": [CREST] * 3},
        geometry=[LineString([(x, 0.0), (x, DX / 2)]) for x in (DX / 2, DX, 1.5 * DX)],
        crs="EPSG:32631",
    )
    z = _elevation()
    _, cap_m = cap_pocket_cells(
        weirs, lambda i: z[:, i * N_PX : (i + 1) * N_PX], half, 0.2, (0.02, 0.5), 0.0
    )
    _, pocket = _cap()
    assert np.isfinite(cap_m).tolist() == pocket.tolist()


def test_pocket_cap_lowers_only_the_fine_cell_block_it_reads(refined_mesh):
    mesh = refined_mesh
    paint = PaintGrid(mesh)
    n_px = 2
    fine = int(np.flatnonzero(mesh.level == 3)[0])
    size = float(mesh.size[fine])
    x1 = mesh.x[fine] + 0.5 * size
    yb = mesh.y[fine] - 0.5 * size
    weir = gpd.GeoDataFrame(
        {"elevation": [10.0]},
        geometry=[LineString([(x1, yb), (x1, yb + size)])],
        crs="EPSG:32631",
    )
    blocks = {i: np.full((n_px, n_px), 20.0, np.float32) for i in range(mesh.n_cells)}
    blocks[fine][0, 0] = 5.0  # one pixel below the crest: 50 m x 50 m
    overlay, cap_m = cap_pocket_cells(
        weir,
        blocks.__getitem__,
        paint,
        max_wet_fraction=0.3,
        overtopping_m=(0.02, 0.5),
        below_crest_m=0.0,
    )
    assert np.isfinite(cap_m[fine]) and np.isfinite(cap_m).sum() == 1
    assert list(overlay) == [fine]
    block = overlay[fine]
    assert np.isnan(block[0, 0]) and np.all(block.ravel()[1:] == 10.0)
