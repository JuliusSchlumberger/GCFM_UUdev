"""Tests for src.mesh_paint.PaintGrid on one-level and refined synthetic meshes."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import shapely
from affine import Affine
from shapely.geometry import LineString, box
from src.grid import Mesh
from src.mesh_paint import PaintGrid
from src.protection_weir import GridArrays, cap_pocket_cells

EPSG = 32631
X0, Y0, DX, NMAX, MMAX = 300000.0, 4500000.0, 400.0, 5, 6
GRID_DEF = {"x0": X0, "y0": Y0, "dx": DX, "nmax": NMAX, "mmax": MMAX, "epsg": EPSG}


def _refined_mesh(tmp_path: Path) -> Mesh:
    from hydromt_sfincs import SfincsModel

    sf = SfincsModel(root=str(tmp_path / "model"), mode="w+")
    polygons = gpd.GeoDataFrame(
        {"refinement_level": [1, 2]},
        geometry=[
            box(X0 + 900, Y0 + 500, X0 + 1700, Y0 + 1300),
            box(X0 + 1100, Y0 + 700, X0 + 1300, Y0 + 900),
        ],
        crs=EPSG,
    )
    sf.quadtree_grid.create(
        x0=X0,
        y0=Y0,
        nmax=NMAX,
        mmax=MMAX,
        dx=DX,
        dy=DX,
        rotation=0.0,
        epsg=EPSG,
        refinement_polygons=polygons,
    )
    sf.quadtree_grid.write(str(tmp_path / "sfincs.nc"))
    return Mesh.from_quadtree(tmp_path / "sfincs.nc")


def _segment_keys(coords: np.ndarray) -> set:
    return {
        tuple(sorted([(round(a, 3), round(b, 3)), (round(c, 3), round(d, 3))]))
        for a, b, c, d in coords
    }


def test_one_level_paint_grid_is_the_regular_grid():
    mask = np.ones((NMAX, MMAX), dtype=np.int8)
    mask[0, :2] = 0
    paint = PaintGrid(Mesh.from_grid_def(GRID_DEF, mask))
    assert paint.shape == (NMAX, MMAX)
    assert paint.transform == Affine(DX, 0.0, X0, 0.0, DX, Y0)
    assert np.array_equal(paint.paint(paint.mesh.mask, 0), mask)
    values = np.arange(NMAX * MMAX, dtype=float)
    assert np.array_equal(paint.per_cell(paint.paint(values, np.nan), "mean"), values)


def test_refined_cells_paint_their_whole_footprint_and_aggregate_back(tmp_path):
    mesh = _refined_mesh(tmp_path)
    paint = PaintGrid(mesh)
    assert paint.dx == DX / 4 and paint.shape == (NMAX * 4, MMAX * 4)
    counts = np.bincount(paint.cell.ravel(), minlength=mesh.n_cells)
    assert np.array_equal(counts, paint.pixels_per_cell**2)
    rng = np.random.default_rng(0)
    values = rng.integers(0, 5, mesh.n_cells)
    assert np.array_equal(paint.per_cell(paint.paint(values, -1), "mode"), values)
    flags = values == 3
    assert np.array_equal(paint.per_cell(paint.paint(flags, False), "any"), flags)
    assert np.array_equal(paint.per_cell(paint.paint(flags, False), "majority"), flags)
    field = paint.paint(values.astype(float), np.nan)
    field[0, 0] = 99.0  # one pixel of a cell above the rest sets that cell's max
    field[paint.cell == paint.cell[-1, -1]] = np.nan
    cell_max = paint.per_cell(field, "max")
    assert cell_max[paint.cell[0, 0]] == 99.0
    assert np.isnan(cell_max[paint.cell[-1, -1]]), "an all-NaN cell stays NaN"


def test_painted_faces_carry_their_value_along_the_whole_face(tmp_path):
    mesh = _refined_mesh(tmp_path)
    paint = PaintGrid(mesh)
    values = np.arange(mesh.n_faces, dtype=np.float32)
    u, v = paint.paint_faces(values)
    lengths = np.bincount(
        np.r_[u[np.isfinite(u)], v[np.isfinite(v)]].astype(int), minlength=mesh.n_faces
    )
    assert np.allclose(lengths * paint.dx, mesh.face_length)


def test_traced_class_boundary_becomes_one_segment_per_mesh_face(
    tmp_path, face_segments
):
    mesh = _refined_mesh(tmp_path)
    paint = PaintGrid(mesh)
    water_cells = mesh.level == 3
    water_cells |= (mesh.level == 1) & (mesh.m <= 2)
    grid = paint.grid_arrays(EPSG, np.zeros(mesh.n_cells))
    water = paint.paint(water_cells, False)
    lines = grid.seaward_edges(~water & grid.valid_mask, water)
    traced = gpd.GeoDataFrame(
        {"elevation": [1.0] * len(lines)}, geometry=lines, crs=EPSG
    )
    faces = paint.to_faces(traced, uniform=("elevation",))
    face_keys = _segment_keys(face_segments(mesh))
    out_keys = _segment_keys(
        np.array([[*g.coords[0], *g.coords[-1]] for g in faces.geometry])
    )
    interior = out_keys & face_keys
    assert len(out_keys) == len(faces)
    assert np.isclose(faces.length.sum(), traced.length.sum())
    # every segment not on an interior face runs along the domain edge
    for seg in out_keys - interior:
        (xa, ya), (xb, yb) = seg
        assert xa == xb in (X0, X0 + MMAX * DX) or ya == yb in (Y0, Y0 + NMAX * DX)
    assert np.array_equal(
        paint.to_faces(paint.to_pixel_edges(faces)).geometry.length,
        faces.geometry.length,
    )


def test_whole_face_segments_keep_their_geometry_and_order():
    paint = PaintGrid(Mesh.from_grid_def(GRID_DEF))
    segs = [
        LineString([(X0 + DX, Y0 + DX), (X0 + DX, Y0)]),
        LineString([(X0, Y0 + DX), (X0 + DX, Y0 + DX)]),
    ]
    gdf = gpd.GeoDataFrame({"elevation": [2.0, 3.0]}, geometry=segs, crs=EPSG)
    out = paint.to_faces(gdf, uniform=("elevation",))
    assert list(out.geometry) == segs and out["elevation"].tolist() == [2.0, 3.0]


def test_to_faces_rejects_mixed_values_on_one_face_and_edges_inside_a_cell(tmp_path):
    mesh = _refined_mesh(tmp_path)
    paint = PaintGrid(mesh)
    coarse = int(np.flatnonzero(mesh.level == 1)[0])
    x1 = mesh.x[coarse] + 0.5 * DX
    yb = mesh.y[coarse] - 0.5 * DX
    halves = [
        LineString([(x1, yb), (x1, yb + DX / 2)]),
        LineString([(x1, yb + DX / 2), (x1, yb + DX)]),
    ]
    gdf = gpd.GeoDataFrame({"elevation": [1.0, 2.0]}, geometry=halves, crs=EPSG)
    with pytest.raises(ValueError, match="differs along one mesh face"):
        paint.to_faces(gdf, uniform=("elevation",))
    inside = LineString([(mesh.x[coarse], yb), (mesh.x[coarse], yb + paint.dx)])
    with pytest.raises(ValueError, match="inside mesh cell"):
        paint.to_faces(gpd.GeoDataFrame(geometry=[inside], crs=EPSG))


def test_pocket_cap_lowers_only_the_fine_cell_block_it_reads(tmp_path):
    mesh = _refined_mesh(tmp_path)
    paint = PaintGrid(mesh)
    n_px = 2
    fine = int(np.flatnonzero(mesh.level == 3)[0])
    size = float(mesh.size[fine])
    x1 = mesh.x[fine] + 0.5 * size
    yb = mesh.y[fine] - 0.5 * size
    weir = gpd.GeoDataFrame(
        {"elevation": [10.0]},
        geometry=[LineString([(x1, yb), (x1, yb + size)])],
        crs=EPSG,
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


def test_grid_arrays_mark_inactive_and_missing_elevation_invalid():
    mask = np.ones((NMAX, MMAX), dtype=np.int8)
    mask[1, 1] = 0
    paint = PaintGrid(Mesh.from_grid_def(GRID_DEF, mask))
    z = np.zeros(NMAX * MMAX, dtype=np.float32)
    z[0] = np.nan
    grid = paint.grid_arrays(EPSG, z)
    assert isinstance(grid, GridArrays)
    assert (
        not grid.valid_mask[1, 1]
        and not grid.valid_mask[0, 0]
        and grid.valid_mask.sum() == NMAX * MMAX - 2
    )


def test_line_through_coarse_cells_is_routed_along_their_faces(tmp_path):
    paint = PaintGrid(_refined_mesh(tmp_path))
    through = LineString(
        [(X0 + 1600, Y0 + 200), (X0 + 2400, Y0 + 200)]
    )  # inside two 400 m cells
    gdf = gpd.GeoDataFrame(geometry=[through], crs=EPSG)
    with pytest.raises(ValueError, match="inside mesh cell"):
        paint.to_faces(gdf.iloc[:1])
    routed = paint.route_along_faces(gdf.iloc[:1])
    coords = list(shapely.line_merge(routed.geometry.union_all()).coords)
    assert coords[0] == (X0 + 1600, Y0 + 200) and coords[-1] == (X0 + 2400, Y0 + 200)
    # Down the west face, along the south edge of both cells, up the east edge; no spike on their shared face.
    assert len(paint.to_faces(routed)) == 4
    assert min(y for _, y in coords) == Y0 and max(y for _, y in coords) == Y0 + 200
    cut = paint.route_along_faces(
        gpd.GeoDataFrame(
            geometry=[
                LineString(
                    [
                        (X0 + 1600, Y0 + 1700),
                        (X0 + 1700, Y0 + 1700),
                        (X0 + 1700, Y0 + 2000),
                    ]
                )
            ],
            crs=EPSG,
        )
    )
    paint.to_faces(cut)


def test_int32_cell_index_paints_faces_and_cells_like_int64(tmp_path, monkeypatch):
    from src import mesh_paint

    mesh = _refined_mesh(tmp_path)
    small = PaintGrid(mesh)
    monkeypatch.setattr(mesh_paint, "_cell_dtype", lambda n: np.int64)
    wide = PaintGrid(mesh)
    assert small.cell.dtype == np.int32 and wide.cell.dtype == np.int64
    np.testing.assert_array_equal(small.cell, wide.cell)
    face_values = np.arange(len(mesh.face_a), dtype=np.float32)
    for a, b in zip(small.paint_faces(face_values), wide.paint_faces(face_values)):
        np.testing.assert_array_equal(a, b)
    field = np.arange(small.cell.size, dtype=float).reshape(small.shape)
    np.testing.assert_array_equal(
        small.per_cell(field, "max"), wide.per_cell(field, "max")
    )
