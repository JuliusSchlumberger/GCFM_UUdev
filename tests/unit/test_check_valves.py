"""Tests for the check valve placement on weir faces in src.check_valves."""

from src.check_valves import CHECK_VALVE_TYPE, check_valve_lines, polyline_faces
from src.grid import Mesh


def _mesh():
    grid = {
        "x0": 0.0,
        "y0": 0.0,
        "dx": 100.0,
        "nmax": 2,
        "mmax": 3,
        "epsg": 32631,
        "rotation": 0.0,
    }
    return Mesh.from_grid_def(grid)


def test_valves_run_from_land_to_water_and_skip_same_side_faces():
    mesh = _mesh()
    # Weir along x = 100 (y 0-200) between column 0 (water) and column 1 (land),
    # and along x = 200 between two land columns.
    faces = polyline_faces([[100.0, 0.0], [100.0, 200.0]], mesh) + polyline_faces(
        [[200.0, 0.0], [200.0, 200.0]], mesh
    )
    water = mesh.x < 100.0
    gdf, skipped = check_valve_lines(faces, water, mesh, 100.0, "EPSG:32631")
    assert len(gdf) == 2 and skipped == 2
    assert (gdf["type"] == CHECK_VALVE_TYPE).all() and (gdf["par1"] == 100.0).all()
    for line in gdf.geometry:
        (x_in, _), (x_out, _) = line.coords
        assert x_in == 150.0 and x_out == 50.0


def test_inactive_cells_get_no_valve():
    mesh = _mesh()
    mesh.mask[mesh.x < 100.0] = 0
    faces = polyline_faces([[100.0, 0.0], [100.0, 200.0]], mesh)
    gdf, skipped = check_valve_lines(faces, mesh.x < 100.0, mesh, 100.0, "EPSG:32631")
    assert gdf.empty and skipped == 2
