"""SFINCS check valves on the weir faces: drainage from land to water only (rule 12a)."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import geopandas as gpd
import numpy as np
from shapely.geometry import LineString
from src.grid import Mesh

CHECK_VALVE_TYPE = (
    3  # SFINCS drainage type: Q = c sqrt(z_in - z_out), intake to outfall only
)
SIDE_OFFSET_M = 1.0  # off a weir face, to find the mesh cell on each side


def weir_polylines(weir_file: Path) -> list[tuple[list[str], list[list[float]]]]:
    """Return each polyline of a sfincs.weir file as (its text lines, its points)."""
    out = []
    lines = weir_file.read_text().split("\n")
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s and s[0].isalpha():
            nrow = int(lines[i + 1].split()[0])
            block = lines[i : i + 2 + nrow]
            out.append((block, [list(map(float, ln.split()[:2])) for ln in block[2:]]))
            i += 2 + nrow
        else:
            i += 1
    return out


def polyline_faces(pts: list[list[float]], mesh: Mesh) -> list[tuple[int, int]]:
    # Mesh cells (a, b) beside each finest-cell stretch of a face-following polyline,
    # a west/south of b, each pair once.
    step_m = float(mesh.size.min())
    faces = []
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        k = max(1, round(np.hypot(xb - xa, yb - ya) / step_m))
        f = (np.arange(k) + 0.5) / k
        mx, my = xa + f * (xb - xa), ya + f * (yb - ya)
        ox, oy = (SIDE_OFFSET_M, 0.0) if abs(xa - xb) < 1e-6 else (0.0, SIDE_OFFSET_M)
        a, b = mesh.locate(mx - ox, my - oy), mesh.locate(mx + ox, my + oy)
        faces += [
            (int(i), int(j)) for i, j in zip(a, b) if i >= 0 and j >= 0 and i != j
        ]
    return list(dict.fromkeys(faces))


def weir_faces(weir_file: Path, mesh: Mesh) -> list[tuple[int, int]]:
    """Return the two mesh cells beside every face of a sfincs.weir file, each pair once."""
    return list(
        dict.fromkeys(
            f for _, pts in weir_polylines(weir_file) for f in polyline_faces(pts, mesh)
        )
    )


def write_valve_file(
    path: Path,
    faces: list,
    wet: np.ndarray,
    active: np.ndarray,
    xy: Callable,
    coef: float,
) -> dict:
    """Write one check valve per face from its dry to its wet cell; faces without that pair get none.

    Cells are any keys of wet and active; xy gives a cell's centre.
    """
    valves, skipped = valve_pairs(faces, wet, active)
    with open(path, "w") as fh:
        for land, water in valves:
            (xl, yl), (xw, yw) = xy(land), xy(water)
            fh.write(
                f"{xl:.1f} {yl:.1f} {xw:.1f} {yw:.1f} {CHECK_VALVE_TYPE} {coef:g}\n"
            )
    return {"valves": len(valves), "faces": len(faces), "faces_without_valve": skipped}


def valve_pairs(faces: list, water: np.ndarray, active: np.ndarray) -> tuple[list, int]:
    """Return (land cell, water cell) per face with one active cell of each, and the faces without."""
    pairs, skipped = [], 0
    for a, b in faces:
        if not (active[a] and active[b]) or water[a] == water[b]:
            skipped += 1
            continue
        pairs.append((a, b) if water[b] else (b, a))
    return pairs, skipped


def check_valve_lines(
    faces: list, water: np.ndarray, mesh: Mesh, coef: float, crs
) -> tuple[gpd.GeoDataFrame, int]:
    """Return one check valve line per land/water face (intake on land), and the faces without.

    The line runs between the two cell centres, as SFINCS reads sfincs.drn
    (intake first); par1 is the coefficient c (m^2.5/s).
    """
    pairs, skipped = valve_pairs(faces, water, mesh.active)
    gdf = gpd.GeoDataFrame(
        {
            "name": [f"valve{k}" for k in range(len(pairs))],
            "type": CHECK_VALVE_TYPE,
            "par1": float(coef),
            **{f"par{i}": 0.0 for i in range(2, 7)},
        },
        geometry=[
            LineString([(mesh.x[land], mesh.y[land]), (mesh.x[wet], mesh.y[wet])])
            for land, wet in pairs
        ],
        crs=crs,
    )
    return gdf, skipped
