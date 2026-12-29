"""Model datum: the DEM's geoid offset and the MDT's reference surface above it (rules 06, 07d).

The model datum is the XGM2019e geoid's shape on the EGM2008 grid's level surface, tide free.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

# Geocentric gravitational constant of EGM2008, XGM2019e, GOCO06s and the TOPEX/Poseidon
# ellipsoid; rotation rate of the IERS Conventions (2010).
GM_M3_S2 = 3.986004415e14
OMEGA_RAD_S = 7.292115e-5
MEAN_GRAVITY_M_S2 = 9.7976
EARTH_MEAN_RADIUS_M = 6371000.0

WGS84_GM_M3_S2 = 3.986004418e14
WGS84_SEMI_MAJOR_M = 6378137.0
WGS84_INVERSE_FLATTENING = 298.257223563

# Zero-degree term of the released EGM2008 geoid grid on the WGS84 ellipsoid: it
# fixes the level surface FathomDEM's heights are counted from.
EGM2008_ZERO_DEGREE_M = -0.410

# IERS Conventions (2010): permanent tidal potential over gravity, per P2(sin lat).
PERMANENT_TIDE_P2_M = 0.1985
LOVE_NUMBER_K2 = 0.3
# Fully normalised C20, tide free minus zero tide: Rapp (1989), in Hughes & Bingham (2008) §4.1.
C20_TIDE_FREE_MINUS_ZERO = 1.39119e-8 * LOVE_NUMBER_K2

EGM2008_RADIUS_M = 6378136.3
# Below the half wavelength (0.082 deg) of degree 2190.
GEOID_OFFSET_STEP_DEG = 0.05


def level_ellipsoid_potential(
    semi_major_m: float, inverse_flattening: float, gm_m3_s2: float = GM_M3_S2
) -> float:
    """Return the gravity potential (m2 s-2) on a level ellipsoid."""
    semi_minor_m = semi_major_m * (1.0 - 1.0 / inverse_flattening)
    linear_eccentricity_m = np.sqrt(semi_major_m**2 - semi_minor_m**2)
    return float(
        gm_m3_s2
        / linear_eccentricity_m
        * np.arctan(linear_eccentricity_m / semi_minor_m)
        + OMEGA_RAD_S**2 * semi_major_m**2 / 3.0
    )


def egm2008_grid_potential() -> float:
    """Return the potential (m2 s-2) of the level surface of the EGM2008 grid."""
    wgs84_potential = level_ellipsoid_potential(
        WGS84_SEMI_MAJOR_M, WGS84_INVERSE_FLATTENING, WGS84_GM_M3_S2
    )
    return (
        wgs84_potential
        + (GM_M3_S2 - WGS84_GM_M3_S2) / EARTH_MEAN_RADIUS_M
        - EGM2008_ZERO_DEGREE_M * MEAN_GRAVITY_M_S2
    )


def mdt_convention_shift(
    lat_deg: np.ndarray | float, semi_major_m: float, inverse_flattening: float
) -> np.ndarray | float:
    """Return the shift (m) to add to the MDT to count it from the model datum.

    The MDT stands on the level surface of the ellipsoid named in its file, in
    the mean-tide system. The model datum keeps EGM2008's level surface and tide-free
    system (rule 06's offset changes the geoid's shape only), so the MDT goes from mean
    tide to tide free: (1 + k) x the permanent tide.
    Hughes & Bingham (2008), Sections 2.1 and 6.2.
    """
    level_surface_m = (
        egm2008_grid_potential()
        - level_ellipsoid_potential(semi_major_m, inverse_flattening)
    ) / MEAN_GRAVITY_M_S2
    p2 = 1.5 * np.sin(np.radians(lat_deg)) ** 2 - 0.5
    return level_surface_m - (1.0 + LOVE_NUMBER_K2) * PERMANENT_TIDE_P2_M * p2


def _gfc_header(gfc_path: str | Path) -> dict[str, str]:
    header = {}
    with open(gfc_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("end_of_head"):
                return header
            parts = line.split()
            if len(parts) == 2:
                header[parts[0]] = parts[1]
    raise ValueError(f"{gfc_path}: no end_of_head line")


def tide_free_coefficients(gfc_path: str | Path, lmax: int) -> np.ndarray:
    """Return a model's coefficients (2, lmax + 1, lmax + 1), 4-pi normalised, tide free.

    Rescaled to GM_M3_S2 and EGM2008_RADIUS_M; a zero-tide model gets C20_TIDE_FREE_MINUS_ZERO.
    """
    import pyshtools as pysh

    system = _gfc_header(gfc_path).get("tide_system")
    if system not in ("tide_free", "zero_tide"):
        raise ValueError(
            f"{gfc_path}: tide_system {system!r} is neither tide_free nor zero_tide"
        )
    coeffs = pysh.SHGravCoeffs.from_file(str(gfc_path), format="icgem")
    c = coeffs.pad(lmax).to_array(normalization="4pi", csphase=1)
    c = (
        c
        * (coeffs.gm / GM_M3_S2)
        * (coeffs.r0 / EGM2008_RADIUS_M) ** np.arange(lmax + 1)[None, :, None]
    )
    if system == "zero_tide":
        c[0, 2, 0] += C20_TIDE_FREE_MINUS_ZERO
    return c


def geoid_height_rows(
    coeffs: np.ndarray, lat_deg: np.ndarray, step_deg: float
) -> np.ndarray:
    """Return the geoid height (m) of anomalous-potential coefficients on the WGS84 ellipsoid.

    One row per geodetic latitude, cells of step_deg from lon -180 (cell centres); Bruns' formula
    with normal gravity on the ellipsoid (Somigliana).
    """
    import pyshtools as pysh

    lmax = coeffs.shape[1] - 1
    n_lon = round(360.0 / step_deg)
    if lmax > n_lon // 2:
        raise ValueError(f"{step_deg} deg cells cannot hold degree {lmax}")
    degree, order = np.tril_indices(lmax + 1)  # PlmBar's packing
    cos_c, sin_c = coeffs[0][degree, order], coeffs[1][degree, order]
    phase = np.exp(1j * np.arange(lmax + 1) * np.radians(-180.0 + step_deg / 2.0))
    e2 = (2.0 - 1.0 / WGS84_INVERSE_FLATTENING) / WGS84_INVERSE_FLATTENING
    height = np.empty((len(lat_deg), n_lon), dtype=np.float32)
    for i, lat in enumerate(np.radians(lat_deg)):
        s2 = np.sin(lat) ** 2
        prime_vertical = WGS84_SEMI_MAJOR_M / np.sqrt(1.0 - e2 * s2)
        z = prime_vertical * (1.0 - e2) * np.sin(lat)
        r = np.hypot(prime_vertical * np.cos(lat), z)
        legendre = (
            pysh.legendre.PlmBar(lmax, z / r)
            * ((EGM2008_RADIUS_M / r) ** np.arange(lmax + 1))[degree]
        )
        spectrum = np.zeros(n_lon // 2 + 1, dtype=complex)
        spectrum[: lmax + 1] = (
            phase
            * (
                np.bincount(order, cos_c * legendre, lmax + 1)
                - 1j * np.bincount(order, sin_c * legendre, lmax + 1)
            )
            / 2.0
        )
        spectrum[0] *= 2.0
        normal_gravity = (
            9.7803253359 * (1.0 + 0.00193185265241 * s2) / np.sqrt(1.0 - e2 * s2)
        )
        height[i] = (
            np.fft.irfft(spectrum, n_lon) * n_lon * GM_M3_S2 / (r * normal_gravity)
        )
    return height


def geoid_offset_grid(
    target_gfc: str | Path,
    egm2008_gfc: str | Path,
    bounds_deg: tuple[float, float, float, float],
    step_deg: float = GEOID_OFFSET_STEP_DEG,
):
    """Return (offset, transform, "EPSG:4326"): N_EGM2008 - N_target (m) over bounds_deg.

    bounds_deg: (lon_min, lat_min, lon_max, lat_max), widened to whole step_deg cells plus one. Both
    models tide free, to the target's maximum degree, on the same level surface (degrees 0 and 1
    dropped), so the offset changes the geoid's shape only. Geodetic cell centres.
    """
    from rasterio.transform import from_origin

    lon_min, lat_min, lon_max, lat_max = bounds_deg
    lmax = int(_gfc_header(target_gfc)["max_degree"])
    diff = tide_free_coefficients(egm2008_gfc, lmax) - tide_free_coefficients(
        target_gfc, lmax
    )
    diff[:, :2, :] = 0.0
    # One spare cell each side, so bilinear resampling reaches the bounds' edges.
    row0 = max(int(np.floor((90.0 - lat_max) / step_deg)) - 1, 0)
    row1 = min(int(np.ceil((90.0 - lat_min) / step_deg)) + 1, round(180.0 / step_deg))
    col0 = int(np.floor((lon_min + 180.0) / step_deg)) - 1
    col1 = int(np.ceil((lon_max + 180.0) / step_deg)) + 1
    lat_deg = 90.0 - step_deg * (np.arange(row0, row1) + 0.5)
    rows = geoid_height_rows(diff, lat_deg, step_deg)
    cols = np.arange(col0, col1) % rows.shape[1]
    log.info(
        f"Geoid offset N_EGM2008 - N_target to degree {lmax}: {len(lat_deg)} x {len(cols)} cells of {step_deg} deg"
    )
    transform = from_origin(
        -180.0 + col0 * step_deg, 90.0 - row0 * step_deg, step_deg, step_deg
    )
    return rows[:, cols], transform, "EPSG:4326"
