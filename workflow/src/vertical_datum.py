"""Height of the MDT's reference surface above the model datum (rules 06, 07d)."""

from __future__ import annotations

import numpy as np

# Geocentric gravitational constant of EGM2008, GOCO06s and the TOPEX/Poseidon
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
    the mean-tide system. The model datum is the DEM after rule 06's offset:
    EGM2008's level surface in GOCO06s's zero-tide system. The offset, tide-free
    EGM2008 minus zero-tide GOCO06s, has already taken the DEM from tide free to
    zero tide, so only zero to mean tide is left (no factor 1 + k).
    Hughes & Bingham (2008), Sections 2.1 and 6.2.
    """
    level_surface_m = (
        egm2008_grid_potential()
        - level_ellipsoid_potential(semi_major_m, inverse_flattening)
    ) / MEAN_GRAVITY_M_S2
    p2 = 1.5 * np.sin(np.radians(lat_deg)) ** 2 - 0.5
    return level_surface_m - PERMANENT_TIDE_P2_M * p2
