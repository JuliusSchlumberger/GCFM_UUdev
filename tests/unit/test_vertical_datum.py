"""Tests for the tide-system shift and geoid terms in src.vertical_datum."""

import numpy as np
import pytest
from src.vertical_datum import (
    EGM2008_RADIUS_M,
    GM_M3_S2,
    PERMANENT_TIDE_P2_M,
    WGS84_GM_M3_S2,
    WGS84_INVERSE_FLATTENING,
    WGS84_SEMI_MAJOR_M,
    egm2008_grid_potential,
    geoid_height_rows,
    level_ellipsoid_potential,
    mdt_convention_shift,
)

TOPEX = (6378136.3, 298.257)


def test_potentials_match_published_values():
    assert level_ellipsoid_potential(*TOPEX) == pytest.approx(62636858.57, abs=0.01)
    wgs84 = level_ellipsoid_potential(
        WGS84_SEMI_MAJOR_M, WGS84_INVERSE_FLATTENING, WGS84_GM_M3_S2
    )
    assert wgs84 == pytest.approx(62636851.71, abs=0.01)
    assert egm2008_grid_potential() == pytest.approx(62636855.69, abs=0.01)


def test_shift_is_the_level_surface_where_the_permanent_tide_vanishes():
    lat_deg = np.degrees(np.arcsin(np.sqrt(1.0 / 3.0)))
    assert mdt_convention_shift(lat_deg, *TOPEX) == pytest.approx(-0.294, abs=1e-3)


def test_shift_holds_the_mean_to_tide_free_step():
    equator, pole = mdt_convention_shift(np.array([0.0, 90.0]), *TOPEX)
    assert equator - pole == pytest.approx(1.5 * 1.3 * PERMANENT_TIDE_P2_M)


def test_shift_lowers_the_sea_and_grows_poleward():
    lat_deg = np.linspace(-90.0, 90.0, 37)
    shift_m = mdt_convention_shift(lat_deg, *TOPEX)
    assert (shift_m < 0).all()
    np.testing.assert_allclose(shift_m, shift_m[::-1])
    assert (np.diff(shift_m[lat_deg >= 0]) < 0).all()


def _wgs84_point(lat_deg):
    e2 = (2.0 - 1.0 / WGS84_INVERSE_FLATTENING) / WGS84_INVERSE_FLATTENING
    lat = np.radians(lat_deg)
    n = WGS84_SEMI_MAJOR_M / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
    z, p = n * (1.0 - e2) * np.sin(lat), n * np.cos(lat)
    gamma = (
        9.7803253359
        * (1.0 + 0.00193185265241 * np.sin(lat) ** 2)
        / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
    )
    return np.hypot(p, z), z / np.hypot(p, z), gamma


def test_geoid_rows_evaluate_c20_at_the_geocentric_latitude():
    coeffs = np.zeros((2, 3, 3))
    coeffs[0, 2, 0] = 1e-6
    lat_deg = np.array([-60.0, 0.0, 40.7, 75.0])
    rows = geoid_height_rows(coeffs, lat_deg, 30.0)
    r, sin_c, gamma = _wgs84_point(lat_deg)
    expected = (
        GM_M3_S2
        / (r * gamma)
        * (EGM2008_RADIUS_M / r) ** 2
        * 1e-6
        * np.sqrt(5.0)
        * (1.5 * sin_c**2 - 0.5)
    )
    np.testing.assert_allclose(
        rows, np.repeat(expected[:, None], 12, axis=1), rtol=1e-5
    )


def test_geoid_rows_put_c22_on_the_cell_centre_longitudes():
    coeffs = np.zeros((2, 3, 3))
    coeffs[0, 2, 2] = 1e-6
    (row,) = geoid_height_rows(coeffs, np.array([0.0]), 30.0)
    lon = np.radians(-180.0 + 30.0 * (np.arange(12) + 0.5))
    np.testing.assert_allclose(
        row / row[0], np.cos(2.0 * lon) / np.cos(2.0 * lon[0]), atol=1e-5
    )
