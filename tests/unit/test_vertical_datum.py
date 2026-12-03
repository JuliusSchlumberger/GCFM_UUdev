import numpy as np
import pytest
from src.vertical_datum import (
    PERMANENT_TIDE_P2_M,
    WGS84_GM_M3_S2,
    WGS84_INVERSE_FLATTENING,
    WGS84_SEMI_MAJOR_M,
    egm2008_grid_potential,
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


def test_shift_holds_only_the_zero_to_mean_tide_step():
    equator, pole = mdt_convention_shift(np.array([0.0, 90.0]), *TOPEX)
    assert equator - pole == pytest.approx(1.5 * PERMANENT_TIDE_P2_M)


def test_shift_lowers_the_sea_and_grows_poleward():
    lat_deg = np.linspace(-90.0, 90.0, 37)
    shift_m = mdt_convention_shift(lat_deg, *TOPEX)
    assert (shift_m < 0).all()
    np.testing.assert_allclose(shift_m, shift_m[::-1])
    assert (np.diff(shift_m[lat_deg >= 0]) < 0).all()
