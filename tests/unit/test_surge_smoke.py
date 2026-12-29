"""Smoke tests for storm-tide levels and design boundary series in src.surge."""

import geopandas as gpd
import numpy as np
import pytest
import xarray as xr
from src.surge import (
    _COASTRP_RPS,
    build_design_surge_matrix,
    build_surge_dataset,
    build_time_axis,
    calm_sea_levels,
    ceil_crest,
    load_coastrp_stations,
    load_mdt,
    lookup_storm_tide_at_rp,
    periodic_tide,
    preview_station_rp_yr,
    read_calm_sea_level_m,
    sea_ramp,
    sinusoidal_wave,
    storm_tide_at_rp_interpolated,
    storm_tide_event,
    surge_event_window,
)
from src.vertical_datum import mdt_convention_shift

TOPEX_ELLIPSOID = {"semi_major_axis": 6378136.3, "inverse_flattening": 298.257}
_LEAD_DAYS = 1.0
_PERIOD_HR = 24.0


def _surge_ds(with_hydrograph: bool = False) -> xr.Dataset:
    rps_yr = np.array(_COASTRP_RPS, dtype=float)
    table = np.stack([1.0 + 0.3 * np.log(rps_yr), 1.5 + 0.4 * np.log(rps_yr)])
    times = build_time_axis(_LEAD_DAYS, _PERIOD_HR, 0.5)
    ds = xr.Dataset(
        {
            "storm_tide_rp_table": (("station", "rp_yr"), table),
            "station_calm_sea_level_m": ("station", np.array([0.123, -0.051])),
            "calm_sea_level_m": 0.036,
            "slr_fingerprint": ("station", np.array([1.0, 0.8])),
        },
        coords={"rp_yr": rps_yr, "time": times},
        attrs={"lead_days": _LEAD_DAYS, "period_hr": _PERIOD_HR},
    )
    if with_hydrograph:
        hg_t = np.arange(-6.0, 6.01, 0.5)
        tide = 0.5 * np.cos(2.0 * np.pi * hg_t / 12.42)
        shape = np.clip(1.0 - np.abs(hg_t) / 6.0, 0.0, 1.0)
        hg_rps_yr = np.array([1.0, 10.0, 100.0])
        ds["hg_tide_m"] = (("station", "hg_time"), np.stack([tide, tide]))
        ds["hg_surge_shape"] = (
            ("station", "hg_rp_yr", "hg_time"),
            np.broadcast_to(shape, (2, hg_rps_yr.size, hg_t.size)).copy(),
        )
        ds = ds.assign_coords(hg_time_hr=("hg_time", hg_t), hg_rp_yr=hg_rps_yr)
        ds.attrs.update(
            hg_peak_hr=_LEAD_DAYS * 24.0 + 6.0, hg_ramp_hr=2.0, hg_window_hr=4.0
        )
    return ds


def test_storm_tide_level_increases_with_rp_yr():
    ds = _surge_ds()
    rp2, rp10, rp100 = (lookup_storm_tide_at_rp(ds, rp_yr) for rp_yr in (2, 10, 100))
    assert np.all(rp100 >= rp10) and np.all(rp10 >= rp2)
    assert np.all(rp2 > calm_sea_levels(ds))


def test_lookup_rejects_untabulated_rp():
    with pytest.raises(ValueError, match="not tabulated"):
        lookup_storm_tide_at_rp(_surge_ds(), 30)


def test_interpolated_level_lies_between_neighbours_and_matches_table():
    ds = _surge_ds()
    lo, hi = lookup_storm_tide_at_rp(ds, 25), lookup_storm_tide_at_rp(ds, 50)
    mid = storm_tide_at_rp_interpolated(ds, 30.0)
    assert np.all(mid >= lo) and np.all(mid <= hi)
    np.testing.assert_allclose(storm_tide_at_rp_interpolated(ds, 50.0), hi)
    np.testing.assert_allclose(
        storm_tide_at_rp_interpolated(ds, 1e6), lookup_storm_tide_at_rp(ds, 1000)
    )


def test_levels_are_on_centimetre_grid_and_crest_never_below_input():
    ds = _surge_ds()
    levels = lookup_storm_tide_at_rp(ds, 100, slr_m=0.37)
    np.testing.assert_allclose(levels * 100.0, np.round(levels * 100.0), atol=1e-9)
    assert read_calm_sea_level_m(ds) == pytest.approx(0.04)
    raw = np.array([2.75, 2.751, -0.004, np.nan])
    crest = ceil_crest(raw)
    assert np.all(crest[:3] >= raw[:3])
    assert np.all(crest[:3] - raw[:3] < 0.01)
    assert np.isnan(crest[3])


def test_slr_raises_every_station_by_its_fingerprint():
    ds = _surge_ds()
    diff = lookup_storm_tide_at_rp(ds, 10, slr_m=1.0) - lookup_storm_tide_at_rp(ds, 10)
    np.testing.assert_allclose(diff, ds["slr_fingerprint"].values, atol=0.011)


def test_sinusoidal_wave_peaks_at_design_level_and_spans_window():
    times = build_time_axis(_LEAD_DAYS, _PERIOD_HR, 1.0)
    wave = sinusoidal_wave(0.2, 3.0, times, _LEAD_DAYS, _PERIOD_HR)
    assert times[0] == 0.0 and times[-1] == pytest.approx(_LEAD_DAYS * 24 + _PERIOD_HR)
    assert wave.shape == times.shape
    assert wave.max() == pytest.approx(3.0)
    assert wave.min() == pytest.approx(0.2)
    assert wave[0] == pytest.approx(0.2) and wave[-1] == pytest.approx(0.2)


def test_design_matrix_without_hydrograph_peaks_at_storm_tide_at_rp():
    ds = _surge_ds()
    m = build_design_surge_matrix(ds, 100)
    assert m.shape == (2, ds.sizes["time"])
    np.testing.assert_allclose(m.max(axis=1), lookup_storm_tide_at_rp(ds, 100))
    np.testing.assert_allclose(m[:, 0], calm_sea_levels(ds))
    flat = build_design_surge_matrix(ds, None)
    np.testing.assert_allclose(flat, calm_sea_levels(ds)[:, None] * np.ones_like(m))
    with pytest.raises(ValueError, match="Tide"):
        build_design_surge_matrix(ds, "tide")


def test_design_matrix_with_hydrograph_peaks_at_storm_tide_at_rp_from_calm_start():
    ds = _surge_ds(with_hydrograph=True)
    m = build_design_surge_matrix(ds, 10)
    level = lookup_storm_tide_at_rp(ds, 10)
    np.testing.assert_allclose(m.max(axis=1), level, atol=1e-9)
    np.testing.assert_allclose(m[:, 0], calm_sea_levels(ds))
    tide_only = build_design_surge_matrix(ds, "Tide")
    assert np.all(tide_only.max(axis=1) < level)


def _row(ds, m, t_hr):
    return m[:, int(np.flatnonzero(np.isclose(ds["time"].values, t_hr))[0])]


def test_ramp_rises_from_calm_to_the_cut_hydrographs_first_value():
    # Restart 24 h, ramp 2 h, peak 30 h, window 4 h: the cut hydrograph starts at 26 h.
    ds = _surge_ds(with_hydrograph=True)
    m = build_design_surge_matrix(ds, 10)
    level = lookup_storm_tide_at_rp(ds, 10)
    first = storm_tide_event(ds, np.array([-4.0]), level, rp_yr=10.0)[:, 0]
    calm = calm_sea_levels(ds)
    np.testing.assert_allclose(_row(ds, m, 24.0), calm)
    np.testing.assert_allclose(_row(ds, m, 26.0), first)
    np.testing.assert_allclose(_row(ds, m, 25.0), 0.5 * (calm + first))
    assert np.all(_row(ds, m, 20.0) == calm)


def test_padded_window_ramps_into_tide_then_ramps_the_surge_in_before_its_start():
    # Window start at 28 h, more than one ramp after the restart: tide from
    # 24-26 h, surge ramped in over 26-28 h, the cut hydrograph from 28 h.
    ds = _surge_ds(with_hydrograph=True)
    ds.attrs["hg_before_hr"] = 2.0
    m = build_design_surge_matrix(ds, 10)
    tide_only = build_design_surge_matrix(ds, "Tide")
    np.testing.assert_allclose(_row(ds, m, 26.0), _row(ds, tide_only, 26.0))
    full = storm_tide_event(
        ds, np.array([-2.0]), lookup_storm_tide_at_rp(ds, 10), rp_yr=10.0
    )[:, 0]
    np.testing.assert_allclose(_row(ds, m, 28.0), full)
    surge_27 = _row(ds, m, 27.0) - _row(ds, tide_only, 27.0)
    surge_28 = full - _row(ds, tide_only, 28.0)
    np.testing.assert_allclose(surge_27, 0.5 * surge_28)


def test_storm_tide_event_hits_peak_and_is_tide_outside_window():
    ds = _surge_ds(with_hydrograph=True)
    rel_hr = np.linspace(-20.0, 20.0, 81)
    level = storm_tide_at_rp_interpolated(ds, 30.0)
    event = storm_tide_event(ds, rel_hr, level, rp_yr=30.0)
    tide = storm_tide_event(ds, rel_hr, None)
    assert event.shape == (2, rel_hr.size)
    np.testing.assert_allclose(event[:, rel_hr == 0.0].ravel(), level, atol=1e-9)
    assert np.all(event >= tide - 1e-12)
    outside = np.abs(rel_hr) > 6.0
    np.testing.assert_allclose(event[:, outside], tide[:, outside])
    with pytest.raises(ValueError, match="rp_yr is required"):
        storm_tide_event(ds, rel_hr, level)


def _with_protection(level_m: float) -> xr.Dataset:
    ds = _surge_ds(with_hydrograph=True)
    ds["protection_level"] = ("station", np.full(2, level_m))
    return ds


def _event_end(after_hr=1.0, min_hr=0.0, max_hr=240.0):
    return {
        "after_protection_hr": after_hr,
        "min_after_peak_hr": min_hr,
        "max_after_peak_hr": max_hr,
    }


def test_surge_event_ends_a_tail_after_the_envelope_falls_below_protection():
    # Triangle shape over +-6 h (0.5 h steps), high water 0.5 m; station 1's
    # envelope 0.5 + 2.84 (1 - |t|/6) is above the 2.0 m protection level for
    # |t| <= 2.83 h -> first rise above at -2.5 h, below for good from 3.0 h.
    ds = _with_protection(2.0)
    assert surge_event_window(ds, 100.0, 1.0, _event_end(), 1.0) == (3.0, 4.0)
    assert surge_event_window(ds, 100.0, 5.5, _event_end(min_hr=5.0), 1.0) == (
        5.5,
        5.0,
    )


def test_surge_event_grows_with_return_period():
    ds = _with_protection(2.0)
    rp10, rp100 = (
        surge_event_window(ds, rp, 0.5, _event_end(), 0.5)[1] for rp in (10.0, 100.0)
    )
    assert rp100 >= rp10


def test_surge_event_below_protection_gets_the_minimum_and_above_it_the_cap():
    assert surge_event_window(
        _with_protection(50.0), 100.0, 2.0, _event_end(min_hr=2.0), 1.0
    ) == (2.0, 2.0)
    # Protection at tidal high water: always above -> capped at the shapes'
    # +-6 h and at max_after_peak_hr.
    ds = _with_protection(0.5)
    assert surge_event_window(ds, 100.0, 2.0, _event_end(), 1.0) == (6.0, 6.0)
    assert surge_event_window(ds, 100.0, 2.0, _event_end(max_hr=4.0), 1.0) == (6.0, 4.0)


def test_load_mdt_clips_descending_lat_0_360_file_to_bbox(tmp_path):
    lat = np.arange(10.0, -10.5, -1.0)
    lon = np.arange(0.0, 360.0, 1.0)
    mdt = lat[:, None] * 1000.0 + np.where(lon > 180, lon - 360, lon)[None, :]
    path = tmp_path / "mdt.nc"
    xr.Dataset(
        {
            "mdt": (("time", "latitude", "longitude"), mdt[None]),
            "crs": ((), 0, TOPEX_ELLIPSOID),
        },
        coords={"time": [0], "latitude": lat, "longitude": lon},
    ).to_netcdf(path)

    da = load_mdt(str(path), bbox=(-2.0, -1.0, 2.0, 1.0), margin_deg=1.0)

    assert da.dims == ("latitude", "longitude")
    np.testing.assert_array_equal(da["latitude"], np.arange(-2.0, 2.5, 1.0))
    np.testing.assert_array_equal(da["longitude"], np.arange(-3.0, 3.5, 1.0))
    raw = da["latitude"].values[:, None] * 1000.0 + da["longitude"].values[None, :]
    shift_m = mdt_convention_shift(
        da["latitude"].values,
        TOPEX_ELLIPSOID["semi_major_axis"],
        TOPEX_ELLIPSOID["inverse_flattening"],
    )
    np.testing.assert_allclose(da.values, raw + shift_m[:, None])


def test_load_mdt_without_reference_ellipsoid_raises(tmp_path):
    path = tmp_path / "mdt.nc"
    xr.Dataset(
        {"mdt": (("latitude", "longitude"), np.zeros((2, 2)))},
        coords={"latitude": [0.0, 1.0], "longitude": [0.0, 1.0]},
    ).to_netcdf(path)
    with pytest.raises(KeyError, match="reference ellipsoid"):
        load_mdt(str(path))


def _coastrp_nc(path) -> str:
    ds = xr.Dataset(
        {
            "station_x_coordinate": ("stations", np.array([0.6, 0.9])),
            "station_y_coordinate": ("stations", np.array([40.6, 40.8])),
            **{
                f"storm_tide_rp_{rp:04d}": (
                    "stations",
                    1.0 + 0.3 * np.log(rp) + np.array([0.0, 0.2]),
                )
                for rp in _COASTRP_RPS
            },
        }
    )
    ds.to_netcdf(path)
    return str(path)


def test_preview_rp_is_unchanged_when_numeric_and_smallest_tabulated_for_tide_or_none():
    assert preview_station_rp_yr(250) == 250
    assert preview_station_rp_yr("Tide") == min(_COASTRP_RPS)
    assert preview_station_rp_yr(None) == min(_COASTRP_RPS)


@pytest.mark.parametrize("surge_rp_yr", ["Tide", None])
def test_surge_preview_without_storm_tide_rp_builds_valid_dataset(
    tmp_path, surge_rp_yr
):
    station_rp_yr = preview_station_rp_yr(surge_rp_yr)
    stations = load_coastrp_stations(
        _coastrp_nc(tmp_path / "coastrp.nc"), station_rp_yr
    )
    stations = gpd.GeoDataFrame(
        stations.assign(dist_m=[100.0, 200.0]), crs=stations.crs
    )
    calm_m = np.array([0.1, 0.2])
    times = build_time_axis(_LEAD_DAYS, _PERIOD_HR, 0.5)
    ds = build_surge_dataset(
        stations,
        times,
        _LEAD_DAYS,
        _PERIOD_HR,
        station_rp_yr,
        calm_sea_level_m=float(calm_m.mean()),
        station_calm_sea_level_m=calm_m,
    )
    assert np.all(np.isfinite(ds["storm_tide_at_rp_m"].values))
    assert np.all(np.isfinite(ds["water_level"].values))
    if surge_rp_yr is None:
        flat = build_design_surge_matrix(ds, None)
        np.testing.assert_allclose(
            flat, calm_sea_levels(ds)[:, None] * np.ones_like(flat)
        )
    else:
        with pytest.raises(ValueError, match="hydrograph"):
            build_design_surge_matrix(ds, surge_rp_yr)


def test_lead_in_starts_at_the_calm_level_of_its_own_slr():
    ds = _surge_ds()
    wl = build_design_surge_matrix(ds, 10, slr_m=0.3)
    np.testing.assert_allclose(wl[:, 0], calm_sea_levels(ds, 0.3))


def test_periodic_tide_repeats_outside_the_window():
    hg_t = np.arange(-30.0, 30.01, 0.5)
    tide = 0.5 * np.cos(2.0 * np.pi * hg_t / 12.5)
    rel_hr = np.array([-80.0, -45.0, 0.0, 47.0, 95.5])
    np.testing.assert_allclose(
        periodic_tide(rel_hr, hg_t, tide),
        0.5 * np.cos(2.0 * np.pi * rel_hr / 12.5),
        atol=1e-9,
    )


def test_sea_ramp_runs_hourly_from_start_to_each_station_without_a_kink():
    hours, levels = sea_ramp(0.10, np.array([0.40, -0.20]), 6.0)
    np.testing.assert_array_equal(hours, np.arange(7.0))
    np.testing.assert_allclose(levels[0], [0.10, 0.10])
    np.testing.assert_allclose(levels[-1], [0.40, -0.20])
    steps = np.diff(levels[:, 0])
    assert np.all(steps > 0) and steps[0] < steps[2] and steps[-1] < steps[2]
    assert np.all(np.diff(levels[:, 1]) < 0)


def test_sea_ramp_shorter_than_an_hour_and_zero_length():
    hours, levels = sea_ramp(0.0, np.array([1.0]), 0.5)
    np.testing.assert_array_equal(hours, [0.0, 0.5])
    np.testing.assert_allclose(levels[:, 0], [0.0, 1.0])
    hours, levels = sea_ramp(0.0, np.array([1.0]), 0.0)
    np.testing.assert_array_equal(hours, [0.0])
    np.testing.assert_allclose(levels[:, 0], [1.0])
