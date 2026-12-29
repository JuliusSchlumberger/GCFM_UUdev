"""Smoke tests for the data-catalogue helpers in src.io."""

from pathlib import Path

import geopandas as gpd
import pytest
import src.io
import yaml
from shapely.geometry import box
from src.io import (
    catalogue_entry,
    compress_netcdf,
    load_catalogue,
    raw_input_path,
    read_geometry,
    require_keys,
    site_setting,
)

SITE_VALUES = {
    "results_dir": "/site/results",
    "raw_data_root": "/site/raw_data",
    "sfincs_exe": "/site/bin/sfincs",
    "adaptation_data_root": "/site/adaptation_inputs",
}


def _catalogue(tmp_path):
    path = tmp_path / "data_catalogue.yml"
    path.write_text(
        yaml.safe_dump(
            {
                "meta": {"root": "placeholder"},
                "datasets": [
                    {"name": "dem", "file_path": "dem/tiles"},
                    {"name": "landuse", "file_path": "lc/lc100.tif"},
                ],
            }
        )
    )
    return path


@pytest.fixture
def site_file(tmp_path, monkeypatch):
    """Point site_setting at a tmp site.yml and clear the override variables."""
    path = tmp_path / "site.yml"
    monkeypatch.setattr(src.io, "SITE_FILE", path)
    for env_var in src.io.SITE_ENV_VARS.values():
        monkeypatch.delenv(env_var, raising=False)
    return path


def test_site_setting_reads_site_file(site_file):
    site_file.write_text(yaml.safe_dump(SITE_VALUES))
    for key, value in SITE_VALUES.items():
        assert site_setting(key) == value


def test_site_setting_env_var_overrides_site_file(site_file, monkeypatch):
    site_file.write_text(yaml.safe_dump(SITE_VALUES))
    for key, env_var in src.io.SITE_ENV_VARS.items():
        monkeypatch.setenv(env_var, f"/env/{key}")
        assert site_setting(key) == f"/env/{key}"


def test_site_setting_raises_naming_key_env_var_and_copy_command(site_file):
    for key, env_var in src.io.SITE_ENV_VARS.items():
        with pytest.raises(OSError, match=key) as err:
            site_setting(key)
        assert env_var in str(err.value)
        assert "cp config/site.example.yml config/site.yml" in str(err.value)


@pytest.mark.parametrize("value", ["", "  ", "<results_dir>"])
def test_site_setting_treats_empty_and_placeholder_as_unset(site_file, value):
    site_file.write_text(yaml.safe_dump({"results_dir": value}))
    with pytest.raises(OSError, match="GCFM_RESULTS_DIR"):
        site_setting("results_dir")


def test_site_setting_rejects_unknown_keys(site_file):
    with pytest.raises(ValueError, match="results"):
        site_setting("results")
    site_file.write_text(yaml.safe_dump({**SITE_VALUES, "result_dir": "/x"}))
    with pytest.raises(ValueError, match="result_dir"):
        site_setting("results_dir")


def test_load_catalogue_roots_paths_at_raw_data_root(tmp_path, monkeypatch):
    monkeypatch.setenv("GCFM_RAW_DATA_ROOT", str(tmp_path / "raw"))
    cat = load_catalogue(_catalogue(tmp_path))
    assert cat["meta"]["root"] == str(tmp_path / "raw")
    assert Path(raw_input_path(cat, "landuse")) == tmp_path / "raw" / "lc" / "lc100.tif"


def test_catalogue_entry_unknown_name_raises_keyerror(tmp_path, monkeypatch):
    monkeypatch.setenv("GCFM_RAW_DATA_ROOT", str(tmp_path))
    cat = load_catalogue(_catalogue(tmp_path))
    assert catalogue_entry(cat, "dem")["file_path"] == "dem/tiles"
    with pytest.raises(KeyError, match="nope"):
        catalogue_entry(cat, "nope")


def test_read_geometry_round_trips_gpkg(tmp_path):
    gdf = gpd.GeoDataFrame(
        {"id": [1, 2]}, geometry=[box(0, 0, 1, 1), box(1, 1, 2, 2)], crs="EPSG:4326"
    )
    path = tmp_path / "polys.gpkg"
    gdf.to_file(path)
    back = read_geometry(str(path))
    assert back.crs == gdf.crs
    assert back["id"].tolist() == [1, 2]
    assert back.geometry.geom_equals(gdf.geometry).all()


def test_require_keys_names_every_missing_key_path():
    require_keys({"a": 1, "b": None}, ("a", "b"), "block")
    with pytest.raises(KeyError, match=r"block\.b, block\.c"):
        require_keys({"a": 1}, ("a", "b", "c"), "block")


def test_build_revision_joins_the_revisions_compiled_into_the_binary(tmp_path):
    exe = tmp_path / "sfincs.exe"
    exe.write_bytes(
        b"MZ\x90\x00$Rev: v2.5.0 Hautacam Release 2026.02\x00\x01\x02"
        b"$Rev: git SFINCS_SnapWave:main\x00$Rev: v2.5.0 Hautacam Release 2026.02\x00"
    )
    assert (
        src.io.sfincs_build_revision(exe)
        == "git SFINCS_SnapWave:main; v2.5.0 Hautacam Release 2026.02"
    )


def test_build_revision_rejects_a_missing_binary_and_one_without_revision(tmp_path):
    with pytest.raises(FileNotFoundError, match="sfincs_exe"):
        src.io.sfincs_build_revision(tmp_path / "missing.exe")
    plain = tmp_path / "plain.exe"
    plain.write_bytes(b"MZ\x90\x00no revision here\x00")
    with pytest.raises(ValueError, match="build revision"):
        src.io.sfincs_build_revision(plain)


def test_fresh_path_removes_file_and_creates_parent(tmp_path):
    old = tmp_path / "a.bin"
    old.write_bytes(b"old")
    assert not src.io.fresh_path(old).exists()
    assert src.io.fresh_path(tmp_path / "sub" / "b.bin").parent.is_dir()


def test_compress_netcdf_keeps_dtypes_fill_values_and_values(tmp_path):
    import netCDF4
    import numpy as np
    import xarray as xr

    path = tmp_path / "grid.nc"
    level = np.array([1, 2, 2, 3], dtype=np.int8)
    z = np.array([0.5, np.nan, -1.25, 2.0], dtype=np.float32)
    xr.Dataset(
        {"level": ("cell", level), "z": ("cell", z, {"units": "m"})},
        attrs={"title": "mesh"},
    ).to_netcdf(path, encoding={"z": {"_FillValue": -9999.0}})
    compress_netcdf(path)
    with netCDF4.Dataset(path) as ds:
        assert ds["z"].filters()["zlib"] and ds["level"].filters()["zlib"]
        assert ds["z"].getncattr("_FillValue") == -9999.0
        assert ds["level"].dtype == np.int8 and ds.getncattr("title") == "mesh"
    with xr.open_dataset(path) as ds:
        np.testing.assert_array_equal(ds["level"].values, level)
        np.testing.assert_array_equal(ds["z"].values, z)
        assert ds["z"].attrs["units"] == "m"
