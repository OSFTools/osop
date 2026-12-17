# (C) Crown Copyright, Met Office. All rights reserved.

# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.

"""Tests for pycpt convert."""

import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# pytestmark = pytest.mark.integration
import xarray as xr

import osop.pycpt_convert as convert


def test_mean_ensemble(ds_ensemble):
    """Test Mean ensemble - average the ensembel for each coord."""
    # Set up false arrays
    valid_time = pd.to_datetime(["2020-01-01"])
    forecast_month = [1, 2, 3]
    lat = [50.0, 51.0]
    lon = [-1.0, 0.0]
    number = [2, 3]

    da_out = convert._mean_ensemble(ds_ensemble["var"])

    np.testing.assert_allclose(da_out.values, 0.0)
    assert "number" not in da_out


def test_prepare_data(ds_ensemble):
    """Test prepare data - check the output dataset has the expected variable and data array."""
    F, var_name = convert._prepare_data(ds_ensemble)

    assert var_name == "var"
    assert F.equals(ds_ensemble[var_name])


@pytest.fixture
def ds_ensemble():
    """Set up a dataset with an ensemble dimension."""
    valid_time = pd.to_datetime(["2020-01-01"])
    forecast_month = [1, 2, 3]
    lat = [50.0, 51.0]
    lon = [-1.0, 0.0]
    number = [2, 3]

    ds_ensemble = xr.Dataset(
        {
            "var": (
                ("valid_time", "forecastMonth", "latitude", "longitude", "number"),
                np.zeros((1, 3, 2, 2, 2)),
            )
        },
        coords={
            "valid_time": valid_time,
            "forecastMonth": forecast_month,
            "latitude": lat,
            "longitude": lon,
            "number": number,
        },
    )

    return ds_ensemble


@pytest.fixture
def dataset():
    """Create a dataset for testing."""
    lat = [50.0, 51.0]
    lon = [-1.0, 0.0]

    dataset = xr.Dataset(
        {"var": (("time", "step", "latitude", "longitude"), np.zeros((1, 3, 2, 2)))},
        coords={
            "time": [pd.Timestamp("2020-01-01")],
            "step": pd.to_timedelta(["61 days", "92 days", "123 days"]),
            "latitude": lat,
            "longitude": lon,
        },
    )

    return dataset


@pytest.fixture
def ds_lagged():
    """Create a dataset for testing."""
    times = pd.date_range("2020-01-01", periods=2)
    forecast_month = [1, 2, 3]
    lat = [50.0, 51.0]
    lon = [-1.0, 0.0]

    ds_lagged = xr.Dataset(
        {
            "var": (
                ("start_date", "forecastMonth", "latitude", "longitude"),
                np.zeros((2, 3, 2, 2)),
            )
        },
        coords={
            "start_date": times,
            "forecastMonth": forecast_month,
            "latitude": lat,
            "longitude": lon,
        },
    )

    return ds_lagged


def test_standardize_dims(dataset, ds_lagged):
    """Test standardize dims for both lagged and burst."""
    out_burst = convert._standardize_dims(dataset, is_lagged=False, st_dim_name="time")
    # Check co-ords that are meant to be there are:
    assert set(out_burst.dims) == {"time", "step", "Y", "X"}
    # Check removal of old co-ords
    assert "latitude" not in out_burst.dims
    assert "longitude" not in out_burst.dims

    out_lagged = convert._standardize_dims(
        ds_lagged, is_lagged=True, st_dim_name="start_date"
    )
    assert set(out_lagged.dims) == {"time", "step", "Y", "X"}
    assert "start_date" not in out_lagged.dims
    assert "forecastMonth" not in out_lagged.dims
    assert "latitude" not in out_lagged.dims


def test_reconstruct_valid_time_step():
    """Test reconstruct valid time."""
    time = np.array(["2000-01-01", "2000-02-01"], dtype="datetime64[ns]")
    step = pd.to_timedelta(["0 days", "30 days"]).to_numpy()

    ds = xr.Dataset(
        {"var": (("time", "step"), np.zeros((2, 2)))},
        coords={"time": time, "step": step},
    )

    out = convert._reconstruct_valid_time(ds)

    assert "valid_time" in out.coords
    assert out["valid_time"].dims == ("time", "step")
    assert out["valid_time"].values[0, 0] == np.datetime64("2000-01-01T00:00:00", "ns")


def test_reconstruct_valid_time_scalar(dataset):
    """Test time step part 2."""
    # Reuse dataset fixture, but collapse time to a scalar coord and
    # slice step so the data variable matches the new coord length
    ds = (
        dataset[["var"]]
        .isel(latitude=0, longitude=0, time=0, step=slice(0, 2), drop=True)
        .assign_coords(
            time=np.datetime64("2020-01-01", "ns"),
            step=np.array([2, 3]),
        )
    )

    out = convert._reconstruct_valid_time(ds)

    assert "valid_time" in out.coords
    assert out["valid_time"].dims == ("step",)
    assert out["valid_time"].values[0] == np.datetime64(
        pd.Timestamp("2020-03-01"), "ns"
    )


def test_reconstruct_valid_time_timedelta_step():
    """Test valid time part3."""
    step = pd.to_timedelta(["0 days", "30 days"]).to_numpy()
    ds = xr.Dataset(
        {"var": (("step",), np.zeros((2,)))},
        coords={"time": np.datetime64("2000-01-01", "ns"), "step": step},
    )

    out = convert._reconstruct_valid_time(ds)

    assert "valid_time" in out.coords
    assert out["valid_time"].dims == ("step",)
    assert out["valid_time"].values[0] == np.datetime64("2000-01-01T00:00:00", "ns")
    assert out["valid_time"].values[1] == np.datetime64("2000-01-31T00:00:00", "ns")


def test_reconstruct_valid_time_numeric_step_time_dim_loop():
    """Test valod time branch 4."""
    time = np.array(["2000-01-01", "2000-02-01"], dtype="datetime64[ns]")
    step = np.array([2, 3, 4], dtype=np.int64)  # MUST be numeric dtype

    ds = xr.Dataset(
        {"var": (("time", "step"), np.zeros((2, 3)))},
        coords={"time": time, "step": step},
    )

    out = convert._reconstruct_valid_time(ds)

    assert "valid_time" in out.coords
    assert out["valid_time"].dims == ("time", "step")

    # First time row
    vt0 = out["valid_time"].values[0]
    assert vt0[0] == np.datetime64(pd.Timestamp("2000-03-01"), "ns")
    assert vt0[1] == np.datetime64(pd.Timestamp("2000-04-01"), "ns")
    assert vt0[2] == np.datetime64(pd.Timestamp("2000-05-01"), "ns")

    # Second time row (forces second iteration of `for t in ...`)
    vt1 = out["valid_time"].values[1]
    assert vt1[0] == np.datetime64(pd.Timestamp("2000-04-01"), "ns")


def test_build_backend_kwargs_default_non_lagged():
    """Test backend kwargs busrt."""
    out = convert._build_backend_kwargs(
        cfgrib_kwargs=None, is_lagged=False, st_dim_name="time"
    )
    assert out == {"indexpath": ""}


def test_build_backend_kwargs_merges_user_kwargs():
    """Test back end kwards."""
    out = convert._build_backend_kwargs(
        cfgrib_kwargs={"filter_by_keys": {"shortName": "t2m"}},
        is_lagged=False,
        st_dim_name="time",
    )
    assert out["indexpath"] == ""
    assert out["filter_by_keys"]["shortName"] == "t2m"


def test_build_backend_kwargs_lagged_adds_time_dims():
    out = convert._build_backend_kwargs(
        cfgrib_kwargs=None, is_lagged=True, st_dim_name="indexing_time"
    )
    assert out["time_dims"] == ("forecastMonth", "indexing_time")


@pytest.fixture(scope="module")
def grib_test_file():
    grib = (
        Path(__file__).parent
        / "test_data"
        / "test_pycptf"
        / "pycpt_ecmwf_51_1993-2016_monthly_mean_5_234_40.10.10.40_total_precipitation.grib"
    )

    assert grib.is_file(), f"Test GRIB not found: {grib}"
    return grib


def test_grib_open_fix_real_grib(grib_test_file):
    ds = convert.grib_open_fix(grib_test_file)

    # PyCPT contract checks
    assert set(ds.dims) >= {"time", "step", "Y", "X"}
    assert "valid_time" in ds.coords

    # basic sanity checks
    assert ds.sizes["Y"] > 1
    assert ds.sizes["X"] > 1
    assert ds.sizes["step"] > 0


@pytest.mark.parametrize("cast", ["forecast", "hindcast"])
@pytest.mark.parametrize("lagged", [True, False])
@pytest.mark.parametrize("single_lead", [True, False])
def test_grib_open_fix_lead_dimensions(
    monkeypatch, tmp_path, cast, lagged, single_lead
):
    """Convert scalar leads at load time, keeping forecast init time scalar."""
    init_dim = "indexing_time" if lagged else "time"
    lead_dim = "forecastMonth" if lagged else "step"
    times = pd.to_datetime(["2000-11-01", "2001-11-01"])
    leads = [1, 2, 3] if lagged else pd.to_timedelta([30, 61, 92], unit="D")
    source = xr.Dataset(
        {
            "tprate": (
                (init_dim, lead_dim, "latitude", "longitude"),
                np.arange(24, dtype=np.float32).reshape(2, 3, 2, 2) * 1e-8,
            )
        },
        coords={
            init_dim: times,
            lead_dim: leads,
            "latitude": [30.0, 31.0],
            "longitude": [25.0, 26.0],
            "valid_time": (
                (init_dim, lead_dim),
                np.array(
                    [
                        ["2000-12-01", "2001-01-01", "2001-02-01"],
                        ["2001-12-01", "2002-01-01", "2002-02-01"],
                    ],
                    dtype="datetime64[ns]",
                ),
            ),
        },
    )
    if cast == "forecast":
        source = source.isel({init_dim: 0})
    expected = source.isel({lead_dim: slice(0, 1)}) if single_lead else source
    raw = source.isel({lead_dim: 0}) if single_lead else source
    grib = tmp_path / "input.grib"
    grib.touch()
    monkeypatch.setattr(convert, "get_tindex", lambda path: init_dim)
    monkeypatch.setattr(convert.xr, "open_dataset", lambda *args, **kwargs: raw)

    result = convert.grib_open_fix(grib, cast=cast)
    expected = convert._standardize_dims(expected, lagged, init_dim)
    if lagged:
        expected = convert._reconstruct_valid_time(expected)
    xr.testing.assert_equal(result.transpose(*expected.dims), expected)
    assert ("time" in result.dims) == (cast == "hindcast")

    Ti, Tm, Te, Sec = convert.time_handle(result, cast)
    season = convert.meta_handle(
        result, Ti, Tm, Te, Sec, cast, steps_to_sum=1, lead_months=1
    )
    assert season.dims == ("T", "Y", "X")
    assert season.sizes["T"] == (1 if cast == "forecast" else 2)
    assert "time" not in season.coords


def test_grib_open_fix_obs_keeps_scalar_step(monkeypatch, tmp_path):
    """Do not introduce a lead dimension into observation data."""
    source = xr.Dataset(
        {"tp": (("time", "latitude", "longitude"), np.ones((2, 2, 2)))},
        coords={
            "time": pd.to_datetime(["2000-12-01", "2001-12-01"]),
            "step": np.timedelta64(0, "ns"),
            "latitude": [30.0, 31.0],
            "longitude": [25.0, 26.0],
        },
    )
    grib = tmp_path / "obs.grib"
    grib.touch()
    monkeypatch.setattr(convert, "get_tindex", lambda path: "time")
    monkeypatch.setattr(convert.xr, "open_dataset", lambda *args, **kwargs: source)

    result = convert.grib_open_fix(grib, cast="obs")

    xr.testing.assert_identical(
        result, source.rename({"latitude": "Y", "longitude": "X"})
    )
