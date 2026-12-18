# (C) Crown Copyright, Met Office. All rights reserved.

# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Tests for regridders module."""

import os
from pathlib import Path
import subprocess
import sys
import textwrap

import numpy as np
import pytest
import xarray as xr

from osop.regridders import interp_target, regrid_data_std

TEST_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data")


def test_interp_target():
    """Test interp_target function."""
    domain = {"x0": -1.0, "x1": 2.0, "y0": 35.0, "y1": 39.0}
    res = 1.0
    result = interp_target(domain, res)

    # Check if the result is an xarray Dataset
    assert isinstance(result, xr.Dataset)

    # Check if the result has the expected dimensions
    assert "latitude" in result.sizes
    assert "longitude" in result.sizes

    # Check if the result has the expected coordinates
    assert np.allclose(result.latitude.values, np.arange(34.5, 39.5, res))
    assert np.allclose(result.longitude.values, np.arange(-1.5, 2.5, res))

    # Check if the result has the expected attributes
    assert "units" in result.latitude.attrs
    assert "units" in result.longitude.attrs
    assert result.latitude.attrs["units"] == "degrees_north"
    assert result.longitude.attrs["units"] == "degrees_east"


def test_interp_target_raises_x():
    """Test interp_target function raises an error for x0 >= x1."""
    domain = {"x0": 2.0, "x1": -1.0, "y0": 35.0, "y1": 39.0}
    res = 1.0
    with pytest.raises(
        ValueError, match="x0 must be smaller than x1 but got 2.0, -1.0"
    ):
        interp_target(domain, res)


def test_interp_target_raises_y():
    """Test interp_target function raises an error for y0 >= y1."""
    domain = {"x0": -1.0, "x1": 2.0, "y0": 39.0, "y1": 35.0}
    res = 1.0
    with pytest.raises(
        ValueError, match="y0 must be smaller than y1 but got 39.0, 35.0"
    ):
        interp_target(domain, res)


def test_regrid_std(xr_3x3_ds):
    """Test regrid_data_std function."""
    domain = {"x0": 1.0, "x1": 2.0, "y0": 1.0, "y1": 2.0}
    res = 1.0
    target = interp_target(domain, res)
    result = regrid_data_std(xr_3x3_ds, target)
    assert isinstance(result[0], xr.Dataset)
    assert result[1].equals(target)
    assert "latitude" in result[0].sizes
    assert "longitude" in result[0].sizes
    assert np.allclose(result[0].latitude.values, target.latitude.values)
    assert np.allclose(result[0].longitude.values, target.longitude.values)
    assert np.allclose(
        result[0].data.values, np.array([[3.0, 4.0], [6.0, 7.0]]), rtol=1e-04
    )


def test_regrid_std_2t(xr_3x3_2t_ds):
    """Test regrid_data_std function with a time dimension."""
    domain = {"x0": 1.0, "x1": 2.0, "y0": 1.0, "y1": 2.0}
    res = 1.0
    target = interp_target(domain, res)
    result = regrid_data_std(xr_3x3_2t_ds, target)
    assert isinstance(result[0], xr.Dataset)
    assert result[1].equals(target)
    assert "latitude" in result[0].sizes
    assert "longitude" in result[0].sizes
    assert np.allclose(result[0].latitude.values, target.latitude.values)
    assert np.allclose(result[0].longitude.values, target.longitude.values)
    assert np.allclose(
        result[0].isel(time=0).data.values,
        np.array([[3.0, 4.0], [6.0, 7.0]]),
        rtol=1e-04,
    )


def test_regrid_std_fail(xr_3x3_ds, caplog):
    """Include and chain the underlying error when regridding fails."""
    # use an invalid target (not an xarray Dataset) to check it raises an error
    target = np.array([[1.0, 2.0], [3.0, 4.0]])
    with pytest.raises(ValueError, match="Unable to regrid input dataset:") as exc:
        regrid_data_std(xr_3x3_ds, target)

    assert isinstance(exc.value.__cause__, AttributeError)
    assert str(exc.value) == f"Unable to regrid input dataset: {exc.value.__cause__}"
    assert f"Regridding failed: {exc.value.__cause__}" in caplog.text


@pytest.mark.parametrize(("lat", "lon"), [("lat", "lon"), ("latitude", "longitude")])
def test_regrid_preserves_non_spatial_axes_and_lazy_data(xr_3x3_ds, lat, lon):
    """Keep attributes, non-spatial coordinates and Dask arrays when regridding."""
    source = (
        xr_3x3_ds.rename({"latitude": lat, "longitude": lon})
        .isel({lat: slice(None, None, -1), lon: slice(None, None, -1)})
        .expand_dims(valid_time=["2000-01", "2001-01"], category=[0, 1, 2])
        .chunk({lat: -1, lon: -1})
    )
    source.attrs["title"] = "Source probabilities"
    source["data"].attrs["units"] = "1"
    target = xr.Dataset(
        coords={
            lat: [0.3, 1.7],
            lon: [0.8, 1.2],
            "valid_time": ["unrelated time"],
            "category": [0.5],
        }
    )

    result, returned_target = regrid_data_std(source, target)
    expected = source.interp({lat: target[lat]}).interp({lon: target[lon]})
    for coord in (lat, lon):
        expected[coord].attrs = source[coord].attrs

    assert result["data"].chunks is not None
    assert returned_target is target
    xr.testing.assert_identical(result.compute(), expected.compute())
    xr.testing.assert_identical(result.valid_time, source.valid_time)
    xr.testing.assert_identical(result.category, source.category)


def test_regrid_retains_global_boundary_preparation():
    """Wrap global longitudes and pad poles before the ordered interpolation."""
    source = xr.Dataset(
        {"data": (("lat", "lon"), np.arange(12, dtype=float).reshape(3, 4))},
        coords={"lat": [-89.0, 0.0, 89.0], "lon": [0.0, 90.0, 180.0, 270.0]},
    )
    target = xr.Dataset(
        coords={
            "lat": [-90.0, -45.0, 45.0, 90.0],
            "lon": [-180.0, -90.0, 0.0, 90.0, 180.0],
        }
    )

    result, _ = regrid_data_std(source, target)
    original = source.regrid.linear(target)

    xr.testing.assert_allclose(result, original)
    np.testing.assert_array_equal(result["data"].isel(lat=0), np.full(5, 1.5))
    np.testing.assert_array_equal(result["data"].isel(lat=-1), np.full(5, 9.5))
    xr.testing.assert_equal(
        result["data"].isel(lon=0, drop=True),
        result["data"].isel(lon=-1, drop=True),
    )


def test_regrid_reproducible_across_processes(tmp_path):
    """Interpolation must be bitwise reproducible across Python hash seeds."""
    script = textwrap.dedent(
        """
        import sys
        import numpy as np
        import xarray as xr
        from osop.regridders import regrid_data_std

        source = xr.Dataset(
            {"prob": (
                ("valid_time", "lat", "lon"),
                np.random.default_rng(42).random((24, 4, 5)).astype("float32"),
            )},
            coords={
                "valid_time": np.arange(24),
                "lat": [20.0, 22.0, 24.0, 26.0],
                "lon": [30.0, 32.0, 34.0, 36.0, 38.0],
            },
        )
        target = xr.Dataset(coords={
            "lat": [20.3, 21.7, 23.4, 25.1],
            "lon": [30.8, 32.2, 34.7, 37.3],
        })
        result, _ = regrid_data_std(source, target)
        expected = source.interp(lat=target.lat).interp(lon=target.lon)
        np.savez(sys.argv[1], actual=result.prob.values, expected=expected.prob.values)
        """
    )
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(
        [str(Path(__file__).resolve().parents[2]), env.get("PYTHONPATH", "")]
    )
    results = []
    for seed in ("1", "2", "3"):
        output = tmp_path / f"regrid-{seed}.npz"
        process = subprocess.run(
            [sys.executable, "-c", script, str(output)],
            env={**env, "PYTHONHASHSEED": seed},
            check=False,
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert process.returncode == 0, process.stdout + process.stderr
        with np.load(output) as arrays:
            results.append(arrays["actual"])
            expected = arrays["expected"]

    for result in results[1:]:
        np.testing.assert_array_equal(result, results[0])
    np.testing.assert_array_equal(results[0], expected)


@pytest.fixture
def xr_3x3_ds():
    """Xarray Dataset fixture with a 3x3 array.

    The data increases from top to bottom and left to right:
    [[1, 2, 3],
     [4, 5, 6],
     [7, 8, 9]]

    Coordinates:
    - latitude: top-to-bottom [0.0, 1.0, 2.0] (degrees_north)
    - longitude: left-to-right [0.0, 1.0, 2.0] (degrees_east)
    """
    data = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]]).astype(float)
    lat = np.array([0.0, 1.0, 2.0])
    lon = np.array([0.0, 1.0, 2.0])

    xr_3x3_ds = xr.Dataset(
        {"data": (("latitude", "longitude"), data)},
        coords={
            "latitude": ("latitude", lat, {"units": "degrees_north"}),
            "longitude": ("longitude", lon, {"units": "degrees_east"}),
        },
    )

    return xr_3x3_ds


@pytest.fixture
def xr_3x3_2t_ds(xr_3x3_ds):
    """Xarray Dataset fixture with a 3x3 array and a time dimension.

    The data increases from top to bottom and left to right:
    [[1, 2, 3],
     [4, 5, 6],
     [7, 8, 9]]

    Coordinates:
    - time: [0.0, 1.0] (hours since 2000-01-01)
    - latitude: top-to-bottom [0.0, 1.0, 2.0] (degrees_north)
    - longitude: left-to-right [0.0, 1.0, 2.0] (degrees_east)
    """
    time = ["2026-01-01 00:00", "2026-02-01 00:00"]
    data = np.stack([xr_3x3_ds.data.values] * len(time), axis=0)

    xr_3x3_2t_ds = xr.Dataset(
        {"data": (("time", "latitude", "longitude"), data)},
        coords={
            "valid_time": ("valid_time", time, {"units": "hours since 2000-01-01"}),
            "latitude": (
                "latitude",
                xr_3x3_ds.latitude.values,
                {"units": "degrees_north"},
            ),
            "longitude": (
                "longitude",
                xr_3x3_ds.longitude.values,
                {"units": "degrees_east"},
            ),
        },
    )

    return xr_3x3_2t_ds
