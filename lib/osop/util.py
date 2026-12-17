# (C) Crown Copyright, Met Office. All rights reserved.

# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.

"""A module with utility functions for seasonal forecasts."""

import logging
import os
import tempfile
import warnings

import eccodes

logger = logging.getLogger(__name__)
import pandas as pd
import xarray as xr


def sel_season_time(dataset, start_year, end_year):
    """Extract data for specified years from Dec of first year to Nov of last year.

    Parameters
    ----------
    dataset : xarray.Dataset
        The data to extract the time from.
    start_year : int
        The start year of the period to extract.
    end_year : int
        The end year of the period to extract.

    Returns
    -------
    xarray.Dataset
        The data with the time extracted.
    """
    return dataset.sel(time=slice(str(start_year) + "-12-01", str(end_year) + "-11-30"))


def season_stats(dataset, start_year, end_year, stats=["mean"]):
    """Calculate the climatology mean and quantiles for a dataset.

    This is done over a given time period for standard meteorological seasons
    and the categories of the terciles for each season.

    Parameters
    ----------
    dataset : xarray.Dataset
        The data to calculate the stats on.
    start_year : int
        The start year of the period to calculate the stats.
    end_year : int
        The end year of the period to calculate the stats.
    stats : list, optional
        The statistics to calculate, default is ['mean'].
        Options: ['mean', 'seas_ts'], where seas_ts is the seasonal time series
        for all years.

    Returns
    -------
    dict
        A dictionary with the calculated stats as xarray.Datasets.
    """
    # select the time period
    dataset = sel_season_time(dataset, start_year, end_year)

    # seasonal aggregation - meaning
    # if want other aggregations will need more thought, probably using Iris
    month_length = dataset.time.dt.days_in_month

    seasonal_ds = (dataset * month_length).resample(
        time="QS-DEC"
    ).sum() / month_length.resample(time="QS-DEC").sum()

    # make an empty dict for putting the stats in
    ds_stats = {}

    for stat in stats:
        if stat == "mean":
            # calculate the seasonal mean, this is a dataset
            means = seasonal_ds.groupby("time.season").mean("time")
            ds_stats["mean"] = means
        elif stat == "seas_ts":
            ds_stats["seas_ts"] = seasonal_ds
        elif stat == "terciles":
            terc = seasonal_ds.groupby("time.season").quantile([1.0 / 3.0, 2.0 / 3.0])

            # Ensure 'quantile' is the second dimension for all data variables.
            def _reorder_da(da: xr.DataArray) -> xr.DataArray:
                if "quantile" not in da.dims:
                    return da
                desired_start = [d for d in ("season", "quantile") if d in da.dims]
                rest = [d for d in da.dims if d not in desired_start]
                new_order = desired_start + rest
                return da.transpose(*new_order)

            # use the _reorder_da function to ensure the quantile
            # dimension is in the same place for all data variables
            # if terc is a dataset, apply to all data variables,
            # otherwise just apply to the data array
            if isinstance(terc, xr.Dataset):
                for v in list(terc.data_vars):
                    terc[v] = _reorder_da(terc[v])
            else:
                terc = _reorder_da(terc)

            ds_stats["terciles"] = terc
        else:
            raise ValueError(f"Unknown stat {stat}")

    return ds_stats


def get_tindex(infile):
    """Use eccodes to check if there is an indexing time dimension.

    Parameters
    ----------
    infile : str
        Name of file to check.

    Returns
    -------
    str
        Name of time dimension to use for indexing. Returns 'time' for burst
        ensemble and 'indexing_time' for lagged.
    """
    f = open(infile, "rb")
    gid = eccodes.codes_grib_new_from_file(f)
    key = "indexingDate"
    try:
        eccodes.codes_get(gid, key)
        st_dim_name = "indexing_time"

    except eccodes.KeyValueNotFoundError:
        st_dim_name = "time"

    eccodes.codes_release(gid)
    return st_dim_name


def promote_scalar_lead(ds, lead_dim):
    """Promote a scalar lead and its valid times without expanding init time.

    Datasets with an existing lead dimension are returned unchanged.
    """
    if lead_dim in ds.coords and ds[lead_dim].ndim == 0:
        ds = ds.expand_dims(lead_dim)
        if "valid_time" in ds.coords and lead_dim not in ds.valid_time.dims:
            ds = ds.assign_coords(
                valid_time=ds.valid_time.expand_dims({lead_dim: ds[lead_dim]}, axis=-1)
            )
    return ds


# move
def index(forecast_local, st_dim_name):
    """Reindex and restyle the forecast grib.

    This ensures that the data layout is consistent and compatible with
    hindcast terciles. Scalar forecastMonth coordinates become length-one
    dimensions before applying the same chunking as multi-lead files.

    Parameters
    ----------
    forecast_local : str
        File location for the grib file.
    st_dim_name : str
        Name of the start date dimension (important for lagged models).

    Returns
    -------
    xarray.Dataset
        A re-indexed x-array for forecast data.
    """
    logger.debug("Reading Forecast data from file")
    forecast_data = xr.open_dataset(
        forecast_local,
        engine="cfgrib",
        backend_kwargs=dict(time_dims=("forecastMonth", st_dim_name)),
    )
    forecast_data = promote_scalar_lead(forecast_data, "forecastMonth")
    # force dask.array using chunks on leadtime, latitude and longitude coordinate
    forecast_data = forecast_data.chunk(
        {"forecastMonth": 1, "latitude": "auto", "longitude": "auto"}
    )
    forecast_data = forecast_data.rename(
        {"latitude": "lat", "longitude": "lon", st_dim_name: "start_date"}
    )
    return forecast_data


showwarning = warnings.showwarning


def log_warning(message, category, filename, lineno, file=None, line=None):
    msg = str(message)

    if "warning" in msg:
        logger.warning(msg)
    else:
        showwarning(message, category, filename, lineno, file=file, line=line)


warnings.showwarning = log_warning


def download_and_rename_cds(
    client, dataset: str, request: dict, final_path: str
) -> str:
    """Download a CDS dataset using a cdsapi.Client and atomically rename.

    This helper wraps `client.retrieve(dataset, request, target_path)` and
    performs unique temp-file handling and basic exception cleanup so callers
    can react to specific CDS API errors in one place.
    """
    # Ensure directory exists
    dirpath = os.path.dirname(final_path)
    if dirpath and not os.path.exists(dirpath):
        os.makedirs(dirpath, exist_ok=True)

    with tempfile.NamedTemporaryFile(
        dir=dirpath or ".",
        prefix=os.path.basename(final_path) + ".",
        suffix=".part",
        delete=False,
    ) as temp_file:
        temp_path = temp_file.name

    try:
        client.retrieve(dataset, request, temp_path)

        if not os.path.exists(temp_path) or os.path.getsize(temp_path) == 0:
            raise IOError(f"CDS download failed or produced empty file: {temp_path}")

        os.replace(temp_path, final_path)
        return final_path

    except Exception:
        # Cleanup partial file on error if present
        try:
            if os.path.exists(temp_path):
                os.remove(temp_path)
        except Exception:
            pass
        raise
