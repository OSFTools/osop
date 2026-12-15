# (C) Crown Copyright, Met Office. All rights reserved.

# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.

"""Functions to make forecasts and hindcasts products."""

import logging
import os

logger = logging.getLogger(__name__)

# Date and calendar libraries
from dateutil.relativedelta import relativedelta
import eccodes
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from osop.compare_terciles import mme_process_forecasts, update_config
from osop.util import get_tindex, index


def valid_time(output, save_name):
    """Input Valid_time into the array for later.

    Parameters
    ----------
    output : xarray.DataArray
        Target array.
    save_name : str
        Save path.

    Returns
    -------
    xarray.DataArray
        The updated array.
    """
    # Build valid_time if it is missing
    if "valid_time" not in output.coords:
        if "start_date" in output.coords and "forecastMonth" in output.coords:
            sd = pd.to_datetime(output["start_date"].values)
            fm = output["forecastMonth"].values.astype(int)

            vt_list = [
                [pd.Timestamp(std) + relativedelta(months=int(f) - 1) for f in fm]
                for std in sd
            ]
            vt_2d = np.array(vt_list, dtype="datetime64[ns]")
            output = output.assign_coords(
                valid_time=(("start_date", "forecastMonth"), vt_2d)
            )

            # Wrap as a DataArray with the correct dims and coords
            vt_da = xr.DataArray(
                data=vt_2d,
                dims=("start_date", "forecastMonth"),
                coords={
                    "start_date": output["start_date"],
                    "forecastMonth": output["forecastMonth"],
                },
                name="valid_time",
            )

            # Assign as a coordinate
            output = output.assign_coords(valid_time=vt_da)
        else:
            logger.debug(
                "MME: cannot build valid_time; missing 'start_date' or 'forecastMonth' in %s",
                save_name,
            )

    # Ensure datetime64 dtype for valid_time
    if "valid_time" in output.coords:
        vt_da = output["valid_time"]
        vt_vals = np.asarray(vt_da.values)
        if vt_vals.dtype != "datetime64[ns]":
            vt_vals = vt_vals.astype("datetime64[ns]")
        output = output.assign_coords(valid_time=(vt_da.dims, vt_vals))
    return output


def process_mme_products(array, output, aggr, config, sig, member_weight=0.1):
    """Calculate anomalies and save them to netCDF files.

    Parameters
    ----------
    array : xarray.DataArray
        Target array.
    output : dict
        Enters as an empty array.
    aggr : str
        '1m' or 'nm' array.
    config : dict
        Configuration parameters.
    sig : str
        Signifier for addition to save path for mean, anom or tercile mme.
    member_weight : float, optional
        The fractional weight for the service, i.e. weight/sum of weights.

    Returns
    -------
    xarray.DataArray
        The combined mme for 1 month and n month combined.
    str
        The save name for the output file.
    """
    # populate array and divide by members fractional weight
    if output[aggr] is None:
        output[aggr] = xr.zeros_like(array)
    output[aggr] += array * member_weight

    save_name = "{origin}_{systemfc}_1993-2016_monthly_mean_{start_month}_{leads_str}_{area_str}_{var}.{aggr}.{sig}".format(
        **config,
        aggr=aggr,
        sig=sig,
    )

    return output[aggr], save_name


def mme_products_hindcast(services, config, productsdir):
    """Load each indexed dataset and combine for MME.

    Parameters
    ----------
    services : dict
        List of services to combine.
    config : dict
        The configuration parameters for the forecast.
    productsdir : str
        The location for the files to output to and get from.

    Returns
    -------
    None

    Notes
    -----
    Saves array (xarray.DataArray) - The multi-model ensemble forecast percentages.
    """
    # Remove the MME entry and JMA
    services.pop("{origin}".format(**config), None)
    services.pop("jma", None)

    mme_combined = {}
    mme_combined_mean = {}
    mme_combined_anom = {}

    services_values = {
        origin: val[0] if isinstance(val, (list, tuple)) else val
        for origin, val in services.items()
    }
    services_weights = {
        origin: val[1] if isinstance(val, (list, tuple)) and len(val) > 1 else 1
        for origin, val in services.items()
    }

    for aggr in ["1m", "nm"]:
        mme_combined[aggr] = None
        mme_combined_mean[aggr] = None
        mme_combined_anom[aggr] = None

        targets = {
            "tercile_probs.nc": mme_combined,
            "ensmean.nc": mme_combined_mean,
            "anom.nc": mme_combined_anom,
        }
        for suffix, target in targets.items():
            for origin, system_value in services_values.items():
                config_copy_hc = update_config(origin, system_value, config)

                # Load and run each array, 1m-nm and tercile, mean and anom
                file_name = "{fpath}/{origin}_{systemfc}_1993-2016_monthly_mean_{start_month}_{leads_str}_{area_str}_{var}.{aggr}.{suffix}".format(
                    fpath=productsdir,
                    **config_copy_hc,
                    aggr=aggr,
                    suffix=suffix,
                )
                logger.debug("Combining MME product for {suffix}".format(suffix=suffix))
                output, save_name = process_mme_products(
                    xr.open_dataset(file_name),
                    target,
                    aggr,
                    config,
                    suffix,
                    member_weight=services_weights[origin],
                )
                # rebuild valid time
                output = valid_time(output, save_name)
            # Save out final mme array
            output.to_netcdf(f"{productsdir}/{save_name}")
    return


def calc_anoms(hcst, hcst_bname, config, productsdir):
    """Calculate anomalies and save them to netCDF files.

    Parameters
    ----------
    hcst : xarray.Dataset
        Hindcast dataset.
    hcst_bname : str
        Base name of the hindcast grib file.
    config : dict
        Configuration parameters.
    productsdir : str
        Directory path to save the netCDF files.

    Returns
    -------
    tuple of xarray.Dataset
        The original hindcast data and the n-month aggregated data.

    Notes
    -----
    Saves 1 month and n month anomalies to netCDF files.
    """
    logger.debug("Re-arranging time metadata in xr.Dataset object")
    # Add start_month to the xr.Dataset
    start_month = pd.to_datetime(hcst.start_date.values[0]).month
    hcst = hcst.assign_coords({"start_month": start_month})

    # Ensure forecastMonth is a real dimension (it is a scalar coord for single-lead data)
    if "forecastMonth" not in hcst.dims:
        fm = np.atleast_1d(hcst.forecastMonth.values)
        hcst = hcst.drop_vars("forecastMonth").expand_dims(forecastMonth=fm)

    vt = xr.DataArray(
        dims=("start_date", "forecastMonth"),
        coords={"forecastMonth": hcst.forecastMonth, "start_date": hcst.start_date},
    )
    vt.data = [
        [
            pd.to_datetime(std) + relativedelta(months=int(fcmonth) - 1)
            for fcmonth in vt.forecastMonth.values
        ]
        for std in vt.start_date.values
    ]
    hcst = hcst.assign_coords(valid_time=vt)

    # CALCULATE n-month AGGREGATIONS
    # NOTE rolling() assigns the label to the end of the N month period, so the first N-1 elements have NaN and can be dropped
    logger.debug("Computing n-month aggregation")
    # rollng method defaults to look backwards
    hcst_nm = (
        hcst.rolling(forecastMonth=len(config["leads"])).mean().dropna("forecastMonth")
    )

    # Calculate Anomalies (and save to file)
    logger.debug("Computing anomalies 1m")
    hcmean = hcst.mean(["number", "start_date"])
    # Calculate Mean across all ensemble members
    hc_ens_mean = hcst.mean(["number"])
    anom = hcst - hcmean
    anom = anom.assign_attrs(reference_period="{hcstarty}-{hcendy}".format(**config))

    logger.debug("Computing anomalies nm")
    hcmean_nm = hcst_nm.mean(["number", "start_date"])
    hc_ens_mean_nm = hcst_nm.mean(["number"])
    anom_nm = hcst_nm - hcmean_nm
    anom_nm = anom_nm.assign_attrs(
        reference_period="{hcstarty}-{hcendy}".format(**config)
    )

    logger.debug("Saving mean and anomalies 1m/nm to netCDF files")
    anom.to_netcdf(f"{productsdir}/{hcst_bname}.1m.anom.nc")
    anom_nm.to_netcdf(f"{productsdir}/{hcst_bname}.nm.anom.nc")
    hc_ens_mean.to_netcdf(f"{productsdir}/{hcst_bname}.1m.ensmean.nc")
    hc_ens_mean_nm.to_netcdf(f"{productsdir}/{hcst_bname}.nm.ensmean.nc")

    return hcst, hcst_nm


def get_thresh(icat, quantiles, xrds, dims=["number", "start_date"]):
    """Calculate the boundaries of forecast categories defined by quantiles (e.g. terciles).

    Parameters
    ----------
    icat : int
        The category number. 0 (lower than), 1 (normal), 2 (higher than).
    quantiles : list of float
        The list of quantiles. Use [1/3., 2/3.] for terciles.
    xrds : xarray.Dataset
        The dataset containing the hindcast data.
    dims : list of str, optional
        The dimensions to consider when calculating the quantiles. Defaults to ['number', 'start_date'].

    Returns
    -------
    tuple of xarray.DataArray or float
        A tuple containing the lower and upper boundaries for the forecast category.

    Raises
    ------
    ValueError
        If any of the specified dimensions are not present in the dataset.
    """
    if not all(elem in xrds.sizes for elem in dims):
        raise ValueError(
            "Some of the dimensions in {} is not present in the xr.Dataset {}".format(
                dims, xrds
            )
        )
    else:
        if icat == 0:
            xrds_lo = -np.inf
            xrds_hi = xrds.quantile(quantiles[icat], dim=dims)

        elif icat == len(quantiles):
            xrds_lo = xrds.quantile(quantiles[icat - 1], dim=dims)
            xrds_hi = np.inf

        else:
            xrds_lo = xrds.quantile(quantiles[icat - 1], dim=dims)
            xrds_hi = xrds.quantile(quantiles[icat], dim=dims)

    return xrds_lo, xrds_hi


def prob_terc(config, hcst_bname, hcst, hcst_nm, productsdir):
    """Calculate probabilities for tercile categories.

    Counts members within each category and saves them to netCDF files.
    This function computes the tercile thresholds for both 1-month and n-month aggregated hindcast data
    and saves them to netCDF files.

    Parameters
    ----------
    config : dict
        Configuration parameters.
    hcst_bname : str
        Basename of hindcast file.
    hcst : xarray.Dataset
        The dataset containing the hindcast data.
    hcst_nm : xarray.Dataset
        The dataset containing the n-month aggregated hindcast data.
    productsdir : str
        Directory path to save the netCDF files.

    Returns
    -------
    None

    Notes
    -----
    Saves tercile forecasts to netCDF file.
    """
    logger.debug("Computing probabilities (tercile categories)")
    quantiles = [1 / 3.0, 2 / 3.0]
    numcategories = len(quantiles) + 1

    for aggr, h in [("1m", hcst), ("nm", hcst_nm)]:
        if os.path.isfile(f"{productsdir}/{hcst_bname}.{aggr}.tercile_probs.nc"):
            logger.debug(f"{productsdir}/{hcst_bname}.{aggr}.tercile_probs.nc exists")
        else:
            logger.debug(f"Computing tercile probabilities {aggr}")

            l_probs_hcst = list()
            # Loop over the categories and calculate the probabilities
            for icat in range(numcategories):
                h_lo, h_hi = get_thresh(icat, quantiles, h)
                probh = np.logical_and(h > h_lo, h <= h_hi).sum("number") / float(
                    h.sizes["number"]
                )

                # Instead of using the coordinate 'quantile' coming from the hindcast xr.Dataset
                # we will create a new coordinate called 'category'
                if "quantile" in probh:
                    probh = probh.drop("quantile")
                l_probs_hcst.append(probh.assign_coords({"category": icat}))

                # on second iteration the values of h_lo and h_hi are the
                # quantiles we wish to save
                if icat == 1:
                    tercs = xr.concat([h_lo, h_hi], dim="category")
                    if "quantile" in tercs:
                        tercs = tercs.drop("quantile")
                    # include metadata about the reference period and start month
                    tercs = tercs.assign_attrs(
                        reference_period="{hcstarty}-{hcendy}".format(**config)
                    )
                    tercs = tercs.assign_attrs(start_month=f"{config['start_month']}")

            logger.debug(f"Concatenating {aggr} tercile probs categories")
            probs = xr.concat(l_probs_hcst, dim="category")
            logger.debug(f"Saving {aggr} tercile probs netCDF files")
            probs.to_netcdf(f"{productsdir}/{hcst_bname}.{aggr}.tercile_probs.nc")

            logger.debug(f"Saving tercile thresholds {aggr} netCDF files")
            tercs.to_netcdf(f"{productsdir}/{hcst_bname}.{aggr}.tercile_thresholds.nc")


def calc_products(config, downloaddir, productsdir):
    """Calculate anomalies and tercile probabilities for a given hindcast dataset.

    Parameters
    ----------
    config : dict
        Configuration parameters.
    downloaddir : str
        Directory path to save the netCDF files.
    productsdir : str
        Directory path to save the netCDF files.

    Returns
    -------
    None
    """
    hcst_bname = "{origin}_{system}_{hcstarty}-{hcendy}_monthly_mean_{start_month}_{leads_str}_{area_str}_{var}".format(
        **config
    )
    hcst_fname = f"{downloaddir}/{hcst_bname}.grib"

    # For the re-shaping of time coordinates in xarray.Dataset we need to select the right coord
    #  -> burst mode ensembles (e.g. ECMWF SEAS5) use "time". This is the default option
    #  -> lagged start ensembles (e.g. MetOffice GloSea6) use "indexing_time" (see CDS documentation about nominal start date)
    st_dim_name = get_tindex(hcst_fname)
    hcst = index(hcst_fname, st_dim_name)
    logger.debug("this is hcst from index", hcst)

    ## calc anoms
    logger.info(f"Calculating anomalies for {hcst_bname}")
    hcst, hcst_nm = calc_anoms(hcst, hcst_bname, config, productsdir)
    ## calc terc probs and thresholds
    logger.info(f"Calculating tercile probabilities for {hcst_bname}")
    prob_terc(config, hcst_bname, hcst, hcst_nm, productsdir)


def calc_products_mme(services, config, productsdir):
    """Calculate anomalies and tercile probabilities for the MME combined data.

    Parameters
    ----------
    services : dict
        All the services intended for the MME.
    config : dict
        Configuration parameters.
    productsdir : str
        Directory path to save the netCDF files.

    Returns
    -------
    None
    """
    hcst_bname = "{origin}_{systemfc}_{hcstarty}-{hcendy}_monthly_mean_{start_month}_{leads_str}_{area_str}_{var}".format(
        **config
    )

    # Combined the services to produce a mme for hindcast verification
    hcst = mme_products_hindcast(services, config, productsdir)
