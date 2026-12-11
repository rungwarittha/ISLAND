"""
Compute every ingredient for one ``WRFState`` and package it as a Dataset.

    state = next(readers.read_wrfout(path))
    ds = compute_ingredients(state)
    save(ds, "storm_chars.nc")

The output keeps the variable names of the earlier Maui output
(``lib_ingredients_maui.py``) so existing plotting code keeps working, and
adds Qu, Qv and z_w_up_max. Each variable carries ``long_name``, ``units``
and a ``description`` of how it was computed.
"""

import numpy as np
import xarray as xr

from . import ingredients as ing
from .readers import WRFState

__version__ = "1.0"

# name: (long_name, units, description)
VARIABLE_INFO = {
    "VIMF": ("Vertically integrated moisture flux magnitude", "kg m-1 s-1",
             "sqrt(Qu^2 + Qv^2); trapezoidal integral over model levels, surface to model top"),
    "Qu": ("Vertically integrated moisture flux, grid x component", "kg m-1 s-1",
           "(1/g) integral(q u dp); grid-relative"),
    "Qv": ("Vertically integrated moisture flux, grid y component", "kg m-1 s-1",
           "(1/g) integral(q v dp); grid-relative"),
    "VIMD": ("Vertically integrated moisture flux divergence", "kg m-2 s-1",
             "mx*my*[d(Qu/my)/dx + d(Qv/mx)/dy]; positive = diverging (column drying)"),
    "wq": ("Vertically integrated vertical moisture flux", "kg m-1 s-1",
           "(1/g) integral(q w dp); positive = upward; an index of moist ascent"),
    "TPW": ("Total precipitable water", "kg m-2",
            "(1/g) integral(q dp), trapezoidal"),
    "w_up_max": ("Maximum upward vertical velocity in the column", "m s-1",
                 "NaN where no level has w > 0"),
    "z_w_up_max": ("Height of w_up_max", "m",
                   "geopotential height above mean sea level"),
    "CAPE": ("Most-unstable convective available potential energy", "J kg-1",
             "wrf-python cape_2d (MCAPE)"),
    "CIN": ("Most-unstable convective inhibition", "J kg-1",
            "wrf-python cape_2d (MCIN)"),
    "u_850": ("Grid x wind at 850 hPa", "m s-1", "NaN where 850 hPa is below ground"),
    "v_850": ("Grid y wind at 850 hPa", "m s-1", "NaN where 850 hPa is below ground"),
    "qflux_850": ("Vertical moisture flux w*q at 850 hPa", "m s-1",
                  "NaN where 850 hPa is below ground"),
    "omega_850": ("Pressure vertical velocity at 850 hPa", "Pa s-1",
                  "negative = rising; NaN where 850 hPa is below ground"),
    "temp_850": ("Temperature at 850 hPa", "K", "NaN where 850 hPa is below ground"),
    "theta_e_850": ("Equivalent potential temperature at 850 hPa", "K",
                    "NaN where 850 hPa is below ground"),
    "lls": ("Low-level bulk wind shear, 900-700 hPa", "m s-1",
            "|V(700) - V(900)|; NaN where 900 hPa is below ground"),
    "echo_top_30dbz": ("Echo-top height, 30 dBZ", "m",
                       "highest 250-m level (MSL) with reflectivity > 30 dBZ"),
    "echo_top_0dbz": ("Echo-top height, 0 dBZ", "m",
                      "highest 250-m level (MSL) with reflectivity > 0 dBZ"),
    "PV_mean": ("Layer-mean Ertel potential vorticity, 0.25-4 km MSL", "PVU",
                "mean over 16 height levels; levels below ground excluded"),
    "SST": ("Sea-surface temperature", "K", "copied from WRF"),
}


def compute_ingredients(state: WRFState, condensate_loading=False) -> xr.Dataset:
    """
    Compute all ingredients for one state.

    Parameters
    ----------
    state : WRFState
        Output of a reader in ``readers.py``.
    condensate_loading : bool
        If True, the virtual potential temperature used in PV includes the
        weight of cloud and rain water (as in the Yunji script). Default
        False (as in the Maui script).

    Returns
    -------
    xarray.Dataset
        2-D fields on (Time, south_north, west_east), with XLAT/XLONG
        coordinates. Ingredients that need an optional input that is
        missing (reflectivity, SST) are left out.
    """
    s = state

    # --- derived thermodynamic fields --------------------------------------
    temp = ing.temperature(s.theta, s.p)
    q = ing.specific_humidity(s.qv)
    rho = ing.density(s.p, temp, s.qv)
    theta_v = ing.virtual_potential_temperature(
        s.theta, s.qv,
        s.qc if condensate_loading else None,
        s.qr if condensate_loading else None)
    theta_e = ing.equivalent_potential_temperature(s.qv, temp, s.p)
    omega = ing.omega(s.qv, temp, s.w, s.p)

    # --- ingredients --------------------------------------------------------
    out = {}
    out.update(ing.moisture_flux(s.u, s.v, q, s.p, s.mapfac_mx, s.mapfac_my,
                                 s.dx, s.dy))
    out["wq"] = ing.vertical_moisture_flux(s.w, q, s.p)
    out["TPW"] = ing.precipitable_water(q, s.p)
    out["w_up_max"], out["z_w_up_max"] = ing.max_updraft(s.w, s.z)
    out["CAPE"], out["CIN"] = ing.cape_cin(s.p, temp, s.qv, s.z, s.hgt, s.psfc)
    out.update(ing.level_fields_850(s.u, s.v, s.w, q, temp, theta_e, omega,
                                    s.p, s.psfc))
    out["lls"] = ing.low_level_shear(s.u, s.v, s.p, s.psfc)
    out["PV_mean"] = ing.potential_vorticity_mean(
        s.u, s.v, s.w, rho, theta_v, s.z, s.lat, s.dx, s.dy)
    if s.refl is not None:
        tops = ing.echo_tops(s.refl, s.z, thresholds=(30.0, 0.0))
        out["echo_top_30dbz"], out["echo_top_0dbz"] = tops[30.0], tops[0.0]
    if s.sst is not None:
        out["SST"] = s.sst

    # --- package ------------------------------------------------------------
    dims = ("Time", "south_north", "west_east")
    data_vars = {}
    for name in VARIABLE_INFO:          # fixed, documented order
        if name not in out:
            continue
        long_name, units, desc = VARIABLE_INFO[name]
        data_vars[name] = xr.Variable(
            dims, out[name][np.newaxis].astype(np.float32),
            attrs={"long_name": long_name, "units": units, "description": desc})

    ds = xr.Dataset(
        data_vars,
        coords={
            "Time": ("Time", [np.datetime64(s.time, "ns")]),
            "XLAT": (("south_north", "west_east"), s.lat.astype(np.float32),
                     {"long_name": "latitude", "units": "degrees_north"}),
            "XLONG": (("south_north", "west_east"), s.lon.astype(np.float32),
                      {"long_name": "longitude", "units": "degrees_east"}),
        },
        attrs={
            "title": "Storm-environment ingredients from WRF output",
            "source_file": s.source,
            "DX": s.dx, "DY": s.dy,
            "condensate_loading": int(condensate_loading),
            "island_version": __version__,
        },
    )
    if s.member is not None:
        ds.attrs["member"] = s.member
    return ds


def save(ds, path):
    """Write the Dataset to NetCDF with zlib compression."""
    enc = {v: {"zlib": True, "complevel": 4} for v in ds.data_vars}
    ds.to_netcdf(path, encoding=enc)
