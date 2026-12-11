"""
Storm-environment "ingredients" computed from one WRF state.

Every function takes plain NumPy arrays (see ``readers.WRFState`` for the
shape and unit conventions) and returns NumPy arrays, so the physics can be
read without any xarray/coordinate bookkeeping. ``pipeline.py`` assembles
the results into a labelled, documented NetCDF file.

Array conventions
-----------------
3-D: (bottom_top, south_north, west_east), index 0 = lowest model level.
2-D: (south_north, west_east).
Missing values are NaN (e.g. a pressure level below the ground).

Contents
--------
Thermodynamics ........ temperature, specific_humidity,
                        virtual_potential_temperature, density,
                        equivalent_potential_temperature, omega
Interpolation ......... to_pressure_level, to_height_levels
Column integrals ...... column_integral, moisture_flux (VIMF/VIMD),
                        vertical_moisture_flux (wq), precipitable_water
850-hPa fields ........ below_ground_mask, level_fields_850,
                        low_level_shear
Convection ............ max_updraft, cape_cin, echo_tops
Dynamics .............. potential_vorticity_mean
"""

import warnings

import numpy as np
import wrf

from .constants import (EPS_V, G, KAPPA, OMEGA_EARTH, P0, P700, P850, P900,
                        RD)


# =============================================================================
# Thermodynamics
# =============================================================================
def temperature(theta, p):
    """Temperature from potential temperature: T = theta * (p/p0)^(Rd/cp)  [K]."""
    return theta * (p / P0) ** KAPPA


def specific_humidity(qv):
    """
    Specific humidity from mixing ratio: q = qv / (1 + qv)  [kg kg-1].

    Mixing ratio is per kg of DRY air; specific humidity is per kg of TOTAL
    air, which is what the moisture-flux integrals need (dp/g is total air
    mass).
    """
    return qv / (1.0 + qv)


def virtual_potential_temperature(theta, qv, qc=None, qr=None):
    """
    Virtual potential temperature  [K].

        theta_v = theta * (1 + 0.608 qv)                  (default)
        theta_v = theta * (1 + 0.608 qv - qc - qr)        (if qc, qr given)

    The second form ("density potential temperature") adds the weight of
    cloud and rain water. The earlier Maui script used the first form, the
    Yunji script the second; ``pipeline.compute_ingredients`` chooses with
    ``condensate_loading``.
    """
    factor = 1.0 + EPS_V * qv
    if qc is not None:
        factor = factor - qc
    if qr is not None:
        factor = factor - qr
    return theta * factor


def density(p, temp, qv):
    """Moist-air density from the ideal gas law, rho = p / (Rd * Tv)  [kg m-3]."""
    tv = temp * (1.0 + EPS_V * qv)
    return p / (RD * tv)


def equivalent_potential_temperature(qv, temp, p):
    """Equivalent potential temperature theta_e (wrf-python, Bolton 1980)  [K]."""
    return _fill_to_nan(wrf.eth(qv, temp, p, meta=False))


def omega(qv, temp, w, p):
    """Pressure vertical velocity, omega ~ -rho g w (wrf-python)  [Pa s-1]."""
    return _fill_to_nan(wrf.omega(qv, temp, w, p, meta=False))


# =============================================================================
# Interpolation helpers
# =============================================================================
def _fill_to_nan(a):
    """wrf-python marks missing values with a huge fill value; use NaN instead."""
    a = np.array(a, dtype=np.float64)
    a[np.abs(a) > 1e30] = np.nan
    return a


def to_pressure_level(field, p, level_pa):
    """
    Linearly interpolate a 3-D field to one pressure level  [units of field].

    Columns where the level lies below the lowest model level (i.e. inside
    the terrain) come back as NaN.
    """
    return _fill_to_nan(wrf.interplevel(field, p, level_pa, meta=False))


def to_height_levels(field, z, levels_m):
    """Linearly interpolate a 3-D field to several heights (m MSL) -> (nlev, ny, nx)."""
    return _fill_to_nan(wrf.interplevel(field, z, np.asarray(levels_m, float),
                                        meta=False))


# =============================================================================
# Column integrals and moisture fluxes
# =============================================================================
def column_integral(f, p):
    """
    Mass-weighted column integral, (1/g) * integral(f dp), surface to model top.

    Trapezoidal rule between adjacent model levels:

        sum_k  0.5 * (f_k + f_k+1) * |p_k+1 - p_k| / g

    Because dp/g is the mass of air per square metre in each layer, the
    result is "f summed over all the air in the column". Using |dp| makes
    the result independent of whether the levels are ordered surface-up or
    top-down, so no sign correction is needed.

    Units: [f] * kg m-2  (e.g. f in kg/kg -> kg m-2;  f in m/s -> kg m-1 s-1).
    """
    dp = np.abs(np.diff(p, axis=0))
    f_mid = 0.5 * (f[:-1] + f[1:])
    return np.sum(f_mid * dp, axis=0) / G


def moisture_flux(u, v, q, p, mapfac_mx, mapfac_my, dx, dy):
    """
    Vertically integrated moisture flux (VIMF) and its divergence (VIMD).

        Qu = (1/g) integral(q u dp)       Qv = (1/g) integral(q v dp)    [kg m-1 s-1]
        VIMF = sqrt(Qu^2 + Qv^2)                                         [kg m-1 s-1]
        VIMD = mx*my * [ d(Qu/my)/dx + d(Qv/mx)/dy ]                     [kg m-2 s-1]

    Physical meaning
    ----------------
    (Qu, Qv) is the water vapour carried sideways by the whole column, per
    metre of width per second. VIMD is the net export of that vapour from
    the column per square metre: VIMD > 0 the column loses vapour
    (divergence), VIMD < 0 it gains vapour (convergence). From the column
    water budget, d(PW)/dt = E - P - VIMD, so convergence (-VIMD) is the main
    vapour supply for heavy rain.

    Map factors
    -----------
    WRF's DX/DY are distances on the map projection; the true distance is
    DX/mx. The divergence is written in its flux form on the projected grid:
    the x-flux crosses a cell face whose true length scales with 1/my, and
    vice versa, then the result is divided by the true cell area 1/(mx*my).
    For Mercator and Lambert projections mx = my, and this reduces to the
    formula used in vimf_compute.py and lib_ingredients_lib_maui.py,
    m^2 * [d(Qu/m)/dx + d(Qv/m)/dy].

    u, v are grid-relative winds, so (Qu, Qv) are grid-relative too, which is
    what the divergence on the grid requires.

    Returns
    -------
    dict with Qu, Qv, VIMF, VIMD (2-D arrays).
    """
    qu = column_integral(q * u, p)
    qv = column_integral(q * v, p)

    # Centred differences inside the domain, one-sided at the edges.
    dqu_dx = np.gradient(qu / mapfac_my, dx, axis=1)
    dqv_dy = np.gradient(qv / mapfac_mx, dy, axis=0)
    vimd = mapfac_mx * mapfac_my * (dqu_dx + dqv_dy)

    return {"Qu": qu, "Qv": qv, "VIMF": np.hypot(qu, qv), "VIMD": vimd}


def vertical_moisture_flux(w, q, p):
    """
    Column-integrated vertical moisture flux, wq = (1/g) integral(q w dp)  [kg m-1 s-1].

    Positive = net upward motion of moist air in the column. This is a
    mass-weighted INDEX of moist ascent (vapour times vertical speed, summed
    over the column), not the vapour flux through any one level, and it does
    not enter the column water budget.
    """
    return column_integral(q * w, p)


def precipitable_water(q, p):
    """
    Total precipitable water, TPW = (1/g) integral(q dp)  [kg m-2 = mm].

    Uses the same trapezoidal rule as the fluxes. (The older
    ``total_precipitable_water`` used the lower-level value of q in each
    layer, which gives a slightly larger value; the trapezoid is more
    accurate and consistent with VIMF.)
    """
    return column_integral(q, p)


# =============================================================================
# 850-hPa and low-level fields
# =============================================================================
def below_ground_mask(psfc, level_pa=P850):
    """
    True where a pressure level lies below the ground (surface pressure < level).

    Over high terrain the 850-hPa surface does not exist; any value there
    would be an extrapolation, so level fields are set to NaN.
    """
    return psfc < level_pa


def level_fields_850(u, v, w, q, temp, theta_e, omega_, p, psfc):
    """
    Fields on the 850-hPa surface, NaN where 850 hPa is below ground.

    Returns
    -------
    dict with
        u_850, v_850   grid-relative wind                              [m s-1]
        qflux_850      vertical moisture flux w*q                      [m s-1]
        omega_850      pressure vertical velocity                      [Pa s-1]
        temp_850       temperature                                     [K]
        theta_e_850    equivalent potential temperature                [K]
    """
    blocked = below_ground_mask(psfc, P850)
    fields = {"u_850": u, "v_850": v, "qflux_850": w * q,
              "omega_850": omega_, "temp_850": temp, "theta_e_850": theta_e}
    out = {}
    for name, f in fields.items():
        lev = to_pressure_level(f, p, P850)
        lev[blocked] = np.nan
        out[name] = lev
    return out


def low_level_shear(u, v, p, psfc):
    """
    Bulk wind shear between 900 and 700 hPa  [m s-1].

        LLS = |V(700 hPa) - V(900 hPa)|

    NaN where 900 hPa is below ground (the layer is not complete). The older
    scripts masked with the 850-hPa test; 900 hPa is the correct test for a
    layer that starts at 900 hPa.
    """
    du = to_pressure_level(u, p, P700) - to_pressure_level(u, p, P900)
    dv = to_pressure_level(v, p, P700) - to_pressure_level(v, p, P900)
    lls = np.hypot(du, dv)
    lls[below_ground_mask(psfc, P900)] = np.nan
    return lls


# =============================================================================
# Convection
# =============================================================================
def max_updraft(w, z):
    """
    Strongest upward velocity in each column and its height.

    Returns
    -------
    w_up_max : max(w) over the column, NaN if no level has w > 0   [m s-1]
    z_w_up_max : height (MSL) of that maximum                      [m]
    """
    k = np.argmax(w, axis=0)[np.newaxis]
    w_max = np.take_along_axis(w, k, axis=0)[0]
    z_max = np.take_along_axis(z, k, axis=0)[0]
    up = w_max > 0.0
    return np.where(up, w_max, np.nan), np.where(up, z_max, np.nan)


def cape_cin(p, temp, qv, z, hgt, psfc):
    """
    Most-unstable CAPE and CIN (wrf-python ``cape_2d``)  [J kg-1].

    The parcel is the one with the highest theta_e in the lowest 3000 m
    (wrf-python's MCAPE/MCIN definition).
    """
    out = _fill_to_nan(wrf.cape_2d(p / 100.0, temp, qv, z, hgt, psfc / 100.0,
                                   ter_follow=True, meta=False))
    return out[0], out[1]


def echo_tops(refl, z, thresholds=(30.0, 0.0), dz=250.0, z_top=20000.0):
    """
    Echo-top heights: highest altitude where reflectivity exceeds a threshold.

    Reflectivity is converted to linear units (mm6 m-3), interpolated to a
    regular height grid (``dz`` spacing up to ``z_top`` m MSL), converted
    back to dBZ, and the highest grid level where reflectivity is strictly
    GREATER than each threshold is taken (strict, so fields that are exactly
    0 dBZ, as WRF writes at the initial time, give no 0-dBZ echo). Interpolating
    in linear units avoids the bias of averaging logarithms.

    Returns
    -------
    dict {threshold: 2-D echo-top height [m MSL], NaN where never reached}
    """
    zlev = np.arange(dz, z_top + 1.0, dz)
    lin = to_height_levels(10.0 ** (refl / 10.0), z, zlev)
    with np.errstate(divide="ignore", invalid="ignore"):
        dbz = 10.0 * np.log10(lin)

    tops = {}
    for thr in thresholds:
        hit = dbz > thr                               # (nlev, ny, nx), NaN -> False
        # Index of the highest level that reaches the threshold.
        k_top = len(zlev) - 1 - np.argmax(hit[::-1], axis=0)
        tops[thr] = np.where(hit.any(axis=0), zlev[k_top], np.nan)
    return tops


# =============================================================================
# Dynamics
# =============================================================================
def potential_vorticity_mean(u, v, w, rho, theta_v, z, lat, dx, dy,
                             z_bottom=250.0, z_top=4000.0, n_levels=16):
    """
    Layer-mean Ertel potential vorticity between ``z_bottom`` and ``z_top``  [PVU].

        PV = (1/rho) * (zeta_vec + f k) . grad(theta_v)

    with the full 3-D vorticity
        zeta_x = dw/dy - dv/dz,  zeta_y = du/dz - dw/dx,  zeta_z = dv/dx - du/dy
    and f = 2 Omega sin(lat). 1 PVU = 1e-6 K m2 kg-1 s-1.

    The fields are first interpolated to ``n_levels`` evenly spaced heights
    (metres above MEAN SEA LEVEL, as in the original lib), so over terrain
    higher than ``z_bottom`` the lowest levels are NaN and the mean uses only
    the levels above ground. Horizontal derivatives use the projected grid
    spacing without map-factor correction (a <10% effect on these domains).
    """
    zlev = np.linspace(z_bottom, z_top, n_levels)
    U, V, W, R, TH = (to_height_levels(f, z, zlev)
                      for f in (u, v, w, rho, theta_v))
    dzl = zlev[1] - zlev[0]

    def ddx(a):
        return np.gradient(a, dx, axis=2, edge_order=2)

    def ddy(a):
        return np.gradient(a, dy, axis=1, edge_order=2)

    def ddz(a):
        return np.gradient(a, dzl, axis=0, edge_order=2)

    zeta_x = ddy(W) - ddz(V)
    zeta_y = ddz(U) - ddx(W)
    zeta_z = ddx(V) - ddy(U)
    f_cor = 2.0 * OMEGA_EARTH * np.sin(np.deg2rad(lat))

    pv = (zeta_x * ddx(TH) + zeta_y * ddy(TH) + (f_cor + zeta_z) * ddz(TH)) / R
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns
        return np.nanmean(pv, axis=0) * 1e6
