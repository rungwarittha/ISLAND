"""
Readers that turn the different WRF output styles into one standard state.

Every ingredient in ``ingredients.py`` takes plain NumPy arrays from a
``WRFState``. This module is the ONLY place that knows how a particular
dataset is laid out on disk, so adding a new style means adding one reader
here and nothing else.

Supported styles
----------------
``wrfout``
    Standard ``wrfout_<domain>_<YYYY-MM-DD_HH:MM:SS>`` files. One file holds
    every variable, including the base state (PB, PHB) and map factors.
    One or more output times per file. Examples:
      * PSU EnKF members  /bell-scratch2/precip/DATA/model/PSU_enkf/2022/<mmddhh>/<ens>/
      * June 2017 Mei-yu  /home/krasmussen/scratch/DATA/PRECIP/June2017_meiyu/<run>/

``compact``
    Yunji's compact output: one file PER VARIABLE PER TIME, named
    ``<VAR>_<domain>_<YYYY-MM-DD_HH:MM:SS>``, with an extra leading
    ``member`` dimension holding every ensemble member. Example:
      * /bell-scratch2/rpanasawatwong/glade/<mmddhh>/fcst/

    IMPORTANT: these files store WRF's *perturbation* fields exactly as WRF
    writes them:
      * T  = perturbation potential temperature (theta - 300 K), NOT temperature
      * P  = perturbation pressure, NOT full pressure
      * PH = perturbation geopotential, NOT height
    The base state (PB, PHB) and the map factors are not in the compact
    files, so they are read from a ``base_file``: any full wrfout file of the
    same domain and vertical grid (the base state does not change in time).
    ``read_compact`` checks that the shapes match and that the rebuilt
    lowest-level pressure is consistent with PSFC.

Conventions of ``WRFState``
---------------------------
All arrays are float64 NumPy arrays for ONE time and ONE member:
  * 3-D fields are (bottom_top, south_north, west_east) on mass points
    (already destaggered), with index 0 the lowest model level.
  * 2-D fields are (south_north, west_east).
"""

import glob
import os
import re
from dataclasses import dataclass
from typing import Iterator, Optional

import numpy as np
import xarray as xr

from .constants import G, T0_WRF


# ---------------------------------------------------------------------------
# Standard state
# ---------------------------------------------------------------------------
@dataclass
class WRFState:
    """Full (base + perturbation) WRF fields for one time and one member."""

    # --- 3-D, mass points --------------------------------------------------
    p: np.ndarray            # full pressure                          [Pa]
    z: np.ndarray            # geopotential height above sea level    [m]
    theta: np.ndarray        # full potential temperature             [K]
    qv: np.ndarray           # water-vapour mixing ratio              [kg kg-1]
    u: np.ndarray            # grid-relative x wind                   [m s-1]
    v: np.ndarray            # grid-relative y wind                   [m s-1]
    w: np.ndarray            # vertical wind                          [m s-1]
    qc: Optional[np.ndarray]    # cloud-water mixing ratio (optional) [kg kg-1]
    qr: Optional[np.ndarray]    # rain-water mixing ratio (optional)  [kg kg-1]
    refl: Optional[np.ndarray]  # simulated reflectivity (optional)   [dBZ]

    # --- 2-D ---------------------------------------------------------------
    psfc: np.ndarray         # surface pressure                       [Pa]
    hgt: np.ndarray          # terrain height                         [m]
    lat: np.ndarray          # latitude                               [deg N]
    lon: np.ndarray          # longitude                              [deg E]
    mapfac_mx: np.ndarray    # map-scale factor, x direction          [-]
    mapfac_my: np.ndarray    # map-scale factor, y direction          [-]
    sst: Optional[np.ndarray]   # sea-surface temperature (optional)  [K]

    # --- metadata ----------------------------------------------------------
    dx: float                # grid spacing in x (projected)          [m]
    dy: float                # grid spacing in y (projected)          [m]
    time: np.datetime64      # valid time
    source: str              # file(s) the state was read from
    member: Optional[int] = None  # 1-based ensemble member, if any


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _destagger(a, axis):
    """Average a staggered array to mass points along ``axis``."""
    a = np.moveaxis(a, axis, 0)
    return np.moveaxis(0.5 * (a[:-1] + a[1:]), 0, axis)


def _f64(da):
    """DataArray (or None) -> float64 NumPy array (or None)."""
    return None if da is None else np.asarray(da.values, dtype=np.float64)


def _time_from_name(path):
    """Parse 'YYYY-MM-DD_HH:MM:SS' at the end of a WRF file name."""
    m = re.search(r"(\d{4}-\d{2}-\d{2})_(\d{2}:\d{2}:\d{2})$",
                  os.path.basename(path))
    if m is None:
        raise ValueError(f"Cannot parse a valid time from file name: {path}")
    return np.datetime64(f"{m.group(1)}T{m.group(2)}")


def _optional(ds, name):
    """Return ds[name] if present, else None (missing optional variable)."""
    return ds[name] if name in ds.variables else None


# ---------------------------------------------------------------------------
# Style 1: standard wrfout files
# ---------------------------------------------------------------------------
def read_wrfout(path) -> Iterator[WRFState]:
    """
    Yield one ``WRFState`` per output time in a standard wrfout file.

    Parameters
    ----------
    path : str
        Path to a ``wrfout_*`` file.
    """
    with xr.open_dataset(path, decode_times=False) as ds:
        dx, dy = float(ds.attrs["DX"]), float(ds.attrs["DY"])
        times = [np.datetime64(t.decode().replace("_", "T"))
                 for t in ds["Times"].values]

        for it, valid_time in enumerate(times):
            s = ds.isel(Time=it)
            # Full fields = perturbation + base state.
            p = _f64(s["P"]) + _f64(s["PB"])
            geopot = _destagger(_f64(s["PH"]) + _f64(s["PHB"]), axis=0)

            yield WRFState(
                p=p,
                z=geopot / G,
                theta=_f64(s["T"]) + T0_WRF,
                qv=_f64(s["QVAPOR"]),
                u=_destagger(_f64(s["U"]), axis=2),
                v=_destagger(_f64(s["V"]), axis=1),
                w=_destagger(_f64(s["W"]), axis=0),
                qc=_f64(_optional(s, "QCLOUD")),
                qr=_f64(_optional(s, "QRAIN")),
                refl=_f64(_optional(s, "REFL_10CM")),
                psfc=_f64(s["PSFC"]),
                hgt=_f64(s["HGT"]),
                lat=_f64(s["XLAT"]),
                lon=_f64(s["XLONG"]),
                mapfac_mx=_f64(s["MAPFAC_MX"]),
                mapfac_my=_f64(s["MAPFAC_MY"]),
                sst=_f64(_optional(s, "SST")),
                dx=dx, dy=dy, time=valid_time, source=path,
            )


# ---------------------------------------------------------------------------
# Style 2: compact one-variable-per-file output with a member dimension
# ---------------------------------------------------------------------------
# Variables needed from the compact files (optional ones may be absent).
COMPACT_REQUIRED = ["P", "PH", "T", "QVAPOR", "U", "V", "W", "PSFC"]
COMPACT_OPTIONAL = ["QCLOUD", "QRAIN", "REFL_10CM", "SST"]


def compact_file_groups(folder, domain):
    """
    Group compact files by valid time.

    Parameters
    ----------
    folder : str
        Folder holding files such as ``P_d02_2022-05-28_12:00:00``.
    domain : str
        WRF domain tag, e.g. ``'d02'``.

    Returns
    -------
    list of dict
        One ``{VAR: path}`` dict per valid time, sorted by time. Times that
        lack a required variable raise an error; missing optional variables
        are simply left out.
    """
    by_time = {}
    for var in COMPACT_REQUIRED + COMPACT_OPTIONAL:
        for path in glob.glob(os.path.join(folder, f"{var}_{domain}_*")):
            by_time.setdefault(_time_from_name(path), {})[var] = path

    groups = []
    for t in sorted(by_time):
        missing = [v for v in COMPACT_REQUIRED if v not in by_time[t]]
        if missing:
            raise FileNotFoundError(f"{folder}: time {t} is missing {missing}")
        groups.append(by_time[t])
    return groups


def read_compact(files, base_file, members=None) -> Iterator[WRFState]:
    """
    Yield one ``WRFState`` per ensemble member for one valid time.

    Parameters
    ----------
    files : dict
        ``{VAR: path}`` for one valid time (see ``compact_file_groups``).
    base_file : str
        A full wrfout file of the same domain and vertical grid. Supplies
        PB, PHB, HGT, XLAT, XLONG and the map factors.
    members : iterable of int, optional
        0-based member indices to read. Default: all members.
    """
    valid_time = _time_from_name(files["P"])

    # --- time-invariant fields from the base file --------------------------
    with xr.open_dataset(base_file, decode_times=False) as b:
        b = b.isel(Time=0)
        pb, phb = _f64(b["PB"]), _f64(b["PHB"])
        static = {k: _f64(b[v]) for k, v in [
            ("hgt", "HGT"), ("lat", "XLAT"), ("lon", "XLONG"),
            ("mapfac_mx", "MAPFAC_MX"), ("mapfac_my", "MAPFAC_MY")]}

    # --- open every variable file lazily -----------------------------------
    opened = {v: xr.open_dataset(p, decode_times=False) for v, p in files.items()}
    try:
        dx = float(opened["P"].attrs["DX"])
        dy = float(opened["P"].attrs["DY"])
        n_members = opened["P"].sizes["member"]

        # The base state must be on exactly the same grid.
        p_shape = opened["P"]["P"].shape[-3:]
        if pb.shape != p_shape:
            raise ValueError(f"base_file grid {pb.shape} does not match "
                             f"compact grid {p_shape}: {base_file}")

        def field(var, m):
            """One member, first (only) time of a compact variable."""
            if var not in opened:
                return None
            return _f64(opened[var][var].isel(member=m, Time=0))

        for m in (range(n_members) if members is None else members):
            p = field("P", m) + pb
            psfc = field("PSFC", m)

            # Sanity check: the lowest model level sits a few tens of metres
            # above the ground, so its pressure should be a little below PSFC.
            # A large offset means P was not a perturbation or the base file
            # belongs to a different configuration.
            offset = np.nanmean(psfc - p[0])
            if not 0.0 < offset < 1000.0:
                raise ValueError(
                    f"PSFC - p(lowest level) = {offset:.0f} Pa for member "
                    f"{m + 1}; expected 0-1000 Pa. Check base_file.")

            yield WRFState(
                p=p,
                z=_destagger(field("PH", m) + phb, axis=0) / G,
                theta=field("T", m) + T0_WRF,
                qv=field("QVAPOR", m),
                u=_destagger(field("U", m), axis=2),
                v=_destagger(field("V", m), axis=1),
                w=_destagger(field("W", m), axis=0),
                qc=field("QCLOUD", m),
                qr=field("QRAIN", m),
                refl=field("REFL_10CM", m),
                psfc=psfc,
                sst=field("SST", m),
                dx=dx, dy=dy, time=valid_time,
                source=files["P"], member=m + 1,
                **static,
            )
    finally:
        for ds in opened.values():
            ds.close()
