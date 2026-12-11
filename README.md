# ISLAND

### Ingredients-based Storm aLgorithm Applied to the eNsemble Data (ISLAND)

ISLAND uses WRF ensemble forecasts to study how the storm environment relates
to storm type and rainfall. This repository holds the ISLAND library, which
turns WRF output into maps of storm "ingredients", such as moisture flux, CAPE,
wind shear and vertical motion.

The scripts for the other steps (storm modes, rain rates, ensemble summaries
and plots) are in the [Cheyenne](https://github.com/rungwarittha/Cheyenne)
repository.

## Quick start

**WRF files in, storm ingredients out.** Each `wrfout` file gives one NetCDF
file per output time, holding 2-D maps of moisture flux, TPW, CAPE/CIN, 850-hPa
fields, shear, echo tops, PV and more.

### Run

```bash
git clone git@github.com:rungwarittha/ISLAND.git   # first time only
cd ISLAND
PY=/home/rpanasawatwong/.conda/envs/myenv/bin/python   # needs wrf-python

IN=/bell-scratch2/precip/DATA/model/PSU_enkf/2022/062900/001   # run / member
OUT=/bell-scratch2/rpanasawatwong/proj3/island_test/062900/001   # change to your folder

$PY island.py wrfout $OUT $IN/wrfout_d02_2022-06-29_13:00:00   # one time
$PY island.py wrfout $OUT $IN/wrfout_d02_*                     # all times
```

`$OUT` is created if needed. Allow about 20 s per file (3-km `d02` grid).

### Output

`$OUT/storm_chars_d02_<YYYY-MM-DD_HH:MM:SS>.nc`

To see the variables, units and descriptions: `ncdump -h <file>`

### Good to know

- **Existing files are skipped.** To redo them, put `--overwrite` before
  `wrfout`: `$PY island.py --overwrite wrfout $OUT ...`
- **PSU runs start 12 h after the folder name.** `062900` begins at 06-29 12:00 UTC.
- **Echo tops are all NaN at the first time.** WRF has no reflectivity yet.
- **850-hPa fields and shear are NaN over high terrain.** The level is below ground.

This section is also available on its own in [QUICKSTART.md](QUICKSTART.md).
For Yunji's one-file-per-variable output (`compact` mode), see [Usage](#usage).

## Overview

Computes storm-environment "ingredients" (moisture flux, CAPE, 850-hPa
fields, shear, echo tops, PV, …) from WRF output. This is a clean rewrite of
`lib_ingredients_lib_maui.py` + `lib_ingredients_maui.py` +
`lib_ingredients_yunji-maui.py`. It handles more than one WRF output layout
through a single set of physics functions.

```
ISLAND/
├── README.md
├── QUICKSTART.md               how to run it, short version
├── island.py                   command-line driver
└── island/                     the Python package (import island)
    ├── constants.py            physical constants (one value each)
    ├── readers.py              WRF output style  ->  standard WRFState
    ├── ingredients.py          the physics, on plain NumPy arrays
    └── pipeline.py             compute everything, label it, save NetCDF
```

## Design

```
 wrfout file ──┐                                       ┌──> ingredients.py (physics)
               ├── readers.py ──> WRFState ──> pipeline ┤
 compact files ┘   (only place     (full fields,        └──> NetCDF with units
                    that knows      destaggered,             and descriptions
                    file layout)    one time, one member)
```

* **Readers** are the only code that knows how a dataset is laid out on
  disk. Each one returns a `WRFState` with *full* fields (base +
  perturbation), destaggered to mass points, as float64 NumPy arrays for one
  time and one member. To support a new output style, write one more reader.
* **Ingredients** are plain functions of NumPy arrays, with the equation and
  its physical meaning in each docstring.
* **Pipeline** calls them in order and writes one NetCDF per time (per
  member), with `long_name`, `units` and `description` on every variable.

## Supported WRF output styles

| style | layout | examples |
|---|---|---|
| `wrfout` | standard `wrfout_<dom>_<time>`; all variables, base state and map factors in one file; any number of times | PSU EnKF (`/bell-scratch2/precip/DATA/model/PSU_enkf/2022/<mmddhh>/<ens>/`), June 2017 Mei-yu 1 km (`/home/krasmussen/scratch/DATA/PRECIP/June2017_meiyu/<run>/`) |
| `compact` | Yunji's output: one file per variable per time, `<VAR>_<dom>_<time>`, with a leading `member` dimension | `/bell-scratch2/rpanasawatwong/glade/<mmddhh>/fcst/` |

**Compact files hold perturbation fields.** `T` is θ − 300 K, `P` is the
perturbation pressure and `PH` is the perturbation geopotential, exactly as
WRF writes them. These files don't include the base state (`PB`, `PHB`) or
the map factors, so the `compact` reader takes them from `--base-file`: any
full wrfout of the same domain (the base state doesn't change in time). It
checks that the grids match and that the rebuilt lowest-level pressure sits
0–1000 Pa below `PSFC`. If it doesn't, the reader stops with an error.

## Usage

Use the conda environment that has wrf-python, and run from this folder:

```bash
PY=~/.conda/envs/myenv/bin/python
```

```bash
cd ~/ISLAND
```

Standard wrfout (one PSU member):

```bash
$PY island.py wrfout /bell-scratch2/rpanasawatwong/proj3/052600/001 /bell-scratch2/precip/DATA/model/PSU_enkf/2022/052600/001/wrfout_d02_*
```

Compact files (all members, or pick some with `--members 1 2 3`):

```bash
$PY island.py compact /bell-scratch2/rpanasawatwong/proj3/ing/052800 /bell-scratch2/rpanasawatwong/glade/052800/fcst --domain d02 --base-file /bell-scratch2/precip/DATA/model/PSU_enkf/2022/052600/001/wrfout_d02_2022-05-26_12:00:00
```

Options: `--overwrite` recomputes existing files (by default they're skipped,
so an interrupted job can just be resubmitted); `--condensate-loading`
includes cloud and rain water in θv (affects `PV_mean` only).

From Python:

```python
import sys; sys.path.insert(0, "/home/rpanasawatwong/ISLAND")
import island as si

for state in si.read_wrfout(path):
    ds = si.compute_ingredients(state)
    si.save(ds, "out.nc")
```

Speed: about 7 s per time on the 354×354 3 km grid, and about 22 s on the
600×600 1 km grid.

## Output variables

All variables are 2-D on `(Time, south_north, west_east)`, with `XLAT`/`XLONG`
coordinates. The names follow the earlier Maui output so existing plotting
code still works. All `*_850` fields are NaN where 850 hPa is below ground
(surface pressure < 850 hPa).

| name | units | definition |
|---|---|---|
| `VIMF` | kg m⁻¹ s⁻¹ | √(Qu² + Qv²) |
| `Qu`, `Qv` | kg m⁻¹ s⁻¹ | (1/g)∫q·u dp, (1/g)∫q·v dp, grid-relative, surface → model top |
| `VIMD` | kg m⁻² s⁻¹ | mx·my·[∂(Qu/my)/∂x + ∂(Qv/mx)/∂y]; > 0 diverging (column drying) |
| `wq` | kg m⁻¹ s⁻¹ | (1/g)∫q·w dp; index of moist ascent |
| `TPW` | kg m⁻² | (1/g)∫q dp |
| `w_up_max`, `z_w_up_max` | m s⁻¹, m | strongest updraft in the column and its height (MSL); NaN if no ascent |
| `CAPE`, `CIN` | J kg⁻¹ | most-unstable parcel, wrf-python `cape_2d` |
| `u_850`, `v_850` | m s⁻¹ | grid-relative wind on 850 hPa |
| `qflux_850` | m s⁻¹ | w·q on 850 hPa (q in kg kg⁻¹, so the units are those of w) |
| `omega_850` | Pa s⁻¹ | pressure vertical velocity on 850 hPa; < 0 rising |
| `temp_850` | K | temperature on 850 hPa |
| `theta_e_850` | K | equivalent potential temperature on 850 hPa |
| `lls` | m s⁻¹ | \|V₇₀₀ − V₉₀₀\|; NaN where 900 hPa is below ground |
| `echo_top_30dbz`, `echo_top_0dbz` | m | highest 250-m level (MSL) with reflectivity > threshold |
| `PV_mean` | PVU | Ertel PV averaged over 16 levels from 0.25–4 km MSL |
| `SST` | K | copied from WRF |

All column integrals use the trapezoidal rule between model levels with
|Δp|. The result doesn't depend on the vertical ordering, so there's no
sign correction to get wrong.

## Validation

Tested on the files below, comparing against the earlier code:

| comparison | result |
|---|---|
| Mei-yu 1 km CTRL, 2017-06-02 06:00, vs `vimf_compute.py` output (June 20 run) | VIMF, Qu, Qv, VIMD, wq, w_up_max, z_w_up_max, u_850 identical to float32 rounding (r = 1.0000) |
| PSU EnKF d02 member 001, 2022-05-27 00:00, vs `lib_ingredients_maui.py` run on the same file | every ingredient r ≥ 0.998; VIMF, VIMD, wq, 850-hPa fields and lls identical to rounding; echo tops differ by one 250-m level at a few grid points |

Intentional differences from the old code:

* **TPW** is about 5 % lower. The old function used the lower-level q for
  each layer instead of the layer average, which biases it high; the new one
  uses the same trapezoidal rule as VIMF.
* **CAPE/CIN** differ by about 1 % on average, from consistent constants
  (Rd = 287.04, cp = 1004.5 everywhere).
* **PV_mean** differs by about 1 %, because density now uses virtual
  temperature (p / Rd·Tv) instead of dry temperature.
* **`lls` mask**: NaN where 900 hPa (the bottom of the layer) is below
  ground. The old code used the 850-hPa test; on the tested file both masks
  removed the same points.
* **Grid spacing and map factors** always come from the files. The old Maui
  driver hard-coded `dx = 3.0` km, and the Yunji driver didn't pass map
  factors (they're 1.06–1.10 on the Mei-yu domain).
* **Compact files**: the old Yunji driver used the perturbation `T`, `P` and
  `PH` as if they were full temperature, pressure and height. Its saved
  output (e.g. `/bell-scratch2/rpanasawatwong/proj3/ing/052800/`) has domain-mean VIMF ≈ 0
  and 850-hPa fields almost all NaN, so it should be recomputed with this
  package.

## Known limitations

* PV horizontal derivatives use the projected grid spacing without a
  map-factor correction (map factors are up to about 1.10 on these domains, so the error is up to about 10 %).
* `PV_mean` and the echo tops use heights above **mean sea level**, as in the
  original code. Over terrain higher than 250 m the lowest PV levels are
  underground and are skipped.
* CAPE/CIN are NaN where wrf-python finds no valid parcel (for example, no
  LFC gives no CIN).
* The 850-hPa wind is grid-relative. To get earth-relative winds, rotate them
  with `COSALPHA`/`SINALPHA` (the rotation is small on Mercator grids).
