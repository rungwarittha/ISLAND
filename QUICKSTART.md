# island: quick start

**WRF files in, storm ingredients out.** Each `wrfout` file gives one NetCDF
file per output time, holding 2-D maps of moisture flux, TPW, CAPE/CIN, 850-hPa
fields, shear, echo tops, PV and more.

## Run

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

## Output

`$OUT/storm_chars_d02_<YYYY-MM-DD_HH:MM:SS>.nc`

To see the variables, units and descriptions: `ncdump -h <file>`

## Good to know

- **Existing files are skipped.** To redo them, put `--overwrite` before
  `wrfout`: `$PY island.py --overwrite wrfout $OUT ...`
- **PSU runs start 12 h after the folder name.** `062900` begins at 06-29 12:00 UTC.
- **Echo tops are all NaN at the first time.** WRF has no reflectivity yet.
- **850-hPa fields and shear are NaN over high terrain.** The level is below ground.

For Yunji's one-file-per-variable output (`compact` mode), formulas and
limitations, see [README.md](README.md).
