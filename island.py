#!/usr/bin/env python
"""
Command-line driver: compute storm ingredients for a set of WRF outputs.

Standard wrfout files (one output file per input file and time)
---------------------------------------------------------------
    python island.py wrfout OUTDIR FILE [FILE ...]

    # e.g. one PSU EnKF member
    python island.py wrfout /bell-scratch2/rpanasawatwong/proj3/052500/001 \\
        /bell-scratch2/precip/DATA/model/PSU_enkf/2022/052500/001/wrfout_d02_*

Compact one-variable-per-file output with all members in each file
-------------------------------------------------------------------
    python island.py compact OUTDIR FOLDER --domain d02 \\
        --base-file BASE_WRFOUT [--members 1 2 3]

    # e.g. Yunji's forecasts initialised 05-28 00 UTC, all members
    python island.py compact /bell-scratch2/rpanasawatwong/proj3/ing/052800 \\
        /bell-scratch2/rpanasawatwong/glade/052800/fcst --domain d02 \\
        --base-file /bell-scratch2/precip/DATA/model/PSU_enkf/2022/052600/001/wrfout_d02_2022-05-26_12:00:00

Output names
------------
    wrfout : OUTDIR/storm_chars_<domain>_<YYYY-MM-DD_HH:MM:SS>.nc
    compact: OUTDIR/<member, 3 digits>/storm_chars_<domain>_<YYYY-MM-DD_HH:MM:SS>.nc

Existing output files are skipped unless --overwrite is given, so a job
that was cut off can simply be resubmitted.
"""

import argparse
import os
import sys
import time

import numpy as np

# Allow running from any directory without installing the package.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import island as si  # noqa: E402


def _stamp(t):
    """numpy datetime64 -> 'YYYY-MM-DD_HH:MM:SS' (WRF file-name style)."""
    return str(np.datetime64(t, "s")).replace("T", "_")


def _process(state, out_path, args):
    """Compute and save one state, unless the output already exists."""
    if os.path.exists(out_path) and not args.overwrite:
        print(f"  skip (exists) {out_path}", flush=True)
        return
    t0 = time.time()
    ds = si.compute_ingredients(state, condensate_loading=args.condensate_loading)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    si.save(ds, out_path)
    print(f"  wrote {out_path}  ({time.time() - t0:.1f} s)", flush=True)


def run_wrfout(args):
    for path in sorted(args.files):
        domain = os.path.basename(path).split("_")[1]          # wrfout_<dom>_...
        print(path, flush=True)
        for state in si.read_wrfout(path):
            name = f"storm_chars_{domain}_{_stamp(state.time)}.nc"
            _process(state, os.path.join(args.outdir, name), args)


def run_compact(args):
    members = None if args.members is None else [m - 1 for m in args.members]
    for files in si.compact_file_groups(args.folder, args.domain):
        print(files["P"], flush=True)
        for state in si.read_compact(files, args.base_file, members):
            name = f"storm_chars_{args.domain}_{_stamp(state.time)}.nc"
            out = os.path.join(args.outdir, f"{state.member:03d}", name)
            _process(state, out, args)


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--overwrite", action="store_true",
                   help="recompute files that already exist")
    p.add_argument("--condensate-loading", action="store_true",
                   help="include cloud + rain water in theta_v (affects PV_mean)")
    sub = p.add_subparsers(dest="style", required=True)

    pw = sub.add_parser("wrfout", help="standard wrfout files")
    pw.add_argument("outdir")
    pw.add_argument("files", nargs="+")
    pw.set_defaults(func=run_wrfout)

    pc = sub.add_parser("compact", help="one-variable-per-file output with members")
    pc.add_argument("outdir")
    pc.add_argument("folder", help="folder with <VAR>_<domain>_<time> files")
    pc.add_argument("--domain", required=True, help="e.g. d02")
    pc.add_argument("--base-file", required=True,
                    help="full wrfout of the same domain (PB, PHB, map factors, terrain)")
    pc.add_argument("--members", type=int, nargs="+",
                    help="1-based members to process (default: all)")
    pc.set_defaults(func=run_compact)

    args = p.parse_args(argv)
    t0 = time.time()
    args.func(args)
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
