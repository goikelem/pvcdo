#!/usr/bin/env python3
"""Run the same operations with pvcdo and CDO on your own file and report differences.

    python tools/compare_with_cdo.py rain.nc
    python tools/compare_with_cdo.py rain.nc --box 33,48,3,15 --ops timmean monsum fldmean

Needs cdo on the PATH, netCDF4 and numpy. The input is not modified; results go to a
temporary folder. Values, missing cells and dates are compared.
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

OPERATORS = ["timmean", "timsum", "timstd", "monsum", "monmean", "yearsum", "ymonmean", "fldmean", "zonmean"]
PVCDO = [sys.executable, str(Path(__file__).resolve().parent.parent / "pvcdo_cli.py")]


def read(path):
    """({variable: values with NaN for missing}, dates) of the data variables."""
    out, stamps = {}, None
    with netCDF4.Dataset(path) as nc:
        bounds = {getattr(v, "bounds", None) for v in nc.variables.values()}
        for name, v in nc.variables.items():
            if name == "time" and v.size:
                when = netCDF4.num2date(v[:], v.units, getattr(v, "calendar", "standard"))
                stamps = [str(t)[:10] for t in np.atleast_1d(when)]
            if name in nc.dimensions or name in bounds or v.ndim == 0 or v.dtype.kind not in "iuf":
                continue
            out[name] = np.squeeze(np.ma.filled(np.ma.masked_invalid(np.ma.asarray(v[:], "float64")), np.nan))
    return out, stamps


def differences(reference, ours, tolerance):
    (a, ta), (b, tb) = read(reference), read(ours)
    notes = []
    for name in a:
        if name not in b:
            notes.append(f"{name}: not in the pvcdo output")
        elif a[name].shape != b[name].shape:
            notes.append(f"{name}: shape {a[name].shape} (CDO) and {b[name].shape} (pvcdo)")
        else:
            mask = int((np.isnan(a[name]) != np.isnan(b[name])).sum())
            both = np.isfinite(a[name]) & np.isfinite(b[name])
            if mask:
                notes.append(f"{name}: {mask} cells missing in one output only")
            if both.any():
                rel = np.abs(a[name][both] - b[name][both]) / np.maximum(np.abs(a[name][both]), 1)
                if rel.max() > tolerance:
                    notes.append(f"{name}: {int((rel > tolerance).sum())} values differ, largest {rel.max():.2g} (relative)")
    if not a:
        notes.append("no data variables to compare")
    if ta != tb:
        notes.append(f"dates differ: CDO {ta and ta[:3]}, pvcdo {tb and tb[:3]}")
    return notes


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input")
    parser.add_argument("--ops", nargs="+", default=OPERATORS, help="operators, e.g. timmean selmon,7")
    parser.add_argument("--box", help="lon1,lon2,lat1,lat2: cut out this area first (quicker, less memory)")
    parser.add_argument("--tolerance", type=float, default=5e-5, help="relative (default 5e-5)")
    args = parser.parse_args()
    if not shutil.which("cdo"):
        sys.exit("cdo is not installed (sudo apt install cdo, or conda install -c conda-forge cdo)")
    if not Path(args.input).is_file():
        sys.exit(f"no such file: {args.input}")
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        source = args.input
        if args.box:
            source = str(Path(tmp) / "box.nc")
            subprocess.run(["cdo", "-s", "-f", "nc4", f"sellonlatbox,{args.box}", args.input, source], check=True)
        for op in args.ops:
            reference, ours = str(Path(tmp) / "cdo.nc"), str(Path(tmp) / "pvcdo.nc")
            runs = (("CDO", ["cdo", "-s", "-O", "-f", "nc4", "-b", "F64", "--timestat_date", "last", op, source, reference]),
                    ("pvcdo", [*PVCDO, "-O", op, source, ours]))
            for tool, command in runs:
                done = subprocess.run(command, capture_output=True, text=True, stdin=subprocess.DEVNULL)
                if done.returncode:
                    reason = (done.stderr.strip().splitlines() or [f"exit code {done.returncode}"])[-1]
                    print(f"FAILED  {op}: {tool}: {reason[:200]}")
                    failed += 1
                    break
            else:
                notes = differences(reference, ours, args.tolerance)
                failed += bool(notes)
                print(f"{'DIFFERS' if notes else 'agrees '} {op}" + "".join(f"\n          {n}" for n in notes))
    print(f"\n{len(args.ops) - failed} of {len(args.ops)} operations agree")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
