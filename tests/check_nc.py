"""Check a VortexLab NetCDF file with the reference netCDF library: it opens, the time axis
is increasing, there are the expected number of frames, and every field is finite.
usage: python tests/check_nc.py FILE.nc [EXPECTED_FRAMES]     (exit code 1 on failure)"""
import sys

import netCDF4
import numpy as np

path = sys.argv[1]
want = int(sys.argv[2]) if len(sys.argv) > 2 else None
problems = []

with netCDF4.Dataset(path) as ds:
    print("format:", ds.data_model, " dims:", {k: len(v) for k, v in ds.dimensions.items()})
    t = ds["time"][:]
    if len(t) > 1 and not np.all(np.diff(t) > 0):
        problems.append("time is not increasing")
    if want is not None and len(t) != want:
        problems.append(f"{len(t)} frames, expected {want}")
    for name, var in ds.variables.items():
        if var.ndim != 4:
            continue
        a = np.ma.filled(var[:], np.nan)
        ok = bool(np.isfinite(a).all())
        print(f"  {name:8s} {str(var.shape):20s} min {np.nanmin(a):11.4g}  max {np.nanmax(a):11.4g}  [{var.units}]")
        if not ok:
            problems.append(f"{name} has NaN or Inf values")

for p in problems:
    print("FAIL:", p)
print("OK" if not problems else "FAILED")
sys.exit(1 if problems else 0)
