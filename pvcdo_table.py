"""'outputtab': print field values as a text table, one row per time step, variable, level and grid cell.

    pvcdo -outputtab,date,value -remapnn,lon=38.5_lat=13.5 in.nc > point.txt
    pvcdo -outputtab,date,time,name,value -selname,t2m in.nc

Keys: date time timestep year month day hour minute second  level  lon lat  x y (cell indices, 1-based)
      name  value.
The first line starts with '#' and names the columns, so  pandas.read_csv(sep=r"\\s+", comment="#")
and awk skip it. Missing values are written as nan.
"""
from __future__ import annotations

import numpy as np

import pvcdo_ops as ops
from pvcdo_io import ToolError, find_time

KEYS = ("date", "time", "timestep", "year", "month", "day", "hour", "minute", "second",
        "level", "lon", "lat", "x", "y", "name", "value")
WIDTH = {"date": 10, "time": 8, "timestep": 8, "year": 5, "month": 5, "day": 4, "hour": 5, "minute": 7,
         "second": 7, "level": 10, "lon": 11, "lat": 11, "x": 6, "y": 6, "name": 12, "value": 13}


def _text(key, array, kind):
    """Column cells as strings."""
    if key == "value":
        digits = 7 if kind == 4 else 15
        return [("nan" if not np.isfinite(x) else "%.*g" % (digits, x)) for x in array]
    if key in ("lon", "lat", "level"):
        return [("nan" if not np.isfinite(x) else "%.7g" % x) for x in array]
    return [str(x) for x in array]


def table(data, keys) -> str:
    unknown = [k for k in keys if k not in KEYS]
    if unknown:
        raise ToolError(f"outputtab: unknown key '{unknown[0]}' (use {', '.join(KEYS)})")
    fields = ops.field_names(data)
    if not fields:
        raise ToolError("outputtab: no data variables")
    time_name = find_time(data)
    if time_name:
        tdim, stamps = ops.dates(data)
    else:
        tdim, stamps = None, [(0, 0, 0, 0, 0, 0)]
    try:
        ydim, xdim = ops.horizontal_dims(data)
    except ToolError:
        ydim = xdim = None
    try:
        zdim = ops.level_dim(data)
    except ToolError:
        zdim = None
    lon_name, lat_name = ops.lonlat(data)

    def grid_coordinate(name, vdim, other, ny, nx):
        """lon or lat of every cell of a (y, x) field, flattened."""
        if not name:
            return np.full(ny * nx, np.nan)
        v = np.asarray(data.vars[name].data, dtype="float64")
        v = v[0] if v.ndim == 3 else v
        if v.ndim == 1:
            return np.tile(v, ny) if vdim == xdim else np.repeat(v, nx)
        return v.reshape(-1)

    rows = {k: [] for k in keys}
    for t, stamp in enumerate(stamps):
        for name in fields:
            v = data.vars[name]
            extra = [d for d in v.dims if d not in (tdim, zdim, ydim, xdim)]
            if any(data.sizes[d] != 1 for d in extra):
                raise ToolError(f"outputtab: '{name}' has the dimension '{extra[0]}'; select one value first "
                                f"(for example with seltimestep or sellevidx)")
            a = np.asarray(v.data, dtype="float64")
            dims = list(v.dims)
            if tdim in dims:
                a = np.take(a, t, axis=dims.index(tdim))
                dims.remove(tdim)
            elif t:
                continue                                        # constant field: listed once
            for d in extra:                                     # length-1 dimensions
                a = np.take(a, 0, axis=dims.index(d))
                dims.remove(d)
            nz = data.sizes[zdim] if zdim in dims else 1
            for k in range(nz):
                plane = np.take(a, k, axis=dims.index(zdim)) if zdim in dims else a
                pdims = [d for d in dims if d != zdim]
                ny = data.sizes[ydim] if ydim in pdims else 1
                nx = data.sizes[xdim] if xdim in pdims else 1
                if pdims == [xdim, ydim]:
                    plane = plane.T                              # stored as (x, y)
                n = plane.size
                flat = plane.reshape(-1)
                level = (data.vars[zdim].data[k] if zdim in data.vars and zdim in dims else 0)
                for key in keys:
                    if key == "value":
                        rows[key] += _text(key, flat, v.ondisk.itemsize if v.ondisk.kind == "f" else 8)
                    elif key == "name":
                        rows[key] += [name] * n
                    elif key == "date":
                        rows[key] += ["%04d-%02d-%02d" % stamp[:3]] * n
                    elif key == "time":
                        rows[key] += ["%02d:%02d:%02d" % stamp[3:]] * n
                    elif key == "timestep":
                        rows[key] += [str(t + 1)] * n
                    elif key in ("year", "month", "day", "hour", "minute", "second"):
                        rows[key] += [str(stamp[("year", "month", "day", "hour", "minute", "second").index(key)])] * n
                    elif key == "level":
                        rows[key] += _text("level", np.full(n, float(level)), 8)
                    elif key in ("lon", "lat"):
                        name_ = lon_name if key == "lon" else lat_name
                        vdim = xdim if key == "lon" else ydim
                        rows[key] += _text(key, grid_coordinate(name_, vdim, None, ny, nx), 8)
                    elif key == "x":
                        rows[key] += [str(i % nx + 1) for i in range(n)]
                    elif key == "y":
                        rows[key] += [str(i // nx + 1) for i in range(n)]
    n = len(rows[keys[0]])
    header = "# " + " ".join(f"{k:>{WIDTH[k]}}" for k in keys)
    body = ("  " + " ".join(f"{rows[k][i]:>{WIDTH[k]}}" for k in keys) for i in range(n))
    return "\n".join([header, *body])
