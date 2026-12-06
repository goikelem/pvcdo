"""CDO-style 'sinfo' and 'info' listings.

The layout follows CDO's own output so that scripts and habits carry over:

    pvcdo sinfo in.nc      structure: variables, grids, levels, time steps
    pvcdo sinfon in.nc     the same, with variable names in the last column
    pvcdo info in.nc       min / mean / max of every field and time step
    pvcdo infon in.nc      the same, with variable names

'sinfo' and 'sinfon' read no field data, so they are quick on large files.
"""
from __future__ import annotations

import numpy as np

import pvcdo_ops as ops
from pvcdo_io import ToolError, file_format, find_time, parse_units, seconds_to_date

_CODES = {"f4": "F32", "f8": "F64", "i1": "I8", "i2": "I16", "i4": "I32", "i8": "I64",
          "u1": "U8", "u2": "U16", "u4": "U32", "u8": "U64"}
_PRESSURE = {"pa", "hpa", "mb", "mbar", "millibar", "millibars", "bar"}
_HEIGHT = {"m", "meter", "meters", "metre", "metres", "km"}


def _code(dtype) -> str:
    dt = np.dtype(dtype)
    return _CODES.get(f"{dt.kind}{dt.itemsize}", "F64" if dt.kind == "f" else "I32")


def _num(x, digits=7) -> str:
    return f"{float(x):.{digits}g}"


def _digits(var) -> int:
    """Significant digits worth printing: a float32 axis carries about 7."""
    return 7 if var.ondisk.kind == "f" and var.ondisk.itemsize == 4 else 12


def _grid_of(data, v, ydim, xdim):
    """(key, kind, nx, ny, points) of the horizontal grid a variable lives on."""
    dims = tuple(d for d in v.dims if d in (ydim, xdim))
    if not dims:
        return (), "generic", 1, 1, 1
    sizes = data.sizes
    if ydim in dims and xdim in dims:
        lon, lat = ops.lonlat(data)
        curvilinear = bool(lon and lat and data.vars[lat].ndim >= 2)
        kind = "curvilinear" if curvilinear else ("lonlat" if lon and lat else "generic")
        return dims, kind, sizes[xdim], sizes[ydim], sizes[xdim] * sizes[ydim]
    n = sizes[dims[0]]
    return dims, "generic", n, 1, n


def _axis_line(name, values, units, circular_ok=False, digits=7) -> str:
    n = values.size
    label = f"{name:>33} : "
    if n == 1:
        return f"{label}{_num(values[0], digits)} {units}".rstrip()
    first, last = _num(values[0], digits), _num(values[-1], digits)
    step = np.diff(values.astype("float64"))
    if np.allclose(step, step[0], rtol=1e-3, atol=abs(step[0]) * 1e-3):
        line = f"{label}{first} to {last} by {_num(step.mean(), digits)} {units}"
        if circular_ok and abs(step.mean() * n - 360.0) < abs(step.mean()) * 0.01:
            line += "  circular"
        return line.rstrip()
    return f"{label}{first} to {last} {units}".rstrip()


def _level_type(data, zdim) -> str:
    if zdim is None:
        return "surface"
    units = str(data.vars[zdim].attrs.get("units", "")).strip().lower() if zdim in data.vars else ""
    if units in _PRESSURE:
        return "pressure"
    if units in _HEIGHT:
        return "height"
    return "generic"


def _time_stamps(data):
    name = find_time(data)
    if name is None:
        return None, []
    tdim, stamps = ops.dates(data)
    return name, stamps


def _layout(data):
    """Everything the two listings share."""
    fields = ops.field_names(data)
    time_name, stamps = _time_stamps(data)
    tdim = data.vars[time_name].dims[0] if time_name else None
    try:
        ydim, xdim = ops.horizontal_dims(data)
    except ToolError:
        ydim = xdim = None
    try:
        zdim = ops.level_dim(data)
    except ToolError:
        zdim = None
    grids, zaxes, rows = {}, {}, []
    for name in fields:
        v = data.vars[name]
        gkey, gkind, nx, ny, points = _grid_of(data, v, ydim, xdim)
        gid = grids.setdefault(gkey, (len(grids) + 1, gkind, nx, ny, points))[0]
        zkey = zdim if zdim and zdim in v.dims else None
        zid = zaxes.setdefault(zkey, len(zaxes) + 1)
        levels = data.sizes[zdim] if zkey else 1
        rows.append(dict(name=name, var=v, varying=bool(tdim and tdim in v.dims), levels=levels,
                         zid=zid, zdim=zkey, points=points, gid=gid, code=_code(v.ondisk)))
    return fields, rows, grids, zaxes, time_name, stamps, ydim, xdim


def sinfo(data, path, names=False):
    """(text, number of variables, number of time steps)"""
    fields, rows, grids, zaxes, time_name, stamps, ydim, xdim = _layout(data)
    out = [f"   File format : {file_format(path)}",
           "    -1 : Institut Source   T Steptype Levels Num    Points Num Dtype : "
           + ("Parameter name" if names else "Parameter ID")]
    for i, r in enumerate(rows, 1):
        step = "instant" if r["varying"] else "constant"
        out.append(f"{i:6d} : {'unknown':<8} {'unknown':<8} {'v' if r['varying'] else 'c'} {step:<8} "
                   f"{r['levels']:6d} {r['zid']:3d} {r['points']:9d} {r['gid']:3d}  {r['code']:<3}  : "
                   + (r["name"] if names else str(-i)))

    out.append("   Grid coordinates :")
    for key, (gid, kind, nx, ny, points) in sorted(grids.items(), key=lambda kv: kv[1][0]):
        size = f"points={points}" + (f" ({nx}x{ny})" if ny > 1 and kind != "generic" else "")
        out.append(f"{gid:6d} : {kind:<24} : {size}")
        lon, lat = ops.lonlat(data)
        if kind == "lonlat" and ydim and xdim:
            for coord, circ in ((lon, True), (lat, False)):
                v = data.vars[coord]
                out.append(_axis_line(coord, np.asarray(v.data, dtype="float64"),
                                      v.attrs.get("units", ""), circ, _digits(v)))
        elif kind == "curvilinear":
            for coord in (lon, lat):
                v = data.vars[coord]
                a = np.asarray(v.data, dtype="float64")
                out.append(f"{coord:>33} : {_num(np.nanmin(a), _digits(v))} to {_num(np.nanmax(a), _digits(v))} "
                           f"{v.attrs.get('units', '')}".rstrip())
        else:
            for d in key:
                if d in data.vars and data.vars[d].ndim == 1:
                    v = data.vars[d]
                    out.append(_axis_line(d, np.asarray(v.data, dtype="float64"),
                                          v.attrs.get("units", ""), digits=_digits(v)))

    out.append("   Vertical coordinates :")
    for zkey, zid in sorted(zaxes.items(), key=lambda kv: kv[1]):
        n = data.sizes[zkey] if zkey else 1
        out.append(f"{zid:6d} : {_level_type(data, zkey):<24} : levels={n}")
        if zkey and zkey in data.vars and data.vars[zkey].kind in "iuf":
            v = data.vars[zkey]
            text = "  ".join(_num(x, 9) for x in np.asarray(v.data, dtype="float64"))
            out.append(f"{zkey:>33} : {text} {v.attrs.get('units', '')}".rstrip())

    if time_name:
        v = data.vars[time_name]
        n = len(stamps)
        out.append("   Time coordinate :")
        out.append(f"{time_name:>33} : {n} step{'' if n == 1 else 's'}")
        if " since " in str(v.attrs.get("units", "")):
            _, ref = parse_units(v.attrs["units"])
            unit = str(v.attrs["units"]).split()[0]
            line = (f"     RefTime =  {ref[0]:04d}-{ref[1]:02d}-{ref[2]:02d} "
                    f"{ref[3]:02d}:{ref[4]:02d}:{ref[5]:02d}  Units = {unit}  "
                    f"Calendar = {v.attrs.get('calendar', 'standard')}")
            if str(v.attrs.get("bounds", "")) in data.vars:
                line += "  Bounds = true"
            out.append(line)
        out.append("  " + "  ".join(["YYYY-MM-DD hh:mm:ss"] * min(n, 4)))
        for i in range(0, n, 4):
            out.append("  " + "  ".join("%04d-%02d-%02d %02d:%02d:%02d" % t for t in stamps[i:i + 4]))
    return "\n".join(out), len(rows), len(stamps)


def info(data, path, names=False):
    """(text, number of variables, number of time steps)"""
    fields, rows, grids, zaxes, time_name, stamps, ydim, xdim = _layout(data)
    out = ["    -1 :       Date     Time   Level Gridsize    Miss :     Minimum        Mean     Maximum : "
           + ("Parameter name" if names else "Parameter ID")]
    steps = max(len(stamps), 1)
    tdim = data.vars[time_name].dims[0] if time_name else None
    for t in range(steps):
        stamp = "%04d-%02d-%02d %02d:%02d:%02d" % stamps[t] if stamps else "0000-00-00 00:00:00"
        for i, r in enumerate(rows, 1):
            if t and not r["varying"]:
                continue                                    # constant fields are listed once
            v = r["var"]
            a, dims = np.asarray(v.data, dtype="float64"), list(v.dims)
            if r["varying"]:
                a = np.take(a, t, axis=dims.index(tdim))
                dims.remove(tdim)
            levels = data.vars[r["zdim"]].data if r["zdim"] and r["zdim"] in data.vars else None
            for k in range(r["levels"]):
                plane = np.take(a, k, axis=dims.index(r["zdim"])) if r["zdim"] else a
                ok = np.isfinite(plane)
                stats = (plane[ok].min(), plane[ok].mean(), plane[ok].max()) if ok.any() else (np.nan,) * 3
                level = float(levels[k]) if levels is not None and levels.dtype.kind in "iuf" else 0
                out.append(f"{i:6d} : {stamp} {level:7g} {plane.size:8d} {plane.size - int(ok.sum()):7d} :"
                           f"{stats[0]:12.5g}{stats[1]:12.5g}{stats[2]:12.5g} : "
                           + (r["name"] if names else str(-i)))
    return "\n".join(out), len(rows), len(stamps)
