"""GRIB edition 2 output, with ecCodes.

Two routes:
  copy_messages  copy / cat / mergetime of GRIB inputs: the original messages are
                 copied byte for byte, so no metadata or precision is lost.
  write_grib     everything else: instantaneous fields on a regular lon/lat grid.
Anything that would need guessing (an unknown parameter, other units, the interval
of an accumulation) is refused rather than written with a wrong label.
"""
from __future__ import annotations

import numpy as np

from pvcdo_io import ToolError, _need, dates, find_time

MISSING = 9.999e20
_PRESSURE = ("isobaricInhPa", "isobaricInPa")


def _ecc():
    return _need("eccodes", "eccodes", "GRIB output")


def copy_messages(sources, target, by_time: bool) -> None:
    ecc = _ecc()
    messages = []                                   # (valid time, bytes)
    for source in sources:
        with open(source, "rb") as fh:
            while (gid := ecc.codes_grib_new_from_file(fh)) is not None:
                try:
                    if ecc.codes_get_long(gid, "edition") != 2:
                        raise ToolError(f"{source}: GRIB edition 1 input; only GRIB2 messages can be copied")
                    when = (ecc.codes_get_long(gid, "validityDate"), ecc.codes_get_long(gid, "validityTime"))
                    messages.append((when, ecc.codes_get_message(gid)))
                finally:
                    ecc.codes_release(gid)
    if not messages:
        raise ToolError("no GRIB messages found in the inputs")
    if by_time:
        messages.sort(key=lambda m: m[0])           # stable: order within a time is kept
    with open(target, "wb") as out:
        out.writelines(m for _, m in messages)


def _units(text) -> str:
    """'kg m-2', 'kg m**-2' and 'kg/m^2' are the same unit."""
    t = str(text).replace("**", "").replace("^", "").replace(" ", "")
    return {"kgm-2": "kg/m2", "kgm-2s-1": "kg/m2/s", "ms-1": "m/s", "m/s": "m/s"}.get(t, t)


def _set_parameter(ecc, gid, name, attrs) -> None:
    param = attrs.get("GRIB_paramId")
    try:
        if param:
            ecc.codes_set(gid, "paramId", int(param))
        else:
            ecc.codes_set(gid, "shortName", str(attrs.get("GRIB_shortName", name)))
    except ecc.CodesInternalError as exc:
        raise ToolError(f"GRIB2 output: '{name}' is not a known GRIB parameter. Rename it to its GRIB "
                        "short name (chname,OLD,NEW; for example t, 2t, msl) or write .nc") from exc
    if ecc.codes_get(gid, "stepType") != "instant":
        raise ToolError(f"GRIB2 output: '{name}' maps to an accumulated GRIB parameter, and its "
                        "interval is not known. Write .nc instead")
    wanted, have = ecc.codes_get(gid, "units"), attrs.get("units")
    if have and _units(have) != _units(wanted):
        raise ToolError(f"GRIB2 output: '{name}' is in '{have}', but this GRIB parameter is in "
                        f"'{wanted}'. Convert the values first, or write .nc")


def write_grib(data, path) -> None:
    ecc = _ecc()
    from pvcdo_ops import field_names, horizontal_dims, lonlat
    lon, lat = lonlat(data)
    if not lon or not lat or data.vars[lon].ndim != 1 or data.vars[lat].ndim != 1:
        raise ToolError("GRIB2 output needs a regular longitude/latitude grid; write .nc instead")
    ydim, xdim = horizontal_dims(data)
    x, y = data.vars[lon].data.astype(float), data.vars[lat].data.astype(float)
    for axis, name in ((x, lon), (y, lat)):
        step = np.diff(axis)
        if axis.size < 2 or step[0] == 0 or not np.allclose(step, step[0], rtol=0, atol=abs(step[0]) * 1e-3):
            raise ToolError(f"GRIB2 output: '{name}' is not evenly spaced")
    tname = find_time(data)
    if tname is None:
        raise ToolError("GRIB2 output needs a time coordinate")
    tdim, stamps = dates(data)

    with open(path, "wb") as out:
        written = 0
        for name in field_names(data):
            v = data.vars[name]
            if ydim not in v.dims or xdim not in v.dims or v.kind not in "iuf":
                continue
            step_type = v.attrs.get("GRIB_stepType", "instant")
            if step_type != "instant" or "time:" in str(v.attrs.get("cell_methods", "")):
                raise ToolError(f"GRIB2 output: '{name}' is accumulated or processed over time, and its "
                                "interval cannot be written correctly from this data. Write .nc instead "
                                "(copy and mergetime of GRIB inputs do keep it)")
            extra = [d for d in v.dims if d not in (tdim, ydim, xdim)]
            if len(extra) > 1:
                raise ToolError(f"GRIB2 output: '{name}' has too many dimensions ({'/'.join(v.dims)})")
            level = extra[0] if extra else None
            if level and (level not in _PRESSURE or level not in data.vars):
                raise ToolError(f"GRIB2 output: only pressure levels are supported, not '{level}'")
            order = [d for d in (tdim, level, ydim, xdim) if d in v.dims]
            values = np.transpose(v.data.astype(float), [v.dims.index(d) for d in order])
            times = stamps if tdim in v.dims else stamps[:1]
            levels = data.vars[level].data if level else [None]
            values = values.reshape(len(times), len(levels), y.size, x.size)
            kind = v.attrs.get("GRIB_typeOfLevel", "surface")
            for i, stamp in enumerate(times):
                for k, value in enumerate(levels):
                    gid = ecc.codes_grib_new_from_samples("regular_ll_sfc_grib2")
                    try:
                        for key, val in (("Ni", x.size), ("Nj", y.size),
                                         ("longitudeOfFirstGridPointInDegrees", x[0] % 360),
                                         ("longitudeOfLastGridPointInDegrees", x[-1] % 360),
                                         ("latitudeOfFirstGridPointInDegrees", y[0]),
                                         ("latitudeOfLastGridPointInDegrees", y[-1]),
                                         ("iDirectionIncrementInDegrees", abs(x[1] - x[0])),
                                         ("jDirectionIncrementInDegrees", abs(y[1] - y[0])),
                                         ("iScansNegatively", int(x[1] < x[0])),
                                         ("jScansPositively", int(y[1] > y[0])),
                                         ("dataDate", stamp[0] * 10000 + stamp[1] * 100 + stamp[2]),
                                         ("dataTime", stamp[3] * 100 + stamp[4])):
                            ecc.codes_set(gid, key, val)
                        if level:
                            hpa = float(value) / (100 if level == "isobaricInPa" else 1)
                            ecc.codes_set(gid, "typeOfLevel", "isobaricInhPa")
                            ecc.codes_set(gid, "level", int(round(hpa)))
                        _set_parameter(ecc, gid, name, v.attrs)
                        if not level and kind != "surface":
                            # scalar level such as 2 m above ground, kept as 'heightAboveGround=2.0'
                            found = dict(p.split("=", 1) for p in str(v.attrs.get("grib_level", "")).split(", ")
                                         if "=" in p)
                            ecc.codes_set(gid, "typeOfLevel", str(kind))
                            if kind in found:
                                ecc.codes_set(gid, "level", int(round(float(found[kind]))))
                        field = values[i, k].ravel()
                        missing = ~np.isfinite(field)
                        ecc.codes_set(gid, "bitsPerValue", 24)
                        if missing.any():
                            ecc.codes_set(gid, "missingValue", MISSING)
                            ecc.codes_set(gid, "bitmapPresent", 1)
                            field = np.where(missing, MISSING, field)
                        ecc.codes_set_values(gid, field)
                        ecc.codes_write(gid, out)
                        written += 1
                    finally:
                        ecc.codes_release(gid)
        if not written:
            raise ToolError("GRIB2 output: no gridded numeric field")
