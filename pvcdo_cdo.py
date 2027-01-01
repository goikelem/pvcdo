"""Operators with CDO-style names, syntax and chaining. CDO itself is not used.

    pvcdo [-O] [-f nc|nc4|grb2|tif] OPERATOR[,params] [-OPERATOR ...] infile... [outfile]
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np

import pvcdo_geo as geo
import pvcdo_info as info
import pvcdo_ops as ops
from pvcdo_table import table
from pvcdo_io import GRIB_SUFFIXES, ToolError, _is_grib, atomic, close_all, dates, find_time, limit_file_caches, netcdf_flavour, read, write

OPERATORS: dict = {}          # name -> (function, number of inputs (-1 = any), writes a file, help)


def operator(name, nin=1, out=True, help=""):
    def register(func):
        OPERATORS[name] = (func, nin, out, help)
        return func
    return register


def _numbers(params, n=None, kind=float):
    try:
        values = []
        for p in params:
            if kind is int and "/" in p:                     # 1/10 or 1/10/2
                a, b, *c = (int(x) for x in p.split("/"))
                values.extend(range(a, b + 1, c[0] if c else 1))
            else:
                values.append(kind(p))
    except ValueError as exc:
        raise ToolError(f"bad parameter list: {','.join(params)}") from exc
    if not values or (n is not None and len(values) != n):
        raise ToolError(f"expected {n or 'at least one'} parameter(s)")
    return values


def _none(params):
    if params:
        raise ToolError("this operator takes no parameters")


# -- information ---------------------------------------------------------------
def _listing(function, names):
    def run(d, p):
        _none(p)
        start = time.perf_counter()
        text, nvars, nsteps = function(d[0], d[0].source or "", names)
        print(text)
        print(f"pvcdo  {function.__name__:>5}: Processed {nvars} variable{'' if nvars == 1 else 's'} "
              f"over {nsteps} timestep{'' if nsteps == 1 else 's'} [{time.perf_counter() - start:.2f}s]",
              file=sys.stderr)
    return run


operator("sinfo", out=False, help="structure of a file (CDO layout)")(_listing(info.sinfo, False))
operator("sinfon", out=False, help="structure of a file, with variable names")(_listing(info.sinfo, True))
operator("info", out=False, help="min, mean and max of every field (CDO layout)")(_listing(info.info, False))
operator("infon", out=False, help="min, mean and max of every field, with variable names")(_listing(info.info, True))


@operator("outputtab", out=False, help="outputtab,KEY,...: table of values (date,time,lon,lat,level,name,value ...)")
def _outputtab(d, p):
    print(table(d[0], p or ["date", "time", "lon", "lat", "level", "value"]))


@operator("showvar", out=False, help="same as showname")
@operator("showname", out=False, help="list variable names")
def _showname(d, p):
    _none(p)
    print(" " + " ".join(ops.field_names(d[0])))


@operator("showlevel", out=False, help="list vertical levels")
def _showlevel(d, p):
    _none(p)
    dim = ops.level_dim(d[0])
    print(" " + " ".join("%g" % x for x in d[0].vars[dim].data))


@operator("ntime", out=False, help="number of time steps")
def _ntime(d, p):
    _none(p)
    print(len(dates(d[0])[1]))


@operator("showtimestamp", out=False, help="list time stamps")
def _stamps(d, p):
    _none(p)
    print("  ".join("%04d-%02d-%02dT%02d:%02d:%02d" % t for t in dates(d[0])[1]))


# -- selection -----------------------------------------------------------------
@operator("copy", -1, help="copy / concatenate in time")
@operator("cat", -1, help="concatenate in time")
def _cat(d, p):
    _none(p)
    return d[0] if len(d) == 1 else ops.concat(d, ops.record_dim(d[0]))


@operator("mergetime", -1, help="merge files and sort by time")
def _mergetime(d, p):
    _none(p)
    out = _cat(d, p)
    tdim, stamps = dates(out)
    return ops.isel(out, tdim, np.array(sorted(range(len(stamps)), key=stamps.__getitem__)))


@operator("merge", -1, help="merge variables of several files")
def _merge(d, p):
    _none(p)
    if len(d) > 1 and all(geo.is_raster(x) for x in d):
        times = [tuple(dates(x)[1]) if find_time(x) else None for x in d]
        names = set(ops.field_names(d[0]))
        if all(t and len(t) == 1 for t in times) and len(set(times)) == len(d) \
                and all(set(ops.field_names(x)) == names for x in d):
            geo.check_same_grid(d)
            print("pvcdo: merge: the inputs are one field on different dates; merging in time", file=sys.stderr)
            return _mergetime(d, p)
        return geo.merge_layers(d)
    return ops.merge(d)


for _name in ("add", "sub"):
    def _ymon(d, p, n=_name):
        _none(p)
        return ops.by_month(d[0], d[1], n)
    operator("ymon" + _name, 2, help=f"{_name} the value of the same calendar month of file 2")(_ymon)


for _name, _correlate in (("timcor", True), ("timcovar", False)):
    def _relate(d, p, c=_correlate):
        _none(p)
        return ops.time_relation(d[0], d[1], c)
    operator(_name, 2, help=f"{'correlation' if _correlate else 'covariance'} over time of two files")(_relate)


@operator("sellonlatidxbox", help="same as selindexbox")
@operator("selindexbox", help="selindexbox,x1,x2,y1,y2  (1-based indices)")
def _idxbox(d, p):
    values = _numbers(p, 4, kind=int)
    return ops.index_box(d[0], *values)


@operator("spi", help="spi,SCALE[,FIRSTYEAR,LASTYEAR]  Standardized Precipitation Index of monthly totals")
def _spi(d, p):
    from pvcdo_climate import spi
    values = _numbers(p, kind=int)
    if len(values) not in (1, 3):
        raise ToolError("use spi,SCALE or spi,SCALE,FIRSTYEAR,LASTYEAR")
    return spi(d[0], values[0], tuple(values[1:]) or None)


@operator("spei", nin=2, help="spei,SCALE[,FIRSTYEAR,LASTYEAR]  SPEI from monthly precipitation and PET files")
def _spei(d, p):
    from pvcdo_climate import spei
    values = _numbers(p, kind=int)
    if len(values) not in (1, 3):
        raise ToolError("use spei,SCALE or spei,SCALE,FIRSTYEAR,LASTYEAR")
    return spei(d[0], d[1], values[0], tuple(values[1:]) or None)


@operator("pet_thornthwaite", help="monthly PET from monthly mean temperature")
def _pet_th(d, p):
    from pvcdo_climate import thornthwaite
    _none(p)
    return thornthwaite(d[0])


@operator("pet_hargreaves", nin=2, help="monthly PET from monthly Tmin and Tmax files")
def _pet_hg(d, p):
    from pvcdo_climate import hargreaves
    _none(p)
    return hargreaves(d[0], d[1])


@operator("trend_mk", help="Theil-Sen slope and Mann-Kendall test of annual values")
def _trend_mk(d, p):
    from pvcdo_climate import trend
    _none(p)
    return trend(d[0])


@operator("selname", help="selname,VAR,...")
def _selname(d, p):
    return ops.select_variables(d[0], p or [""])


@operator("delname", help="delname,VAR,...")
def _delname(d, p):
    return ops.select_variables(d[0], p or [""], exclude=True)


@operator("chname", help="chname,OLD,NEW,...")
def _chname(d, p):
    if not p or len(p) % 2:
        raise ToolError("chname needs old,new pairs")
    out = d[0].copy()
    mapping = dict(zip(p[::2], p[1::2]))
    missing = [n for n in mapping if n not in out.vars]
    if missing:
        raise ToolError(f"no such variable: {', '.join(missing)}")
    names = [mapping.get(n, n) for n in out.vars]
    if len(set(names)) != len(names):
        raise ToolError("renaming would create duplicate names")
    out.vars = dict(zip(names, out.vars.values()))
    return out


@operator("seltimestep", help="seltimestep,1,2 or 1/10[/step]  (1-based, negative from end)")
def _seltimestep(d, p):
    tdim = ops.record_dim(d[0])
    n = d[0].sizes[tdim]
    idx = [s - 1 if s > 0 else n + s for s in _numbers(p, kind=int)]
    idx = [i for i in idx if 0 <= i < n]
    return ops.isel(d[0], tdim, np.array(idx, dtype=int))


def _select_time(data, test):
    tdim, stamps = dates(data)
    return ops.isel(data, tdim, np.array([i for i, t in enumerate(stamps) if test(t)], dtype=int))


@operator("selyear", help="selyear,Y,... or Y1/Y2")
def _selyear(d, p):
    years = set(_numbers(p, kind=int))
    return _select_time(d[0], lambda t: t[0] in years)


@operator("selmon", help="selmon,M,...")
def _selmon(d, p):
    months = set(_numbers(p, kind=int))
    return _select_time(d[0], lambda t: t[1] in months)


@operator("seldate", help="seldate,YYYY-MM-DD[,YYYY-MM-DD]  (whole days)")
def _seldate(d, p):
    try:
        days = [tuple(int(x) for x in s.split("-")) for s in p]
        if len(days) not in (1, 2) or any(len(x) != 3 for x in days):
            raise ValueError
    except ValueError as exc:
        raise ToolError("seldate needs YYYY-MM-DD[,YYYY-MM-DD]") from exc
    return _select_time(d[0], lambda t: days[0] <= t[:3] <= days[-1])


@operator("selday", help="selday,D,...  (day of month)")
def _selday(d, p):
    days = set(_numbers(p, kind=int))
    return _select_time(d[0], lambda t: t[2] in days)


@operator("sellevel", help="sellevel,VALUE,...")
def _sellevel(d, p):
    dim = ops.level_dim(d[0])
    if dim not in d[0].vars:
        raise ToolError(f"'{dim}' has no coordinate values; use sellevidx")
    values = d[0].vars[dim].data.astype(float)
    wanted = _numbers(p)
    idx = np.where(np.any([np.isclose(values, w) for w in wanted], axis=0))[0]
    return ops.isel(d[0], dim, idx)


@operator("sellevidx", help="sellevidx,N,...  (1-based)")
def _sellevidx(d, p):
    dim = ops.level_dim(d[0])
    idx = [i - 1 for i in _numbers(p, kind=int)]
    if any(i < 0 or i >= d[0].sizes[dim] for i in idx):
        raise ToolError("level index out of range")
    return ops.isel(d[0], dim, np.array(idx))


@operator("sellonlatbox", help="sellonlatbox,lon1,lon2,lat1,lat2")
def _box(d, p):
    return ops.lonlat_box(d[0], *_numbers(p, 4))


@operator("maskregion", help="maskregion,SHAPEFILE: cells outside the polygons -> missing")
def _maskregion(d, p):
    if len(p) != 1 or not p[0]:
        raise ToolError("maskregion needs one file: maskregion,region.shp")
    return ops.mask_region(d[0], p[0])


@operator("extractbymask", help="extractbymask,SHAPEFILE: maskregion, then crop to the polygons")
def _extractbymask(d, p):
    if len(p) != 1 or not p[0]:
        raise ToolError("extractbymask needs one file: extractbymask,region.shp")
    return ops.extract_by_mask(d[0], p[0])


# -- arithmetic ----------------------------------------------------------------
for _name in ops.BINARY:
    operator(_name, 2, help=f"{_name} two files")(
        lambda d, p, n=_name: (_none(p), ops.binary(d[0], d[1], n, by_order=True))[1])
    operator(_name + "c", help=f"{_name}c,CONSTANT")(
        lambda d, p, n=_name: ops.map_fields(d[0], lambda a, c=_numbers(p, 1)[0]: ops.BINARY[n](a, c)))

for _name, _func in {"abs": np.abs, "sqr": np.square, "sqrt": np.sqrt, "exp": np.exp,
                     "ln": np.log, "log": np.log, "log10": np.log10}.items():     # log = ln
    operator(_name, help=f"{_name} of every value")(
        lambda d, p, f=_func: (_none(p), ops.map_fields(d[0], f))[1])


@operator("setmisstoc", help="setmisstoc,C: missing -> C")
def _misstoc(d, p):
    c = _numbers(p, 1)[0]
    return ops.map_fields(d[0], lambda a: np.where(np.isnan(a), c, a))


@operator("setctomiss", help="setctomiss,C: C -> missing")
def _ctomiss(d, p):
    c = _numbers(p, 1)[0]
    out = d[0].copy()
    for name in ops.gridded_names(out):
        v = out.vars[name]
        same = v.data == (v.data.dtype.type(c) if v.data.dtype.kind == "f" else c)
        if same.any():
            v.data = np.where(same, np.nan, v.data.astype(v.data.dtype if v.data.dtype.kind == "f" else "float64"))
    return out


@operator("setrtomiss", help="setrtomiss,MIN,MAX: range -> missing")
def _rtomiss(d, p):
    lo, hi = _numbers(p, 2)
    return ops.map_fields(d[0], lambda a: np.where((a >= lo) & (a <= hi), np.nan, a))


@operator("expr", help="expr,'new=a*2;...'  (output holds only the new variables)")
def _expr(d, p):
    script = ",".join(p)
    out = ops.assign(d[0], script)
    names = [s.split("=")[0].strip() for s in script.split(";") if s.strip()]
    coords = ops.coordinate_names(d[0])
    out.vars = {k: v for k, v in out.vars.items() if k in coords or k in names}
    return out


# -- statistics ------------------------------------------------------------------
_PERIODS = {
    "year": lambda t: (t[0],),
    "mon": lambda t: (t[0], t[1]),
    "day": lambda t: t[:3],
    "ymon": lambda t: (t[1],),
    "yday": lambda t: (t[1], t[2]),
    "seas": lambda t: (t[0] + (t[1] == 12), t[1] % 12 // 3),      # DJF, MAM, JJA, SON
}


def _regular(data):
    lat = ops.lonlat(data)[1]
    if not lat or data.vars[lat].ndim != 1:
        raise ToolError("zonal and meridional statistics need a regular lon/lat grid")


def _register_stats():
    for stat in ops.STATS:
        if stat == "rms":
            continue

        def tim(d, p, s=stat):
            _none(p)
            return ops.reduce_data(d[0], [ops.record_dim(d[0])], s)

        def fld(d, p, s=stat):
            _none(p)
            y, x = ops.horizontal_dims(d[0])
            w = None if s in ("min", "max", "sum") else ops.area_weights(d[0])
            if w is None and s not in ("min", "max", "sum") and ops.lonlat(d[0])[1] \
                    and d[0].vars[ops.lonlat(d[0])[1]].ndim > 1:
                print("pvcdo: warning: curvilinear grid, cells are weighted equally", file=sys.stderr)
            return ops.reduce_data(d[0], [y, x], s, w)

        def zon(d, p, s=stat):
            _none(p)
            _regular(d[0])
            return ops.reduce_data(d[0], [ops.horizontal_dims(d[0])[1]], s)

        def mer(d, p, s=stat):
            _none(p)
            _regular(d[0])
            w = None if s in ("min", "max", "sum") else ops.area_weights(d[0])
            return ops.reduce_data(d[0], [ops.horizontal_dims(d[0])[0]], s, w)

        def vert(d, p, s=stat):
            _none(p)
            dim = ops.level_dim(d[0])
            out = ops.reduce_data(d[0], [dim], s)
            if s.startswith(("std", "var")):        # one level only: as CDO, 0 (or missing for n-1)
                for name in ops.field_names(d[0]):
                    v = out.vars[name]
                    if dim not in v.dims:
                        one = np.nan if s.endswith("1") else 0.0
                        v.data = np.where(np.isnan(v.data), np.nan, one).astype(v.data.dtype)
            return out

        def ens(d, p, s=stat):
            _none(p)
            return ops.ensemble(d, s)

        operator("tim" + stat, help=f"{stat} over time")(tim)
        operator("fld" + stat, help=f"{stat} over the horizontal field")(fld)
        operator("zon" + stat, help=f"zonal {stat}")(zon)
        operator("mer" + stat, help=f"meridional {stat}")(mer)
        operator("vert" + stat, help=f"{stat} over levels (unweighted)")(vert)
        operator("ens" + stat, -1, help=f"{stat} across files")(ens)
        for prefix, key in _PERIODS.items():
            def period(d, p, s=stat, k=key):
                _none(p)
                return ops.group_reduce(d[0], k, s)
            operator(prefix + stat, help=f"{prefix} {stat}")(period)


_register_stats()


# -- interpolation -----------------------------------------------------------
@operator("remapdis", help="remapdis,GRID[,N]: inverse-distance mean of the N (4) nearest points")
def _remapdis(d, p):
    if not 1 <= len(p) <= 2:
        raise ToolError("use remapdis,GRID or remapdis,GRID,N")
    return ops.remap_distance(d[0], p[0], _numbers(p[1:], 1, kind=int)[0] if len(p) > 1 else 4)


@operator("setgrid", help="setgrid,GRID: replace the longitude/latitude values")
def _setgrid(d, p):
    return ops.set_grid(d[0], ",".join(p))


@operator("griddes", out=False, help="print the grid description")
def _griddes(d, p):
    _none(p)
    print(ops.describe_grid(d[0]))


@operator("remapbil", help="remapbil,GRID: bilinear (GRID = rNXxNY or lon0:lon1:d/lat0:lat1:d)")
def _bil(d, p):
    return ops.remap(d[0], ",".join(p), "bil")


@operator("remapnn", help="remapnn,GRID: nearest neighbour")
def _nn(d, p):
    return ops.remap(d[0], ",".join(p), "nn")


@operator("remapcon", help="remapcon,GRID: first-order conservative (area-weighted)")
def _con(d, p):
    return ops.remap(d[0], ",".join(p), "con")


# gdal_translate-style output formats: -of NAME
FORMATS = {"nc": "classic", "netcdf": "classic", "nc2": "classic", "nc4": "netcdf4", "netcdf4": "netcdf4",
           "gtiff": "gtiff", "tif": "gtiff", "tiff": "gtiff", "geotiff": "gtiff", "zarr": "zarr",
           "grb2": "grib", "grib2": "grib", "grib": "grib"}


# -- command line ------------------------------------------------------------
def usage() -> str:
    lines = ["usage: pvcdo [-O] [-f nc|nc4|grb2|tif] OPERATOR[,params] [-OPERATOR ...] infile... [outfile]",
             "", "Operators:"]
    lines += [f"  {n:<14} {h}" for n, (_, _, _, h) in sorted(OPERATORS.items())]
    return "\n".join(lines)


def _split(token):
    name, *params = token.lstrip("-").split(",")
    if name not in OPERATORS:
        raise ToolError(f"unknown operator '{name}' (see pvcdo --operators)")
    return name, params


def run(argv, history="") -> int:
    args = list(argv)
    overwrite, fmt = False, None
    if not args or args[0] in ("-h", "--help", "--operators"):
        print(usage())
        return 0
    translate = bool(args) and args[0] == "gdal_translate"
    if translate:
        args.pop(0)
    while args and args[0] in ("-O", "-f", "-of"):
        flag = args.pop(0)
        if flag == "-O":
            overwrite = True
        elif flag == "-f":
            value = args.pop(0) if args else ""
            fmt = FORMATS.get(value.lower())
            if fmt is None:
                raise ToolError(f"unsupported output format '{value}'")
        elif flag == "-of":
            value = args.pop(0) if args else ""
            fmt = FORMATS.get(value.lower())
            if fmt is None:
                raise ToolError(f"unsupported output format '{value}' (use NetCDF, nc4, GTiff, GRIB2 or Zarr)")
            translate = True
    if not args:
        raise ToolError("no operator given")
    if "-of" in args:
        raise ToolError("put -of FORMAT before the operators and files; other options of "
                        "gdal_translate are not supported")
    if translate and not (args[0].startswith("-") or args[0].split(",")[0] in OPERATORS):
        if len(args) != 2:                      # -of FORMAT input output
            raise ToolError("translating takes one input and one output: pvcdo -of FORMAT in out")
        args.insert(0, "copy")
    elif translate and args[0].startswith("-") and args[0].lstrip("-").split(",")[0] not in OPERATORS:
        raise ToolError(f"option '{args[0]}' is not supported with -of (options: -of FORMAT, -O)")
    # A sink such as outputtab or sinfo writes to the terminal and takes the data produced by
    # the operators after it. Written first it is right already. Written after other operators
    # (cdo -selname,v -outputtab,date,value -remapnn,... in.nc) it is moved to the front, so the
    # others still apply before it.
    first_op = args[0].lstrip("-").split(",")[0]
    sinks = [] if first_op in OPERATORS and not OPERATORS[first_op][2] else \
        [i for i, t in enumerate(args) if i and t.startswith("-")
             and t.lstrip("-").split(",")[0] in OPERATORS and not OPERATORS[t.lstrip("-").split(",")[0]][2]]
    if sinks:
        args.insert(0, args.pop(sinks[0]))
        if not args[1].startswith("-"):
            args[1] = "-" + args[1]
    name, params = _split(args.pop(0))
    func, nin, has_out, _ = OPERATORS[name]
    outfile = None
    if has_out:
        if len(args) < 2:
            raise ToolError(f"{name}: need input and output files")
        outfile = args.pop()
        target = os.path.realpath(os.path.expanduser(outfile))
        if nin < 0 and any(not a.startswith("-") and os.path.realpath(os.path.expanduser(a)) == target for a in args):
            raise ToolError(f"{outfile} is both an input and the output (did a wildcard such as *.tif match "
                            "an earlier result?). Use another output name, or narrow the pattern or delete the old file")

    # GRIB in, GRIB out, only joining: copy the messages themselves, so nothing is lost
    grib_out = outfile is not None and (fmt == "grib" or (fmt is None and outfile.lower().endswith(GRIB_SUFFIXES)))
    if grib_out and name in ("copy", "cat", "mergetime") and not params and args \
            and all(os.path.isfile(a) and _is_grib(Path(a)) for a in args):
        from pvcdo_grib import copy_messages
        atomic(outfile, overwrite, lambda tmp: copy_messages(args, tmp, name == "mergetime"))
        return 0

    def evaluate(func, nin, params, tokens):
        inputs = []
        while tokens and (nin < 0 or len(inputs) < nin):
            token = tokens.pop(0)
            if token.startswith("-"):
                sub, subparams = _split(token)
                f, n, out, _ = OPERATORS[sub]
                if not out:
                    raise ToolError(f"'{sub}' produces no data and cannot be chained")
                inputs.append(evaluate(f, n, subparams, tokens))
            else:
                inputs.append(read(token))
        if len(inputs) < max(nin, 1):
            raise ToolError("not enough input files")
        return func(inputs, params)

    first = next((a for a in args if not a.startswith("-")), None)
    limit_file_caches(sum(os.path.isfile(a) for a in args))
    result = evaluate(func, nin, params, args)
    if args:
        raise ToolError(f"unexpected extra arguments: {' '.join(args)}")
    if has_out:
        if history:
            result.attrs["history"] = "\n".join(filter(None, [history, str(result.attrs.get("history", ""))]))
        result.flavour = netcdf_flavour(first) if first else None
        write(result, outfile, overwrite=overwrite, fmt=fmt)
    return 0
