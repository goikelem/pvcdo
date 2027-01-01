"""Array operations shared by the operators and tools."""
from __future__ import annotations

import ast
import re
import warnings

import numpy as np
from pathlib import Path

import pvcdo_geo as geo
from pvcdo_io import (Data, ToolError, Var, date_to_seconds, dates, find_time, parse_units, read)

LON_NAMES = ("lon", "longitude", "xlong", "nav_lon", "xlong_m")
LAT_NAMES = ("lat", "latitude", "xlat", "nav_lat", "xlat_m")
LEVEL_NAMES = ("lev", "level", "plev", "height", "depth", "isobaricinhpa", "pressure",
               "bottom_top", "bottom_top_stag", "soil_layers_stag")


# --------------------------------------------------------------- inspection --
def find_named(data: Data, names, standard):
    for n, v in data.vars.items():
        if n.lower() in names or v.attrs.get("standard_name") == standard:
            return n
    return None


def lonlat(data: Data):
    return find_named(data, LON_NAMES, "longitude"), find_named(data, LAT_NAMES, "latitude")


def coordinate_names(data: Data) -> set:
    """Variables that describe the grid or time and must not be treated as fields."""
    dims = set(data.sizes)
    out = {n for n in data.vars if n in dims}
    for v in data.vars.values():
        for key in ("coordinates", "bounds", "grid_mapping"):
            out.update(str(v.attrs.get(key, "")).split())
    out.update(n for n in lonlat(data) if n)
    if find_time(data):
        out.add(find_time(data))
    out.update(n for n, v in data.vars.items() if v.kind not in "iufb"
               or n in ("XLAT_U", "XLONG_U", "XLAT_V", "XLONG_V", "XTIME", "time_bnds", "time_bounds"))
    return out & set(data.vars)


def field_names(data: Data) -> list:
    skip = coordinate_names(data)
    return [n for n in data.vars if n not in skip]


def gridded_names(data: Data) -> list:
    """field_names without scalars such as 'crs' (CDO does not calculate with them),
    unless the data holds nothing but scalars."""
    names = field_names(data)
    return [n for n in names if data.vars[n].dims] or names


def horizontal_dims(data: Data):
    """(y dimension, x dimension)."""
    lon, lat = lonlat(data)
    if lon and lat:
        vlon, vlat = data.vars[lon], data.vars[lat]
        if vlat.ndim == 1 and vlon.ndim == 1 and vlat.dims != vlon.dims:
            return vlat.dims[0], vlon.dims[0]
        if vlat.ndim >= 2:
            return vlat.dims[-2], vlat.dims[-1]
    for y, x in (("south_north", "west_east"), ("y", "x")):
        if y in data.sizes and x in data.sizes:
            return y, x
    raise ToolError("could not identify the horizontal grid")


def level_dim(data: Data):
    found = [d for d in data.sizes if d.lower() in LEVEL_NAMES or
             (d in data.vars and data.vars[d].attrs.get("axis") == "Z")]
    if not found:
        raise ToolError("no vertical dimension found")
    return found[0]


def record_dim(data: Data):
    for d in data.sizes:
        if d in data.unlimited:
            return d
    t = find_time(data)
    if t:
        return data.vars[t].dims[0]
    raise ToolError("no record (time) dimension found")


# ---------------------------------------------------------------- selection --
def isel(data: Data, dim: str, index) -> Data:
    """Take indices (array or slice) along dim; the dimension is kept."""
    if dim not in data.sizes:
        raise ToolError(f"no dimension '{dim}'")
    idx = np.arange(data.sizes[dim])[index]
    if idx.size == 0:
        raise ToolError(f"selection along '{dim}' is empty")
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    for name, v in data.vars.items():
        out.vars[name] = v.copy()
        for axis, d in enumerate(v.dims):
            if d == dim:
                out.vars[name] = v.take(axis, idx)      # reads only idx when still on disk
    return out


def select_variables(data: Data, names, exclude=False) -> Data:
    missing = [n for n in names if n not in data.vars]
    if missing:
        raise ToolError(f"no such variable: {', '.join(missing)}")
    if exclude:
        keep = [n for n in data.vars if n not in names]
    else:
        wanted = set(names)
        dims = {d for n in names for d in data.vars[n].dims}
        for n in coordinate_names(data):
            if set(data.vars[n].dims) <= dims:
                wanted.add(n)
        for n in list(wanted):
            for key in ("bounds", "grid_mapping"):
                wanted.update(x for x in str(data.vars[n].attrs.get(key, "")).split() if x in data.vars)
        keep = [n for n in data.vars if n in wanted]
    return Data({n: data.vars[n].copy() for n in keep}, dict(data.attrs), set(data.unlimited))


def lonlat_box(data: Data, lon1, lon2, lat1, lat2) -> Data:
    lon_name, lat_name = lonlat(data)
    if not (lon_name and lat_name):
        raise ToolError("no longitude/latitude coordinates")
    lon, lat = data.vars[lon_name].data.astype(float), data.vars[lat_name].data.astype(float)
    ydim, xdim = horizontal_dims(data)
    lat1, lat2 = sorted((lat1, lat2))
    span = 360.0 if lon2 - lon1 >= 360 else (lon2 - lon1) % 360.0
    offset = (lon - lon1) % 360.0
    in_lon, in_lat = offset <= span + 1e-9, (lat >= lat1) & (lat <= lat2)
    if lon.ndim == 1:
        xi = np.where(in_lon)[0]
        xi = xi[np.argsort(offset[xi], kind="stable")]
        out = isel(isel(data, ydim, np.where(in_lat)[0]), xdim, xi)
        out.vars[lon_name].data = lon1 + offset[xi]
        return out
    if lon.ndim == 3:                      # WRF XLAT(Time, south_north, west_east)
        in_lon, in_lat = in_lon[0], in_lat[0]
    yy, xx = np.where(in_lon & in_lat)
    if yy.size == 0:
        raise ToolError("no grid points inside the box")
    out = data
    for dim, i0, i1 in ((ydim, yy.min(), yy.max()), (xdim, xx.min(), xx.max())):
        out = isel(out, dim, slice(i0, i1 + 1))
        if dim + "_stag" in out.sizes:
            out = isel(out, dim + "_stag", slice(i0, i1 + 2))
    return out


# --------------------------------------------------------------- statistics --
BLOCK = 4_000_000       # values per block in reduce_array
STATS = ("mean", "avg", "min", "max", "sum", "std", "std1", "var", "var1", "rms")


def reduce_array(a, axes, stat, weights=None):
    """Reduce over axes, keeping them with length 1. NaN = missing.

    'mean' ignores missing values; 'avg' is missing if any contributor is missing.
    """
    a = np.asarray(a)
    axes = tuple(axes)
    # Work in blocks along the longest axis that is kept, so that the double-precision
    # temporaries stay small. Each result depends on its own block only.
    kept = [i for i in range(a.ndim) if i not in axes and a.shape[i] > 1]
    if kept and a.size > BLOCK:
        axis = max(kept, key=lambda i: a.shape[i])
        step = max(1, BLOCK // (a.size // a.shape[axis]))
        if step < a.shape[axis]:
            if weights is not None:
                weights = np.broadcast_to(weights, a.shape)
            cut = [(slice(None),) * axis + (slice(i, i + step),) for i in range(0, a.shape[axis], step)]
            return np.concatenate([reduce_array(a[c], axes, stat, None if weights is None else weights[c])
                                   for c in cut], axis=axis)
    a = a.astype("float64", copy=False)
    valid = ~np.isnan(a)
    count = valid.sum(axis=axes, keepdims=True)
    with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)
        if stat == "min":
            res = np.nanmin(a, axis=axes, keepdims=True)
        elif stat == "max":
            res = np.nanmax(a, axis=axes, keepdims=True)
        elif stat == "sum":
            res = np.nansum(a, axis=axes, keepdims=True)
        else:
            w = np.ones(a.shape) if weights is None else np.broadcast_to(weights, a.shape)
            w = np.where(valid, w, 0.0)
            filled = np.where(valid, a, 0.0)
            total = w.sum(axis=axes, keepdims=True)
            mean = (w * filled).sum(axis=axes, keepdims=True) / total
            if stat in ("mean", "avg"):
                res = mean
            elif stat == "rms":
                res = np.sqrt((w * filled ** 2).sum(axis=axes, keepdims=True) / total)
            elif stat in ("var", "std", "var1", "std1"):
                res = (w * (filled - mean) ** 2).sum(axis=axes, keepdims=True) / total
                if stat.endswith("1"):
                    res = np.where(count > 1, res * count / (count - 1), np.nan)
                if stat.startswith("std"):
                    res = np.sqrt(res)
            else:
                raise ToolError(f"unknown statistic '{stat}'")
    bad = count == 0
    if stat == "avg":
        bad = count < int(np.prod([a.shape[i] for i in axes]))
    return np.where(bad, np.nan, res)


def reduce_stored(v: Var, axes, stat, weights=None):
    """reduce_array for a variable still on disk, reading it in slabs along its first
    dimension (normally time), so memory does not grow with the length of the record."""
    if stat not in STATS:
        raise ToolError(f"unknown statistic '{stat}'")
    axes = tuple(axes)
    n = v.shape[0]
    step = max(1, BLOCK // max(1, int(np.prod(v.shape[1:]))))
    slabs = [slice(i, min(i + step, n)) for i in range(0, n, step)]

    def read(s):
        a = v.take(0, np.arange(s.start, s.stop)).data
        return a, None if weights is None else np.broadcast_to(weights, v.shape)[s]

    if 0 not in axes:                               # every slab is reduced on its own
        parts = []
        for s in slabs:
            a, w = read(s)
            parts.append(reduce_array(a, axes, stat, w))
        return np.concatenate(parts, axis=0)

    # the first dimension is reduced: keep running totals (Chan's method for the variance)
    count = total = mean = m2 = square = low = high = 0
    for s in slabs:
        a, w = read(s)
        a = np.asarray(a, dtype="float64")
        valid = ~np.isnan(a)
        c = valid.sum(axis=axes, keepdims=True)
        first = s.start == 0
        if stat in ("min", "max"):
            fn = np.fmin if stat == "min" else np.fmax          # these ignore NaN
            part = fn.reduce(a, axis=axes, keepdims=True)
            low = part if first else fn(low, part)
        elif stat == "sum":
            total = total + np.where(valid, a, 0).sum(axis=axes, keepdims=True)
        else:
            w = np.where(valid, 1.0 if w is None else w, 0.0)
            filled = np.where(valid, a, 0.0)
            wsum = w.sum(axis=axes, keepdims=True)
            with np.errstate(invalid="ignore", divide="ignore"):
                slab_mean = (w * filled).sum(axis=axes, keepdims=True) / wsum
                slab_mean = np.where(wsum > 0, slab_mean, 0.0)
                delta = slab_mean - mean
                both = total + wsum
                share = np.where(both > 0, wsum / both, 0.0)
                m2 = m2 + (w * (filled - slab_mean) ** 2).sum(axis=axes, keepdims=True) \
                    + delta ** 2 * total * share
                mean = mean + delta * share
                square = square + (w * filled ** 2).sum(axis=axes, keepdims=True)
                total = both
        count = count + c

    bad = count == 0
    with np.errstate(invalid="ignore", divide="ignore"):
        if stat in ("min", "max"):
            res = low
        elif stat == "sum":
            res = total
        elif stat in ("mean", "avg"):
            res = np.where(total > 0, mean, np.nan)
        elif stat == "rms":
            res = np.sqrt(square / total)
        else:
            res = m2 / total
            if stat.endswith("1"):
                res = np.where(count > 1, res * count / (count - 1), np.nan)
            if stat.startswith("std"):
                res = np.sqrt(res)
    if stat == "avg":
        bad = count < int(np.prod([v.shape[i] for i in axes]))
    return np.where(bad, np.nan, res)


def _result(v: Var, values, stat) -> Var:
    out = v.copy(data=values)
    if values.dtype.kind == "f" and v.mem_dtype == np.float32:
        out.data = values.astype("float32")
        out.dtype = np.dtype("float32")
    else:
        out.dtype = out.data.dtype
        if v.mem_dtype.kind in "iub":
            out.fill = None
    return out


def reduce_data(data: Data, dims, stat, weights: Var | None = None, mean_time=False) -> Data:
    """Statistic over dims for every field. Reduced dimensions stay with length 1.

    Coordinates along a reduced dimension are averaged. Time takes the last
    contributing value (CDO --timestat_date last), or the mean with mean_time (NCO).
    CF time bounds then span the whole period (CDO), or are averaged (NCO).
    """
    dims = [d for d in dims]
    for d in dims:
        if d not in data.sizes:
            raise ToolError(f"no dimension '{d}'")
    fields = set(field_names(data))
    time = find_time(data)
    bounds = str(data.vars[time].attrs.get("bounds", "")) if time else ""
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    for name, v in data.vars.items():
        axes = [i for i, d in enumerate(v.dims) if d in dims]
        if not axes:
            out.vars[name] = v.copy()
        elif name in fields:
            w = None if weights is None else _align(weights, v)
            big = not v.loaded and np.prod(v.shape) > BLOCK       # still on disk
            values = reduce_stored(v, axes, stat, w) if big else reduce_array(v.data, axes, stat, w)
            out.vars[name] = _result(v, values, stat)
            if time and data.vars[time].dims[0] in dims and data.vars[time].dims[0] in v.dims:
                out.vars[name].attrs["cell_methods"] = f"time: {stat}"    # CF: processed over time
        elif mean_time and v.kind in "iuf" and (name == time or name == bounds):
            out.vars[name] = _result(v, reduce_array(v.data, axes, "mean"), "mean")
        elif name == bounds and v.ndim == 2 and v.kind in "iuf" and axes == [0]:
            out.vars[name] = v.copy(data=np.array([[v.data[0, 0], v.data[-1, -1]]], dtype=v.data.dtype))
        elif name == time or v.kind not in "iuf" or "time" in name.lower():
            values = v.data
            for i in axes:
                values = np.take(values, [values.shape[i] - 1], axis=i)
            out.vars[name] = v.copy(data=values.copy())
        else:
            out.vars[name] = _result(v, reduce_array(v.data, axes, "mean"), "mean")
    return out


def _align(w: Var, v: Var):
    """Broadcast weight variable w to the layout of v (by dimension name)."""
    present = [d for d in v.dims if d in w.dims]
    arr = w.data
    extra = [d for d in w.dims if d not in v.dims]
    if extra:
        if any(arr.shape[w.dims.index(d)] != 1 for d in extra):
            return None
        arr = arr.squeeze(tuple(w.dims.index(d) for d in extra))
    kept = [d for d in w.dims if d in v.dims]
    arr = np.transpose(arr, [kept.index(d) for d in present])
    shape = [arr.shape[present.index(d)] if d in present else 1 for d in v.dims]   # size 1 broadcasts
    return np.broadcast_to(arr.reshape(shape), v.shape)


def area_weights(data: Data):
    """Latitude-band weights for a regular lon/lat grid, else None (equal weights).
    CF latitude bounds are used when the file has them, else midpoints between centres."""
    lon, lat = lonlat(data)
    if not lat or data.vars[lat].ndim != 1:
        return None
    y = data.vars[lat].data.astype(float)
    if y.size == 1:
        return None
    bounds = data.vars.get(str(data.vars[lat].attrs.get("bounds", "")))
    if bounds is not None and bounds.shape == (y.size, 2):
        edges = np.deg2rad(np.clip(bounds.data.astype(float), -90, 90))
        w = np.abs(np.sin(edges[:, 1]) - np.sin(edges[:, 0]))
        if np.isfinite(w).all() and w.sum() > 0:
            return Var(data.vars[lat].dims, w)
    mid = (y[1:] + y[:-1]) / 2
    edges = np.concatenate([[y[0] - (mid[0] - y[0])], mid, [y[-1] + (y[-1] - mid[-1])]])
    w = np.abs(np.diff(np.sin(np.deg2rad(np.clip(edges, -90, 90)))))
    return Var(data.vars[lat].dims, w)


def group_reduce(data: Data, key, stat) -> Data:
    """Statistic over groups of time steps; key maps a date tuple to a hashable group."""
    tdim, stamps = dates(data)
    groups: dict = {}
    for i, d in enumerate(stamps):
        groups.setdefault(key(d), []).append(i)
    parts = [reduce_data(isel(data, tdim, np.array(groups[k])), [tdim], stat) for k in sorted(groups)]
    return concat(parts, tdim, convert_time=False)


# ----------------------------------------------------------------- combining --
def concat(datasets, dim, convert_time=True) -> Data:
    first = datasets[0]
    out = first.copy()
    time = find_time(first)
    for other in datasets[1:]:
        if set(field_names(other)) != set(field_names(first)):
            raise ToolError("inputs do not hold the same variables")
    for name, v in first.vars.items():
        if dim not in v.dims:
            if name in first.sizes:
                for other in datasets[1:]:
                    if name not in other.vars or not np.array_equal(other.vars[name].data, v.data):
                        raise ToolError(f"coordinate '{name}' differs between inputs")
            continue
        axis = v.dims.index(dim)
        for other in datasets:
            if name not in other.vars or other.vars[name].dims != v.dims:
                raise ToolError(f"variable '{name}' is missing or laid out differently in one input")
        if name != time:
            joined = _joined_var([other.vars[name] for other in datasets], axis)
            if joined is not None:
                out.vars[name] = joined
                continue
        pieces = []
        for other in datasets:
            o = other.vars[name]
            values = o.data
            if convert_time and name == time and name != "Times":
                values = _convert_time(o, v)
            pieces.append(values)
        try:
            out.vars[name].data = np.concatenate(pieces, axis=axis)
        except ValueError as exc:
            raise ToolError(f"cannot concatenate '{name}': {exc}") from exc
    out.unlimited.add(dim)
    return out


def _convert_time(src: Var, ref: Var):
    """Express src time values in the units of ref."""
    cal_a, cal_b = src.attrs.get("calendar", "standard"), ref.attrs.get("calendar", "standard")
    ua, ub = src.attrs.get("units"), ref.attrs.get("units")
    if ua == ub and cal_a == cal_b:
        return src.data
    same = {"standard", "gregorian"}
    if cal_a != cal_b and not (cal_a in same and cal_b in same):
        raise ToolError(f"inputs use different calendars ({cal_a}, {cal_b})")
    step_a, ref_a = parse_units(ua)
    step_b, ref_b = parse_units(ub)
    shift = date_to_seconds(ref_a, cal_a) - date_to_seconds(ref_b, cal_a)
    return (src.data.astype("float64") * step_a + shift) / step_b


def check_grid(a: Data, b: Data):
    """Refuse to combine fields that sit on different coordinates."""
    time = find_time(a)
    if geo.crs_wkt(a) and geo.crs_wkt(b) and not geo.same_crs(geo.crs_wkt(a), geo.crs_wkt(b)):
        raise ToolError("the inputs are in different projections (remap them to one grid first)")
    names = set(a.sizes) | {n for n in lonlat(a) if n}
    for n in names:
        if n == time or n not in a.vars or n not in b.vars:
            continue
        x, y = a.vars[n].data, b.vars[n].data
        if x.dtype.kind in "iuf" and x.shape == y.shape and not np.allclose(x, y, atol=1e-4, equal_nan=True):
            raise ToolError(f"coordinate '{n}' differs between inputs")


def ensemble(datasets, stat) -> Data:
    first = datasets[0]
    for other in datasets[1:]:
        check_grid(first, other)
    out = first.copy()
    for name in field_names(first):
        arrays = []
        for d in datasets:
            if name not in d.vars or d.vars[name].shape != first.vars[name].shape:
                raise ToolError(f"variable '{name}' is missing or has another shape in one input")
            arrays.append(d.vars[name].data)
        stack = np.stack(arrays)
        out.vars[name] = _result(first.vars[name], reduce_array(stack, [0], stat)[0], stat)
    return out


def merge(datasets) -> Data:
    """Put variables of several files into one; shared names must be identical."""
    out = datasets[0].copy()
    for other in datasets[1:]:
        for name, v in other.vars.items():
            if name not in out.vars:
                out.vars[name] = v.copy()
                continue
            old = out.vars[name]
            same = old.dims == v.dims and old.data.shape == v.data.shape and (
                np.array_equal(old.data, v.data, equal_nan=v.data.dtype.kind == "f"))
            if not same:
                raise ToolError(f"variable '{name}' differs between inputs")
        out.unlimited |= other.unlimited
        for k, a in other.attrs.items():
            out.attrs.setdefault(k, a)
    out.sizes
    return out


BINARY = {"add": np.add, "sub": np.subtract, "mul": np.multiply, "div": np.divide}


class _Computed:
    """Loader for a result that is worked out when asked for, one slab at a time.
    parts are Vars; a slab of the result needs the matching slab of every part that has
    the dimension at full length (a single-step operand is used whole)."""

    def __init__(self, func, dims, shape, parts):
        self.func, self.dims, self.shape, self.parts = func, dims, tuple(shape), parts

    def __call__(self):
        return self.func(*self.parts)

    def take(self, axis, idx):
        dim, idx = self.dims[axis], np.asarray(idx)
        parts = [p.take(p.dims.index(dim), idx)
                 if dim in p.dims and p.shape[p.dims.index(dim)] == self.shape[axis] else p
                 for p in self.parts]
        shape = list(self.shape)
        shape[axis] = idx.size
        return _Computed(self.func, self.dims, shape, parts)


class _Joined:
    """Loader for Vars placed end to end along one axis, read only where asked. index holds
    the positions wanted, in output order, counted over the whole joined length."""

    joins = True            # values are passed on unchanged

    def __init__(self, parts, axis, index=None):
        self.parts, self.axis = parts, axis
        self.index = np.arange(sum(p.shape[axis] for p in parts)) if index is None else np.asarray(index)

    def __call__(self):
        ends = np.cumsum([p.shape[self.axis] for p in self.parts])
        owner = np.searchsorted(ends, self.index, side="right")
        shape = list(self.parts[0].shape)
        shape[self.axis] = self.index.size
        out = np.empty(shape, dtype=np.result_type(*[p.mem_dtype for p in self.parts]))
        before = (slice(None),) * self.axis
        for n in np.unique(owner):
            where = np.flatnonzero(owner == n)
            local = self.index[where] - (ends[n] - self.parts[n].shape[self.axis])
            out[before + (where,)] = self.parts[n].take(self.axis, local).data
        return out

    def take(self, axis, idx):
        if axis == self.axis:
            return _Joined(self.parts, self.axis, self.index[idx])
        return _Joined([p.take(axis, idx) for p in self.parts], self.axis, self.index)


def _joined_var(parts, axis):
    """One Var for parts end to end along axis, without reading them, or None if they are
    small enough (or of a kind) to be joined directly."""
    first = parts[0]
    shapes = {p.shape[:axis] + p.shape[axis + 1:] for p in parts}
    total = sum(int(np.prod(p.shape)) for p in parts)
    if total <= BLOCK or len(shapes) != 1 or any(p.kind not in "iuf" for p in parts):
        return None                             # np.concatenate reports shapes that differ
    shape = first.shape[:axis] + (sum(p.shape[axis] for p in parts),) + first.shape[axis + 1:]
    out = Var(first.dims, None, dict(first.attrs), first.dtype, first.fill, loader=_Joined(parts, axis),
              shape=shape, mem_dtype=np.result_type(*[p.mem_dtype for p in parts]))
    out.compression = dict(first.compression)
    return out


class _Picked:
    """Loader for var.take(axis, idx) that is not built until needed, for index lists that
    repeat (a 12-month climatology expanded to every time step)."""

    def __init__(self, var, axis, idx):
        self.var, self.axis, self.idx = var, axis, np.asarray(idx)

    def __call__(self):
        return np.take(self.var.data, self.idx, axis=self.axis)

    def take(self, axis, idx):
        if axis == self.axis:
            return _Picked(self.var, self.axis, self.idx[idx])
        return _Picked(self.var.take(axis, idx), self.axis, self.idx)


def _fieldwise(v: Var, parts, func, stat) -> Var:
    """_result(v, func(*parts)), put off until needed when the variable is large.
    func must work element by element and return float64."""
    if np.prod(v.shape) <= BLOCK:
        return _result(v, func(*parts), stat)
    dtype = np.dtype("float32" if v.mem_dtype == np.float32 else "float64")
    out = Var(v.dims, None, dict(v.attrs), dtype, None if v.mem_dtype.kind in "iub" else v.fill,
              loader=_Computed(lambda *p: func(*p).astype(dtype, copy=False), v.dims, v.shape, parts),
              shape=v.shape, mem_dtype=dtype)
    out.compression = dict(v.compression)
    return out


def binary(a: Data, b: Data, op: str, by_order=False, scalars=False) -> Data:
    """a <op> b for fields with matching names. b may have a single time step.

    by_order (CDO): if the names differ but both files hold the same number of
    fields, pair them in file order.
    """
    names = field_names if scalars else gridded_names
    fa, fb = names(a), names(b)
    pairs = [(n, n) for n in fa if n in fb]
    if not pairs and by_order and len(fa) == len(fb):
        pairs = list(zip(fa, fb))
    if not pairs:
        raise ToolError("the inputs have no variables in common")
    check_grid(a, b)
    out = a.copy()
    for na, nb in pairs:
        va, vb = a.vars[na], b.vars[nb]
        same = va.shape == vb.shape
        if same and va.dims != vb.dims:
            raise ToolError(f"dimensions of '{na}' and '{nb}' do not match")
        if not same:
            common = [d for d in va.dims if d in vb.dims]
            if not set(vb.dims) <= set(va.dims) or [d for d in vb.dims if d in common] != common or any(
                    vb.shape[i] not in (1, a.sizes[d]) for i, d in enumerate(vb.dims)):
                raise ToolError(f"shapes of '{na}' and '{nb}' do not match")

        def apply(x, y):
            other = y.data if x.shape == y.shape else _align(y, x)
            with np.errstate(all="ignore"):
                res = np.array(BINARY[op](x.data.astype("float64"), np.asarray(other, dtype="float64")))
            res[~np.isfinite(res)] = np.nan
            return res

        # parts are copies, so that reading them leaves no full-size cache in the inputs
        out.vars[na] = _fieldwise(va, [va.copy() if not va.loaded else va, vb], apply, op)
    return out


def by_month(data: Data, climatology: Data, op: str) -> Data:
    """ymonadd / ymonsub: combine every step with the step of the same month in climatology."""
    tdim, stamps = dates(data)
    months = [t[1] for t in dates(climatology)[1]]
    if len(set(months)) != len(months):
        raise ToolError("the second file must hold at most one time step per calendar month")
    absent = sorted({t[1] for t in stamps} - set(months))
    if absent:
        raise ToolError(f"the second file has no values for month(s) {', '.join(map(str, absent))}")
    cdim = dates(climatology)[0]
    index = np.array([months.index(t[1]) for t in stamps])
    matched = climatology.copy()
    for name, v in climatology.vars.items():
        if cdim not in v.dims:
            continue
        axis = v.dims.index(cdim)
        shape = v.shape[:axis] + (index.size,) + v.shape[axis + 1:]
        if name in field_names(climatology):
            matched.vars[name] = Var(v.dims, None, dict(v.attrs), v.dtype, v.fill,
                                     loader=_Picked(v, axis, index), shape=shape, mem_dtype=v.mem_dtype)
        else:
            matched.vars[name] = v.take(axis, index)
    return binary(data, _like_time(matched, data, cdim, tdim), op, by_order=True)


def _like_time(other: Data, ref: Data, cdim: str, tdim: str) -> Data:
    """other with the time dimension and time values of ref, so that the grids compare equal."""
    out = other.copy()
    for v in out.vars.values():
        v.dims = tuple(tdim if d == cdim else d for d in v.dims)
    name, target = find_time(out), find_time(ref)
    if name:
        del out.vars[name]
    out.vars[target] = ref.vars[target].copy()
    out.unlimited = set(ref.unlimited)
    return out


def time_relation(a: Data, b: Data, correlate: bool) -> Data:
    """timcor / timcovar: per grid cell, over the time steps where both inputs have a value.
    The covariance divides by n, as CDO does."""
    tdim, stamps = dates(a)
    other = dates(b)[0]
    fa, fb = gridded_names(a), gridded_names(b)
    fa = [n for n in fa if tdim in a.vars[n].dims]
    fb = [n for n in fb if other in b.vars[n].dims]
    if not fa or len(fa) != len(fb):
        raise ToolError("the two inputs need the same number of variables over time")
    check_grid(a, b)
    out = isel(a, tdim, slice(-1, None))
    for name, partner in zip(fa, fb):
        v, w = a.vars[name], b.vars[partner]
        axis = v.dims.index(tdim)
        x = np.asarray(v.data, dtype="float64")
        y = np.asarray(w.data, dtype="float64")
        if x.shape != y.shape:
            raise ToolError(f"'{name}' and '{partner}' differ in shape or number of time steps")
        valid = ~(np.isnan(x) | np.isnan(y))
        n = valid.sum(axis, keepdims=True)
        with np.errstate(all="ignore"):
            dx = np.where(valid, x - np.where(valid, x, 0).sum(axis, keepdims=True) / n, 0)
            dy = np.where(valid, y - np.where(valid, y, 0).sum(axis, keepdims=True) / n, 0)
            res = (dx * dy).sum(axis, keepdims=True) / n
            if correlate:
                res = res * n / np.sqrt((dx ** 2).sum(axis, keepdims=True) * (dy ** 2).sum(axis, keepdims=True))
                res = np.clip(res, -1, 1)               # NaN where a series is constant
                res[n < 2] = np.nan
        attrs = dict(v.attrs)
        if correlate:
            attrs["units"] = "1"
        else:
            units = [str(t.attrs.get("units", "")) for t in (v, w)]
            attrs["units"] = " ".join(u for u in units if u)
        out.vars[name] = Var(v.dims, res.astype("float32"), attrs, fill=-9999.0)
    return out


def index_box(data: Data, x1, x2, y1, y2) -> Data:
    """sellonlatidxbox: 1-based, inclusive indices; x1 > x2 wraps around in longitude."""
    ydim, xdim = horizontal_dims(data)
    nx, ny = data.sizes[xdim], data.sizes[ydim]
    if not (1 <= x1 <= nx and 1 <= x2 <= nx and 1 <= y1 <= ny and 1 <= y2 <= ny):
        raise ToolError(f"indices must be within 1..{nx} (x) and 1..{ny} (y)")
    xi = np.arange(x1 - 1, x2) if x1 <= x2 else np.r_[x1 - 1:nx, 0:x2]
    lo, hi = sorted((y1, y2))
    return isel(isel(data, ydim, np.arange(lo - 1, hi)), xdim, xi)


def map_fields(data: Data, func, scalars=False) -> Data:
    out = data.copy()
    for name in (field_names if scalars else gridded_names)(data):
        v = data.vars[name]

        def apply(x):
            with np.errstate(all="ignore"):
                res = np.array(func(x.data.astype("float64")), dtype="float64")
            res[~np.isfinite(res)] = np.nan
            return res

        out.vars[name] = _fieldwise(v, [v.copy() if not v.loaded else v], apply, "map")
    return out


def _inside_polygons(data: Data, shapefile):
    """(horizontal dimensions, boolean array): which cell centres the polygons contain."""
    import pvcdo_shape as shape

    lon_name, lat_name = lonlat(data)
    if not (lon_name and lat_name):
        raise ToolError("no longitude/latitude coordinates")
    features = shape.read_polygons(shapefile)
    vlon, vlat = data.vars[lon_name], data.vars[lat_name]
    lon, lat = vlon.data.astype(float), vlat.data.astype(float)
    if lon.ndim == 1 and lat.ndim == 1 and vlon.dims != vlat.dims:
        dims = (vlat.dims[0], vlon.dims[0])                    # regular grid
        inside = shape.mask_grid(lon, lat, features)
    elif lon.ndim == 1 and lat.ndim == 1:
        dims = vlon.dims                                       # one list of points
        inside = shape.mask_points(lon, lat, features)
    else:
        dims = horizontal_dims(data)                           # curvilinear (WRF ...)
        if lon.ndim == 3:
            lon, lat = lon[0], lat[0]
        inside = shape.mask_points(lon, lat, features)
    if not inside.any():
        raise ToolError("no grid points inside the polygons (do the shapefile and the data "
                        "use the same longitude/latitude coordinates?)")
    return dims, inside


def extract_by_mask(data: Data, shapefile) -> Data:
    """maskregion, then cut the grid down to the rows and columns that hold cells inside."""
    dims, inside = _inside_polygons(data, shapefile)
    out = mask_region(data, shapefile)
    for axis, dim in enumerate(dims):
        used = np.flatnonzero(inside.any(axis=tuple(a for a in range(inside.ndim) if a != axis)))
        index = np.arange(used[0], used[-1] + 1)
        lon_name = lonlat(out)[0]
        lon = out.vars[lon_name]
        # a region across the 0 meridian of a global 0..360 grid: take it as one piece
        if lon.dims == (dim,) and used.size < index.size:
            x = lon.data.astype(float)
            gap = int(np.argmax(np.diff(used))) if used.size > 1 else 0
            step = abs(x[1] - x[0])
            if x.size * step >= 360 - 1e-6 and used.size > 1 and used[0] == 0 and used[-1] == x.size - 1:
                east = np.arange(used[gap + 1], x.size)
                index = np.r_[east, np.arange(0, used[gap] + 1)]
                shifted = x.copy()
                shifted[east] -= 360
                out.vars[lon_name] = Var(lon.dims, shifted, {k: a for k, a in lon.attrs.items() if k != "bounds"})
                out.vars.pop(str(lon.attrs.get("bounds", "")), None)
        out = isel(out, dim, index)
    return out


def mask_region(data: Data, shapefile) -> Data:
    """Set every cell outside the polygons of a shapefile to missing (CDO maskregion)."""
    import sys

    dims, inside = _inside_polygons(data, shapefile)
    out, partial = data.copy(), []
    for name in field_names(data):
        v = data.vars[name]
        have = [d for d in dims if d in v.dims]
        if len(have) != len(dims):
            if have:
                partial.append(name)
            continue
        axes = [v.dims.index(d) for d in dims]
        keep = np.transpose(inside, np.argsort(axes))
        shape_ = [1] * v.data.ndim
        for a, n in zip(sorted(axes), keep.shape):
            shape_[a] = n
        res = np.where(keep.reshape(shape_), v.data.astype("float64"), np.nan)
        out.vars[name] = _result(v, res, "mask")
    if partial:
        print(f"pvcdo: warning: not masked (other grid): {', '.join(partial)}", file=sys.stderr)
    return out


# ------------------------------------------------------------------- regrid --
def grid_from_file(path):
    """(lon, lat) from a CDO grid description (lonlat or gaussian) or from a data file."""
    with open(path, "rb") as fh:
        head = fh.read(4096)
    if b"\0" in head or head[:3] == b"CDF" or head[1:4] == b"HDF":
        data = read(path)
        lon_name, lat_name = lonlat(data)
        if not lon_name or not lat_name or data.vars[lon_name].ndim != 1 or data.vars[lat_name].ndim != 1:
            raise ToolError(f"{path}: no one-dimensional longitude/latitude grid")
        return data.vars[lon_name].data.astype(float), data.vars[lat_name].data.astype(float)
    keys, key = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        if "=" in line:
            key, value = (part.strip() for part in line.split("=", 1))
            keys[key] = value
        elif line and key:                              # xvals / yvals run over several lines
            keys[key] += " " + line
    kind = keys.get("gridtype")
    if kind not in ("lonlat", "latlon", "gaussian"):
        raise ToolError(f"{path}: only lonlat and gaussian grid descriptions are supported, not '{kind}'")
    axes = []
    for axis in "xy":
        try:
            if axis + "vals" in keys:
                values = np.array(keys[axis + "vals"].split(), dtype=float)
            else:
                values = float(keys[axis + "first"]) + np.arange(int(keys[axis + "size"])) * float(keys[axis + "inc"])
        except (KeyError, ValueError) as exc:
            raise ToolError(f"{path}: needs {axis}vals, or {axis}size, {axis}first and {axis}inc") from exc
        if not values.size or values.size != int(keys.get(axis + "size", values.size)):
            raise ToolError(f"{path}: {axis}size does not match the number of values")
        axes.append(values)
    return axes[0], axes[1]


def describe_grid(data: Data) -> str:
    """The horizontal grid as a CDO grid description."""
    lon_name, lat_name = lonlat(data)
    if not lon_name or not lat_name or data.vars[lon_name].ndim != 1 or data.vars[lat_name].ndim != 1:
        raise ToolError("griddes: only one-dimensional longitude/latitude grids are supported")
    x, y = (data.vars[n].data.astype(float) for n in (lon_name, lat_name))
    lines = ["#", "# gridID 1", "#", "gridtype  = lonlat", f"gridsize  = {x.size * y.size}",
             f"xsize     = {x.size}", f"ysize     = {y.size}", f"xname     = {lon_name}",
             'xunits    = "degrees_east"', f"yname     = {lat_name}", 'yunits    = "degrees_north"']
    for axis, values in (("x", x), ("y", y)):
        step = np.diff(values)
        if values.size > 1 and np.allclose(step, step[0], rtol=0, atol=abs(step[0]) * 1e-5):
            lines += [f"{axis}first    = {values[0]:.10g}",
                      f"{axis}inc      = {(values[-1] - values[0]) / step.size:.10g}"]
        else:
            lines.append(f"{axis}vals     = " + " ".join(f"{v:.10g}" for v in values))
    return "\n".join(lines)


def set_grid(data: Data, spec: str) -> Data:
    """setgrid: replace the longitude and latitude values; the data stay as they are."""
    lon_name, lat_name = lonlat(data)
    if not lon_name or not lat_name or data.vars[lon_name].ndim != 1 or data.vars[lat_name].ndim != 1:
        raise ToolError("setgrid: needs one-dimensional longitude/latitude coordinates")
    out = data.copy()
    for name, values in zip((lon_name, lat_name), target_grid(spec)):
        v = out.vars[name]
        if values.size != v.shape[0]:
            raise ToolError(f"setgrid: the new grid has {values.size} values for '{name}', the data {v.shape[0]}")
        out.vars.pop(str(v.attrs.get("bounds", "")), None)          # they belonged to the old grid
        out.vars[name] = Var(v.dims, np.asarray(values, dtype=float),
                             {k: a for k, a in v.attrs.items() if k != "bounds"})
    return out


def remap_distance(data: Data, spec: str, neighbours: int = 4) -> Data:
    """remapdis: inverse-distance mean of the nearest source points (straight-line distance
    through the sphere, as CDO).
    Missing neighbours are left out. Points outside the source grid become missing."""
    from scipy.spatial import cKDTree
    lon_name, lat_name = lonlat(data)
    if not lon_name or not lat_name or data.vars[lon_name].ndim != 1 or data.vars[lat_name].ndim != 1:
        raise ToolError("remapdis needs a regular 1-D lon/lat source grid")
    ydim, xdim = horizontal_dims(data)
    new_lon, new_lat = target_grid(spec)
    src_x, src_y = (data.vars[n].data.astype(float) for n in (lon_name, lat_name))
    if not 1 <= neighbours <= src_x.size * src_y.size:
        raise ToolError("remapdis: the number of neighbours must be between 1 and the grid size")

    def sphere(lon, lat):
        lon, lat = (np.deg2rad(a).ravel() for a in np.meshgrid(lon, lat))
        return np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])

    chord, index = cKDTree(sphere(src_x, src_y)).query(sphere(new_lon, new_lat), k=neighbours)
    chord, index = chord.reshape(-1, neighbours), index.reshape(-1, neighbours)
    weight = np.where(chord < 1e-9, 0, 1 / np.maximum(chord, 1e-9))
    on_point = chord[:, 0] < 1e-9                              # the target is a source point
    weight[on_point] = 0
    weight[on_point, 0] = 1

    order = np.sort(src_x)                                     # which targets lie inside
    west, width = order[0], order[-1] - order[0]
    glob = order.size > 1 and width + np.max(np.diff(order)) >= 360 - 1e-6
    inside_x = np.ones(new_lon.size, bool) if glob else (new_lon - west) % 360 <= width + 1e-9
    inside_y = (new_lat >= src_y.min() - 1e-9) & (new_lat <= src_y.max() + 1e-9)
    inside = (inside_y[:, None] & inside_x[None]).ravel()

    fields = set(field_names(data))
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    for name, v in data.vars.items():
        if name in (lon_name, lat_name):
            attrs = {k: a for k, a in v.attrs.items() if k != "bounds"}
            out.vars[name] = Var(v.dims, new_lon if name == lon_name else new_lat, attrs)
        elif ydim not in v.dims and xdim not in v.dims:
            out.vars[name] = v.copy()
        elif name in fields and ydim in v.dims and xdim in v.dims:
            ay, ax = v.dims.index(ydim), v.dims.index(xdim)
            a = np.moveaxis(v.data.astype("float64"), (ay, ax), (-2, -1))
            picked = a.reshape(a.shape[:-2] + (-1,))[..., index]
            valid = np.isfinite(picked)
            total = (np.where(valid, picked, 0) * weight).sum(-1)
            norm = (valid * weight).sum(-1)
            with np.errstate(invalid="ignore", divide="ignore"):
                res = np.where((norm > 0) & inside, total / norm, np.nan)
            res = res.reshape(a.shape[:-2] + (new_lat.size, new_lon.size))
            out.vars[name] = _result(v, np.moveaxis(res, (-2, -1), (ay, ax)), "remap")
    return out


def target_grid(spec: str):
    """'r360x180' (global regular), 'lon0:lon1:dlon/lat0:lat1:dlat', one point
    'lon=38.5_lat=13.5', a CDO grid description file, or a NetCDF file whose grid is used."""
    if Path(spec).is_file():
        return grid_from_file(spec)
    try:
        if spec.startswith("lon="):
            m = re.fullmatch(r"lon=([^_,/]+)_lat=([^_,/]+)", spec)
            if not m:
                raise ToolError("remap to a point needs exactly one location: lon=LON_lat=LAT")
            lon, lat = np.array([float(m[1])]), np.array([float(m[2])])
        elif spec.startswith("r"):
            nx, ny = (int(x) for x in spec[1:].split("x"))
            lon = np.arange(nx) * 360.0 / nx
            lat = -90 + (np.arange(ny) + 0.5) * 180.0 / ny
        else:
            parts = [[float(x) for x in p.split(":")] for p in spec.split("/")]
            lon, lat = (a0 + np.arange(int(np.floor((a1 - a0) / d + 1e-9)) + 1) * d
                        for a0, a1, d in parts)
        if not lon.size or not lat.size:
            raise ValueError
    except (ValueError, ZeroDivisionError) as exc:
        raise ToolError(f"unsupported target grid '{spec}' (use rNXxNY or lon0:lon1:dlon/lat0:lat1:dlat)") from exc
    return lon, lat


def _bounds(data: Data, coordinate: str):
    """The CF cell bounds (n, 2) of a 1-D coordinate, or None."""
    v = data.vars[coordinate]
    bounds = data.vars.get(str(v.attrs.get("bounds", "")))
    if bounds is None or bounds.shape != (v.shape[0], 2):
        return None
    values = bounds.data.astype(float)
    return values if np.isfinite(values).all() else None


def _edges(centres, latitude=False):
    """Cell boundaries halfway between the centres of an increasing axis."""
    if centres.size < 2:
        raise ToolError("remapcon needs cells: at least two points in each direction, on both grids")
    mid = (centres[1:] + centres[:-1]) / 2
    edges = np.concatenate([[2 * centres[0] - mid[0]], mid, [2 * centres[-1] - mid[-1]]])
    return np.clip(edges, -90, 90) if latitude else edges


def _overlaps(src, dst, latitude, bounds=None):
    """(target, source) matrix: length shared by each pair of cells, in longitude degrees
    or in sine of latitude, so that the product of the two is proportional to area."""
    do = np.argsort(dst)
    d = _edges(dst[do], latitude)
    if bounds is None:                              # source cells: from the centres
        so = np.argsort(src)
        s = _edges(src[so], latitude)
        low, high = s[:-1], s[1:]
    else:                                           # source cells: as the file states them
        so = np.arange(src.size)
        first = bounds[:, 0]
        second = bounds[:, 1]
        if not latitude:                            # a cell crossing 0/360, e.g. 355 to 5
            second = first + (second - first + 180) % 360 - 180
        low, high = np.minimum(first, second), np.maximum(first, second)
    if latitude:
        d, low, high = (np.sin(np.deg2rad(np.clip(x, -90, 90))) for x in (d, low, high))
    w = 0
    for shift in ((0,) if latitude else (-720, -360, 0, 360, 720)):
        w = w + np.clip(np.minimum(d[1:, None], high[None] + shift)
                        - np.maximum(d[:-1, None], low[None] + shift), 0, None)
    out = np.zeros_like(w)
    out[np.ix_(do, so)] = w
    out[out < 1e-12] = 0
    return out


def _conservative(data: Data, new_lon, new_lat, lon_name, lat_name) -> Data:
    """First-order conservative remapping: area-weighted mean of the valid source cells."""
    ydim, xdim = horizontal_dims(data)
    wx = _overlaps(data.vars[lon_name].data.astype(float), new_lon, False, _bounds(data, lon_name))
    wy = _overlaps(data.vars[lat_name].data.astype(float), new_lat, True, _bounds(data, lat_name))
    ux, uy = np.where(wx.any(0))[0], np.where(wy.any(0))[0]
    if ux.size and uy.size:                       # read only the part of the source that is used
        data = isel(isel(data, ydim, uy), xdim, ux)
        wx, wy = wx[:, ux], wy[:, uy]
    fields = set(field_names(data))
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    for name, v in data.vars.items():
        if name in (lon_name, lat_name):
            attrs = {k: a for k, a in v.attrs.items() if k != "bounds"}
            out.vars[name] = Var(v.dims, new_lon if name == lon_name else new_lat, attrs)
        elif ydim not in v.dims and xdim not in v.dims:
            out.vars[name] = v.copy()
        elif name in fields and ydim in v.dims and xdim in v.dims:
            ay, ax = v.dims.index(ydim), v.dims.index(xdim)
            a = np.moveaxis(v.data.astype("float64"), (ay, ax), (-2, -1))
            valid = np.isfinite(a)
            total = wy @ np.where(valid, a, 0) @ wx.T
            area = wy @ valid.astype(float) @ wx.T
            with np.errstate(invalid="ignore", divide="ignore"):
                res = np.where(area > 0, total / area, np.nan)
            out.vars[name] = _result(v, np.moveaxis(res, (-2, -1), (ay, ax)), "remap")
    out.sizes
    return out


def remap(data: Data, spec: str, method: str) -> Data:
    """Bilinear ('bil'), nearest-neighbour ('nn') or conservative ('con') to a lon/lat grid.
    The source is a 1-D lon/lat grid, or a projected x/y grid that carries its CRS.

    Points outside the source grid become missing.
    """
    lon_name, lat_name = lonlat(data)
    if not lon_name or not lat_name or data.vars[lon_name].ndim != 1 or data.vars[lat_name].ndim != 1:
        if geo.crs_wkt(data):
            return geo.remap_projected(data, *target_grid(spec), method)
        raise ToolError("remapping needs a regular 1-D lon/lat source grid, or a projected grid with a CRS")
    ydim, xdim = horizontal_dims(data)
    new_lon, new_lat = target_grid(spec)
    if method == "con":
        return _conservative(data, new_lon, new_lat, lon_name, lat_name)
    src_x = data.vars[lon_name].data.astype(float)
    src_y = data.vars[lat_name].data.astype(float)

    def weights(src, dst, periodic):
        order = np.argsort(src)
        s = src[order]
        if s.size < 2:
            raise ToolError("source grid needs at least two points in each direction")
        if periodic:
            dst = s[0] + (dst - s[0]) % 360.0
            if s[-1] - s[0] + np.max(np.diff(s)) >= 360 - 1e-6:       # global: wrap around
                s = np.append(s, s[0] + 360)
                order = np.append(order, order[0])
        i = np.clip(np.searchsorted(s, dst, side="right") - 1, 0, s.size - 2)
        t = (dst - s[i]) / (s[i + 1] - s[i])
        outside = (t < -1e-9) | (t > 1 + 1e-9)
        t = np.clip(t, 0, 1)
        if method == "nn":
            t = np.round(t)
        return order[i], order[i + 1], t, outside

    x0, x1, tx, xout = weights(src_x, new_lon, True)
    y0, y1, ty, yout = weights(src_y, new_lat, False)
    # Only the source rows and columns that the target touches are needed. For a point that is
    # four values per field, so a large file on disk is not read as a whole.
    ux, uy = np.unique(np.concatenate([x0, x1])), np.unique(np.concatenate([y0, y1]))
    if ux.size < src_x.size or uy.size < src_y.size:
        data = isel(isel(data, ydim, uy), xdim, ux)
        x0, x1 = np.searchsorted(ux, x0), np.searchsorted(ux, x1)
        y0, y1 = np.searchsorted(uy, y0), np.searchsorted(uy, y1)
    fields = set(field_names(data))
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    for name, v in data.vars.items():
        if name in (lon_name, lat_name):
            attrs = {k: a for k, a in v.attrs.items() if k != "bounds"}
            values = new_lon if name == lon_name else new_lat
            out.vars[name] = Var(v.dims, values, attrs)
        elif ydim not in v.dims and xdim not in v.dims:
            out.vars[name] = v.copy()
        elif name in fields and ydim in v.dims and xdim in v.dims:
            ay, ax = v.dims.index(ydim), v.dims.index(xdim)
            a = np.moveaxis(v.data.astype("float64"), (ay, ax), (-2, -1))
            res = np.zeros(a.shape[:-2] + (new_lat.size, new_lon.size))
            for yi, wy in ((y0, 1 - ty), (y1, ty)):
                for xi, wx in ((x0, 1 - tx), (x1, tx)):
                    w = np.outer(wy, wx)
                    # a zero-weight neighbour must not spread its missing value
                    res += np.where(w == 0, 0.0, w * a[..., yi[:, None], xi[None, :]])
            res[..., yout, :] = np.nan
            res[..., :, xout] = np.nan
            out.vars[name] = _result(v, np.moveaxis(res, (-2, -1), (ay, ax)), "remap")
    out.sizes
    return out


# --------------------------------------------------------------- expressions --
_FUNCS = {"abs": np.abs, "sqrt": np.sqrt, "exp": np.exp, "log": np.log, "ln": np.log,
          "log10": np.log10, "sin": np.sin, "cos": np.cos, "tan": np.tan, "pow": np.power,
          "min": np.minimum, "max": np.maximum, "where": np.where}
_BIN = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply, ast.Div: np.divide,
        ast.Pow: np.power, ast.Mod: np.fmod}
_CMP = {ast.Lt: np.less, ast.LtE: np.less_equal, ast.Gt: np.greater,
        ast.GtE: np.greater_equal, ast.Eq: np.equal, ast.NotEq: np.not_equal}


def assign(data: Data, script: str) -> Data:
    """Run 'name=expression;...' statements. Parsed with ast; never eval()."""
    out = data.copy()
    for statement in filter(None, (s.strip() for s in script.split(";"))):
        try:
            tree = ast.parse(statement.replace("^", "**")).body
        except SyntaxError as exc:
            raise ToolError(f"cannot parse expression '{statement}'") from exc
        if len(tree) != 1 or not isinstance(tree[0], ast.Assign) or len(tree[0].targets) != 1 \
                or not isinstance(tree[0].targets[0], ast.Name):
            raise ToolError(f"expected 'name=expression', got '{statement}'")
        used: list = []

        def ev(node):
            if isinstance(node, ast.Constant) and type(node.value) in (int, float):
                return np.float64(node.value)
            if isinstance(node, ast.Name):
                if node.id not in out.vars:
                    raise ToolError(f"no such variable: {node.id}")
                used.append(out.vars[node.id])
                return node.id
            if isinstance(node, ast.BinOp) and type(node.op) in _BIN:
                return apply(_BIN[type(node.op)], node.left, node.right)
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
                return apply(np.negative if isinstance(node.op, ast.USub) else np.positive, node.operand)
            if isinstance(node, ast.Compare) and len(node.ops) == 1 and type(node.ops[0]) in _CMP:
                return apply(_CMP[type(node.ops[0])], node.left, node.comparators[0])
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                    and node.func.id in _FUNCS and not node.keywords:
                return apply(_FUNCS[node.func.id], *node.args)
            raise ToolError(f"unsupported syntax in '{statement}'")

        def value(x):
            """Resolve to (dims, array)."""
            if isinstance(x, str):
                return out.vars[x].dims, out.vars[x].data.astype("float64")
            return x if isinstance(x, tuple) else ((), x)

        def apply(func, *nodes):
            args = [value(ev(n)) for n in nodes]
            dims = max((a[0] for a in args), key=len)
            arrays = []
            for d, arr in args:
                if d and d != dims:
                    arr = _align(Var(d, arr), Var(dims, np.empty([out.sizes[x] for x in dims])))
                    if arr is None or not set(d) <= set(dims):
                        raise ToolError(f"dimensions do not match in '{statement}'")
                arrays.append(arr)
            with np.errstate(all="ignore"):
                res = np.asarray(func(*arrays))
                nan = np.zeros(res.shape, bool)
                for arr in arrays:                 # missing in -> missing out
                    if func is not np.where:
                        nan |= np.isnan(arr)
            res = res.astype("float64")
            res[nan | ~np.isfinite(res)] = np.nan
            return dims, res

        dims, result = value(ev(tree[0].value))
        like = max(used, key=lambda v: v.ndim) if used else None
        attrs = dict(like.attrs) if isinstance(tree[0].value, ast.Name) else (
            {k: like.attrs[k] for k in ("coordinates", "grid_mapping") if k in like.attrs} if like else {})
        out.vars[tree[0].targets[0].id] = Var(dims, np.array(result), attrs)
    return out


# ----------------------------------------------------------------- printing --
def describe(data: Data, with_values=False) -> str:
    lines = ["dimensions:"]
    lines += [f"    {d} = {n}" + ("  (unlimited)" if d in data.unlimited else "")
              for d, n in data.sizes.items()]
    lines.append("variables:")
    for name, v in data.vars.items():
        lines.append(f"    {v.dtype.name} {name}({', '.join(v.dims)})")
        lines += [f"        {name}:{k} = {a!r}" for k, a in v.attrs.items()]
        if with_values:
            lines.append("        values: " + np.array2string(v.data, threshold=200).replace("\n", "\n        "))
    lines.append("global attributes:")
    lines += [f"    :{k} = {a!r}" for k, a in data.attrs.items()]
    return "\n".join(lines)
