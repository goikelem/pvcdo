"""GeoTIFF reading and writing, and the coordinate reference system (CRS) of a grid.

The rule: a file keeps the projection it has. Nothing here moves data to another
CRS except remapbil, remapnn and remapcon, whose target grid is longitude/latitude.
The CRS travels as a CF grid-mapping variable ('crs'), as GDAL writes it.
"""
from __future__ import annotations

import datetime as _dt
import re
import sys
from pathlib import Path

import numpy as np

from pvcdo_io import Data, ToolError, Var, _add_time, _need, decode

CRS_NAME = "crs"
_WKT_KEYS = ("crs_wkt", "spatial_ref")
_FILE_DATE = re.compile(r"(?<!\d)((?:19|20)\d\d)[._-](0[1-9]|1[0-2])(?:[._-](0[1-9]|[12]\d|3[01]))?(?!\d)")
_COMPACT_DATE = re.compile(r"(?<!\d)((?:19|20)\d\d)(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?!\d)")    # 20260903
_BAND_DATE = re.compile(r"(.+)_(\d{4})-(\d\d)-(\d\d)(?:T(\d\d)(\d\d))?")                     # as written here


def warn(text) -> None:
    print(f"pvcdo: warning: {text}", file=sys.stderr)


# ----------------------------------------------------------------------- CRS --
def mapping_name(data: Data):
    """Name of the grid-mapping variable of this data, or None."""
    for v in data.vars.values():
        name = str(v.attrs.get("grid_mapping", "")).split(":")[0].strip()
        if name in data.vars:
            return name
    return next((n for n, v in data.vars.items()
                 if not v.dims and any(k in v.attrs for k in _WKT_KEYS)), None)


def crs_wkt(data: Data):
    name = mapping_name(data)
    if name:
        for key in _WKT_KEYS:
            if data.vars[name].attrs.get(key):
                return str(data.vars[name].attrs[key])
    return None


def mapping_var(wkt: str, geographic: bool) -> Var:
    """CF grid-mapping variable. pyproj, when installed, adds the CF projection parameters."""
    attrs = {}
    try:
        from pyproj import CRS
        with __import__("warnings").catch_warnings():
            __import__("warnings").simplefilter("ignore")
            attrs = {k: v for k, v in CRS.from_wkt(wkt).to_cf().items() if v is not None}
    except Exception:                       # pyproj missing, or a CRS CF cannot describe
        if geographic:
            attrs = {"grid_mapping_name": "latitude_longitude"}
    attrs["crs_wkt"] = attrs["spatial_ref"] = wkt
    return Var((), np.int32(0), attrs)


def same_crs(a: str, b: str) -> bool:
    if a == b:
        return True
    for module in ("pyproj", "rasterio.crs"):
        try:
            CRS = __import__(module, fromlist=["CRS"]).CRS
            return CRS.from_wkt(a) == CRS.from_wkt(b)
        except ImportError:
            continue
    return False


# ------------------------------------------------------------------- merging --
def is_raster(data: Data) -> bool:
    return str(data.source or "").lower().endswith((".tif", ".tiff")) or crs_wkt(data) is not None


def _label(data: Data, i: int) -> str:
    return Path(data.source).stem if data.source else f"input{i + 1}"


def check_same_grid(datasets) -> None:
    """Bands of one raster share size, position and CRS. Nothing is resampled to make them."""
    from pvcdo_ops import horizontal_dims
    first = datasets[0]
    dims = horizontal_dims(first)
    for i, other in enumerate(datasets[1:], 1):
        why = None
        a, b = crs_wkt(first), crs_wkt(other)
        if a and b and not same_crs(a, b):
            why = "another projection"
        elif horizontal_dims(other) != dims:
            why = "other axes (projected x/y against lon/lat)"
        else:
            for d in dims:
                x, y = first.vars[d].data, other.vars[d].data
                if x.shape != y.shape:
                    why = f"{y.size} instead of {x.size} cells along {d}"
                elif not np.allclose(x, y, rtol=0, atol=abs(x[-1] - x[0]) / max(x.size - 1, 1) * 0.01):
                    why = f"other {d} positions"
        if why:
            raise ToolError(f"merge: {_label(other, i)} is on a different grid than {_label(first, 0)} ({why}). "
                            "Merging never reprojects or resamples: leave that file out "
                            "(for example with a narrower pattern), or remap it to the common grid first")


def merge_layers(datasets) -> Data:
    """Stack rasters as separate layers. A band name used by several files with different
    values (such as band_1) is replaced by the file name."""
    from pvcdo_ops import field_names, merge
    from pvcdo_io import find_time
    check_same_grid(datasets)
    parts = [d.copy() for d in datasets]
    stamps = [d.vars[find_time(d)].data.tolist() + [d.vars[find_time(d)].attrs.get("units")]
              if find_time(d) else None for d in parts]
    if len({str(s) for s in stamps if s}) > 1:             # several dates: layers, not time steps
        for d in parts:
            t = find_time(d)
            if not t:
                continue
            dim = d.vars[t].dims[0]
            if d.sizes[dim] != 1:
                raise ToolError("merge: an input holds several time steps; use mergetime")
            del d.vars[t]
            for v in d.vars.values():
                if dim in v.dims:
                    v.data, v.dims = np.take(v.data, 0, axis=v.dims.index(dim)), \
                        tuple(x for x in v.dims if x != dim)
            d.unlimited.discard(dim)
    seen, clash = {}, set()
    for d in parts:
        for n in field_names(d):
            v = d.vars[n]
            if n in seen and not (seen[n].shape == v.shape and np.array_equal(
                    seen[n].data, v.data, equal_nan=v.kind == "f")):
                clash.add(n)
            seen.setdefault(n, v)
    used = set()
    for i, d in enumerate(parts):
        single = len(field_names(d)) == 1
        renamed = {}
        for n in field_names(d):
            if n in clash:
                new = _label(d, i) if single else f"{_label(d, i)}_{n}"
                base, k = new, 2
                while new in used:
                    new, k = f"{base}_{k}", k + 1
                used.add(new)
                renamed[n] = new
        d.vars = {renamed.get(n, n): v for n, v in d.vars.items()}
    return merge(parts)


# ------------------------------------------------------------------- reading --
def read_geotiff(p: Path) -> Data:
    """Read a (Geo)TIFF as stored: same CRS, same data type. A date in the file name
    becomes the time step."""
    rasterio = _need("rasterio", "rasterio", "GeoTIFF")
    with rasterio.open(p) as src:
        values = src.read()                                     # (band, row, col)
        tr = src.transform
        if tr.b != 0 or tr.d != 0:
            raise ToolError(f"{p.name}: rotated GeoTIFF grids are not supported")
        nodata = src.nodata
        crs = src.crs
        wkt = crs.to_wkt() if crs else None
        geographic = bool(crs and crs.is_geographic)
        linear = None if not crs or geographic else getattr(crs, "linear_units", None)
        x = tr.c + (np.arange(src.width) + 0.5) * tr.a
        y = tr.f + (np.arange(src.height) + 0.5) * tr.e
        names = list(src.descriptions or [])
        units = list(src.units or [])
        scales = list(getattr(src, "scales", None) or [])
        offsets = list(getattr(src, "offsets", None) or [])
    if y.size > 1 and y[0] > y[-1]:                              # south to north, as GDAL's NetCDF
        y, values = y[::-1], values[:, ::-1, :]
    if not crs:
        # No CRS is invented. Degrees are only named so when the numbers can be nothing else.
        ungeoreferenced = (tr.a, tr.c, tr.e, tr.f) == (1, 0, 1, 0)       # plain pixel numbers
        geographic = bool(not ungeoreferenced and x.min() >= -180 and x.max() <= 360
                          and y.min() >= -90 and y.max() <= 90)
        warn(f"{p.name} has no CRS; none is assigned"
             + (" (coordinates look like longitude/latitude)" if geographic else ""))
    xname, yname = ("lon", "lat") if geographic else ("x", "y")
    if geographic:
        yattrs = {"standard_name": "latitude", "units": "degrees_north"}
        xattrs = {"standard_name": "longitude", "units": "degrees_east"}
    elif crs:
        unit = {"metre": "m", "meter": "m"}.get(str(linear).lower(), str(linear) if linear else "m")
        yattrs = {"standard_name": "projection_y_coordinate", "units": unit}
        xattrs = {"standard_name": "projection_x_coordinate", "units": unit}
    else:
        yattrs, xattrs = {}, {}
    out = Data()
    out.vars[yname] = Var((yname,), y.copy(), yattrs)
    out.vars[xname] = Var((xname,), x, xattrs)
    if wkt:
        out.vars[CRS_NAME] = mapping_var(wkt, geographic)
    for i, band in enumerate(values):
        name = (names[i] if i < len(names) else None) or f"band_{i + 1}"
        name = name.replace("/", "_")
        if name in out.vars:
            name = f"{name}_{i + 1}"
        attrs = {}
        if i < len(units) and units[i]:
            attrs["units"] = units[i]
        if wkt:
            attrs["grid_mapping"] = CRS_NAME
        if nodata is not None:
            attrs["_FillValue"] = np.asarray(nodata).astype(band.dtype)[()] \
                if band.dtype.kind == "f" or float(nodata).is_integer() else nodata
        scale = scales[i] if i < len(scales) else 1.0
        offset = offsets[i] if i < len(offsets) else 0.0
        if scale != 1.0 or offset != 0.0:
            attrs["scale_factor"], attrs["add_offset"] = scale, offset
        out.vars[name] = decode((yname, xname), band.copy(), attrs)
    if _time_from_bands(out):
        return out
    found = _FILE_DATE.search(p.name) or _COMPACT_DATE.search(p.name)
    if found:
        try:
            day = _dt.date(int(found[1]), int(found[2]), int(found[3] or 1))
        except ValueError:
            return out
        _add_time(out, (day - _dt.date(1900, 1, 1)).days, "days since 1900-01-01", "standard")
    return out


def _time_from_bands(data: Data) -> bool:
    """Bands named NAME_YYYY-MM-DD become NAME(time, y, x), so dates survive a GeoTIFF."""
    groups: dict = {}                       # NAME -> [(days, band name), ...]
    bands = [n for n, v in data.vars.items() if v.ndim == 2]
    for n in bands:
        m = _BAND_DATE.fullmatch(n)
        if not m:
            return False
        try:
            when = _dt.datetime(*(int(x or 0) for x in m.groups()[1:]))
        except ValueError:
            return False
        groups.setdefault(m[1], []).append(((when - _dt.datetime(1900, 1, 1)).total_seconds() / 86400, n))
    axes = {tuple(d for d, _ in g) for g in groups.values()}
    if len(axes) != 1 or len(set(next(iter(axes)))) != len(next(iter(axes))):
        return False                        # no bands, or the names do not share one time axis
    if any(name in data.vars for name in (*groups, "time")):
        return False
    for name, g in groups.items():
        parts = [data.vars.pop(n) for _, n in g]
        first = parts[0]
        data.vars[name] = Var(("time",) + first.dims, np.stack([v.data for v in parts]), first.attrs,
                              first.dtype, first.fill)
    data.vars["time"] = Var(("time",), np.array(next(iter(axes)), dtype="float64"),
                            {"units": "days since 1900-01-01", "calendar": "standard", "standard_name": "time"})
    data.unlimited.add("time")
    return True


# ------------------------------------------------------------------- writing --
def _pixel(values, name):
    """(first centre, step) of an evenly spaced axis."""
    v = np.asarray(values, dtype="float64")
    if v.size < 2:
        raise ToolError(f"GeoTIFF output: '{name}' needs at least two points to define the pixel size")
    d = np.diff(v)
    step = (v[-1] - v[0]) / (v.size - 1)
    if step == 0 or not np.allclose(d, step, rtol=0, atol=abs(step) * 1e-3):
        raise ToolError(f"GeoTIFF output: '{name}' is not evenly spaced")
    return v[0], step


def write_geotiff(data: Data, path: Path) -> None:
    """Every gridded field (and each of its time steps or levels) becomes one band.
    The CRS is the one the data carries; data without one is written without one."""
    rasterio = _need("rasterio", "rasterio", "GeoTIFF")
    from pvcdo_ops import field_names, horizontal_dims, lonlat
    from pvcdo_io import dates, find_time
    try:
        ydim, xdim = horizontal_dims(data)
    except ToolError as exc:
        raise ToolError(f"GeoTIFF output needs a gridded field ({exc})") from exc
    lon, lat = lonlat(data)
    xname = xdim if xdim in data.vars else lon
    yname = ydim if ydim in data.vars else lat
    if not xname or not yname or data.vars[xname].ndim != 1 or data.vars[yname].ndim != 1:
        raise ToolError("GeoTIFF output needs a regular grid with 1-D coordinates (not curvilinear)")
    x0, dx = _pixel(data.vars[xname].data, xname)
    y0, dy = _pixel(data.vars[yname].data, yname)

    bands, names, units, skipped = [], [], [], []
    for name in field_names(data):
        v = data.vars[name]
        if ydim not in v.dims or xdim not in v.dims or v.kind not in "iufb":
            if v.ndim >= 2 and v.kind in "iufb":
                raise ToolError(f"GeoTIFF output: '{name}' ({'/'.join(v.dims)}) is on another grid than "
                                f"{ydim}/{xdim}, and a GeoTIFF holds one grid. Leave it out (for example "
                                f"with delname,{name}) or write NetCDF")
            skipped.append(name)
            continue
        a = np.moveaxis(v.data, (v.dims.index(ydim), v.dims.index(xdim)), (-2, -1))
        planes = a.reshape((-1,) + a.shape[-2:])
        labels = [str(k + 1) for k in range(len(planes))]
        t = find_time(data)
        dated = bool(t) and v.dims[0] == data.vars[t].dims[0] and len(planes) == v.shape[0]
        if dated:
            stamps = dates(data)[1]
            labels = ["%04d-%02d-%02d" % s[:3] + ("T%02d%02d" % s[3:5] if any(s[3:]) else "") for s in stamps]
        for k, plane in enumerate(planes):
            bands.append((plane[::-1] if dy > 0 else plane, v))    # north-up
            names.append(name if len(planes) == 1 and not dated else f"{name}_{labels[k]}")
            units.append(str(v.attrs.get("units", "")))
    if not bands:
        raise ToolError("GeoTIFF output: no gridded numeric field")
    if skipped:
        warn(f"not written to GeoTIFF: {', '.join(skipped)}")

    # one data type and one nodata value for the file
    types = []
    for plane, v in bands:
        t = v.dtype
        if plane.dtype.kind == "f" and t.kind in "iu":
            ok = plane[~np.isnan(plane)]
            if not np.all(ok == np.round(ok)):
                t = np.dtype("float64")
        types.append(t)
    dtype = np.result_type(*types)
    if dtype.kind == "b":
        dtype = np.dtype("uint8")
    missing = any(p.dtype.kind == "f" and np.isnan(p).any() for p, _ in bands)
    fills = {float(v.fill) for _, v in bands if v.fill is not None}
    nodata = fills.pop() if len(fills) == 1 else None
    if nodata is not None and dtype.kind in "iu":
        info = np.iinfo(dtype)
        if not (info.min <= nodata <= info.max and nodata == int(nodata)):
            nodata = None
    if nodata is None and missing:
        nodata = np.nan if dtype.kind == "f" else float(np.iinfo(dtype).min if dtype.kind == "i"
                                                        else np.iinfo(dtype).max)
    wkt = crs_wkt(data)
    north = y0 + (len(data.vars[yname].data) - 1) * dy if dy > 0 else y0
    height, width = bands[0][0].shape
    transform = rasterio.Affine(dx, 0, x0 - dx / 2, 0, -abs(dy), north + abs(dy) / 2)
    with rasterio.open(path, "w", driver="GTiff", height=height, width=width, count=len(bands),
                       dtype=dtype.name, transform=transform, nodata=nodata,
                       crs=rasterio.crs.CRS.from_wkt(wkt) if wkt else None) as dst:
        for i, (plane, _) in enumerate(bands, 1):
            if nodata is not None and plane.dtype.kind == "f":
                plane = np.where(np.isnan(plane), nodata, plane)
            dst.write(plane.astype(dtype), i)
            dst.set_band_description(i, names[i - 1])
            if units[i - 1]:
                dst.set_band_unit(i, units[i - 1])


# ------------------------------------------------------ projected -> lon/lat --
def _to_source(wkt, lon, lat):
    """Longitude/latitude (WGS 84) -> coordinates of the CRS given by wkt."""
    try:
        from pyproj import CRS, Transformer
        return Transformer.from_crs("EPSG:4326", CRS.from_wkt(wkt), always_xy=True).transform(lon, lat)
    except ImportError:
        rasterio = _need("rasterio", "rasterio (or pyproj)", "Reprojection")
        from rasterio.warp import transform
        x, y = transform("EPSG:4326", rasterio.crs.CRS.from_wkt(wkt), lon.ravel(), lat.ravel())
        return np.reshape(x, lon.shape), np.reshape(y, lat.shape)


def _wgs84() -> Var:
    try:
        from pyproj import CRS
        wkt = CRS.from_epsg(4326).to_wkt()
    except ImportError:
        wkt = _need("rasterio", "rasterio (or pyproj)", "Reprojection").crs.CRS.from_epsg(4326).to_wkt()
    return mapping_var(wkt, True)


def remap_projected(data: Data, new_lon, new_lat, method: str) -> Data:
    """remapbil / remapnn / remapcon from a projected (x, y) grid to a longitude/latitude grid."""
    from pvcdo_ops import _edges, _result, field_names, horizontal_dims
    wkt = crs_wkt(data)
    ydim, xdim = horizontal_dims(data)
    if ydim not in data.vars or xdim not in data.vars:
        raise ToolError("remapping a projected grid needs its x and y coordinates")
    src_x, src_y = (data.vars[n].data.astype("float64") for n in (xdim, ydim))
    if src_x.size < 2 or src_y.size < 2:
        raise ToolError("source grid needs at least two points in each direction")
    ox, oy = np.argsort(src_x), np.argsort(src_y)
    sx, sy = src_x[ox], src_y[oy]

    if method == "con":
        lon_e, lat_e = _edges(new_lon), _edges(new_lat, True)
        # sample points, equally spaced in area, in every target cell
        cx, cy = _to_source(wkt, *np.meshgrid(new_lon, new_lat))
        span = max(np.nanmedian(np.abs(np.diff(cx, axis=1))) if new_lon.size > 1 else 0,
                   np.nanmedian(np.abs(np.diff(cy, axis=0))) if new_lat.size > 1 else 0)
        cell = min(np.median(np.diff(sx)), np.median(np.diff(sy)))
        k = int(np.clip(np.ceil(4 * span / cell), 8, 32))
        if new_lon.size * new_lat.size * k * k > 3e8:
            raise ToolError("remapcon: target grid is too large for this projected source; "
                            "use a smaller area or remapbil")
        f = (np.arange(k) + 0.5) / k
        lons = (lon_e[:-1, None] + np.diff(lon_e)[:, None] * f)              # (nx, k)
        se = np.sin(np.deg2rad(lat_e))
        lats = np.rad2deg(np.arcsin(se[:-1, None] + np.diff(se)[:, None] * f))   # (ny, k)
        xe, ye = _edges(sx), _edges(sy)

        def samples(j):                     # source cell of every sample of target row j
            px, py = _to_source(wkt, *np.meshgrid(lons.ravel(), lats[j]))
            xi = np.searchsorted(xe, px, side="right") - 1
            yi = np.searchsorted(ye, py, side="right") - 1
            inside = (xi >= 0) & (xi < sx.size) & (yi >= 0) & (yi < sy.size)
            shape = (k, new_lon.size, k)
            return [z.reshape(shape).transpose(1, 0, 2).reshape(new_lon.size, -1)
                    for z in (np.where(inside, yi, 0), np.where(inside, xi, 0), inside)]
        rows = [samples(j) for j in range(new_lat.size)]

        def resample(a):
            res = np.full(a.shape[:-2] + (new_lat.size, new_lon.size), np.nan)
            for j, (yi, xi, inside) in enumerate(rows):
                got = a[..., yi, xi]
                valid = inside & np.isfinite(got)
                n = valid.sum(-1)
                with np.errstate(invalid="ignore"):
                    res[..., j, :] = np.where(n > 0, np.where(valid, got, 0).sum(-1) / n, np.nan)
            return res
    else:
        px, py = _to_source(wkt, *np.meshgrid(new_lon, new_lat))

        def locate(s, d):
            i = np.clip(np.searchsorted(s, d, side="right") - 1, 0, s.size - 2)
            with np.errstate(invalid="ignore"):
                t = (d - s[i]) / (s[i + 1] - s[i])
            out = ~((t >= -1e-9) & (t <= 1 + 1e-9))
            t = np.clip(np.nan_to_num(t), 0, 1)
            return i, np.round(t) if method == "nn" else t, out
        xi, tx, xout = locate(sx, px)
        yi, ty, yout = locate(sy, py)

        def resample(a):
            res = np.zeros(a.shape[:-2] + px.shape)
            for j, wy in ((yi, 1 - ty), (yi + 1, ty)):
                for i, wx in ((xi, 1 - tx), (xi + 1, tx)):
                    w = wy * wx
                    res += np.where(w == 0, 0.0, w * a[..., j, i])
            res[..., xout | yout] = np.nan
            return res

    old_mapping = mapping_name(data)
    fields = set(field_names(data))
    out = Data(attrs=dict(data.attrs), unlimited=set(data.unlimited))
    out.vars["lat"] = Var(("lat",), new_lat, {"standard_name": "latitude", "units": "degrees_north"})
    out.vars["lon"] = Var(("lon",), new_lon, {"standard_name": "longitude", "units": "degrees_east"})
    out.vars[CRS_NAME] = _wgs84()
    for name, v in data.vars.items():
        if name in (xdim, ydim, old_mapping):
            continue
        if ydim not in v.dims and xdim not in v.dims:
            out.vars[name] = v.copy()
        elif name in fields and ydim in v.dims and xdim in v.dims:
            ay, ax = v.dims.index(ydim), v.dims.index(xdim)
            a = np.moveaxis(v.data.astype("float64"), (ay, ax), (-2, -1))[..., oy, :][..., ox]
            res = _result(v, np.moveaxis(resample(a), (-2, -1), (ay, ax)), "remap")
            res.dims = tuple({ydim: "lat", xdim: "lon"}.get(d, d) for d in v.dims)
            res.attrs["grid_mapping"] = CRS_NAME
            res.attrs.pop("coordinates", None)
            out.vars[name] = res
    if not np.any([np.isfinite(out.vars[n].data).any() for n in fields if n in out.vars]):
        warn("the target grid does not overlap the data: every value is missing")
    return out
