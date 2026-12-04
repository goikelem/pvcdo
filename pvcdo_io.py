"""In-memory data model, NetCDF I/O and CF time handling for the pvcdo CLI.

NetCDF and Zarr are read with xarray when it is installed; without it scipy reads
classic NetCDF-3 only. GRIB needs cfgrib, GeoTIFF needs rasterio.
Everything is loaded into memory.
"""
from __future__ import annotations

import datetime as _dt
import importlib
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")


class ToolError(Exception):
    """An error to report to the user without a traceback."""


class Var:
    def __init__(self, dims, data, attrs=None, dtype=None, fill=None):
        self.dims = tuple(dims)
        self.data = np.asarray(data)
        self.attrs = dict(attrs or {})
        self.dtype = np.dtype(dtype) if dtype is not None else self.data.dtype
        self.fill = fill            # value that stands for NaN on disk

    def copy(self, data=None, dims=None):
        return Var(self.dims if dims is None else dims,
                   self.data.copy() if data is None else data,
                   dict(self.attrs), self.dtype, self.fill)


class Data:
    def __init__(self, variables=None, attrs=None, unlimited=()):
        self.vars: dict[str, Var] = dict(variables or {})
        self.attrs = dict(attrs or {})
        self.unlimited = set(unlimited)

    @property
    def sizes(self) -> dict:
        out: dict = {}
        for name, v in self.vars.items():
            for d, n in zip(v.dims, v.data.shape):
                if out.setdefault(d, n) != n:
                    raise ToolError(f"dimension '{d}' has conflicting sizes ({out[d]} and {n}, at '{name}')")
        return out

    def copy(self):
        return Data({k: v.copy() for k, v in self.vars.items()}, dict(self.attrs), set(self.unlimited))


# ------------------------------------------------------------------ CF decode --
def _plain(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return value


def decode(dims, raw, attrs) -> Var:
    """Apply _FillValue / missing_value / scale_factor / add_offset."""
    raw = np.asarray(raw)
    if raw.dtype.byteorder == ">":
        raw = raw.astype(raw.dtype.newbyteorder("="))
    attrs = {k: _plain(v) for k, v in attrs.items()}
    if raw.dtype.kind not in "iuf":
        return Var(dims, raw, attrs)
    fills = [attrs.pop(k) for k in ("_FillValue", "missing_value") if k in attrs]
    if str(attrs.pop("_Unsigned", "")).lower() == "true" and raw.dtype.kind == "i":
        raw = raw.view(raw.dtype.str.replace("i", "u"))
    scale, offset = attrs.pop("scale_factor", None), attrs.pop("add_offset", None)
    packed = scale is not None or offset is not None
    if not fills and not packed:
        return Var(dims, raw, attrs)
    data = raw.astype("float32" if raw.dtype == np.float32 and not packed else "float64")
    for f in fills:
        for x in np.ravel(f):
            data[raw == np.asarray(x).astype(raw.dtype)] = np.nan
    if scale is not None:
        data = data * np.ravel(scale)[0]
    if offset is not None:
        data = data + np.ravel(offset)[0]
    if packed:                              # written back unpacked
        for k in ("valid_range", "valid_min", "valid_max"):   # refer to packed values
            attrs.pop(k, None)
        return Var(dims, data, attrs, data.dtype, 9.969209968386869e36 if fills else None)
    return Var(dims, data, attrs, raw.dtype, np.ravel(fills[0])[0])


def encode(v: Var):
    """Return (array, attrs) ready for writing."""
    data, attrs = v.data, dict(v.attrs)
    if data.dtype.kind == "f":
        nan = np.isnan(data)
        target = v.dtype
        if target.kind in "iu":
            valid = data[~nan]
            if not np.all(valid == np.round(valid)):
                target = np.dtype("float64")
        if target.kind not in "iuf":
            target = data.dtype
        fill = v.fill
        if fill is None and nan.any():
            fill = 9.969209968386869e36 if target.kind == "f" else np.iinfo(target).min
        out = data.copy()
        if fill is not None:
            out[nan] = fill
            attrs["_FillValue"] = np.asarray(fill).astype(target)[()]
        data = out.astype(target)
    return data, attrs


# ----------------------------------------------------------------------- I/O --
def _have_xarray() -> bool:
    try:
        import xarray  # noqa: F401
        return True
    except ImportError:
        return False


def read(path) -> Data:
    p = Path(path).expanduser()
    if not p.exists():
        raise ToolError(f"no such file: {path}")
    if p.suffix.lower() in (".tif", ".tiff"):
        return _read_geotiff(p)
    if _is_grib(p):
        return _read_grib(p)
    if _have_xarray():
        return _read_xarray(p)
    return _read_scipy(p)


def _need(module, packages, what):
    try:
        return importlib.import_module(module)
    except Exception as exc:        # a missing native library is not always ImportError
        raise ToolError(f'{what} needs {packages}. Install with:\n'
                        f'  "{sys.executable}" -m pip install {packages}\n({exc})') from exc


def _is_grib(p: Path) -> bool:
    if p.is_dir():
        return False
    if p.suffix.lower() in (".grb", ".grib", ".grb2", ".grib2"):
        return True
    try:
        with open(p, "rb") as fh:
            return fh.read(4) == b"GRIB"
    except OSError:
        return False


def _read_xarray(p: Path) -> Data:
    import xarray as xr
    kw = dict(decode_cf=False)
    if p.is_dir() and p.suffix.lower() == ".zarr":
        ds = xr.open_zarr(p, **kw)
    else:
        ds = xr.open_dataset(p, **kw)
    try:
        out = Data(attrs={k: _plain(v) for k, v in ds.attrs.items()},
                   unlimited=ds.encoding.get("unlimited_dims", ()))
        for name, v in ds.variables.items():
            out.vars[str(name)] = decode(v.dims, v.values, v.attrs)
        return out
    finally:
        ds.close()


# ---------------------------------------------------------------------- GRIB --
def _read_grib(p: Path) -> Data:
    cfgrib = _need("cfgrib", "cfgrib eccodes", "GRIB")
    parts = cfgrib.open_datasets(str(p), backend_kwargs={"indexpath": ""}, decode_times=False)
    if not parts:
        raise ToolError(f"{p.name}: no readable GRIB messages")
    try:
        return merge_grib(parts)
    finally:
        for ds in parts:
            ds.close()


def merge_grib(parts) -> Data:
    """Combine cfgrib's one-dataset-per-level-type list.

    Dimensions with equal names but different values get _2, _3 ... suffixes, clashing
    variable names get the level type appended, scalar levels become a 'grib_level'
    attribute, and the valid time becomes a 'time' dimension of length 1.
    """
    out = Data()
    registry: dict = {}                 # dimension name -> coordinate values (or size)
    times = []
    for ds in parts:
        out.attrs.update({k: _plain(v) for k, v in ds.attrs.items()})
        variables = dict(ds.variables)
        coords = set(ds.coords)
        scalars = {n: variables.pop(n) for n in list(variables) if n in coords and not variables[n].dims}
        stamp = scalars.get("valid_time", scalars.get("time"))
        if stamp is not None:
            times.append((np.asarray(stamp.values).item(), dict(stamp.attrs)))
        level = ", ".join(f"{n}={np.asarray(v.values).item()}" for n, v in scalars.items()
                          if n not in ("time", "step", "valid_time"))

        rename = {}
        for v in variables.values():
            for dim, size in zip(v.dims, np.shape(v.values)):
                if dim in rename:
                    continue
                own = np.asarray(variables[dim].values) if dim in variables else np.arange(size)
                new, n = dim, 1
                while new in registry and not np.array_equal(registry[new], own):
                    n += 1
                    new = f"{dim}_{n}"
                registry[new] = own
                rename[dim] = new

        for name, v in variables.items():
            dims = tuple(rename[d] for d in v.dims)
            is_coord = name in coords
            new = rename.get(name, name)
            if is_coord and new in out.vars and out.vars[new].dims == dims:
                continue                                    # shared coordinate
            kind = str(v.attrs.get("GRIB_typeOfLevel", "level"))
            base, n = new, 1
            while new in out.vars:
                n += 1
                new = f"{base}_{kind}" if n == 2 else f"{base}_{kind}_{n - 1}"
            var = decode(dims, v.values, v.attrs)
            if level and not is_coord:
                var.attrs["grib_level"] = level
            out.vars[new] = var

    if times:
        if len({t for t, _ in times}) != 1:
            raise ToolError("GRIB messages have different valid times; split the file by time first")
        value, attrs = times[0]
        _add_time(out, value, attrs.get("units"), attrs.get("calendar", "proleptic_gregorian"))
    return out


def _add_time(data: Data, value, units, calendar) -> None:
    """Give every gridded field a leading time dimension of length 1."""
    if not units or "time" in data.sizes:
        return
    for name, v in data.vars.items():
        if len(v.dims) >= 2 and name not in ("latitude", "longitude", "lat", "lon"):
            v.data, v.dims = v.data[None, ...], ("time",) + v.dims
    data.vars["time"] = Var(("time",), np.array([value], dtype="float64"),
                            {"units": units, "calendar": calendar, "standard_name": "time"})
    data.unlimited.add("time")


# ------------------------------------------------------------------- GeoTIFF --
_FILE_DATE = re.compile(r"(?<!\d)((?:19|20)\d\d)[._-](0[1-9]|1[0-2])(?:[._-](0[1-9]|[12]\d|3[01]))?(?!\d)")


def _read_geotiff(p: Path) -> Data:
    """Read a (Geo)TIFF such as CHIRPS. A date in the file name becomes the time step."""
    rasterio = _need("rasterio", "rasterio", "GeoTIFF")
    with rasterio.open(p) as src:
        values = src.read().astype("float32")                 # (band, row, col)
        tr = src.transform
        if tr.b != 0 or tr.d != 0:
            raise ToolError(f"{p.name}: rotated GeoTIFF grids are not supported")
        if src.nodata is not None:
            values[values == np.float32(src.nodata)] = np.nan
        geographic = src.crs is None or bool(src.crs.is_geographic)
        x = tr.c + (np.arange(src.width) + 0.5) * tr.a
        y = tr.f + (np.arange(src.height) + 0.5) * tr.e
        names = list(src.descriptions or [])
        units = list(src.units or [])
    if y.size > 1 and y[0] > y[-1]:                            # south to north
        y, values = y[::-1], values[:, ::-1, :]
    xname, yname = ("lon", "lat") if geographic else ("x", "y")
    out = Data()
    out.vars[yname] = Var((yname,), y.copy(), {"units": "degrees_north"} if geographic else {})
    out.vars[xname] = Var((xname,), x, {"units": "degrees_east"} if geographic else {})
    for i, band in enumerate(values):
        name = (names[i] if i < len(names) else None) or f"band_{i + 1}"
        if name in out.vars:
            name = f"{name}_{i + 1}"
        unit = units[i] if i < len(units) else None
        out.vars[name] = Var((yname, xname), band.copy(), {"units": unit} if unit else {})
    found = _FILE_DATE.search(p.name)
    if found:
        try:
            day = _dt.date(int(found[1]), int(found[2]), int(found[3] or 1))
        except ValueError:
            return out
        _add_time(out, (day - _dt.date(1900, 1, 1)).days, "days since 1900-01-01", "standard")
    return out


def _read_scipy(p: Path) -> Data:
    from scipy.io import netcdf_file
    try:
        f = netcdf_file(str(p), "r", mmap=False, maskandscale=False)
    except (TypeError, ValueError, OSError) as exc:
        raise ToolError(f"{p.name}: cannot read without xarray (only NetCDF-3 is supported): {exc}") from exc
    with f:
        out = Data(attrs={k: _plain(v) for k, v in f._attributes.items()},
                   unlimited=[d for d, n in f.dimensions.items() if n is None])
        for name, v in f.variables.items():
            out.vars[name] = decode(v.dimensions, np.array(v.data), v._attributes)
    return out


def write(data: Data, path, overwrite=False, fmt=None) -> None:
    """Write atomically. fmt: None (default), 'classic' or 'netcdf4'."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise ToolError(f"{path} exists; use -O to overwrite")
    data.sizes                                  # validate before touching disk
    zarr = p.suffix.lower() == ".zarr"
    if zarr and not _have_xarray():
        raise ToolError("Zarr output needs xarray and zarr")
    if zarr and p.exists() and not (p / ".zgroup").exists() and not (p / "zarr.json").exists():
        raise ToolError(f"{path} exists and is not a Zarr store; refusing to replace it")
    if p.is_dir() and not zarr:
        raise ToolError(f"{path} is a directory")
    tmpdir = Path(tempfile.mkdtemp(prefix=".pvcdo-", dir=p.parent or "."))
    try:
        tmp = tmpdir / p.name
        if _have_xarray():
            _write_xarray(data, tmp, zarr, fmt)
        else:
            if fmt == "netcdf4":
                raise ToolError("NetCDF-4 output needs xarray with netCDF4 or h5netcdf")
            _write_scipy(data, tmp)
        if zarr and p.exists():
            shutil.rmtree(p)
        os.replace(tmp, p)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _write_xarray(data: Data, path: Path, zarr: bool, fmt) -> None:
    import xarray as xr
    variables, encoding = {}, {}
    for name, v in data.vars.items():
        arr, attrs = encode(v)
        variables[name] = xr.Variable(v.dims, arr, attrs)
        if "_FillValue" not in attrs:
            encoding[name] = {"_FillValue": None}
    ds = xr.Dataset(variables, attrs=data.attrs)
    if zarr:
        ds.to_zarr(path, mode="w")
        return
    kw = {}
    if fmt:
        kw["format"] = {"classic": "NETCDF3_64BIT", "netcdf4": "NETCDF4"}[fmt]
    unlimited = [d for d in data.unlimited if d in ds.dims]
    ds.to_netcdf(path, encoding=encoding, unlimited_dims=unlimited, **kw)


def _write_scipy(data: Data, path: Path) -> None:
    from scipy.io import netcdf_file
    sizes = data.sizes
    record = next((d for d in sizes if d in data.unlimited
                   and all(d not in v.dims or v.dims[0] == d for v in data.vars.values())), None)
    # scipy corrupts record data when the file also holds a scalar variable
    if any(not v.dims for v in data.vars.values()):
        record = None
    with netcdf_file(str(path), "w", version=2) as f:
        for k, v in data.attrs.items():
            setattr(f, k, v)
        # the record dimension has to be created first
        for d in sorted(sizes, key=lambda d: d != record):
            f.createDimension(d, None if d == record else sizes[d])
        for name, v in data.vars.items():
            arr, attrs = encode(v)
            if arr.dtype.kind == "b" or arr.dtype == np.int64:
                if arr.size and (arr.max() > 2**31 - 1 or arr.min() < -2**31):
                    arr = arr.astype("float64")
                else:
                    arr = arr.astype("int32")
                if "_FillValue" in attrs:
                    attrs["_FillValue"] = arr.dtype.type(attrs["_FillValue"])
            if arr.dtype.kind in "uOU" or arr.dtype == np.float16:
                raise ToolError(f"'{name}': type {arr.dtype} cannot be stored in NetCDF-3; install xarray + netCDF4")
            out = f.createVariable(name, arr.dtype if arr.dtype.kind != "S" else "c", v.dims)
            if v.dims:
                out[:] = arr
            else:
                out.data[...] = arr
            for k, a in attrs.items():
                setattr(out, k, a)


# ------------------------------------------------------------------- CF time --
_UNIT_SECONDS = {"second": 1, "sec": 1, "s": 1, "minute": 60, "min": 60,
                 "hour": 3600, "hr": 3600, "h": 3600, "day": 86400, "d": 86400}
_MONTH_DAYS = {"noleap": (31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31),
               "all_leap": (31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31),
               "360_day": (30,) * 12}
_CALENDARS = {"standard": None, "gregorian": None, "proleptic_gregorian": None, "": None,
              "noleap": "noleap", "365_day": "noleap", "all_leap": "all_leap",
              "366_day": "all_leap", "360_day": "360_day"}
_UNITS_RE = re.compile(r"^\s*(\w+?)s?\s+since\s+(-?\d+)-(\d+)-(\d+)"
                       r"(?:[ T_](\d+)(?::(\d+))?(?::(\d+(?:\.\d*)?))?)?\s*(?:Z|UTC|\+0?0(?::?00)?)?\s*$", re.I)


def _calendar(name):
    key = str(name or "").lower()
    if key not in _CALENDARS:
        raise ToolError(f"unsupported calendar '{name}'")
    return _CALENDARS[key]


def date_to_seconds(date, calendar=None) -> float:
    """(year, month, day, hour, minute, second) -> seconds on a continuous axis."""
    y, mo, d, h, mi, s = date
    cal = _calendar(calendar)
    if cal is None:
        days = _dt.date(y, mo, d).toordinal()
    else:
        months = _MONTH_DAYS[cal]
        days = y * sum(months) + sum(months[:mo - 1]) + d - 1
    return days * 86400 + h * 3600 + mi * 60 + s


def seconds_to_date(seconds, calendar=None):
    total = int(round(float(seconds)))
    days, rem = divmod(total, 86400)
    h, rem = divmod(rem, 3600)
    mi, s = divmod(rem, 60)
    cal = _calendar(calendar)
    if cal is None:
        date = _dt.date.fromordinal(days)
        return date.year, date.month, date.day, h, mi, s
    months = _MONTH_DAYS[cal]
    y, doy = divmod(days, sum(months))
    mo = 0
    while doy >= months[mo]:
        doy -= months[mo]
        mo += 1
    return y, mo + 1, doy + 1, h, mi, s


def parse_units(units):
    m = _UNITS_RE.match(str(units))
    if not m or m.group(1).lower() not in _UNIT_SECONDS:
        raise ToolError(f"unsupported time units '{units}'")
    ref = (int(m[2]), int(m[3]), int(m[4]), int(m[5] or 0), int(m[6] or 0), int(float(m[7] or 0)))
    return _UNIT_SECONDS[m.group(1).lower()], ref


def find_time(data: Data):
    """Name of the time variable (1-D with 'since' units, or WRF 'Times'), else None."""
    names = sorted(data.vars, key=lambda n: (n.lower() not in ("time", "valid_time", "xtime"), n))
    for n in names:
        v = data.vars[n]
        if v.data.ndim == 1 and " since " in str(v.attrs.get("units", "")) and "bnds" not in n.lower() \
                and "bounds" not in n.lower() and (n.lower() in ("time", "valid_time", "xtime") or v.dims[0] == n):
            return n
    if "Times" in data.vars and data.vars["Times"].data.dtype.kind == "S":
        return "Times"
    return None


def dates(data: Data):
    """(time dimension name, list of date tuples)."""
    name = find_time(data)
    if name is None:
        raise ToolError("no usable time coordinate found")
    v = data.vars[name]
    if name == "Times":
        out = []
        for row in v.data:
            text = (row.tobytes() if row.ndim else bytes(row)).decode()
            out.append(tuple(int(x) for x in re.findall(r"\d+", text)[:6]))
        return v.dims[0], out
    step, ref = parse_units(v.attrs["units"])
    cal = v.attrs.get("calendar")
    base = date_to_seconds(ref, cal)
    if not np.all(np.isfinite(v.data)):
        raise ToolError("time coordinate contains missing values")
    return v.dims[0], [seconds_to_date(base + float(x) * step, cal) for x in v.data]
