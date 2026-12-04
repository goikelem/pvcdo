"""In-memory data model, NetCDF I/O and CF time handling for the pvcdo CLI.

Uses xarray when it is installed (NetCDF-3/4, Zarr, single-grid GRIB). Without
xarray it falls back to scipy, which handles classic NetCDF-3 only.
Everything is loaded into memory.
"""
from __future__ import annotations

import datetime as _dt
import os
import re
import shutil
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
    if _have_xarray():
        return _read_xarray(p)
    return _read_scipy(p)


def _read_xarray(p: Path) -> Data:
    import xarray as xr
    kw = dict(decode_cf=False)
    try:
        with open(p, "rb") as fh:
            magic = fh.read(4)
    except (IsADirectoryError, PermissionError):
        magic = b""
    if p.is_dir() and p.suffix.lower() == ".zarr":
        ds = xr.open_zarr(p, **kw)
    elif magic == b"GRIB":
        import cfgrib
        parts = cfgrib.open_datasets(str(p), backend_kwargs={"indexpath": ""}, decode_times=False)
        if len(parts) != 1:
            raise ToolError(f"{p.name}: GRIB file holds {len(parts)} different grids/level types; "
                            "split it first or use the real cdo")
        ds = parts[0]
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
