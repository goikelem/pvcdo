"""In-memory data model, NetCDF I/O and CF time handling for the pvcdo CLI.

NetCDF and Zarr are read with xarray when it is installed; without it scipy reads
classic NetCDF-3 only. GRIB needs cfgrib, GeoTIFF needs rasterio.
Everything is loaded into memory.
"""
from __future__ import annotations

import datetime as _dt
import importlib
import importlib.util
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

VERSION = "2.0.0.dev1"                 # keep equal to pyproject.toml


class ToolError(Exception):
    """An error to report to the user without a traceback."""


class Var:
    """One variable. The values may be read on first use (see _Lazy), so questions about
    shape, kind or dimensions never touch the disk."""

    def __init__(self, dims, data=None, attrs=None, dtype=None, fill=None, *,
                 loader=None, shape=None, mem_dtype=None, ondisk=None):
        self.dims = tuple(dims)
        self.attrs = dict(attrs or {})
        self._loader = loader
        if loader is None or data is not None:
            arr = np.asarray(data)
            self._data, self._shape, self._mem = arr, arr.shape, arr.dtype
            self._loader = None
        else:
            self._data, self._shape, self._mem = None, tuple(shape), np.dtype(mem_dtype)
        self.dtype = np.dtype(dtype) if dtype is not None else self._mem
        self.fill = fill            # value that stands for NaN on disk
        self.ondisk = np.dtype(ondisk) if ondisk is not None else self.dtype
        self.compression = {}       # zlib settings of the file it was read from

    @property
    def data(self):
        if self._data is None:
            arr = np.asarray(self._loader())
            self._data, self._shape, self._mem, self._loader = arr, arr.shape, arr.dtype, None
        return self._data

    @data.setter
    def data(self, value):
        arr = np.asarray(value)
        self._data, self._shape, self._mem, self._loader = arr, arr.shape, arr.dtype, None

    @property
    def shape(self):
        return self._shape

    @property
    def ndim(self):
        return len(self._shape)

    @property
    def kind(self):
        """numpy kind of the values in memory ('f', 'i', 'S' ...)."""
        return self._mem.kind

    @property
    def mem_dtype(self):
        """numpy dtype of the values in memory, without reading them."""
        return self._mem

    @property
    def loaded(self):
        return self._data is not None

    def _keep(self, other):
        other.compression = dict(self.compression)
        return other

    def copy(self, data=None, dims=None):
        dims = self.dims if dims is None else dims
        if data is None and self._data is None:         # still on disk: share the reader
            return self._keep(Var(dims, None, dict(self.attrs), self.dtype, self.fill, loader=self._loader,
                       shape=self._shape, mem_dtype=self._mem, ondisk=self.ondisk))
        return self._keep(Var(dims, self.data.copy() if data is None else data,
                   dict(self.attrs), self.dtype, self.fill, ondisk=self.ondisk))

    def take(self, axis, idx):
        """Values at idx along axis. Reads only those values when the variable is still on disk."""
        idx = np.asarray(idx)
        if self._data is None and hasattr(self._loader, "take"):
            shape = list(self._shape)
            shape[axis] = idx.size
            return self._keep(Var(self.dims, None, dict(self.attrs), self.dtype, self.fill,
                       loader=self._loader.take(axis, idx), shape=shape,
                       mem_dtype=self._mem, ondisk=self.ondisk))
        return self._keep(Var(self.dims, np.take(self.data, idx, axis=axis), dict(self.attrs),
                   self.dtype, self.fill, ondisk=self.ondisk))


class Data:
    def __init__(self, variables=None, attrs=None, unlimited=()):
        self.vars: dict[str, Var] = dict(variables or {})
        self.attrs = dict(attrs or {})
        self.unlimited = set(unlimited)
        self.source = None                  # file this was read from, if any
        self.flavour = None                 # NetCDF format to write, taken from the first input

    @property
    def sizes(self) -> dict:
        out: dict = {}
        for name, v in self.vars.items():
            for d, n in zip(v.dims, v.shape):
                if out.setdefault(d, n) != n:
                    raise ToolError(f"dimension '{d}' has conflicting sizes ({out[d]} and {n}, at '{name}')")
        return out

    def copy(self):
        out = Data({k: v.copy() for k, v in self.vars.items()}, dict(self.attrs), set(self.unlimited))
        out.source = self.source
        return out


# ------------------------------------------------------------------ CF decode --
def _plain(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return value


class _Plan:
    """What decoding does to a variable, worked out from its type and attributes alone."""


def decode_plan(raw_dtype, attrs) -> _Plan:
    """_FillValue / missing_value / scale_factor / add_offset / _Unsigned, without any values."""
    p = _Plan()
    raw_dtype = np.dtype(raw_dtype)
    if raw_dtype.byteorder == ">":
        raw_dtype = raw_dtype.newbyteorder("=")
    p.attrs = attrs = {k: _plain(v) for k, v in attrs.items()}
    p.trivial = raw_dtype.kind not in "iuf"
    p.unsigned, p.fills, p.scale, p.offset, p.packed = False, [], None, None, False
    p.native = raw_dtype
    p.mem, p.dtype, p.fill = raw_dtype, None, None
    if p.trivial:
        return p
    p.fills = [attrs.pop(k) for k in ("_FillValue", "missing_value") if k in attrs]
    if str(attrs.pop("_Unsigned", "")).lower() == "true" and raw_dtype.kind == "i":
        p.unsigned = True
        p.native = raw_dtype = np.dtype(raw_dtype.str.replace("i", "u"))
        p.mem = raw_dtype
    p.scale, p.offset = attrs.pop("scale_factor", None), attrs.pop("add_offset", None)
    p.packed = p.scale is not None or p.offset is not None
    if not p.fills and not p.packed:
        return p
    p.mem = np.dtype("float32" if raw_dtype == np.float32 and not p.packed else "float64")
    if p.packed:                            # written back unpacked
        for k in ("valid_range", "valid_min", "valid_max"):   # refer to packed values
            attrs.pop(k, None)
        p.dtype, p.fill = p.mem, (9.969209968386869e36 if p.fills else None)
    else:
        p.dtype, p.fill = raw_dtype, np.ravel(p.fills[0])[0]
    return p


def decode_apply(raw, p: _Plan):
    raw = np.asarray(raw)
    if raw.dtype.byteorder == ">":
        raw = raw.astype(raw.dtype.newbyteorder("="))
    if p.trivial:
        return raw
    if p.unsigned:
        raw = raw.view(p.native)
    if not p.fills and not p.packed:
        return raw
    data = raw.astype(p.mem)
    for f in p.fills:
        for x in np.ravel(f):
            data[raw == np.asarray(x).astype(raw.dtype)] = np.nan
    if p.scale is not None:
        data = data * np.ravel(p.scale)[0]
    if p.offset is not None:
        data = data + np.ravel(p.offset)[0]
    return data


def decode(dims, raw, attrs) -> Var:
    """Apply _FillValue / missing_value / scale_factor / add_offset."""
    raw = np.asarray(raw)
    p = decode_plan(raw.dtype, attrs)
    data = decode_apply(raw, p)
    return Var(dims, data, p.attrs, p.dtype, p.fill, ondisk=raw.dtype)


class _Lazy:
    """Reads and decodes one variable of an open xarray dataset when asked."""

    def __init__(self, var, plan):
        self.var, self.plan = var, plan

    def __call__(self):
        return decode_apply(self.var.values, self.plan)

    def take(self, axis, idx):
        return _Lazy(self.var.isel({self.var.dims[axis]: idx}), self.plan)


SAFE_FILL = 9.969209968386869e36          # netCDF's default float fill value


def _collides(valid, fill, dtype) -> bool:
    return bool(np.any(valid.astype(dtype) == np.asarray(fill).astype(dtype)))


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
        if fill is not None and target.kind == "f" and nan.any() and _collides(data[~nan], fill, target):
            fill = SAFE_FILL            # a real result equals the input's missing-value code
        if fill is None and nan.any():
            fill = SAFE_FILL if target.kind == "f" else np.iinfo(target).min
        out = data.copy()
        if fill is not None:
            out[nan] = fill
            attrs["_FillValue"] = np.asarray(fill).astype(target)[()]
        data = out.astype(target)
    return data, attrs


# ----------------------------------------------------------------------- I/O --
def _have_backend() -> bool:
    return any(importlib.util.find_spec(m) for m in ("netCDF4", "h5netcdf"))


def _have_xarray() -> bool:
    try:
        import xarray  # noqa: F401
        return True
    except ImportError:
        return False


TEXT_EXT = (".csv", ".tsv", ".txt")
GRIB_SUFFIXES = (".grb", ".grib", ".grb2", ".grib2")


def read(path) -> Data:
    p = Path(path).expanduser()
    if not p.exists():
        raise ToolError(f"no such file: {path}")
    suffix = p.suffix.lower()
    if suffix in (".tif", ".tiff"):
        from pvcdo_geo import read_geotiff
        out = read_geotiff(p)
    elif suffix in TEXT_EXT:
        from pvcdo_text import read_table
        out = read_table(p)
    elif _is_grib(p):
        out = _read_grib(p)
    elif _have_xarray():
        out = _read_xarray(p)
    else:
        out = _read_scipy(p)
    out.source = str(p)
    return out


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


_OPEN: list = []                # datasets that lazily read variables are still attached to
LAZY_ABOVE = 100_000            # variables with more values than this are read on first use
HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"
_ATTEMPTS = ({}, {"engine": "netcdf4"}, {"engine": "h5netcdf"},
             {"engine": "h5netcdf", "phony_dims": "sort"},      # plain HDF5 without dimension scales
             {"engine": "scipy"})


def close_all() -> None:
    """Close every file opened for lazy reading. Call when the command is finished."""
    while _OPEN:
        try:
            _OPEN.pop().close()
        except Exception:
            pass


def file_format(path) -> str:
    """CDO-style name of the container format, from the first bytes."""
    if not path:
        return "NetCDF"
    p = Path(path)
    if p.is_dir():
        return "Zarr"
    try:
        with open(p, "rb") as fh:
            head = fh.read(8)
    except OSError:
        return "NetCDF"
    if head[:3] == b"CDF":
        return {1: "NetCDF", 2: "NetCDF2", 5: "NetCDF5"}.get(head[3], "NetCDF")
    if head == HDF5_MAGIC:
        return "NetCDF4"
    if head[:4] == b"GRIB":
        return "GRIB2" if head[7:8] == b"\x02" else "GRIB"
    return "NetCDF"


def is_hdf5(p: Path) -> bool:
    try:
        with open(p, "rb") as fh:
            return fh.read(8) == HDF5_MAGIC
    except OSError:
        return False


def open_xarray(p: Path, **extra):
    """Open without any CF decoding, trying every installed NetCDF/HDF5 backend in turn."""
    import xarray as xr
    if p.is_dir() and p.suffix.lower() == ".zarr":
        return xr.open_zarr(p, decode_cf=False, **extra)
    errors = []
    for kw in _ATTEMPTS:
        try:
            return xr.open_dataset(p, decode_cf=False, **kw, **extra)
        except Exception as exc:            # next backend
            errors.append(f"  [{kw.get('engine', 'default')}{' phony' if 'phony_dims' in kw else ''}] "
                          f"{str(exc).splitlines()[0] if str(exc) else type(exc).__name__}")
    hint = ""
    if is_hdf5(p):
        hint = (f'\nHDF5 / NetCDF-4 files need netCDF4 or h5netcdf. Install with:\n'
                f'  "{sys.executable}" -m pip install netCDF4 h5netcdf h5py')
    raise ToolError(f"cannot open {p.name}:\n" + "\n".join(errors) + hint)


def hdf5_groups(p: Path) -> bool:
    """True for an HDF5 file that keeps data in groups below the root."""
    if p.is_dir() or not is_hdf5(p):
        return False
    try:
        import netCDF4
        with netCDF4.Dataset(str(p)) as nc:
            return bool(nc.groups)
    except Exception:
        try:
            import h5py
            with h5py.File(p, "r") as f:
                return any(isinstance(v, h5py.Group) for v in f.values())
        except Exception:
            return False


def open_groups(p: Path) -> dict:
    """{'/': dataset, '/Grid': dataset, ...} of an HDF5 file, undecoded."""
    import xarray as xr
    errors = []
    for kw in ({"engine": "netcdf4"}, {"engine": "h5netcdf", "phony_dims": "sort"}):
        try:
            return xr.open_groups(p, decode_cf=False, decode_times=False, decode_timedelta=False, **kw)
        except Exception as exc:
            errors.append(f"  [{kw['engine']}] {exc}")
    raise ToolError(f"cannot open the groups of {p.name}:\n" + "\n".join(errors))


def _read_groups(p: Path) -> Data:
    """Variables of all groups side by side; a clashing name gets its group as prefix."""
    out, registry = Data(), {}                   # dimension name -> size
    for path, ds in open_groups(p).items():
        _OPEN.append(ds)
        group = path.strip("/").replace("/", "_")
        out.attrs.update({k: _plain(v) for k, v in ds.attrs.items()})
        rename = {}
        for dim, size in ds.sizes.items():
            new, n = str(dim), 1
            while registry.setdefault(new, size) != size:
                n += 1
                new = f"{dim}_{n}"
            rename[dim] = new
        for name, v in ds.variables.items():
            new = rename.get(name, str(name))
            if new in out.vars:
                new = f"{group}_{new}"
            var = decode(tuple(rename[d] for d in v.dims), v.values, v.attrs)
            out.vars[new] = var
    return out


def _read_xarray(p: Path) -> Data:
    if hdf5_groups(p):
        return _read_groups(p)
    ds = open_xarray(p)
    _OPEN.append(ds)
    out = Data(attrs={k: _plain(v) for k, v in ds.attrs.items()},
               unlimited=ds.encoding.get("unlimited_dims", ()))
    for name, v in ds.variables.items():
        dtype = np.dtype(v.dtype)
        packing = {k: v.encoding[k] for k in ("zlib", "complevel", "shuffle") if k in v.encoding}
        if dtype.kind not in "iuf" or v.size <= LAZY_ABOVE:
            out.vars[str(name)] = decode(v.dims, v.values, v.attrs)
            out.vars[str(name)].compression = packing
            continue
        plan = decode_plan(dtype, v.attrs)
        out.vars[str(name)] = Var(v.dims, None, plan.attrs, plan.dtype, plan.fill,
                                  loader=_Lazy(v, plan), shape=v.shape, mem_dtype=plan.mem, ondisk=dtype)
        out.vars[str(name)].compression = packing
    return out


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


def _read_scipy(p: Path) -> Data:
    from scipy.io import netcdf_file
    if is_hdf5(p):
        raise ToolError(f"{p.name} is an HDF5 / NetCDF-4 file. Reading it needs xarray with netCDF4 or h5netcdf:\n"
                        f'  "{sys.executable}" -m pip install xarray netCDF4 h5netcdf h5py')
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


def _for_classic(data: Data) -> Data:
    """NetCDF-3 has no unsigned or 64-bit integers: use the next type that holds the values."""
    wider = {"u1": "i2", "u2": "i4", "u4": "f8"}
    out = data.copy()
    for v in out.vars.values():
        new = wider.get(f"{v.dtype.kind}{v.dtype.itemsize}")
        if new:
            v.dtype = np.dtype(new)
            if v.mem_dtype.kind == "u":
                v.data = v.data.astype(new)
    return out


_default_cache = None


def limit_file_caches(files: int) -> None:
    """HDF5 keeps a cache (64 MB by default) for every variable of every open file, so
    memory grows with the number of inputs. Call before opening them. Only many-file
    commands get the small cache: it slows files whose compressed chunks exceed it."""
    global _default_cache
    if not importlib.util.find_spec("netCDF4"):
        return
    import netCDF4
    if _default_cache is None:
        _default_cache = netCDF4.get_chunk_cache()
    netCDF4.set_chunk_cache(*((4 * 1024 * 1024,) + _default_cache[1:] if files > 4 else _default_cache))


def netcdf_flavour(path):
    """Format to write so that the output matches this input file, or None."""
    kind = {"NetCDF": "netcdf3", "NetCDF2": "classic", "NetCDF4": "netcdf4"}
    p = Path(path).expanduser()
    if not p.is_file():
        return None
    with open(p, "rb") as fh:
        head = fh.read(8)
    if not (head[:3] == b"CDF" or head == HDF5_MAGIC) or p.suffix.lower() not in (".nc", ".nc4", ".cdf"):
        return None
    if head == HDF5_MAGIC:
        try:
            import netCDF4
            with netCDF4.Dataset(str(p)) as nc:
                return "netcdf4_classic" if nc.data_model == "NETCDF4_CLASSIC" else None
        except Exception:
            return None
    return kind.get(file_format(p))


def write(data: Data, path, overwrite=False, fmt=None) -> None:
    """Write atomically. fmt: None (from the file name), 'classic', 'netcdf4', 'zarr', 'gtiff' or 'grib'."""
    p = Path(path).expanduser()
    suffix = p.suffix.lower()
    if fmt is None and suffix in (".tif", ".tiff"):
        fmt = "gtiff"                                        # as gdal_translate: from the name
    if fmt is None and suffix in GRIB_SUFFIXES:
        fmt = "grib"
    if fmt is None and suffix in TEXT_EXT:
        raise ToolError(f"{path}: the default output is NetCDF, which this file name does not describe")
    if p.exists() and not overwrite:
        raise ToolError(f"{path} exists; use -O to overwrite")
    data.sizes                                  # validate before touching disk
    gtiff = fmt == "gtiff"
    zarr = fmt == "zarr" or (fmt is None and suffix == ".zarr")
    if fmt in ("classic", "netcdf3", "netcdf4_classic"):
        data = _for_classic(data)
    if fmt is None and data.flavour and suffix in (".nc", ".cdf") and _have_backend():
        fmt = data.flavour
        if fmt != "netcdf4":
            data = _for_classic(data)
    if zarr and not _have_xarray():
        raise ToolError("Zarr output needs xarray and zarr")
    if zarr and p.exists() and not (p / ".zgroup").exists() and not (p / "zarr.json").exists():
        raise ToolError(f"{path} exists and is not a Zarr store; refusing to replace it")
    if p.is_dir() and not zarr:
        raise ToolError(f"{path} is a directory")
    tmpdir = Path(tempfile.mkdtemp(prefix=".pvcdo-", dir=p.parent or "."))
    try:
        tmp = tmpdir / p.name
        if fmt == "grib":
            from pvcdo_grib import write_grib
            write_grib(data, tmp)
        elif gtiff:
            from pvcdo_geo import write_geotiff
            write_geotiff(data, tmp)
        # without netCDF4 / h5netcdf, xarray falls back to scipy and corrupts record data
        # next to a scalar variable (such as 'crs'); _write_scipy handles that case
        elif not zarr and importlib.util.find_spec("netCDF4") and any(_streamable(v) for v in data.vars.values()) \
                and all(v.kind in "iufbS" for v in data.vars.values()):
            clashes = _write_slabs(data, tmp, fmt, set())
            if clashes:                 # write again with a missing-value code nothing equals
                _write_slabs(data, tmp, fmt, clashes)
        elif zarr or (_have_xarray() and _have_backend()):
            _write_xarray(data, tmp, zarr, fmt)
        else:
            if fmt == "netcdf4":
                raise ToolError("NetCDF-4 output needs xarray with netCDF4 or h5netcdf")
            _write_scipy(data, tmp)
        close_all()                     # Windows cannot replace a file that is still open
        if zarr and p.exists():
            shutil.rmtree(p)
        os.replace(tmp, p)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


STREAM_ABOVE = 4_000_000        # values: larger variables not yet in memory are written in slabs


def _from_integers(v: Var, dtype) -> bool:
    """Whether v holds only values read unchanged from integers of this type (or missing)."""
    if v.loaded:
        a = v.data[~np.isnan(v.data)] if v.kind == "f" else v.data
        return bool(np.all(a == np.round(a)))
    if isinstance(v._loader, _Lazy):
        return v.dtype == v.ondisk == dtype
    parts = getattr(v._loader, "parts", None)           # files joined end to end
    return bool(getattr(v._loader, "joins", False)) and all(_from_integers(p, dtype) for p in parts)


def _streamable(v: Var) -> bool:
    """Whether v can be written slab by slab: large, not in memory, and with a data type
    on disk that does not depend on the values."""
    if v.loaded or not v.dims or np.prod(v.shape) <= STREAM_ABOVE:
        return False
    if v.kind == "f" and v.dtype.kind in "iu":      # integers with missing values, unmodified
        return v.fill is not None and _from_integers(v, v.dtype)
    return (v.kind == "f" and v.dtype.kind == "f") or (v.kind in "iu" and v.dtype == v.mem_dtype)


def _write_slabs(data: Data, path: Path, fmt, safe: set) -> set:
    """Write slab by slab. Names in safe get SAFE_FILL. Returns the variables in which a
    real value equals the fill value, so that the caller can write once more."""
    import netCDF4
    model = {"classic": "NETCDF3_64BIT_OFFSET", "netcdf3": "NETCDF3_CLASSIC",
             "netcdf4_classic": "NETCDF4_CLASSIC"}.get(fmt, "NETCDF4")
    unlimited = [d for d in data.sizes if d in data.unlimited]
    if model != "NETCDF4":
        unlimited = unlimited[:1]
    with netCDF4.Dataset(str(path), "w", format=model) as nc:
        nc.set_fill_off()
        nc.setncatts(data.attrs)
        for d, n in data.sizes.items():
            nc.createDimension(d, None if d in unlimited else n)
        jobs = []                               # define everything first, then write
        for name, v in data.vars.items():
            stream = _streamable(v)
            if stream:
                arr, attrs, dtype = None, dict(v.attrs), v.dtype
                if v.kind == "f":
                    fill = SAFE_FILL if name in safe or v.fill is None else v.fill
                    attrs["_FillValue"] = np.asarray(fill).astype(dtype)[()]
            else:
                arr, attrs = encode(v)
                dtype = arr.dtype
            fill = attrs.pop("_FillValue", None)
            zlib = v.compression if v.compression.get("zlib") and v.dims and model.startswith("NETCDF4") else {}
            out = nc.createVariable(name, dtype, v.dims, fill_value=fill, **zlib)
            out.set_auto_maskandscale(False)
            out.set_auto_chartostring(False)
            out.setncatts(attrs)
            jobs.append((v, out, arr, fill, dtype))
        clashes = set()
        for v, out, arr, fill, dtype in jobs:
            if arr is not None:
                out[...] = arr
                continue
            n = v.shape[0]
            step = max(1, STREAM_ABOVE // max(1, int(np.prod(v.shape[1:]))))
            for i in range(0, n, step):
                part = v.take(0, np.arange(i, min(i + step, n))).data
                if v.kind == "f":
                    nan = np.isnan(part)
                    if dtype.kind == "f" and _collides(part[~nan], fill, dtype):
                        clashes.add(out.name)
                    part = np.where(nan, fill, part)
                out[i:i + len(part)] = part.astype(dtype)
    return clashes


def atomic(path, overwrite, produce) -> None:
    """Call produce(temporary file), then move the result to path."""
    p = Path(path).expanduser()
    if p.exists() and not overwrite:
        raise ToolError(f"{path} exists; use -O to overwrite")
    with tempfile.TemporaryDirectory(prefix=".pvcdo-", dir=p.parent) as tmpdir:
        tmp = Path(tmpdir) / p.name
        produce(tmp)
        os.replace(tmp, p)


def _write_xarray(data: Data, path: Path, zarr: bool, fmt) -> None:
    import xarray as xr
    variables, encoding = {}, {}
    for name, v in data.vars.items():
        arr, attrs = encode(v)
        variables[name] = xr.Variable(v.dims, arr, attrs)
        if "_FillValue" not in attrs:
            encoding[name] = {"_FillValue": None}
        if v.compression.get("zlib") and v.dims and fmt != "classic":
            encoding.setdefault(name, {}).update(v.compression)
    ds = xr.Dataset(variables, attrs=data.attrs)
    if zarr:
        ds.to_zarr(path, mode="w")
        return
    kw = {}
    formats = {"classic": "NETCDF3_64BIT", "netcdf4": "NETCDF4", "netcdf3": "NETCDF3_CLASSIC",
               "netcdf4_classic": "NETCDF4_CLASSIC"}
    if fmt in formats:
        kw["format"] = formats[fmt]
    unlimited = [d for d in data.unlimited if d in ds.dims]
    if fmt in ("classic", "netcdf3", "netcdf4_classic"):
        unlimited = unlimited[:1]                   # these formats allow one record dimension
    ds.to_netcdf(path, encoding=encoding, unlimited_dims=unlimited, **kw)


def _scipy_writer():
    """scipy.io.netcdf_file with its variable order corrected. SciPy places scalar variables
    after the record variables, where they overwrite part of the second record."""
    from scipy.io import netcdf_file
    from scipy.io._netcdf import ABSENT, NC_VARIABLE

    class Writer(netcdf_file):
        def _write_var_array(self):
            if not self.variables:
                self.fp.write(ABSENT)
                return
            self.fp.write(NC_VARIABLE)
            self._pack_int(len(self.variables))
            names = sorted(self.variables, key=lambda n: bool(self.variables[n].isrec))
            for name in names:
                self._write_var_metadata(name)
            self.__dict__["_recsize"] = sum(v._vsize for v in self.variables.values() if v.isrec)
            for name in names:
                self._write_var_data(name)

    return Writer


def _write_scipy(data: Data, path: Path) -> None:
    netcdf_file = _scipy_writer()
    sizes = data.sizes
    record = next((d for d in sizes if d in data.unlimited
                   and all(d not in v.dims or v.dims[0] == d for v in data.vars.values())), None)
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
              "366_day": "all_leap", "360_day": "360_day", "julian": "julian"}
_UNITS_RE = re.compile(r"^\s*(\w+?)s?\s+since\s+(-?\d+)-(\d+)-(\d+)"
                       r"(?:[ T_]+(\d+)(?::(\d+))?(?::(\d+(?:\.\d*)?))?)?"
                       r"\s*(?:Z|UTC|GMT|([+-]?)(\d{1,2})(?::?(\d{2}))?)?\s*$", re.I)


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
    elif cal == "julian":
        a = (14 - mo) // 12
        yy, mm = y + 4800 - a, mo + 12 * a - 3
        days = d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - 32083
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
    if cal == "julian":
        c = days + 32082
        yy = (4 * c + 3) // 1461
        e = c - 1461 * yy // 4
        mm = (5 * e + 2) // 153
        return yy - 4800 + mm // 10, mm + 3 - 12 * (mm // 10), e - (153 * mm + 2) // 5 + 1, h, mi, s
    months = _MONTH_DAYS[cal]
    y, doy = divmod(days, sum(months))
    mo = 0
    while doy >= months[mo]:
        doy -= months[mo]
        mo += 1
    return y, mo + 1, doy + 1, h, mi, s


def _month_dates(values, units, calendar):
    """Dates for 'months since' / 'years since': whole calendar steps only."""
    m = _UNITS_RE.match(str(units))
    per = {"month": 1, "year": 12}[m.group(1).lower()]
    steps = np.asarray(values, dtype="float64") * per
    if not np.all(steps == np.round(steps)):
        raise ToolError(f"fractional values with time units '{units}' have no exact date")
    out = []
    for step in steps.astype(int):
        y, mo = divmod(int(m[2]) * 12 + int(m[3]) - 1 + int(step), 12)
        day = int(m[4])
        while True:                                 # 31 January + 1 month -> end of February
            date = (y, mo + 1, day, int(m[5] or 0), int(m[6] or 0), int(float(m[7] or 0)))
            if seconds_to_date(date_to_seconds((y, mo + 1, 1, 0, 0, 0), calendar)
                               + (day - 1) * 86400, calendar)[1] == mo + 1:
                break
            day -= 1
        out.append(date)
    return out


def parse_units(units):
    m = _UNITS_RE.match(str(units))
    if not m or m.group(1).lower() not in _UNIT_SECONDS:
        raise ToolError(f"unsupported time units '{units}'")
    ref = (int(m[2]), int(m[3]), int(m[4]), int(m[5] or 0), int(m[6] or 0), int(float(m[7] or 0)))
    if m[9]:                                    # '... 00:00:00 +03:00' or the odd '... 00:00:00.0 0:00'
        offset = (int(m[9]) * 3600 + int(m[10] or 0) * 60) * (-1 if m[8] == "-" else 1)
        if offset:
            ref = seconds_to_date(date_to_seconds(ref) - offset)
    return _UNIT_SECONDS[m.group(1).lower()], ref


def find_time(data: Data):
    """Name of the time variable (1-D with 'since' units, or WRF 'Times'), else None."""
    names = sorted(data.vars, key=lambda n: (n.lower() not in ("time", "valid_time", "xtime"), n))
    for n in names:
        v = data.vars[n]
        if v.ndim == 1 and " since " in str(v.attrs.get("units", "")) and "bnds" not in n.lower() \
                and "bounds" not in n.lower() and (n.lower() in ("time", "valid_time", "xtime") or v.dims[0] == n):
            return n
    if "Times" in data.vars and data.vars["Times"].kind == "S":
        return "Times"
    return None


def dates(data: Data):
    """(time dimension name, list of date tuples)."""
    name = find_time(data)
    if name is None:
        hint = ""
        if str(data.source or "").lower().endswith((".tif", ".tiff")):
            hint = (": a .tif takes its date from the file name (such as rain_2026.09.03.tif or "
                    "rain_20260903.tif) or from band names (band_1_2026-09-03)")
        raise ToolError("no usable time coordinate found" + hint)
    v = data.vars[name]
    if name == "Times":
        out = []
        for row in v.data:
            text = (row.tobytes() if row.ndim else bytes(row)).decode()
            out.append(tuple(int(x) for x in re.findall(r"\d+", text)[:6]))
        return v.dims[0], out
    cal = v.attrs.get("calendar")
    match = _UNITS_RE.match(str(v.attrs["units"]))
    if match and match.group(1).lower() in ("month", "year"):
        if not np.all(np.isfinite(v.data)):
            raise ToolError("time coordinate contains missing values")
        return v.dims[0], _month_dates(v.data, v.attrs["units"], cal)
    step, ref = parse_units(v.attrs["units"])
    base = date_to_seconds(ref, cal)
    if not np.all(np.isfinite(v.data)):
        raise ToolError("time coordinate contains missing values")
    return v.dims[0], [seconds_to_date(base + float(x) * step, cal) for x in v.data]
