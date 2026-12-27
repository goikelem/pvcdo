"""ncdump-style listing of NetCDF-3, NetCDF-4 and HDF5 files (CDL text).

    pvcdo -h file.nc                 header only, like  ncdump -h
    pvcdo ncdump [-h] [-c] [-v VAR,...] [-k] [-n NAME] file.nc

The listing is built from the types and attributes as stored in the file (nothing is
decoded), so it matches what ncdump shows. Only the root group is listed.
See https://docs.unidata.ucar.edu/nug/current/netcdf_utilities_guide.html
"""
from __future__ import annotations

import re
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

from pvcdo_io import (TEXT_EXT, ToolError, _is_grib, close_all, file_format, hdf5_groups, is_hdf5,
                      open_groups, open_xarray, read, write)

TYPE_NAMES = {"i1": "byte", "i2": "short", "i4": "int", "i8": "int64", "u1": "ubyte", "u2": "ushort",
              "u4": "uint", "u8": "uint64", "f4": "float", "f8": "double", "S1": "char"}
SUFFIX = {"i1": "b", "i2": "s", "i4": "", "i8": "LL", "u1": "UB", "u2": "US", "u4": "U", "u8": "ULL",
          "f4": "f", "f8": ""}
OPTIONS = {"-h": "header", "-c": "coords", "-k": "kind", "-v": ("vars",), "-n": ("name",)}


class RawVar:
    def __init__(self, name, dtype, dims, attrs, reader):
        self.name, self.dtype, self.dims, self.attrs, self.read = name, dtype, tuple(dims), attrs, reader


class Raw:
    def __init__(self):
        self.dims: list = []          # (name, size, unlimited)
        self.vars: list = []
        self.attrs: list = []         # (name, value)
        self.close = lambda: None


# ------------------------------------------------------------------ backends --
def _open_netcdf4(p: Path):
    import netCDF4
    nc = netCDF4.Dataset(str(p))
    nc.set_auto_maskandscale(False)
    raw = Raw()
    raw.close = nc.close
    raw.dims = [(n, len(d), d.isunlimited()) for n, d in nc.dimensions.items()]
    raw.attrs = [(k, nc.getncattr(k)) for k in nc.ncattrs()]
    for n, v in nc.variables.items():
        dtype = v.dtype if isinstance(v.dtype, np.dtype) else np.dtype(str)
        raw.vars.append(RawVar(n, dtype, v.dimensions, [(k, v.getncattr(k)) for k in v.ncattrs()],
                               lambda v=v: v[...]))
    return raw


def _open_xarray(p: Path):
    ds = open_xarray(p)
    raw = Raw()
    raw.close = ds.close
    unlimited = set(ds.encoding.get("unlimited_dims", ()))
    seen = {}
    for v in ds.variables.values():
        for d, n in zip(v.dims, v.shape):
            seen.setdefault(d, n)
    for d, n in ds.sizes.items():
        seen.setdefault(d, n)
    raw.dims = [(d, n, d in unlimited) for d, n in seen.items()]
    raw.attrs = list(ds.attrs.items())
    for n, v in ds.variables.items():
        raw.vars.append(RawVar(str(n), np.dtype(v.dtype), v.dims, list(v.attrs.items()),
                               lambda v=v: v.values))
    return raw


def _open_scipy(p: Path):
    from scipy.io import netcdf_file
    f = netcdf_file(str(p), "r", mmap=True, maskandscale=False)
    raw = Raw()
    def close():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")          # arrays still refer to the mapped file
            f.close()
    raw.close = close
    sizes = {}
    for v in f.variables.values():
        for d, n in zip(v.dimensions, v.shape):
            sizes.setdefault(d, n)
    raw.dims = [(d, sizes.get(d, 0) if n is None else n, n is None) for d, n in f.dimensions.items()]
    raw.attrs = list(f._attributes.items())
    for n, v in f.variables.items():
        raw.vars.append(RawVar(n, v.data.dtype.newbyteorder("="), v.dimensions,
                               list(v._attributes.items()), lambda v=v: np.array(v.data)))
    return raw


def open_raw(path) -> Raw:
    p = Path(path).expanduser()
    if not p.exists():
        raise ToolError(f"no such file: {path}")
    errors = []
    for opener in (_open_netcdf4, _open_xarray, _open_scipy):
        try:
            return opener(p)
        except ToolError as exc:
            errors.append(str(exc))
        except Exception as exc:                    # backend missing or cannot read this file
            errors.append(f"{opener.__name__[6:]}: {exc}")
    hint = ""
    if is_hdf5(p):
        hint = (f'\nInstall a reader for HDF5 / NetCDF-4:\n'
                f'  "{sys.executable}" -m pip install netCDF4 h5netcdf h5py xarray')
    raise ToolError(f"cannot read {p.name}\n" + "\n".join(errors[-2:]) + hint)


# ---------------------------------------------------------------- formatting --
def _type_name(dtype) -> str:
    dt = np.dtype(dtype)
    if dt.kind in "OU" or dt == np.dtype(str):
        return "string"
    return TYPE_NAMES.get(f"{dt.kind}{dt.itemsize}", dt.name)


def _number(x, dtype, data=False) -> str:
    """CDL text of one value. Attributes carry a type suffix (1.5f, 3s); data values do not."""
    dt = np.dtype(dtype)
    key = f"{dt.kind}{dt.itemsize}"
    if dt.kind == "f":
        x = dt.type(x)
        if np.isnan(x):
            return "NaN" + SUFFIX[key]
        if np.isinf(x):
            return ("-" if x < 0 else "") + "Infinity" + SUFFIX[key]
        if dt.itemsize == 4:                    # shortest %g that reads back as the same float
            for digits in range(1, 10):
                text = "%.*g" % (digits, x)
                if np.float32(text) == x:
                    break
            if data:
                return text
            if "e" not in text and "." not in text:
                text += "."
            return text + "f"
        text = "%.15g" % x
        if float(text) != float(x):
            text = "%.17g" % x
        return text
    return str(int(x)) if data else f"{int(x)}{SUFFIX.get(key, '')}"


def _escape(text: str) -> str:
    out = []
    for ch in text:
        if ch == "\\":
            out.append("\\\\")
        elif ch == '"':
            out.append('\\"')
        elif ch == "\t":
            out.append("\\t")
        elif ch == "\r":
            out.append("\\r")
        elif ord(ch) < 32:
            out.append("\\%03o" % ord(ch))
        else:
            out.append(ch)
    return "".join(out)


def _string(text: str, indent: str) -> str:
    """CDL string; a line break ends a piece, as ncdump writes it."""
    text = text.rstrip("\x00")
    pieces = text.split("\n")
    quoted = [f'"{_escape(p)}\\n"' for p in pieces[:-1]] + ([f'"{_escape(pieces[-1])}"'] if pieces[-1] or len(pieces) == 1 else [])
    return (",\n" + indent + "\t").join(quoted) if quoted else '""'


def format_attr(value, indent="\t\t") -> str:
    if isinstance(value, bytes):
        value = value.decode("utf-8", "replace")
    if isinstance(value, str):
        return _string(value, indent)
    arr = np.atleast_1d(np.asarray(value))
    if arr.dtype.kind in "SUO":
        return ", ".join(_string(x.decode() if isinstance(x, bytes) else str(x), indent) for x in arr.ravel())
    return ", ".join(_number(x, arr.dtype) for x in arr.ravel())


# ----------------------------------------------------------------- the dump --
def header(raw: Raw, name: str) -> str:
    lines = [f"netcdf {name} {{", "dimensions:"]
    for d, n, unlimited in raw.dims:
        lines.append(f"\t{d} = UNLIMITED ; // ({n} currently)" if unlimited else f"\t{d} = {n} ;")
    lines.append("variables:")
    for v in raw.vars:
        dims = f"({', '.join(v.dims)})" if v.dims else ""
        lines.append(f"\t{_type_name(v.dtype)} {v.name}{dims} ;")
        for k, a in v.attrs:
            lines.append(f"\t\t{v.name}:{k} = {format_attr(a, chr(9) * 2)} ;")
    if raw.attrs:
        lines += ["", "// global attributes:"]
        lines += [f"\t\t:{k} = {format_attr(a, chr(9) * 2)} ;" for k, a in raw.attrs]
    return "\n".join(lines)


def _values(v: RawVar, width=80) -> str:
    arr = np.asarray(v.read())
    fill = dict(v.attrs).get("_FillValue")
    if arr.dtype.kind in "SU" and v.dims:                         # char array: strings along the last axis
        rows = arr.reshape(-1, arr.shape[-1]) if arr.ndim > 1 else arr.reshape(1, -1)
        items = ['"' + _escape(b"".join(r).decode("utf-8", "replace").rstrip("\x00")) + '"'
                 if arr.dtype.kind == "S" else f'"{_escape("".join(r))}"' for r in rows]
    elif arr.dtype.kind in "OSU":
        items = [f'"{_escape(str(x))}"' for x in arr.ravel()]
    else:
        items = []
        for x in arr.ravel():
            if fill is not None and (x == fill or (np.isnan(x) and np.isnan(fill)
                                                   if arr.dtype.kind == "f" else False)):
                items.append("_")
            else:
                items.append(_number(x, arr.dtype, data=True))
    one = f" {v.name} = " + ", ".join(items) + " ;"
    if len(one) <= width:
        return one
    lines, current = [], " "
    for i, item in enumerate(items):
        piece = item + ("," if i < len(items) - 1 else " ;")
        if len(current) + len(piece) + 1 > width and current.strip():
            lines.append(current.rstrip())
            current = " "
        current += " " + piece
    lines.append(current.rstrip())
    return f" {v.name} =\n" + "\n".join(lines)


def _group_headers(p: Path) -> str:
    """'group: name { ... }' blocks for the groups of an HDF5 file."""
    text = []
    for path, ds in open_groups(p).items():
        if path == "/":
            continue
        raw = Raw()
        raw.dims = [(str(d), n, False) for d, n in ds.sizes.items()]
        raw.vars = [RawVar(str(n), np.dtype(v.dtype), v.dims, list(v.attrs.items()), None)
                    for n, v in ds.variables.items()]
        raw.attrs = list(ds.attrs.items())
        name = path.strip("/")
        body = header(raw, name).split("\n", 1)[1]
        text.append(f"\ngroup: {name} {{\n{body}\n}} // group {name}")
        ds.close()
    return "\n".join(text)


def _converted(p: Path) -> bool:
    """Formats that are listed as the NetCDF that converting them would give."""
    return p.suffix.lower() in (".tif", ".tiff", *TEXT_EXT) or (p.exists() and _is_grib(p))


def dump(path, header_only=False, coords=False, variables=None, kind=False, name=None) -> str:
    p = Path(path).expanduser()
    if p.exists() and _converted(p):
        if kind:
            return "GRIB" if _is_grib(p) else p.suffix[1:].upper()
        with tempfile.TemporaryDirectory() as tmp:
            converted = Path(tmp) / "converted.nc"
            write(read(p), converted)
            return dump(converted, header_only, coords, variables, False, name or p.stem)
    if kind:
        return {"NetCDF": "classic", "NetCDF2": "64-bit offset", "NetCDF5": "cdf5",
                "NetCDF4": "netCDF-4"}.get(file_format(p), file_format(p))
    raw = open_raw(p)
    try:
        text = header(raw, name or p.stem)
        if hdf5_groups(p):
            if not header_only or coords or variables:
                raise ToolError("values of grouped HDF5 files: use pvcdo head, or convert with -of nc4")
            text += "\n" + _group_headers(p)
        if header_only and not (coords or variables):
            return text + "\n}"
        dim_names = {d for d, _, _ in raw.dims}
        wanted = [v for v in raw.vars if
                  (variables and v.name in variables) or
                  (not variables and (not coords or v.name in dim_names))]
        if variables:
            missing = [n for n in variables if n not in {v.name for v in raw.vars}]
            if missing:
                raise ToolError(f"no such variable: {', '.join(missing)}")
        body = ["\ndata:\n"] + [_values(v) + "\n" for v in wanted]
        return text + "\n" + "\n".join(body).rstrip("\n") + "\n}"
    finally:
        raw.close()
        close_all()


def run(argv) -> int:
    opts, files, args = {}, [], list(argv)
    while args:
        token = args.pop(0)
        if token in ("--help",):
            print(__doc__)
            return 0
        if token.startswith("-") and token != "-":
            flag, value = token[:2], token[2:] or None
            if flag not in OPTIONS:
                raise ToolError(f"ncdump: option '{flag}' is not supported "
                                f"(use -h, -c, -k, -v VARS, -n NAME)")
            meaning = OPTIONS[flag]
            if isinstance(meaning, tuple):
                if value is None:
                    if not args:
                        raise ToolError(f"ncdump: option '{flag}' needs a value")
                    value = args.pop(0)
                opts[meaning[0]] = value
            else:
                opts[meaning] = True
                if value:
                    args.insert(0, "-" + value)
        else:
            files.append(token)
    if len(files) != 1:
        raise ToolError("ncdump: give exactly one file")
    variables = [n for n in opts.get("vars", "").split(",") if n] or None
    print(dump(files[0], opts.get("header", False), opts.get("coords", False), variables,
               opts.get("kind", False), opts.get("name")))
    return 0
