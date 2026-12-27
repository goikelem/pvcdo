"""CSV / TXT tables, and head / tail for any file pvcdo reads.

    pvcdo head [N] file ...        pvcdo tail [N] file ...        (also -n N; default 10)

.csv / .tsv   the header line, then N data rows
.txt, other   N lines of text
.nc .h5 .hdf5 .grib .tif       every variable with its first (last) N values

Converting a table (pvcdo -of nc points.csv out.nc): columns named lon and lat (and
optionally time or date, and level) that fill a complete grid become a gridded file;
anything else becomes one variable per column along the dimension 'row'. A table
has no projection, and none is added.
"""
from __future__ import annotations

import collections
import csv
import datetime as _dt
import itertools
import re
from pathlib import Path

import numpy as np

from pvcdo_io import HDF5_MAGIC, ToolError, Var, Data, _is_grib, hdf5_groups, open_groups, read

MISSING = {"", "na", "n/a", "nan", "null", "none", "--"}
_NAMES = {"lon": ("lon", "longitude", "long"), "lat": ("lat", "latitude"),
          "time": ("time", "datetime", "date"), "level": ("level", "lev", "plev")}
_INT = re.compile(r"[+-]?\d+")


def _delimiter(lines, suffix):
    """',', ';', tab, or None for runs of spaces."""
    if suffix == ".tsv":
        return "\t"
    for mark in (",", "\t", ";"):
        counts = {len(next(csv.reader([x], delimiter=mark))) for x in lines}
        if len(counts) == 1 and counts.pop() > 1:
            return mark
    return "," if suffix == ".csv" else None


def _split(line, mark):
    if mark is None:
        return line.split()
    return [x.strip() for x in next(csv.reader([line], delimiter=mark, skipinitialspace=True))]


def _number(text):
    if text.strip().lower() in MISSING:
        return np.nan
    return float(text)


def _column(values):
    """int64, float64 (missing -> NaN) or text."""
    if all(_INT.fullmatch(v) for v in values) and not any(re.match(r"[+-]?0\d", v) for v in values):
        try:
            return np.array([int(v) for v in values], dtype="int64")
        except OverflowError:
            pass
    try:
        return np.array([_number(v) for v in values], dtype="float64")
    except ValueError:
        return np.array(values, dtype=str)


def _is_number(text):
    try:
        _number(text)
        return True
    except ValueError:
        return False


def _parse(p: Path):
    """(column names, columns)."""
    try:
        lines = p.read_text(encoding="utf-8-sig").splitlines()
    except UnicodeDecodeError as exc:
        raise ToolError(f"{p.name} is not a UTF-8 text table") from exc
    comments, body = [], []
    for line in lines:
        if line.lstrip().startswith("#"):
            if not body:
                comments.append(line.lstrip()[1:])
        elif line.strip():
            body.append(line)
    if not body:
        raise ToolError(f"{p.name}: no data rows")
    mark = _delimiter(body[:20], p.suffix.lower())
    rows = [_split(x, mark) for x in body]
    width = len(rows[0])
    bad = next((i for i, r in enumerate(rows) if len(r) != width), None)
    if bad is not None:
        raise ToolError(f"{p.name}: data line {bad + 1} has {len(rows[bad])} columns, the first has {width}")
    first = rows[0]
    dated = any(re.match(r"\d{4}-\d\d-\d\d", c) for c in first)
    named = comments and len(_split(comments[-1].strip(), mark)) == width
    if named:                                                 # '#  date  time  lon ...' (outputtab)
        names = _split(comments[-1].strip(), mark)
    elif not dated and not any(_is_number(c) and c.strip().lower() not in MISSING for c in first):
        names, rows = first, rows[1:]
    else:
        names = [f"col_{i + 1}" for i in range(width)]
    if not rows:
        raise ToolError(f"{p.name}: no data rows")
    unique = []
    for i, n in enumerate(names):
        n = re.sub(r"[^\w.+@-]", "_", n.strip()) or f"col_{i + 1}"
        while n in unique:
            n += "_"
        unique.append(n)
    return unique, [_column([r[i] for r in rows]) for i in range(width)]


def _times(date, clock):
    """Seconds since 1970 from ISO text, or None when the column is not dates."""
    out = []
    for i, text in enumerate(date):
        if clock is not None:
            text = f"{text} {clock[i]}"
        try:
            t = _dt.datetime.fromisoformat(str(text).strip().replace("Z", "+00:00"))
        except ValueError:
            return None
        if t.tzinfo:
            t = t.astimezone(_dt.timezone.utc).replace(tzinfo=None)
        out.append((t - _dt.datetime(1970, 1, 1)).total_seconds())
    return np.array(out)


def read_table(p: Path) -> Data:
    names, columns = _parse(p)
    table = dict(zip(names, columns))
    lower = {n.lower(): n for n in reversed(names)}
    found = {key: next((lower[a] for a in aliases if a in lower), None) for key, aliases in _NAMES.items()}

    attrs = {"lon": {"standard_name": "longitude", "units": "degrees_east"},
             "lat": {"standard_name": "latitude", "units": "degrees_north"}}
    axes = {}                                                   # key -> (values, attrs)
    used = set()
    if found["time"]:
        clock = None
        if found["time"].lower() == "date" and "time" in lower:
            clock = table[lower["time"]]
        seconds = _times(table[found["time"]], clock) if table[found["time"]].dtype.kind == "U" else None
        if seconds is not None:
            axes["time"] = (seconds, {"units": "seconds since 1970-01-01 00:00:00",
                                      "calendar": "proleptic_gregorian", "standard_name": "time"})
            used |= {found["time"]} | ({lower["time"]} if clock is not None else set())
    for key in ("level", "lat", "lon"):
        n = found[key]
        if n and table[n].dtype.kind in "if" and np.all(np.isfinite(table[n])):
            axes[key] = (table[n].astype("float64"), attrs.get(key, {}))
            used.add(n)

    out = Data()
    rows = len(columns[0])
    fields = [n for n in names if n not in used]
    order = [k for k in ("time", "level", "lat", "lon") if k in axes]
    grid = None
    if "lat" in axes and "lon" in axes and fields and all(table[n].dtype.kind in "if" for n in fields):
        keys = [np.unique(axes[k][0], return_inverse=True) for k in order]
        shape = tuple(u.size for u, _ in keys)
        if int(np.prod(shape, dtype=float)) == rows:
            flat = np.ravel_multi_index([i.ravel() for _, i in keys], shape)
            if np.unique(flat).size == rows:
                grid = (keys, shape, flat)
    if grid:
        keys, shape, flat = grid
        for k, (values, _) in zip(order, keys):
            out.vars[k] = Var((k,), values, axes[k][1])
        for n in fields:
            cube = np.empty(rows, dtype=table[n].dtype)
            cube[flat] = table[n]
            out.vars[n] = Var(tuple(order), cube.reshape(shape))
    else:
        for k in order:
            out.vars[k] = Var(("row",), axes[k][0], axes[k][1])
        for n in fields:
            values = table[n]
            if values.dtype.kind == "U":
                values = np.char.encode(values, "utf-8")
            out.vars[n] = Var(("row",), values)
    return out


# --------------------------------------------------------------- head / tail --
def _lines(p: Path, n, tail):
    header = p.suffix.lower() in (".csv", ".tsv")
    with open(p, encoding="utf-8-sig", errors="replace", newline=None) as fh:
        first = list(itertools.islice(fh, 1)) if header else []
        rest = collections.deque(fh, maxlen=n) if tail else itertools.islice(fh, n)
        return [x.rstrip("\n") for x in [*first, *rest]]


def _is_binary(p: Path) -> bool:
    if p.is_dir() or p.suffix.lower() in (".tif", ".tiff", ".nc", ".nc4", ".h5", ".hdf5", ".he5", ".cdf"):
        return True
    with open(p, "rb") as fh:
        start = fh.read(4096)
    return start.startswith((HDF5_MAGIC, b"CDF")) or _is_grib(p) or b"\0" in start


def _values(p: Path, n, tail):
    """One line per variable: type, dimensions and the first or last n values."""
    def line(name, dims, sizes, values):
        shape = ", ".join(f"{d}={s}" for d, s in zip(dims, sizes))
        part = values.ravel()
        part = part[-n:] if tail else part[:n]
        text = ", ".join(x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x) for x in part)
        more = ", ..." if values.size > n else ""
        return f"{values.dtype.name} {name}({shape}): {'... ' if tail and more else ''}{text}{'' if tail else more}"

    if hdf5_groups(p):
        out = []
        for path, ds in open_groups(p).items():
            for name, v in ds.variables.items():
                out.append(line(f"{path.rstrip('/')}/{name}", v.dims, v.shape, np.asarray(v.values)))
            ds.close()
        return out
    data = read(p)
    return [line(name, v.dims, v.shape, v.data) for name, v in data.vars.items()]


def head(argv, tail=False) -> int:
    name = "tail" if tail else "head"
    args, n, files = list(argv), None, []
    while args:
        token = args.pop(0)
        if token == "--help":
            print(__doc__)
            return 0
        if token == "-n":
            token = args.pop(0) if args else ""
            if not token.isdigit():
                raise ToolError(f"{name}: -n needs a number")
            n = int(token)
        elif n is None and not files and re.fullmatch(r"-?\d+", token) and not Path(token).exists():
            n = abs(int(token))
        elif token.startswith("-"):
            raise ToolError(f"{name}: unknown option '{token}'")
        else:
            files.append(token)
    n = 10 if n is None else n
    if n < 1:
        raise ToolError(f"{name}: the count must be at least 1")
    if not files:
        raise ToolError(f"{name}: give a file, e.g. pvcdo {name} 5 data.csv")
    for i, f in enumerate(files):
        p = Path(f).expanduser()
        if not p.exists():
            raise ToolError(f"no such file: {f}")
        if len(files) > 1:
            print(f"{'' if i == 0 else chr(10)}==> {f} <==")
        for text in (_values(p, n, tail) if _is_binary(p) else _lines(p, n, tail)):
            print(text)
    return 0
