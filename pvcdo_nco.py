"""Tools with NCO-style names and options. NCO itself is not used.

Unsupported options are rejected rather than ignored.
"""
from __future__ import annotations

import numpy as np

import pvcdo_ops as ops
from pvcdo_io import Data, ToolError, Var, limit_file_caches, netcdf_flavour, read, write

COMMON = {"-O": "overwrite", "-A": "append", "-h": "nohistory", "-4": "nc4", "-3": "nc3",
          "-o": ("output",), "--output": ("output",)}
SUBSET = {"-v": ("variables",), "-x": "exclude", "-d": ("hyperslab",)}

TOOLS = {
    "ncks":     ({**SUBSET, "-m": "meta", "-M": "gmeta", "-H": "values",
                  "--mk_rec_dmn": ("mkrec",), "--fix_rec_dmn": ("fixrec",)}, "subset, append, print"),
    "ncra":     ({**SUBSET, "-y": ("operation",)}, "average (etc.) over records of one or more files"),
    "ncrcat":   (SUBSET, "concatenate records"),
    "nces":     ({**SUBSET, "-y": ("operation",)}, "ensemble statistics (alias: ncea)"),
    "ncecat":   ({**SUBSET, "-u": ("unew",)}, "stack files along a new record dimension"),
    "ncdiff":   (SUBSET, "file1 - file2"),
    "ncbo":     ({**SUBSET, "--op_typ": ("operation",), "-y": ("operation",)}, "add, sbt, mlt, dvd"),
    "ncwa":     ({**SUBSET, "-a": ("average",), "-w": ("weight",), "-y": ("operation",)}, "(weighted) average over dimensions"),
    "ncflint":  ({**SUBSET, "-w": ("weight",)}, "weighted sum of two files"),
    "ncrename": ({"-v": ("rvar",), "-d": ("rdim",), "-a": ("ratt",)}, "rename variables, dimensions, attributes"),
    "ncatted":  ({"-a": ("att",)}, "edit attributes"),
    "ncpdq":    ({**SUBSET, "-a": ("order",)}, "reorder or reverse dimensions"),
    "ncap2":    ({"-s": ("script",), "-v": "only"}, "arithmetic expressions"),
}
TOOLS["ncea"] = TOOLS["nces"]
REPEATABLE = {"variables", "hyperslab", "rvar", "rdim", "ratt", "att", "script", "average", "order"}
STAT_NAMES = {"avg": "mean", "mean": "mean", "min": "min", "max": "max", "ttl": "sum", "total": "sum",
              "rms": "rms", "sdn": "std1"}


def usage(tool=None) -> str:
    if tool:
        spec, text = TOOLS[tool]
        flags = " ".join(f + (" ARG" if isinstance(v, tuple) else "") for f, v in {**COMMON, **spec}.items())
        return f"{tool}: {text}\noptions: {flags}"
    return "\n".join(f"  {n:<9} {t}" for n, (_, t) in TOOLS.items())


def parse(tool, argv):
    spec = {**COMMON, **TOOLS[tool][0]}
    opts: dict = {}
    files: list = []
    args = list(argv)
    while args:
        token = args.pop(0)
        if not token.startswith("-") or token == "-":
            files.append(token)
            continue
        flag, value = token, None
        if token.startswith("--"):
            if "=" in token:
                flag, value = token.split("=", 1)
        elif len(token) > 2:
            flag, value = token[:2], token[2:]
        if flag not in spec:
            raise ToolError(f"{tool}: option '{flag}' is not supported")
        meaning = spec[flag]
        if isinstance(meaning, tuple):
            key = meaning[0]
            if value is None:
                if not args:
                    raise ToolError(f"{tool}: option '{flag}' needs a value")
                value = args.pop(0)
            if key in REPEATABLE:
                opts.setdefault(key, []).append(value)
            else:
                opts[key] = value
        else:
            opts[meaning] = True
            if value is not None:              # bundled flags such as -Oh
                args.insert(0, "-" + value)
    return opts, files


def _names(opts, key):
    return [n for item in opts.get(key, []) for n in item.split(",") if n]


def subset(data: Data, opts) -> Data:
    names = _names(opts, "variables")
    if names:
        data = ops.select_variables(data, names, exclude=opts.get("exclude", False))
    elif opts.get("exclude"):
        raise ToolError("-x needs -v")
    slabs: dict = {}
    for text in opts.get("hyperslab", []):
        dim, index = slab_indices(data, text)
        slabs.setdefault(dim, []).append(index)
    for dim, found in slabs.items():
        data = ops.isel(data, dim, found[0] if len(found) == 1 else np.unique(np.concatenate(found)))
    return data


def slab_indices(data: Data, text: str):
    """dim,min[,max[,stride]] -> (dim, indices). Integers are 0-based indices, decimals
    coordinate values."""
    parts = text.split(",")
    if not 2 <= len(parts) <= 4:
        raise ToolError(f"bad hyperslab '{text}'")
    dim, lo = parts[0], parts[1]
    if dim not in data.sizes:
        raise ToolError(f"no dimension '{dim}'")
    n = data.sizes[dim]
    hi = parts[2] if len(parts) > 2 else lo
    try:
        stride = int(parts[3]) if len(parts) > 3 and parts[3] else 1
        by_value = any(c in s for s in (lo, hi) for c in ".eE")
        if by_value:
            if dim not in data.vars:
                raise ToolError(f"'{dim}' has no coordinate values")
            coord = data.vars[dim].data.astype(float)
            if len(parts) == 2:                              # nearest point
                return dim, np.array([np.abs(coord - float(lo)).argmin()])
            a = float(lo) if lo else -np.inf
            b = float(hi) if hi else np.inf
            inside = (coord >= a) & (coord <= b) if a <= b else (coord >= a) | (coord <= b)
            idx = np.where(inside)[0]
        else:
            a = int(lo) if lo else 0
            b = int(hi) if hi else n - 1
            if not (0 <= a < n and 0 <= b < n):
                raise ToolError(f"index out of range for '{dim}' (size {n})")
            idx = np.arange(a, b + 1) if a <= b else np.r_[a:n, 0:b + 1]
    except ValueError as exc:
        raise ToolError(f"bad hyperslab '{text}' (dates and units strings are not supported)") from exc
    if stride < 1:
        raise ToolError("stride must be positive")
    return dim, idx[::stride]


def _stat(opts):
    name = opts.get("operation", "avg")
    if name not in STAT_NAMES:
        raise ToolError(f"unsupported operation '{name}'")
    return STAT_NAMES[name]


def _attribute(data: Data, text: str):
    """ncatted spec: att_nm,var_nm,mode,att_type,att_val"""
    parts = text.split(",", 4)
    if len(parts) < 3:
        raise ToolError(f"bad -a '{text}' (att,var,mode,type,value)")
    att, var, mode = parts[:3]
    kind = parts[3] if len(parts) > 3 else ""
    raw = parts[4] if len(parts) > 4 else ""
    if mode not in ("a", "c", "d", "m", "o"):
        raise ToolError(f"unknown ncatted mode '{mode}'")
    if not att and mode != "d":
        raise ToolError("attribute name is required")
    if var == "global":
        targets = [data.attrs]
    elif var:
        if var not in data.vars:
            raise ToolError(f"no such variable: {var}")
        targets = [data.vars[var]]
    else:
        targets = list(data.vars.values())
    value = None
    if mode != "d":
        types = {"c": None, "f": "float32", "d": "float64", "i": "int32", "l": "int32", "s": "int16", "b": "int8"}
        if kind not in types:
            raise ToolError(f"unsupported attribute type '{kind}'")
        if types[kind] is None:
            value = raw
        else:
            try:
                arr = np.array([float(x) for x in raw.split(",")]).astype(types[kind])
            except ValueError as exc:
                raise ToolError(f"bad numeric value '{raw}'") from exc
            value = arr[0] if arr.size == 1 else arr
    for target in targets:
        attrs = target if isinstance(target, dict) else target.attrs
        if att in ("_FillValue", "missing_value") and not isinstance(target, dict):
            if mode == "d":
                target.fill = None
                if np.isnan(target.data).any() if target.kind == "f" else False:
                    raise ToolError("cannot delete _FillValue while data are missing")
            else:
                if target.kind not in "iuf":
                    raise ToolError("_FillValue on a non-numeric variable")
                if mode == "c" and target.fill is not None:
                    continue
                if mode == "m" and target.fill is None:
                    continue
                target.fill = np.ravel(value)[0]       # missing cells follow the new value
            continue
        if mode == "d":
            if att:
                attrs.pop(att, None)
            else:
                attrs.clear()
        elif mode == "o" or (mode == "c" and att not in attrs) or (mode == "m" and att in attrs):
            attrs[att] = value
        elif mode == "a":
            if att not in attrs:
                attrs[att] = value
            elif isinstance(value, str):
                attrs[att] = str(attrs[att]) + value
            else:
                attrs[att] = np.append(attrs[att], value)


def _rename(data: Data, opts):
    def pair(text):
        old, sep, new = text.partition(",")
        if not sep or not new:
            raise ToolError(f"expected old,new, got '{text}'")
        optional = old.startswith(".")
        return old.lstrip("."), new, optional

    for text in opts.get("rdim", []):
        old, new, optional = pair(text)
        if old not in data.sizes:
            if optional:
                continue
            raise ToolError(f"no dimension '{old}'")
        if new in data.sizes:
            raise ToolError(f"dimension '{new}' already exists")
        for v in data.vars.values():
            v.dims = tuple(new if d == old else d for d in v.dims)
        data.unlimited = {new if d == old else d for d in data.unlimited}
    for text in opts.get("rvar", []):
        old, new, optional = pair(text)
        if old not in data.vars:
            if optional:
                continue
            raise ToolError(f"no variable '{old}'")
        if new in data.vars:
            raise ToolError(f"variable '{new}' already exists")
        data.vars = {new if k == old else k: v for k, v in data.vars.items()}
    for text in opts.get("ratt", []):
        old, new, optional = pair(text)
        var, sep, att = old.rpartition("@")
        if sep:
            if var != "global" and var not in data.vars:
                raise ToolError(f"no variable '{var}'")
            targets = [data.attrs if var == "global" else data.vars[var].attrs]
        else:
            targets = [data.attrs] + [v.attrs for v in data.vars.values()]
        hit = False
        for attrs in targets:
            if att in attrs:
                attrs[new.rpartition("@")[2]] = attrs.pop(att)
                hit = True
        if not hit and not optional:
            raise ToolError(f"no attribute '{old}'")


def compute(tool, opts, inputs) -> Data:
    if tool == "ncks":
        out = inputs[0]
        for dim in [opts[k] for k in ("mkrec",) if k in opts]:
            if dim not in out.sizes:
                raise ToolError(f"no dimension '{dim}'")
            out.unlimited = {dim}
            for v in out.vars.values():
                if dim in v.dims:                       # record dimension goes first
                    axis = v.dims.index(dim)
                    v.data = np.moveaxis(v.data, axis, 0)
                    v.dims = (dim,) + tuple(d for d in v.dims if d != dim)
        if "fixrec" in opts:
            out.unlimited -= set(out.unlimited) if opts["fixrec"] == "all" else {opts["fixrec"]}
        return out
    if tool in ("ncra", "ncrcat"):
        rec = ops.record_dim(inputs[0])
        joined = inputs[0] if len(inputs) == 1 else ops.concat(inputs, rec)
        joined.unlimited.add(rec)
        return joined if tool == "ncrcat" else ops.reduce_data(joined, [rec], _stat(opts), mean_time=True)
    if tool in ("nces", "ncea"):
        return ops.ensemble(inputs, _stat(opts))
    if tool == "ncecat":
        new = opts.get("unew", "record")
        if new in inputs[0].sizes:
            raise ToolError(f"dimension '{new}' already exists")
        fields = ops.field_names(inputs[0])
        stacked = []
        time = ops.find_time(inputs[0])
        for d in inputs:
            ops.check_grid(inputs[0], d)
            d = d.copy()
            # like NCO, time labels of a stacked file come from the first input
            if time and time in d.vars and d.vars[time].shape == inputs[0].vars[time].shape:
                d.vars[time] = inputs[0].vars[time].copy()
            for name in fields:
                if name not in d.vars:
                    raise ToolError(f"variable '{name}' missing in one input")
                v = d.vars[name]
                v.data, v.dims = v.data[None, ...], (new,) + v.dims
            stacked.append(d)
        return ops.concat(stacked, new, convert_time=False)
    if tool in ("ncdiff", "ncbo"):
        if len(inputs) != 2:
            raise ToolError(f"{tool} needs two input files")
        names = {"add": "add", "+": "add", "sbt": "sub", "-": "sub", "dff": "sub", "diff": "sub",
                 "mlt": "mul", "dvd": "div"}
        op = opts.get("operation", "sbt")
        if op not in names:
            raise ToolError(f"unsupported operation '{op}'")
        return ops.binary(inputs[0], inputs[1], names[op], scalars=True)
    if tool == "ncflint":
        if len(inputs) != 2:
            raise ToolError("ncflint needs two input files")
        try:
            weights = [float(x) for x in opts.get("weight", "0.5").split(",")]
        except ValueError as exc:
            raise ToolError("ncflint -w needs numbers") from exc
        w1, w2 = weights if len(weights) == 2 else (weights[0], 1 - weights[0])
        scaled = [ops.map_fields(d, lambda a, w=w: a * w, scalars=True) for d, w in zip(inputs, (w1, w2))]
        return ops.binary(scaled[0], scaled[1], "add", scalars=True)
    if tool == "ncwa":
        data = inputs[0]
        dims = _names(opts, "average") or list(data.sizes)
        weights = None
        if "weight" in opts:
            if opts["weight"] not in data.vars:
                raise ToolError(f"no weight variable '{opts['weight']}'")
            weights = data.vars[opts["weight"]]
            for name in ops.field_names(data):
                v = data.vars[name]
                if set(v.dims) & set(dims) and not set(weights.dims) <= set(v.dims):
                    raise ToolError(f"weight '{opts['weight']}' does not conform to '{name}'")
        if weights is not None and weights.data.dtype.kind == "f":
            weights = weights.copy(data=np.nan_to_num(weights.data, nan=0.0))
        out = ops.reduce_data(data, dims, _stat(opts), weights, mean_time=True)
        for v in out.vars.values():                      # ncwa removes the dimensions
            axes = tuple(i for i, d in enumerate(v.dims) if d in dims)
            if axes:
                v.data = v.data.squeeze(axes)
                v.dims = tuple(d for d in v.dims if d not in dims)
        out.unlimited -= set(dims)
        return out
    if tool == "ncpdq":
        order = _names(opts, "order")
        if not order:
            raise ToolError("ncpdq: only -a reordering/reversal is supported")
        out = inputs[0]
        reverse = [d[1:] for d in order if d.startswith("-")]
        names = [d.lstrip("-") for d in order]
        for d in names:
            if d not in out.sizes:
                raise ToolError(f"no dimension '{d}'")
        for d in reverse:
            out = ops.isel(out, d, slice(None, None, -1))
        for v in out.vars.values():
            slots = [i for i, d in enumerate(v.dims) if d in names]
            wanted = [d for d in names if d in v.dims]
            axes = list(range(v.data.ndim))
            for slot, d in zip(slots, wanted):
                axes[slot] = v.dims.index(d)
            v.data = np.transpose(v.data, axes)
            v.dims = tuple(v.dims[i] for i in axes)
        # a record dimension that is no longer outermost becomes fixed
        out.unlimited = {d for d in out.unlimited
                         if all(d not in v.dims or v.dims[0] == d for v in out.vars.values())}
        return out
    if tool == "ncap2":
        scripts = opts.get("script")
        if not scripts:
            raise ToolError("ncap2: give expressions with -s")
        script = ";".join(scripts)
        out = ops.assign(inputs[0], script)
        if opts.get("only"):
            names = {s.split("=")[0].strip() for s in script.split(";") if s.strip()}
            keep = ops.coordinate_names(inputs[0]) | names
            out.vars = {k: v for k, v in out.vars.items() if k in keep}
        return out
    raise ToolError(f"unknown tool {tool}")


def run(tool, argv, history="") -> int:
    if not argv or argv[0] == "--help":
        print(usage(tool))
        return 0
    opts, files = parse(tool, argv)
    output = opts.get("output")
    printing = tool == "ncks" and any(opts.get(k) for k in ("meta", "gmeta", "values"))
    in_place = tool in ("ncrename", "ncatted")
    if in_place:
        if output is None and len(files) == 2:
            output = files.pop()
        if len(files) != 1:
            raise ToolError(f"{tool}: expected input [output]")
    elif output is None and not (printing and len(files) == 1):
        if len(files) < 2:
            raise ToolError(f"{tool}: need input and output files")
        output = files.pop()
    if not files:
        raise ToolError(f"{tool}: no input file")
    if tool in ("ncks", "ncwa", "ncpdq", "ncap2") and len(files) != 1:
        raise ToolError(f"{tool}: takes one input file")

    limit_file_caches(len(files))
    inputs = [read(f) for f in files]
    if tool not in ("ncrename", "ncatted", "ncap2"):
        inputs = [subset(d, opts) for d in inputs]

    if tool == "ncrename":
        _rename(inputs[0], opts)
        result = inputs[0]
    elif tool == "ncatted":
        for spec in opts.get("att", []):
            _attribute(inputs[0], spec)
        result = inputs[0]
    else:
        result = compute(tool, opts, inputs)

    if printing:
        text = ops.describe(result, with_values=opts.get("values", False))
        print(text)
    if output is None and not in_place:
        return 0

    fmt = "netcdf4" if opts.get("nc4") else "classic" if opts.get("nc3") else None
    target = output or files[0]
    overwrite = bool(opts.get("overwrite")) or (in_place and output is None)
    if opts.get("append"):
        from pathlib import Path
        if Path(target).exists():
            base = read(target)
            for d, n in result.sizes.items():
                if base.sizes.get(d, n) != n:
                    raise ToolError(f"-A: dimension '{d}' differs from the one in {target}")
            base.vars.update(result.vars)
            base.attrs.update({k: v for k, v in result.attrs.items() if k != "history"})
            base.unlimited |= result.unlimited
            result, overwrite = base, True
    if history and not opts.get("nohistory"):
        result.attrs["history"] = "\n".join(filter(None, [history, str(result.attrs.get("history", ""))]))
    result.flavour = netcdf_flavour(files[0])
    write(result, target, overwrite=overwrite, fmt=fmt)
    return 0
