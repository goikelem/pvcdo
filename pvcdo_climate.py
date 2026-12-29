"""Climate analysis: Standardized Precipitation Index and monotonic trends.

SPI (McKee et al. 1993): N-month precipitation totals; for each calendar month a gamma
distribution is fitted to the non-zero totals of the baseline years (Thom's maximum
likelihood approximation), mixed with the probability of zero, and mapped to a standard
normal deviate. Values are limited to +/-3.09.

Trend: Theil-Sen slope and the Mann-Kendall test with tie correction, on one value per
year. Serial correlation is not corrected for.
"""
from __future__ import annotations

import sys
import warnings

import numpy as np
from scipy import special

from pvcdo_io import Data, ToolError, Var, dates

LIMIT = 3.09            # as NOAA's implementation
MIN_WET = 4             # non-zero baseline totals needed to fit a distribution
CELLS = 2000            # grid cells handled together in trend()


def _warn(text):
    print(f"pvcdo warning: {text}", file=sys.stderr)


def _fields(data: Data):
    """(time dimension, dates, names of the gridded fields that vary in time)."""
    from pvcdo_ops import field_names
    tdim, stamps = dates(data)
    names = [n for n in field_names(data) if tdim in data.vars[n].dims and data.vars[n].kind in "iuf"]
    if not names:
        raise ToolError("no numeric field with a time dimension")
    return tdim, stamps, names


def spi_values(totals, months, years, scale, base) -> np.ndarray:
    """totals: (time, ...) monthly precipitation, consecutive months."""
    a = np.asarray(totals, dtype="float64")
    if np.nanmin(a, initial=0.0) < 0:
        raise ToolError("precipitation has negative values; SPI needs amounts of 0 or more")
    rolled = np.full(a.shape, np.nan)
    if a.shape[0] >= scale:                     # a missing month makes the whole window missing
        windows = np.lib.stride_tricks.sliding_window_view(a, scale, axis=0)
        rolled[scale - 1:] = windows.sum(axis=-1)
    out = np.full(a.shape, np.nan)
    for month in range(1, 13):
        rows = np.flatnonzero(months == month)
        if not rows.size:
            continue
        fit = rolled[rows[(years[rows] >= base[0]) & (years[rows] <= base[1])]]
        valid, wet = ~np.isnan(fit), fit > 0
        n, n_wet = valid.sum(0), wet.sum(0)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean = np.where(wet, fit, 0).sum(0) / n_wet
            mean_log = np.where(wet, np.log(np.where(wet, fit, 1)), 0).sum(0) / n_wet
            A = np.log(mean) - mean_log
            shape = (1 + np.sqrt(1 + 4 * A / 3)) / (4 * A)
            zero = (n - n_wet) / n
            x = rolled[rows]
            p = zero + (1 - zero) * special.gammainc(shape, x / (mean / shape))
            z = np.clip(special.ndtri(p), -LIMIT, LIMIT)
        ok = (n_wet >= MIN_WET) & (A > 1e-12)
        out[rows] = np.where(ok & ~np.isnan(x), z, np.nan)
    return out


def spi(data: Data, scale: int, base=None) -> Data:
    from pvcdo_ops import isel
    if not 1 <= scale <= 48:
        raise ToolError("SPI scale must be 1 to 48 months")
    tdim, stamps, names = _fields(data)
    index = [t[0] * 12 + t[1] for t in stamps]
    if any(b - a != 1 for a, b in zip(index, index[1:])):
        raise ToolError("SPI needs consecutive monthly totals in time order; for daily data use "
                        "spi,N -monsum FILE (and leave out incomplete months)")
    years = np.array([t[0] for t in stamps])
    months = np.array([t[1] for t in stamps])
    base = base or (int(years[0]), int(years[-1]))
    n_years = len({y for y in years if base[0] <= y <= base[1]})
    if n_years < 10:
        raise ToolError(f"the baseline {base[0]}-{base[1]} holds {n_years} year(s) of data; SPI needs at least 10")
    if n_years < 30:
        _warn(f"SPI baseline has {n_years} years; 30 or more are recommended")
    out = isel(data, tdim, slice(None))
    for name in names:
        v = data.vars[name]
        units = str(v.attrs.get("units", ""))
        if "/" in units or "-1" in units:
            _warn(f"'{name}' is in '{units}'. SPI is defined on monthly totals, not rates")
        axis = v.dims.index(tdim)
        z = spi_values(np.moveaxis(v.data, axis, 0), months, years, scale, base)
        out.vars[name] = Var(v.dims, np.moveaxis(z, 0, axis).astype("float32"),
                             {"units": "1", "long_name": f"{scale}-month Standardized Precipitation Index",
                              "baseline": f"{base[0]}-{base[1]}"}, fill=-9999.0)
    return out


def mann_kendall(y, years):
    """y: (time, cells) with NaN for missing. Returns slope per year, p, tau, z, n."""
    i, j = np.triu_indices(len(years), 1)
    diff = y[j] - y[i]                                   # NaN where either value is missing
    valid = ~np.isnan(y)
    n = valid.sum(0).astype("float64")
    s = np.nansum(np.sign(diff), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # all-missing cells
        slope = np.nanmedian(diff / (years[j] - years[i])[:, None], axis=0)
    ties = np.zeros(y.shape[1])
    ordered = np.sort(y, axis=0)                             # NaN sorts last
    run = np.ones(y.shape[1])
    for k in range(1, len(years) + 1):
        same = ordered[k] == ordered[k - 1] if k < len(years) else np.zeros(y.shape[1], bool)
        ended = ~same
        ties += np.where(ended, run * (run - 1) * (2 * run + 5), 0)
        run = np.where(same, run + 1, 1)
    var = (n * (n - 1) * (2 * n + 5) - ties) / 18
    with np.errstate(all="ignore"):
        z = np.where(var > 0, (s - np.sign(s)) / np.sqrt(var), 0.0)
        tau = s / (n * (n - 1) / 2)
    p = special.erfc(np.abs(z) / np.sqrt(2))
    few = n < 4
    return [np.where(few, np.nan, q) for q in (slope, p, tau, z)] + [n]


def trend(data: Data) -> Data:
    from pvcdo_ops import isel
    tdim, stamps, names = _fields(data)
    years = np.array([t[0] for t in stamps], dtype="float64")
    if len(set(years)) != len(years):
        raise ToolError("trend needs one value per year; use for example trend -yearsum FILE, "
                        "or trend -yearmean -selmon,7 FILE")
    if len(years) < 4:
        raise ToolError("trend needs at least 4 years")
    if len(years) < 10:
        _warn(f"only {len(years)} years: the Mann-Kendall p-value is a rough approximation")
    out = isel(data, tdim, slice(-1, None))
    for name in names:
        del out.vars[name]
    for name in names:
        v = data.vars[name]
        axis = v.dims.index(tdim)
        a = np.moveaxis(np.asarray(v.data, dtype="float64"), axis, 0)
        flat = a.reshape(len(years), -1)
        parts = [mann_kendall(flat[:, c:c + CELLS], years) for c in range(0, flat.shape[1], CELLS)]
        units = str(v.attrs.get("units", ""))
        info = (("slope", f"{units} year-1".strip(), "Theil-Sen slope"),
                ("pvalue", "1", "Mann-Kendall two-sided p-value"),
                ("tau", "1", "Kendall tau"),
                ("z", "1", "Mann-Kendall Z"),
                ("n", "1", "number of years used"))
        for k, (suffix, unit, label) in enumerate(info):
            result = np.concatenate([p[k] for p in parts]).reshape((1,) + a.shape[1:])
            out.vars[f"{name}_{suffix}"] = Var(v.dims, np.moveaxis(result, 0, axis),
                                              {"units": unit, "long_name": f"{label} of {name}"}, fill=-9999.0)
    return out
