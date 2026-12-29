"""Climate analysis: Standardized Precipitation Index and monotonic trends.

SPI (McKee et al. 1993): N-month precipitation totals; for each calendar month a gamma
distribution is fitted to the non-zero totals of the baseline years (Thom's maximum
likelihood approximation), mixed with the probability of zero, and mapped to a standard
normal deviate. Values are limited to +/-3.09.

SPEI (Vicente-Serrano et al. 2010): the same steps for the water balance (precipitation
minus PET), with a three-parameter log-logistic distribution fitted by unbiased
probability-weighted moments, as in the R package SPEI. Limited to +/-3.09.

PET: Thornthwaite (monthly mean temperature) and Hargreaves (monthly mean daily minimum
and maximum temperature), following the R package SPEI, in mm per month.

Trend: Theil-Sen slope and the Mann-Kendall test with tie correction, on one value per
year. Serial correlation is not corrected for.
"""
from __future__ import annotations

import sys
import warnings

import numpy as np
from scipy import special

from pvcdo_io import Data, ToolError, Var, date_to_seconds, dates, find_time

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


def _rolled(a, scale):
    out = np.full(a.shape, np.nan)
    if a.shape[0] >= scale:
        out[scale - 1:] = np.lib.stride_tricks.sliding_window_view(a, scale, axis=0).sum(axis=-1)
    return out


def spei_values(balance, months, years, scale, base) -> np.ndarray:
    """balance: (time, ...) monthly precipitation minus PET, consecutive months."""
    rolled = _rolled(np.asarray(balance, dtype="float64"), scale)
    out = np.full(rolled.shape, np.nan)
    for month in range(1, 13):
        rows = np.flatnonzero(months == month)
        if not rows.size:
            continue
        fit = np.sort(rolled[rows[(years[rows] >= base[0]) & (years[rows] <= base[1])]], axis=0)
        n = (~np.isnan(fit)).sum(0).astype("float64")          # NaN sorts last
        rank = np.arange(fit.shape[0], dtype="float64").reshape((-1,) + (1,) * (fit.ndim - 1))
        x = np.where(np.isnan(fit), 0.0, fit)
        with np.errstate(all="ignore"):
            b0 = x.sum(0) / n                                   # probability-weighted moments
            b1 = (x * rank).sum(0) / (n * (n - 1))
            b2 = (x * rank * (rank - 1)).sum(0) / (n * (n - 1) * (n - 2))
            l1, l2, l3 = b0, 2 * b1 - b0, 6 * b2 - 6 * b1 + b0
            t3 = l3 / l2
            k = -t3                                             # Hosking's generalized logistic
            small = np.abs(k) <= 1e-6
            k = np.where(small, 0.0, k)
            gg = np.where(small, 1.0, k * np.pi / np.sin(k * np.pi))
            alpha = l2 / gg
            xi = np.where(small, l1, l1 - alpha * (1 - gg) / np.where(small, 1, k))
            value = rolled[rows]
            y = (value - xi) / alpha
            arg = 1 - k * y
            y = np.where(small, y, -np.log(np.where(arg > 0, arg, 1)) / np.where(small, 1, k))
            p = 1 / (1 + np.exp(-y))
            p = np.where(~small & (arg <= 0), np.where(k < 0, 0.0, 1.0), p)
            z = np.clip(special.ndtri(p), -LIMIT, LIMIT)
        varies = np.sum((x != x[0]) & ~np.isnan(fit), axis=0) > 0
        ok = (n >= MIN_WET) & varies & (l2 > 0) & (np.abs(t3) < 1)
        out[rows] = np.where(ok & ~np.isnan(value), z, np.nan)
    return out


def _monthly(data: Data, what: str):
    """(time dimension, years, months, name of the one field) of a monthly series."""
    tdim, stamps, names = _fields(data)
    if len(names) != 1:
        raise ToolError(f"{what} must hold one variable over time, not {', '.join(names)} (use selname)")
    index = [t[0] * 12 + t[1] for t in stamps]
    if any(b - a != 1 for a, b in zip(index, index[1:])):
        raise ToolError(f"{what} must hold consecutive monthly values in time order")
    return tdim, np.array([t[0] for t in stamps]), np.array([t[1] for t in stamps]), names[0]


def _aligned(data: Data, name: str, tdim: str, like: Var, likedim: str):
    """data's field as (time, ...) after checking it has the dimensions of `like`."""
    v = data.vars[name]
    rest = [d for d in v.dims if d != tdim]
    other = [d for d in like.dims if d != likedim]
    if len(rest) != len(other) or v.shape[v.dims.index(tdim)] != like.shape[like.dims.index(likedim)]:
        raise ToolError("the two inputs differ in shape")
    a = np.moveaxis(np.asarray(v.data, dtype="float64"), v.dims.index(tdim), 0)
    if a.shape[1:] != tuple(like.shape[like.dims.index(d)] for d in other):
        raise ToolError("the two inputs differ in shape")
    return a


def _same_series(a: Data, b: Data, first, second):
    from pvcdo_ops import check_grid
    check_grid(a, b)
    if not (np.array_equal(first[1], second[1]) and np.array_equal(first[2], second[2])):
        raise ToolError("the two inputs do not cover the same months")


def spei(precip: Data, pet: Data, scale: int, base=None) -> Data:
    from pvcdo_ops import isel
    if not 1 <= scale <= 48:
        raise ToolError("SPEI scale must be 1 to 48 months")
    first, second = _monthly(precip, "precipitation"), _monthly(pet, "PET")
    _same_series(precip, pet, first, second)
    tdim, years, months, name = first
    base = base or (int(years[0]), int(years[-1]))
    n_years = len({y for y in years if base[0] <= y <= base[1]})
    if n_years < 10:
        raise ToolError(f"the baseline {base[0]}-{base[1]} holds {n_years} year(s) of data; SPEI needs at least 10")
    if n_years < 30:
        _warn(f"SPEI baseline has {n_years} years; 30 or more are recommended")
    v, w = precip.vars[name], pet.vars[second[3]]
    units = [str(x.attrs.get("units", "")).replace(" ", "").lower() for x in (v, w)]
    if all(units) and units[0] != units[1]:
        raise ToolError(f"precipitation is in '{v.attrs['units']}' but PET in '{w.attrs['units']}'; "
                        "convert both to mm per month")
    axis = v.dims.index(tdim)
    p = np.moveaxis(np.asarray(v.data, dtype="float64"), axis, 0)
    e = _aligned(pet, second[3], second[0], v, tdim)
    for values, label in ((p, "precipitation"), (e, "PET")):
        if np.nanmin(values, initial=0.0) < 0:
            raise ToolError(f"{label} has negative values (ERA5 stores evaporation as negative: multiply "
                            "by -1 first)")
    out = isel(precip, tdim, slice(None))
    del out.vars[name]
    z = spei_values(p - e, months, years, scale, base)
    out.vars["spei"] = Var(v.dims, np.moveaxis(z, 0, axis).astype("float32"),
                           {"units": "1", "baseline": f"{base[0]}-{base[1]}",
                            "long_name": f"{scale}-month Standardized Precipitation Evapotranspiration Index"},
                           fill=-9999.0)
    return out


def _month_geometry(data: Data, years, months):
    """(length of each month, day of year of its middle), in the file's calendar."""
    calendar = data.vars[find_time(data)].attrs.get("calendar")
    length, middle = [], []
    for y, m in zip(years, months):
        start = date_to_seconds((int(y), int(m), 1, 0, 0, 0), calendar)
        end = date_to_seconds((int(y) + (m == 12), int(m) % 12 + 1, 1, 0, 0, 0), calendar)
        days = (end - start) / 86400
        day_of_year = (start - date_to_seconds((int(y), 1, 1, 0, 0, 0), calendar)) / 86400 + 1
        length.append(days)
        middle.append(day_of_year + np.round(days / 2 - 1))
    return np.array(length), np.array(middle)


def _celsius(a, v: Var):
    units = str(v.attrs.get("units", "")).strip().lower()
    if units in ("k", "kelvin"):
        return a - 273.15
    if np.nanmax(a, initial=0.0) > 70:
        raise ToolError(f"temperatures reach {np.nanmax(a):.0f}; give them in degrees Celsius or K "
                        "(with units 'K')")
    return a


def _latitude(data: Data, v: Var, tdim: str):
    """Latitude in radians, shaped to broadcast over (time, ...)."""
    from pvcdo_ops import lonlat
    lat = lonlat(data)[1]
    if not lat or data.vars[lat].ndim != 1 or data.vars[lat].dims[0] not in v.dims:
        raise ToolError("PET needs a one-dimensional latitude coordinate")
    rest = [d for d in v.dims if d != tdim]
    shape = [1] + [data.vars[lat].shape[0] if d == data.vars[lat].dims[0] else 1 for d in rest]
    return data.vars[lat].data.astype("float64").reshape(shape) / 57.2957795


def _pet_output(data: Data, name, v, tdim, values, method) -> Data:
    from pvcdo_ops import isel
    out = isel(data, tdim, slice(None))
    del out.vars[name]
    out.vars["pet"] = Var(v.dims, np.moveaxis(values, 0, v.dims.index(tdim)).astype("float32"),
                          {"units": "mm", "long_name": f"monthly potential evapotranspiration ({method})"},
                          fill=-9999.0)
    return out


def thornthwaite(data: Data) -> Data:
    tdim, years, months, name = _monthly(data, "temperature")
    if len(months) < 12:
        raise ToolError("Thornthwaite needs at least 12 months, for the annual heat index")
    v = data.vars[name]
    t = _celsius(np.moveaxis(np.asarray(v.data, dtype="float64"), v.dims.index(tdim), 0), v)
    length, middle = (x.reshape((-1,) + (1,) * (t.ndim - 1)) for x in _month_geometry(data, years, months))
    lat = _latitude(data, v, tdim)
    declination = 0.4093 * np.sin(2 * np.pi * middle / 365 - 1.405)
    daylight = 24 / np.pi * np.arccos(np.clip(-np.tan(lat) * np.tan(declination), -1, 1))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)          # all-missing cells
        normals = np.stack([np.nanmean(t[months == m], axis=0) for m in range(1, 13)])
    heat = ((np.maximum(normals, 0) / 5) ** 1.514).sum(0)       # missing if a month never has data
    power = 6.75e-07 * heat ** 3 - 7.71e-05 * heat ** 2 + 0.01792 * heat + 0.49239
    with np.errstate(all="ignore"):
        pet = daylight / 12 * length / 30 * 16 * (10 * np.maximum(t, 0) / heat) ** power
    pet = np.where(heat > 0, pet, 0.0)
    pet = np.where(np.isnan(t) | np.isnan(heat), np.nan, pet)
    return _pet_output(data, name, v, tdim, pet, "Thornthwaite")


def hargreaves(tmin: Data, tmax: Data) -> Data:
    first, second = _monthly(tmin, "minimum temperature"), _monthly(tmax, "maximum temperature")
    _same_series(tmin, tmax, first, second)
    tdim, years, months, name = first
    v = tmin.vars[name]
    low = _celsius(np.moveaxis(np.asarray(v.data, dtype="float64"), v.dims.index(tdim), 0), v)
    high = _celsius(_aligned(tmax, second[3], second[0], v, tdim), tmax.vars[second[3]])
    length, middle = (x.reshape((-1,) + (1,) * (low.ndim - 1)) for x in _month_geometry(tmin, years, months))
    lat = _latitude(tmin, v, tdim)
    declination = 0.409 * np.sin(0.0172 * middle - 1.39)
    distance = 1 + 0.033 * np.cos(0.0172 * middle)
    sunset = np.arccos(np.clip(-np.tan(lat) * np.tan(declination), -1, 1))
    radiation = np.maximum(37.6 * distance * (sunset * np.sin(lat) * np.sin(declination)
                                              + np.cos(lat) * np.cos(declination) * np.sin(sunset)), 0)
    pet = 0.0023 * 0.408 * radiation * ((low + high) / 2 + 17.8) * np.sqrt(np.maximum(high - low, 0))
    pet = np.where(np.isnan(low) | np.isnan(high), np.nan, np.maximum(pet, 0) * length)
    return _pet_output(tmin, name, v, tdim, pet, "Hargreaves")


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
