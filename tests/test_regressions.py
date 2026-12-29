"""One test for every bug fixed in the 2.0 audit. Expected values are computed here with
NumPy, or are the behaviour confirmed against CDO 2.4.0 / NCO 5.2.1."""
import netCDF4
import numpy as np
import pytest

import pvcdo_cli
import pvcdo_io as io

RNG = np.random.default_rng(7)
VALUES = RNG.normal(10, 3, (6, 3, 4)).astype("float32")
VALUES[:, 0, 0] = np.nan
MONTHS = [15, 45, 75, 105, 135, 165]                # days since 2001-01-01: January to June


def _data(values=VALUES, times=MONTHS, units="days since 2001-01-01", calendar="standard"):
    return io.Data({
        "time": io.Var(("time",), np.array(times, float), {"units": units, "calendar": calendar}),
        "lat": io.Var(("lat",), np.array([0.0, 10, 20]), {"units": "degrees_north"}),
        "lon": io.Var(("lon",), np.array([30.0, 31, 32, 33]), {"units": "degrees_east"}),
        "pr": io.Var(("time", "lat", "lon"), values.copy(), {"units": "mm"}, fill=-9999.0),
    }, unlimited=["time"])


@pytest.fixture
def source(tmp_path):
    io.write(_data(), tmp_path / "in.nc")
    return str(tmp_path / "in.nc")


def run(*args):
    assert pvcdo_cli.run([str(a) for a in args]) == 0


def values(path, name="pr"):
    with netCDF4.Dataset(path) as nc:
        return np.ma.filled(nc[name][:].astype("float64"), np.nan)


def test_subtract_single_time_step(tmp_path, source):
    run("sub", source, "-timmean", source, tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES - np.nanmean(VALUES, 0), atol=1e-5)


def test_vertical_spread_of_a_field_without_levels(tmp_path):
    data = _data()
    data.vars["level"] = io.Var(("level",), np.array([1000.0, 500.0]), {"units": "hPa"})
    data.vars["ta"] = io.Var(("time", "level", "lat", "lon"), np.stack([VALUES, VALUES + 2], 1))
    io.write(data, tmp_path / "in.nc")
    run("vertstd", tmp_path / "in.nc", tmp_path / "o.nc")
    np.testing.assert_array_equal(values(tmp_path / "o.nc"), np.where(np.isnan(VALUES), np.nan, 0))


def test_setctomiss_is_exact(tmp_path):
    data = VALUES.copy()
    data[1, 1, :2] = 10.0, 10.000005
    io.write(_data(data), tmp_path / "in.nc")
    run("setctomiss,10", tmp_path / "in.nc", tmp_path / "o.nc")
    out = values(tmp_path / "o.nc")
    assert np.isnan(out[1, 1, 0]) and not np.isnan(out[1, 1, 1])


@pytest.mark.parametrize("command,expected", [(["timmean"], [[0, 6]]), (["ncra"], [[2.5, 3.5]])])
def test_time_bounds(tmp_path, command, expected):
    data = _data(times=np.arange(6))
    data.vars["time"].attrs["bounds"] = "time_bnds"
    data.vars["time_bnds"] = io.Var(("time", "nb"), np.c_[np.arange(6.0), np.arange(6.0) + 1])
    io.write(data, tmp_path / "in.nc")
    run(*command, tmp_path / "in.nc", tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc", "time_bnds"), expected)


def test_ncwa_averages_time_and_skips_missing_weight(tmp_path):
    data = _data()
    weight = np.ones((3, 4))
    weight[1, 1] = np.nan
    data.vars["w"] = io.Var(("lat", "lon"), weight, fill=-9999.0)
    io.write(data, tmp_path / "in.nc")
    run("ncwa", "-a", "time", tmp_path / "in.nc", tmp_path / "t.nc")
    assert values(tmp_path / "t.nc", "time") == np.mean(MONTHS)
    run("ncwa", "-w", "w", "-a", "lat,lon", tmp_path / "in.nc", tmp_path / "o.nc")
    good = ~np.isnan(VALUES) & ~np.isnan(weight)
    expected = [VALUES[i][good[i]].mean() for i in range(6)]
    np.testing.assert_allclose(values(tmp_path / "o.nc"), expected, rtol=1e-6)


def test_average_option_processes_every_record(tmp_path, source):
    run("-O", "-a", "lat,lon", source, tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc"), np.nanmean(VALUES, (1, 2)), rtol=1e-6)


def test_ncks_multislab(tmp_path, source):
    run("ncks", "-d", "time,0,1", "-d", "time,4,5", source, tmp_path / "o.nc")
    np.testing.assert_array_equal(values(tmp_path / "o.nc", "time"), [15, 45, 135, 165])


def test_scipy_writer_keeps_records_next_to_a_scalar(tmp_path):
    data = _data()
    data.vars["crs"] = io.Var((), np.int32(7))
    io._write_scipy(data, tmp_path / "o.nc")
    np.testing.assert_array_equal(values(tmp_path / "o.nc", "time"), MONTHS)
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES)
    with netCDF4.Dataset(tmp_path / "o.nc") as nc:
        assert nc.dimensions["time"].isunlimited() and nc["crs"][...] == 7


@pytest.mark.parametrize("units,calendar,first", [("months since 2001-01-31", "standard", "2001-02-28"),
                                                  ("days since 1900-02-28", "julian", "1900-02-29")])
def test_monthly_units_and_julian_calendar(units, calendar, first):
    stamps = io.dates(_data(times=np.arange(1, 7), units=units, calendar=calendar))[1]
    assert "%04d-%02d-%02d" % stamps[0][:3] == first


@pytest.mark.parametrize("flavour", ["NETCDF3_CLASSIC", "NETCDF4_CLASSIC", "NETCDF4"])
def test_format_and_compression_are_kept(tmp_path, flavour):
    zlib = flavour != "NETCDF3_CLASSIC"
    with netCDF4.Dataset(tmp_path / "in.nc", "w", format=flavour) as nc:
        nc.createDimension("time", None)
        nc.createDimension("x", 4)
        nc.createVariable("pr", "f4", ("time", "x"), zlib=zlib)[:] = np.ones((2, 4))
    run("copy", tmp_path / "in.nc", tmp_path / "o.nc")
    with netCDF4.Dataset(tmp_path / "o.nc") as nc:
        assert nc.data_model == flavour
        assert bool((nc["pr"].filters() or {}).get("zlib")) == zlib


def test_ymonsub(tmp_path, source):
    run("ymonsub", source, "-ymonmean", source, tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc"), np.where(np.isnan(VALUES), np.nan, 0), atol=1e-5)


@pytest.mark.parametrize("stat", ["mean", "avg", "sum", "std1", "max"])
@pytest.mark.parametrize("axes", [(0,), (1, 2)])
def test_block_reduction_matches_one_pass(monkeypatch, stat, axes):
    import pvcdo_ops as ops
    values = RNG.normal(size=(13, 7, 11)).astype("float32")
    values[RNG.random(values.shape) < 0.2] = np.nan
    weights = RNG.random(values.shape)
    whole = ops.reduce_array(values, axes, stat, weights)
    monkeypatch.setattr(ops, "BLOCK", 20)
    np.testing.assert_allclose(ops.reduce_array(values, axes, stat, weights), whole, rtol=1e-12)


@pytest.mark.parametrize("stat", ["mean", "avg", "sum", "min", "max", "std", "std1", "var", "var1", "rms"])
@pytest.mark.parametrize("axes", [(0,), (1, 2), (0, 1, 2)])
def test_streamed_reduction_matches_in_memory(monkeypatch, tmp_path, stat, axes):
    import pvcdo_ops as ops
    values = RNG.normal(5, 2, (23, 7, 11))
    values[RNG.random(values.shape) < 0.2] = np.nan
    values[:, 0, 0] = np.nan                  # never valid
    values[:9, 1, 1] = np.nan                 # whole first slabs missing
    values[:, 2, 2] = 4.0                     # complete column
    weights = RNG.random(values.shape)
    expected = ops.reduce_array(values, axes, stat, weights)
    monkeypatch.setattr(ops, "BLOCK", 200)    # 2 time steps per slab
    stored = io.Var(("t", "y", "x"), loader=_Slabs(values), shape=values.shape, mem_dtype="float64")
    np.testing.assert_allclose(ops.reduce_stored(stored, axes, stat, weights), expected, rtol=1e-10, atol=1e-12)
    assert not stored.loaded                  # never read as a whole


class _Slabs:
    def __init__(self, values):
        self.values = values

    def __call__(self):
        return self.values

    def take(self, axis, idx):
        return _Slabs(np.take(self.values, idx, axis))


@pytest.mark.parametrize("operator", ["timmean", "timstd", "timmax", "monsum", "fldmean", "zonsum"])
def test_commands_give_the_same_result_when_streaming(monkeypatch, tmp_path, operator):
    import pvcdo_ops as ops
    values_ = RNG.gamma(1, 5, (400, 20, 20)).astype("float32")        # above LAZY_ABOVE
    values_[RNG.random(values_.shape) < 0.1] = np.nan
    data = _data(values_[:, :3, :4], times=np.arange(400))
    data.vars["lat"] = io.Var(("lat",), np.linspace(-20, 20, 20), {"units": "degrees_north"})
    data.vars["lon"] = io.Var(("lon",), np.arange(20.0), {"units": "degrees_east"})
    data.vars["pr"] = io.Var(("time", "lat", "lon"), values_, {"units": "mm"}, fill=-9999.0)
    io.write(data, tmp_path / "in.nc")
    run(operator, tmp_path / "in.nc", tmp_path / "whole.nc")
    monkeypatch.setattr(ops, "BLOCK", 4000)                              # 10 time steps per slab
    calls = []
    original = ops.reduce_stored
    monkeypatch.setattr(ops, "reduce_stored", lambda *a: calls.append(1) or original(*a))
    run(operator, tmp_path / "in.nc", tmp_path / "streamed.nc")
    assert calls
    np.testing.assert_allclose(values(tmp_path / "streamed.nc"), values(tmp_path / "whole.nc"), rtol=1e-6)


def _large(tmp_path, fmt="NETCDF4", zlib=False, kind="f4"):
    """A file above LAZY_ABOVE, so that pvcdo leaves it on disk until it is needed."""
    values_ = np.random.default_rng(3).integers(0, 500, (400, 20, 20)).astype(kind)
    with netCDF4.Dataset(tmp_path / "big.nc", "w", format=fmt) as nc:
        nc.createDimension("time", None)
        nc.createDimension("lat", 20)
        nc.createDimension("lon", 20)
        t = nc.createVariable("time", "f8", ("time",))
        t.units = "days since 2001-01-01"
        t[:] = np.arange(400)
        for name, n, units in (("lat", 20, "degrees_north"), ("lon", 20, "degrees_east")):
            v = nc.createVariable(name, "f8", (name,))
            v.units = units
            v[:] = np.arange(n)
        v = nc.createVariable("pr", kind, ("time", "lat", "lon"), fill_value=-99, **({"zlib": True} if zlib else {}))
        data = np.ma.array(values_)
        data[::7, 3, :] = np.ma.masked
        v[:] = data
    return str(tmp_path / "big.nc")


@pytest.mark.parametrize("command", [["mulc,2"], ["sub", "-timmean"], ["ymonsub", "-ymonmean"], ["add", "SELF"],
                                     ["seltimestep,5/200"], ["fldmean", "-mulc,2"]])
@pytest.mark.parametrize("fmt,zlib,kind", [("NETCDF4", True, "f4"), ("NETCDF3_CLASSIC", False, "i4")])
def test_streamed_output_matches_in_memory(monkeypatch, tmp_path, command, fmt, zlib, kind):
    import pvcdo_ops as ops
    source = _large(tmp_path, fmt, zlib, kind)
    args = [command[0]]
    if command[0] in ("sub", "ymonsub"):
        args += [source, command[1], source]
    elif command[0] == "add":
        args += [source, source]
    else:
        args += command[1:] + [source]
    run(*args, tmp_path / "whole.nc")
    monkeypatch.setattr(ops, "BLOCK", 4000)                  # 10 time steps per slab
    monkeypatch.setattr(io, "STREAM_ABOVE", 4000)
    used = []
    original = io._write_slabs
    monkeypatch.setattr(io, "_write_slabs", lambda *a: used.append(1) or original(*a))
    run(*args, tmp_path / "streamed.nc")
    assert used or command[0] == "fldmean"                   # its result is small
    np.testing.assert_allclose(values(tmp_path / "streamed.nc"), values(tmp_path / "whole.nc"), rtol=1e-6, atol=1e-9)
    with netCDF4.Dataset(tmp_path / "streamed.nc") as a, netCDF4.Dataset(tmp_path / "whole.nc") as b:
        assert a.data_model == b.data_model and a["pr"].dtype == b["pr"].dtype
        assert a["pr"].filters() == b["pr"].filters()


def test_streaming_onto_the_input_file(monkeypatch, tmp_path):
    source = _large(tmp_path)
    before = values(source)
    monkeypatch.setattr(io, "STREAM_ABOVE", 4000)
    run("-O", "mulc,2", source, source)
    np.testing.assert_array_equal(values(source), before * 2)


@pytest.mark.parametrize("stream", [False, True])
def test_result_equal_to_the_fill_value_stays_valid(monkeypatch, tmp_path, stream):
    source = _large(tmp_path)                                # _FillValue -99
    if stream:
        monkeypatch.setattr(io, "STREAM_ABOVE", 4000)
    before = values(source)
    run("subc,99", source, tmp_path / "o.nc")                # 0 - 99 is a real -99
    out = values(tmp_path / "o.nc")
    assert (before == 0).any()
    np.testing.assert_array_equal(out, before - 99)
