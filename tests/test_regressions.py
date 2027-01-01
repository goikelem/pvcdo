"""One test for every bug fixed in the 2.0 audit. Expected values are computed here with
NumPy, or are the behaviour confirmed against CDO 2.4.0 / NCO 5.2.1."""
import pytest

netCDF4 = pytest.importorskip("netCDF4")     # these tests read results with it
import numpy as np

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


def _yearly(tmp_path, count=4, fmt="NETCDF4", kind="f4"):
    """Consecutive files of 90 days each, with their own time units, each above LAZY_ABOVE."""
    paths = []
    for n in range(count):
        values_ = np.random.default_rng(n).integers(0, 500, (90, 40, 40)).astype(kind)
        path = tmp_path / f"part{n}.nc"
        with netCDF4.Dataset(path, "w", format=fmt) as nc:
            nc.createDimension("time", None)
            nc.createDimension("lat", 40)
            nc.createDimension("lon", 40)
            t = nc.createVariable("time", "f8", ("time",))
            t.units = f"days since {2001 + n}-01-01"
            t[:] = np.arange(90)
            for name, units in (("lat", "degrees_north"), ("lon", "degrees_east")):
                v = nc.createVariable(name, "f8", (name,))
                v.units = units
                v[:] = np.arange(40)
            v = nc.createVariable("pr", kind, ("time", "lat", "lon"), fill_value=-99)
            data = np.ma.array(values_)
            data[::11, 2, :] = np.ma.masked
            v[:] = data
        paths.append(str(path))
    return paths


@pytest.mark.parametrize("command", [["mergetime"], ["cat"], ["ncrcat"], ["ncra"], ["timmean", "-mergetime"],
                                     ["seltimestep,80/200", "-mergetime"], ["fldmean", "-mergetime"]])
@pytest.mark.parametrize("kind", ["f4", "i4"])
def test_streamed_joining_matches_in_memory(monkeypatch, tmp_path, command, kind):
    import pvcdo_ops as ops
    paths = _yearly(tmp_path, kind=kind)
    if command[0] == "mergetime":
        paths = paths[::-1]                                  # it has to sort them
    run(*command, *paths, tmp_path / "whole.nc")
    monkeypatch.setattr(ops, "BLOCK", 16000)                 # 10 time steps per slab
    monkeypatch.setattr(io, "STREAM_ABOVE", 16000)
    used = []
    original = ops._Joined.__call__
    monkeypatch.setattr(ops._Joined, "__call__", lambda self: used.append(self.index.size) or original(self))
    run(*command, *paths, tmp_path / "streamed.nc")
    assert used and max(used) <= 10                          # never more than one slab at a time
    for name in ("pr", "time"):
        np.testing.assert_allclose(values(tmp_path / "streamed.nc", name), values(tmp_path / "whole.nc", name),
                                   rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize("command,crs,pr", [
    (["sub", "IN", "IN"], 7, 0), (["mulc,2", "IN"], 7, 2), (["add", "IN", "IN"], 7, 2),   # CDO style
    (["ncdiff", "IN", "IN"], 0, 0), (["ncflint", "-w", "1,1", "IN", "IN"], 14, 2),       # as NCO 5.2.1
])
def test_scalar_variables_in_arithmetic(tmp_path, command, crs, pr):
    data = _data()
    data.vars["crs"] = io.Var((), np.int32(7))
    io.write(data, tmp_path / "in.nc")
    run(*[str(tmp_path / "in.nc") if a == "IN" else a for a in command], tmp_path / "o.nc")
    assert values(tmp_path / "o.nc", "crs") == crs
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES * pr, rtol=1e-6)


def _bounded(tmp_path):
    lat = np.array([-10.0, 0, 5, 20, 50])
    edges = np.array([-12.0, -2, 1, 12, 30, 70])              # not the midpoints
    values_ = RNG.random((3, 5, 4)).astype("float32")
    data = io.Data({
        "time": io.Var(("time",), np.arange(3.0), {"units": "days since 2001-01-01"}),
        "lat": io.Var(("lat",), lat, {"units": "degrees_north", "bounds": "lat_bnds"}),
        "lat_bnds": io.Var(("lat", "nv"), np.c_[edges[:-1], edges[1:]]),
        "lon": io.Var(("lon",), np.arange(30.0, 34), {"units": "degrees_east"}),
        "pr": io.Var(("time", "lat", "lon"), values_, {"units": "mm"}),
    }, unlimited=["time"])
    io.write(data, tmp_path / "in.nc")
    return values_, np.diff(np.sin(np.deg2rad(edges))), str(tmp_path / "in.nc")


def test_area_mean_uses_latitude_bounds(tmp_path):
    values_, weight, source = _bounded(tmp_path)
    run("fldmean", source, tmp_path / "o.nc")
    expected = (values_.mean(2) * weight).sum(1) / weight.sum()
    np.testing.assert_allclose(values(tmp_path / "o.nc").squeeze(), expected, rtol=1e-6)


@pytest.mark.parametrize("operator", ["timcor", "timcovar"])
def test_time_relation(tmp_path, operator):
    other = VALUES[::-1] * 0.5 + RNG.normal(size=VALUES.shape).astype("float32")
    other[2, 1, 1] = np.nan
    io.write(_data(), tmp_path / "a.nc")
    io.write(_data(other), tmp_path / "b.nc")
    run(operator, tmp_path / "a.nc", tmp_path / "b.nc", tmp_path / "o.nc")
    out = values(tmp_path / "o.nc")[0]
    for cell in [(1, 1), (2, 3)]:
        x, y = VALUES[(slice(None), *cell)], other[(slice(None), *cell)]
        ok = ~np.isnan(x + y)
        expected = np.corrcoef(x[ok], y[ok])[0, 1] if operator == "timcor" else np.cov(x[ok], y[ok], bias=True)[0, 1]
        assert out[cell] == pytest.approx(expected, rel=1e-5)
    assert np.isnan(out[0, 0])                                  # never valid


@pytest.mark.parametrize("box,columns", [("2,3,1,2", [1, 2]), ("4,2,1,2", [3, 0, 1])])
def test_index_box(tmp_path, source, box, columns):
    run(f"selindexbox,{box}", source, tmp_path / "o.nc")
    np.testing.assert_array_equal(values(tmp_path / "o.nc"), VALUES[:, :2][:, :, columns])


GRID = "gridtype = lonlat\nxsize = 3\nysize = 2\nxvals = 30.4 31.2\n 32.7\nyvals = 2 17\n"


def test_remapdis_with_a_grid_file(tmp_path, source):
    (tmp_path / "g.txt").write_text(GRID)
    run(f"remapdis,{tmp_path / 'g.txt'}", source, tmp_path / "o.nc")

    def xyz(lon, lat):
        lon, lat = np.radians(lon), np.radians(lat)
        return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)

    lon, lat = np.meshgrid([30.0, 31, 32, 33], [0.0, 10, 20])
    d = np.linalg.norm(xyz(lon, lat).reshape(-1, 3) - xyz(31.2, 2.0), axis=1)
    near = np.argsort(d)[:4]
    field = VALUES[1].ravel()[near]
    ok = ~np.isnan(field)
    expected = (field[ok] / d[near][ok]).sum() / (1 / d[near][ok]).sum()
    assert values(tmp_path / "o.nc")[1, 0, 1] == pytest.approx(expected, rel=1e-5)


def test_griddes_output_is_accepted_as_a_target(tmp_path, source, capsys):
    run("griddes", source)
    (tmp_path / "g.txt").write_text(capsys.readouterr().out)
    run(f"remapbil,{tmp_path / 'g.txt'}", source, tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES, rtol=1e-6)    # same grid: same data


def test_setgrid(tmp_path, source):
    (tmp_path / "g.txt").write_text("gridtype=lonlat\nxsize=4\nysize=3\nxfirst=100\nxinc=1\nyfirst=50\nyinc=2\n")
    run(f"setgrid,{tmp_path / 'g.txt'}", source, tmp_path / "o.nc")
    np.testing.assert_array_equal(values(tmp_path / "o.nc", "lon"), [100, 101, 102, 103])
    np.testing.assert_array_equal(values(tmp_path / "o.nc", "lat"), [50, 52, 54])
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES)


def _square(tmp_path, west, east, south, north):
    shapefile = pytest.importorskip("shapefile")
    w = shapefile.Writer(str(tmp_path / "reg"), shapeType=5)
    w.field("n", "C")
    w.poly([[[west, south], [west, north], [east, north], [east, south], [west, south]]])
    w.record("a")
    w.close()
    return tmp_path / "reg.shp"


@pytest.mark.parametrize("suffix", [".nc", ".tif"])
def test_extract_by_mask_crops(tmp_path, source, suffix):
    region = _square(tmp_path, 30.5, 32.5, 5, 25)                 # columns 31, 32; rows 10, 20
    if suffix == ".tif":
        pytest.importorskip("rasterio")
    run(f"extractbymask,{region}", source, tmp_path / ("o" + suffix))
    out = io.read(tmp_path / ("o" + suffix))
    name = next(n for n, v in out.vars.items() if v.data.ndim == 3)
    lat = out.vars["lat"].data
    data = out.vars[name].data[:, np.argsort(lat)]
    np.testing.assert_allclose(out.vars["lon"].data, [31, 32])
    np.testing.assert_allclose(np.sort(lat), [10, 20])
    np.testing.assert_allclose(data, VALUES[:, 1:3, 1:3])
    io.close_all()


def test_extract_by_mask_across_the_meridian(tmp_path):
    data = _data()
    data.vars["lon"] = io.Var(("lon",), np.array([0.0, 90, 180, 270]), {"units": "degrees_east"})
    io.write(data, tmp_path / "g.nc")
    region = _square(tmp_path, -95, 5, -5, 25)                    # 270 and 0
    run(f"extractbymask,{region}", tmp_path / "g.nc", tmp_path / "o.nc")
    np.testing.assert_allclose(values(tmp_path / "o.nc", "lon"), [-90, 0])
    np.testing.assert_allclose(values(tmp_path / "o.nc"), VALUES[:, :, [3, 0]])
