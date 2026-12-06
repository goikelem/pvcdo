"""End-to-end tests of the built-in CDO/NCO commands. Run: python -m pytest"""
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import pvcdo_cli  # noqa: E402
from pvcdo_io import Data, Var, date_to_seconds, dates, merge_grib, read, seconds_to_date, write  # noqa: E402

LAT = np.array([-60.0, -20.0, 20.0, 60.0])
LON = np.arange(0.0, 360.0, 60.0)


def make(path, values, days, units="days since 2000-01-01", name="t2"):
    write(Data({
        "time": Var(("time",), np.asarray(days, float), {"units": units, "calendar": "standard"}),
        "lat": Var(("lat",), LAT, {"units": "degrees_north"}),
        "lon": Var(("lon",), LON, {"units": "degrees_east"}),
        name: Var(("time", "lat", "lon"), values, {"units": "K"}, fill=-999.0),
    }, unlimited={"time"}), path)
    return str(path)


@pytest.fixture
def files(tmp_path):
    rng = np.random.default_rng(1)
    a = rng.normal(280, 10, (4, 4, 6))
    a[1, 2, 3] = np.nan
    b = rng.normal(280, 10, (4, 4, 6))
    fa = make(tmp_path / "a.nc", a, [0, 1, 31, 366])
    fb = make(tmp_path / "b.nc", b, [367, 368, 369, 370])
    return tmp_path, fa, fb, a, b


def run(*args):
    return pvcdo_cli.run([*map(str, args)])


def result(*args, name="t2"):
    *cmd, out = args
    assert run(*cmd, out) == 0
    return read(out).vars[name].data


def test_time_statistics(files):
    d, fa, _, a, _ = files
    np.testing.assert_allclose(result("cdo", "timmean", fa, d / "1.nc")[0], np.nanmean(a, 0))
    avg = result("cdo", "timavg", fa, d / "2.nc")[0]
    assert np.isnan(avg[2, 3]) and not np.isnan(avg[0, 0])
    np.testing.assert_allclose(result("cdo", "timstd1", fa, d / "3.nc")[0], np.nanstd(a, 0, ddof=1))
    years = result("cdo", "yearmean", fa, d / "4.nc")
    np.testing.assert_allclose(years[0], np.nanmean(a[:3], 0))
    np.testing.assert_allclose(years[1], a[3])
    assert result("cdo", "monmean", fa, d / "5.nc").shape[0] == 3
    assert result("cdo", "ymonmean", fa, d / "6.nc").shape[0] == 2      # January, February


def test_field_mean_is_area_weighted(files):
    d, fa, _, a, _ = files
    edges = np.sin(np.deg2rad([-80, -40, 0, 40, 80]))
    w = np.broadcast_to(np.diff(edges)[:, None], (4, 6))
    got = result("cdo", "fldmean", fa, d / "o.nc")
    assert got.shape == (4, 1, 1)
    np.testing.assert_allclose(got[0, 0, 0], np.average(a[0], weights=w))


def test_chaining_selection_and_overwrite(files):
    d, fa, _, a, _ = files
    out = d / "o.nc"
    got = result("cdo", "timmean", "-subc,273.15", "-seltimestep,1/2", fa, out)
    np.testing.assert_allclose(got[0], np.nanmean(a[:2], 0) - 273.15)
    assert run("cdo", "copy", fa, out) == 1                   # exists, no -O
    assert run("cdo", "-O", "selmon,2", fa, out) == 0
    np.testing.assert_allclose(read(out).vars["t2"].data, a[2:3])


def test_box_across_dateline(files):
    d, fa, _, a, _ = files
    out = d / "o.nc"
    got = result("cdo", "sellonlatbox,-60,60,0,90", fa, out)
    np.testing.assert_allclose(read(out).vars["lon"].data, [-60, 0, 60])
    np.testing.assert_allclose(got, a[:, 2:][:, :, [5, 0, 1]])


def test_merge_with_different_time_units(files, tmp_path):
    d, fa, _, a, b = files
    fc = make(d / "c.nc", b, [0, 24, 48, 72], units="hours since 2001-01-02")
    out = d / "o.nc"
    got = result("cdo", "mergetime", fc, fa, out)
    np.testing.assert_allclose(got, np.concatenate([a, b]))
    assert [t[:3] for t in dates(read(out))[1]][4:] == [(2001, 1, 2), (2001, 1, 3), (2001, 1, 4), (2001, 1, 5)]
    assert run("ncrcat", "-O", fa, fc, out) == 0
    assert read(out).vars["t2"].data.shape[0] == 8


def test_arithmetic_remap_and_expr(files):
    d, fa, fb, a, b = files
    np.testing.assert_allclose(result("cdo", "sub", fa, fb, d / "1.nc"), a - b)
    got = result("cdo", "remapbil,0:300:60/-60:60:40", fa, d / "2.nc")
    np.testing.assert_allclose(got, a)                         # identity grid keeps values and gaps
    mid = result("cdo", "remapbil,30:30:1/0:0:1", fa, d / "3.nc")
    np.testing.assert_allclose(mid[0, 0, 0], a[0, 1:3, 0:2].mean())
    np.testing.assert_allclose(result("cdo", "expr,tc=t2-273.15", fa, d / "4.nc", name="tc"), a - 273.15)
    assert run("cdo", "expr,x=__import__('os')", fa, d / "5.nc") == 1


def test_nco_average_and_difference(files):
    d, fa, fb, a, b = files
    np.testing.assert_allclose(result("ncra", fa, fb, d / "1.nc")[0], np.nanmean(np.concatenate([a, b]), 0))
    np.testing.assert_allclose(result("nces", fa, fb, d / "2.nc"), np.nanmean([a, b], 0))
    np.testing.assert_allclose(result("ncdiff", fa, fb, d / "3.nc"), a - b)
    np.testing.assert_allclose(result("ncflint", "-w", "0.25,0.75", fa, fb, d / "4.nc"), .25 * a + .75 * b)
    got = result("ncwa", "-a", "lat,lon", fa, d / "5.nc")
    np.testing.assert_allclose(got, np.nanmean(a, (1, 2)))
    assert result("ncecat", "-u", "member", fa, fb, d / "6.nc").shape == (2, 4, 4, 6)


def test_nco_subset_reorder(files):
    d, fa, _, a, _ = files
    got = result("ncks", "-d", "time,1,2", "-d", "lat,-30.0,30.0", "-v", "t2", fa, d / "1.nc")
    np.testing.assert_allclose(got, a[1:3, 1:3])
    got = result("ncpdq", "-a", "lon,lat", fa, d / "2.nc")
    np.testing.assert_allclose(got, a.transpose(0, 2, 1))
    np.testing.assert_allclose(result("ncpdq", "-a", "-lat", fa, d / "3.nc"), a[:, ::-1])
    assert run("ncks", "--no_such_option", fa, d / "4.nc") == 1
    assert run("ncks", "-d", "lat,0,99", fa, d / "4.nc") == 1
    assert not (d / "4.nc").exists()


def test_nco_metadata(files):
    d, fa, _, a, _ = files
    out = d / "o.nc"
    assert run("ncrename", "-v", "t2,temp", "-a", "temp@units,unit", fa, out) == 0
    assert run("ncatted", "-a", "title,global,o,c,Test", "-a", "_FillValue,temp,o,d,-1.0", out) == 0
    got = read(out)
    assert got.attrs["title"] == "Test" and got.vars["temp"].attrs["unit"] == "K"
    assert got.vars["temp"].fill == -1.0
    np.testing.assert_allclose(got.vars["temp"].data, a)
    assert run("ncap2", "-O", "-s", "double_t=temp*2", out, out) == 0   # output may equal input
    np.testing.assert_allclose(read(out).vars["double_t"].data, a * 2)


def test_wrf_layout(tmp_path):
    lat, lon = np.meshgrid(np.arange(30.0, 35), np.arange(34.0, 40), indexing="ij")
    times = np.array([list("2026-01-01_00:00:00"), list("2026-01-02_00:00:00")], "S1")
    t = np.arange(60, dtype="float32").reshape(2, 5, 6)
    u = np.zeros((2, 5, 7), "float32")
    path = tmp_path / "wrfout"
    write(Data({
        "Times": Var(("Time", "DateStrLen"), times),
        "XLAT": Var(("Time", "south_north", "west_east"), np.stack([lat, lat])),
        "XLONG": Var(("Time", "south_north", "west_east"), np.stack([lon, lon])),
        "T2": Var(("Time", "south_north", "west_east"), t),
        "U": Var(("Time", "south_north", "west_east_stag"), u),
    }, unlimited={"Time"}), path)
    out = tmp_path / "o.nc"
    assert run("cdo", "sellonlatbox,35,37,31,33", path, out) == 0
    got = read(out)
    np.testing.assert_allclose(got.vars["T2"].data, t[:, 1:4, 1:4])
    assert got.vars["U"].data.shape == (2, 3, 4)
    assert run("cdo", "-O", "daymean", path, out) == 0
    assert read(out).vars["T2"].data.shape[0] == 2


@pytest.mark.parametrize("calendar", ["standard", "noleap", "360_day", "all_leap"])
def test_calendar_round_trip(calendar):
    for date in [(1999, 1, 1, 0, 0, 0), (2000, 2, 28, 23, 59, 59), (2001, 12, 30, 12, 0, 0)]:
        assert seconds_to_date(date_to_seconds(date, calendar), calendar) == date


def test_script_runs_commands_without_qt(files):
    d, fa, *_ = files
    proc = subprocess.run([sys.executable, str(ROOT / "pvcdo.py"), "showname", fa],
                          capture_output=True, text=True)
    assert proc.returncode == 0 and proc.stdout.strip() == "t2", proc.stderr


def test_different_grids_are_refused(files):
    d, fa, fb, *_ = files
    other = read(fb)
    other.vars["lat"].data = other.vars["lat"].data + 1
    write(other, d / "shifted.nc")
    for command in (["cdo", "sub"], ["cdo", "ensmean"], ["ncdiff"], ["nces"]):
        assert run(*command, fa, d / "shifted.nc", d / "no.nc") == 1
    assert not (d / "no.nc").exists()


def test_packed_input(tmp_path):
    from scipy.io import netcdf_file
    with netcdf_file(str(tmp_path / "p.nc"), "w") as f:
        f.createDimension("x", 3)
        v = f.createVariable("v", "i2", ("x",))
        v[:] = [0, 10, -32767]
        v.scale_factor, v.add_offset, v._FillValue = 0.5, 100.0, np.int16(-32767)
    got = read(tmp_path / "p.nc").vars["v"].data
    np.testing.assert_allclose(got, [100, 105, np.nan])


def test_scalar_variable_does_not_corrupt_records(tmp_path):
    write(Data({"time": Var(("time",), [0.0, 1.0, 2.0]), "height": Var((), 2.0)},
               unlimited={"time"}), tmp_path / "s.nc")
    got = read(tmp_path / "s.nc")
    np.testing.assert_allclose(got.vars["time"].data, [0, 1, 2])
    assert got.vars["height"].data == 2


@pytest.fixture
def examples(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PATH", "")                     # no external programs available
    rng = np.random.default_rng(2)
    t2m = rng.normal(290, 5, (2, 4, 4)).astype("float32")
    write(Data({"time": Var(("time",), [0.0, 40.0], {"units": "days since 2000-01-01"}),
                "lat": Var(("lat",), np.arange(0.0, 20, 5)), "lon": Var(("lon",), np.arange(30.0, 50, 5)),
                "t2m": Var(("time", "lat", "lon"), t2m)}, unlimited={"time"}), "in.nc")
    grid = ("Time", "south_north", "west_east")
    wrf = {n: rng.normal(3, 1, (30, 2, 3)).astype("float32") for n in ("T2", "RAINNC", "U10", "V10")}
    write(Data({n: Var(grid, a) for n, a in wrf.items()}, unlimited={"Time"}), "wrfout.nc")
    write(read("in.nc"), "day1.nc")
    later = read("in.nc")
    later.vars["time"].data = later.vars["time"].data + 100
    write(later, "day2.nc")
    return t2m, wrf


def cli(line):
    return pvcdo_cli.run(shlex.split(line))


def test_requested_command_lines(examples):
    t2m, wrf = examples
    assert cli("timmean in.nc mean.nc") == 0
    np.testing.assert_allclose(read("mean.nc").vars["t2m"].data[0], t2m.mean(0), rtol=1e-6)
    assert cli("-O fldmean -subc,273.15 -selname,t2m in.nc series.nc") == 0
    assert read("series.nc").vars["t2m"].data.shape == (2, 1, 1)
    assert cli("monmean -sellonlatbox,34,43,3,15 in.nc monthly.nc") == 0
    np.testing.assert_allclose(read("monthly.nc").vars["t2m"].data, t2m[:, 1:, 1:3], rtol=1e-6)
    assert cli("remapbil,r360x180 in.nc regridded.nc") == 0
    assert read("regridded.nc").vars["t2m"].data.shape == (2, 180, 360)
    assert cli("-v T2,RAINNC -d Time,0,23 wrfout.nc subset.nc") == 0
    sub = read("subset.nc")
    assert set(sub.vars) == {"T2", "RAINNC"}
    np.testing.assert_allclose(sub.vars["T2"].data, wrf["T2"][:24])
    assert cli("day1.nc day2.nc both.nc") == 0
    np.testing.assert_allclose(read("both.nc").vars["time"].data, [0, 40, 100, 140])
    assert cli("-O -a lat,lon in.nc series.nc") == 0
    np.testing.assert_allclose(read("series.nc").vars["t2m"].data, t2m.mean((1, 2)), rtol=1e-6)
    assert cli('-s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc') == 0
    np.testing.assert_allclose(read("wind.nc").vars["wspd"].data, np.hypot(wrf["U10"], wrf["V10"]), rtol=1e-6)
    assert cli("-a units,T2,o,c,K wrfout.nc out.nc") == 0
    assert read("out.nc").vars["T2"].attrs["units"] == "K"


def test_viewer_versus_command(examples):
    assert cli("") is None
    assert cli("in.nc") is None
    assert cli("--lazy in.nc") is None
    assert cli("day1.nc day2.nc in.nc") is None          # all exist: never overwritten
    assert cli("-O day1.nc wrfout.nc in.nc") == 1        # incompatible: target kept
    assert "t2m" in read("in.nc").vars
    assert cli("-O day1.nc day2.nc in.nc") == 0
    assert read("in.nc").vars["time"].data.size == 4


def test_mistakes_are_reported(examples, capsys):
    assert cli("timmen in.nc x.nc") == 1
    assert "timmean" in capsys.readouterr().err
    assert cli("-fldmaen in.nc x.nc") == 1
    assert cli("-y max day1.nc day2.nc x.nc") == 1
    assert cli("ncra -y max day1.nc day2.nc max.nc") == 0
    assert cli("-O ncdiff day1.nc day2.nc diff.nc") == 0
    assert not Path("x.nc").exists()


def test_wildcards_are_expanded_for_windows(examples):
    assert pvcdo_cli.expand_wildcards(["day*.nc", "out.nc"]) == ["day1.nc", "day2.nc", "out.nc"]
    assert pvcdo_cli.expand_wildcards(["-s", "x=T2*U10", "*.none"]) == ["-s", "x=T2*U10", "*.none"]


def test_missing_viewer_is_explained(examples, monkeypatch, capsys):
    monkeypatch.setitem(sys.modules, "pvcdo", None)      # as if Qt were not installed
    assert pvcdo_cli.main(["in.nc"]) == 1
    assert "pip install PySide6" in capsys.readouterr().err


class _Obj:
    def __init__(self, **kw):
        self.__dict__.update(kw)

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *_):
        pass


def test_geotiff_with_stand_in_rasterio(tmp_path, monkeypatch):
    """rasterio is replaced, so this checks only what pvcdo does with its results."""
    values = np.array([[[1.0, 2.0], [-9999.0, 4.0]]])
    src = _Obj(read=lambda: values.copy(), transform=_Obj(a=1.0, b=0.0, c=30.0, d=0.0, e=-1.0, f=12.0),
               nodata=-9999.0, crs=None, width=2, height=2, descriptions=(None,), units=(None,))
    monkeypatch.setitem(sys.modules, "rasterio", _Obj(open=lambda p: src))
    names = [tmp_path / f"chirps-v3.0.rnl.2001.01.{d}.tif" for d in (22, 23)]
    for n in names:
        n.write_bytes(b"II*\0")
    assert run("mergetime", *names, tmp_path / "o.nc") == 0
    got = read(tmp_path / "o.nc")
    assert [t[:3] for t in dates(got)[1]] == [(2001, 1, 22), (2001, 1, 23)]
    np.testing.assert_allclose(got.vars["lat"].data, [10.5, 11.5])
    np.testing.assert_allclose(got.vars["band_1"].data[0], [[np.nan, 4], [1, 2]])


def test_grib_parts_are_combined():
    """Plain objects shaped like cfgrib datasets; no real GRIB decoding here."""
    def part(levels, kind, extra):
        v = {"latitude": _Obj(dims=("latitude",), values=np.array([1.0, 0.0]), attrs={}),
             "longitude": _Obj(dims=("longitude",), values=np.array([0.0, 1.0]), attrs={}),
             "valid_time": _Obj(dims=(), values=np.array(86400), attrs={"units": "seconds since 1970-01-01T00:00:00"})}
        dims = ("latitude", "longitude")
        if levels:
            v["isobaricInhPa"] = _Obj(dims=("isobaricInhPa",), values=np.array(levels), attrs={})
            dims = ("isobaricInhPa",) + dims
        v.update({k: _Obj(dims=(), values=np.array(x), attrs={}) for k, x in extra.items()})
        v["t"] = _Obj(dims=dims, values=np.ones([len(levels)] * bool(levels) + [2, 2], "float32"),
                      attrs={"GRIB_typeOfLevel": kind})
        return _Obj(variables=v, coords={n for n in v if n != "t"}, attrs={})

    got = merge_grib([part([850, 500], "isobaricInhPa", {}), part([700], "isobaricInhPa", {}),
                      part([], "surface", {"surface": 0})])
    assert got.vars["t"].dims == ("time", "isobaricInhPa", "latitude", "longitude")
    assert got.vars["t_isobaricInhPa"].dims[1] == "isobaricInhPa_2"
    assert got.vars["t_surface"].attrs["grib_level"] == "surface=0"
    assert "surface" not in got.vars
    assert dates(got)[1] == [(1970, 1, 2, 0, 0, 0)]


def test_missing_reader_is_explained(tmp_path, monkeypatch, capsys):
    for module, name in (("cfgrib", "a.grb"), ("rasterio", "a.tif")):
        monkeypatch.setitem(sys.modules, module, None)
        (tmp_path / name).write_bytes(b"x")
        assert run("sinfo", tmp_path / name) == 1
        assert f"-m pip install {module}" in capsys.readouterr().err


# -- maskregion ------------------------------------------------------------------
def write_shp(path, features):
    """Minimal polygon shapefile writer. features: list of lists of rings (lon, lat points)."""
    import struct
    records = b""
    for n, rings in enumerate(features, 1):
        pts = [p for r in rings for p in r]
        parts, at = [], 0
        for r in rings:
            parts.append(at); at += len(r)
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        body = struct.pack("<i4d2i", 5, min(xs), min(ys), max(xs), max(ys), len(parts), len(pts))
        body += struct.pack(f"<{len(parts)}i", *parts)
        body += b"".join(struct.pack("<2d", *p) for p in pts)
        records += struct.pack(">2i", n, len(body) // 2) + body
    head = struct.pack(">7i", 9994, 0, 0, 0, 0, 0, (100 + len(records)) // 2)
    head += struct.pack("<2i8d", 1000, 5, 0, 0, 0, 0, 0, 0, 0, 0)
    Path(path).write_bytes(head + records)
    return str(path)


SQUARE = [(31, 11), (31, 14), (36, 14), (36, 11), (31, 11)]            # lon 31-36, lat 11-14
HOLE = [(33, 12), (34, 12), (34, 13), (33, 13), (33, 12)]


def test_maskregion_regular_grid(examples):
    t2m, _ = examples                         # lat 0,5,10,15  lon 30,35,40,45
    write_shp("sq.shp", [[SQUARE]])
    assert cli("-O -maskregion,sq.shp in.nc masked.nc") == 1            # no grid point inside
    write_shp("big.shp", [[[(32, 4), (32, 11), (41, 11), (41, 4), (32, 4)]]])   # lat 5,10 x lon 35,40
    assert cli("-O maskregion,big.shp in.nc masked.nc") == 0
    got = read("masked.nc").vars["t2m"].data
    keep = np.zeros((4, 4), bool); keep[1:3, 1:3] = True
    np.testing.assert_allclose(got[:, keep], t2m[:, keep], rtol=1e-6)
    assert np.isnan(got[:, ~keep]).all()
    assert read("masked.nc").vars["lat"].data.shape == (4,)             # grid unchanged


def test_maskregion_hole_and_wrapped_longitudes(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lat, lon = np.arange(10.0, 15.5, 0.5), np.arange(30.0, 37.5, 0.5)
    write(Data({"lat": Var(("lat",), lat), "lon": Var(("lon",), lon),
                "v": Var(("lat", "lon"), np.ones((lat.size, lon.size)))}), "g.nc")
    write_shp("h.shp", [[SQUARE, HOLE]])
    assert cli("maskregion,h.shp g.nc o.nc") == 0
    got = read("o.nc").vars["v"].data
    yy, xx = np.meshgrid(lat, lon, indexing="ij")
    expect = (xx > 31) & (xx < 36) & (yy > 11) & (yy < 14) & ~((xx > 33) & (xx < 34) & (yy > 12) & (yy < 13))
    assert np.array_equal(~np.isnan(got)[(xx != 31) & (xx != 36) & (yy != 11) & (yy != 14) &
                                         (xx != 33) & (xx != 34) & (yy != 12) & (yy != 13)],
                          expect[(xx != 31) & (xx != 36) & (yy != 11) & (yy != 14) &
                                 (xx != 33) & (xx != 34) & (yy != 12) & (yy != 13)])
    assert np.isnan(got[(xx > 33) & (xx < 34) & (yy > 12) & (yy < 13)]).all()      # hole
    shifted = read("g.nc")
    shifted.vars["lon"].data = shifted.vars["lon"].data + 360.0                   # 0..360 style grid
    write(shifted, "g360.nc")
    assert cli("maskregion,h.shp g360.nc o360.nc") == 0
    np.testing.assert_array_equal(np.isnan(read("o360.nc").vars["v"].data), np.isnan(got))


def test_maskregion_curvilinear_and_errors(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lat, lon = np.meshgrid(np.arange(30.0, 35), np.arange(34.0, 40), indexing="ij")
    t = np.arange(60, dtype="float32").reshape(2, 5, 6)
    grid = ("Time", "south_north", "west_east")
    write(Data({"XLAT": Var(grid, np.stack([lat, lat])), "XLONG": Var(grid, np.stack([lon, lon])),
                "T2": Var(grid, t)}, unlimited={"Time"}), "wrf.nc")
    write_shp("w.shp", [[[(34.5, 30.5), (34.5, 32.5), (37.5, 32.5), (37.5, 30.5), (34.5, 30.5)]]])
    assert cli("maskregion,w.shp wrf.nc out.nc") == 0
    got = read("out.nc").vars["T2"].data
    keep = (lat > 30.5) & (lat < 32.5) & (lon > 34.5) & (lon < 37.5)
    np.testing.assert_allclose(got[:, keep], t[:, keep])
    assert np.isnan(got[:, ~keep]).all()
    write_shp("far.shp", [[[(100, 0), (100, 1), (101, 1), (101, 0), (100, 0)]]])
    assert cli("maskregion,far.shp wrf.nc nope.nc") == 1
    assert cli("maskregion,missing.shp wrf.nc nope.nc") == 1
