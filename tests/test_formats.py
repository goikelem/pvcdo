"""GeoTIFF projections, -of translation, head/tail, CSV/TXT and grouped HDF5."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pvcdo_cli  # noqa: E402
from pvcdo_geo import crs_wkt  # noqa: E402
from pvcdo_io import read  # noqa: E402


def run(*args):
    return pvcdo_cli.run([str(a) for a in args])


@pytest.fixture
def utm(tmp_path):
    rasterio = pytest.importorskip("rasterio")
    values = np.arange(400, dtype="int32").reshape(20, 20) + 16_777_217     # not exact in float32
    path = tmp_path / "utm.tif"
    with rasterio.open(path, "w", driver="GTiff", height=20, width=20, count=1, dtype="int32",
                       crs="EPSG:32637", nodata=-1,
                       transform=rasterio.transform.from_origin(500000, 1500000, 1000, 1000)) as dst:
        dst.write(values, 1)
    return path


def test_translation_keeps_projection_and_values(utm, tmp_path):
    rasterio = pytest.importorskip("rasterio")
    assert run("-of", "nc", utm, tmp_path / "a.nc") == 0
    got = read(tmp_path / "a.nc")
    assert "32637" in crs_wkt(got) and got.vars["band_1"].attrs["grid_mapping"] == "crs"
    assert {"x", "y"} <= set(got.vars) and "lon" not in got.vars
    assert run("-of", "GTiff", tmp_path / "a.nc", tmp_path / "b.tif") == 0
    with rasterio.open(utm) as a, rasterio.open(tmp_path / "b.tif") as b:
        assert (a.crs, a.transform, a.dtypes, a.nodata) == (b.crs, b.transform, b.dtypes, b.nodata)
        np.testing.assert_array_equal(a.read(), b.read())


@pytest.mark.parametrize("op", ["remapbil", "remapnn", "remapcon"])
def test_only_remap_changes_the_projection(utm, tmp_path, op):
    assert run(f"{op},39.05:39.15:0.05/13.42:13.52:0.05", utm, tmp_path / "r.nc") == 0
    got = read(tmp_path / "r.nc")
    assert "4326" in crs_wkt(got) and got.vars["band_1"].dims == ("lat", "lon")
    values = got.vars["band_1"].data
    assert np.all((values >= 16_777_217) & (values <= 16_777_616))


def test_conservative_remap_keeps_the_mean(tmp_path):
    values = np.random.default_rng(0).random((4, 8))
    (tmp_path / "g.csv").write_text("lat,lon,v\n" + "".join(
        f"{-67.5 + 45 * j},{45 * i},{values[j, i]}\n" for j in range(4) for i in range(8)))
    assert run("remapcon,r4x2", tmp_path / "g.csv", tmp_path / "r.nc") == 0
    band = np.sin(np.deg2rad(np.arange(-90, 91, 45)))
    before = np.average(values.mean(1), weights=np.diff(band))
    np.testing.assert_allclose(read(tmp_path / "r.nc").vars["v"].data.mean(), before)


def test_head_tail_and_header_of_text(tmp_path, capsys):
    path = tmp_path / "s.csv"
    path.write_text("station,lat,t\nA,1,10\nB,2,\nC,3,12\n")
    assert run("head", "2", path) == 0
    assert capsys.readouterr().out.splitlines() == ["station,lat,t", "A,1,10", "B,2,"]
    assert run("tail", "-n", "1", path) == 0
    assert capsys.readouterr().out.splitlines() == ["station,lat,t", "C,3,12"]
    assert run("-h", path) == 0
    assert "row = 3" in capsys.readouterr().out


def test_grouped_hdf5(tmp_path, capsys):
    netCDF4 = pytest.importorskip("netCDF4")
    path = tmp_path / "g.hdf5"
    with netCDF4.Dataset(path, "w") as f:
        group = f.createGroup("Grid")
        group.createDimension("time", 1)
        group.createVariable("time", "f8", ("time",))[:] = 1
        group["time"].units = "days since 2001-01-01"
    assert run("-h", path) == 0
    assert "group: Grid" in capsys.readouterr().out
    assert run("-of", "nc4", path, tmp_path / "o.nc") == 0
    time = read(tmp_path / "o.nc").vars["time"]
    assert time.attrs["units"] == "days since 2001-01-01" and time.data[0] == 1
    assert run("head", "5", path) == 0
    assert "/Grid/time" in capsys.readouterr().out


def raster(path, value, shape=(14, 18), crs="EPSG:4326", origin=(32, 16, 1)):
    rasterio = pytest.importorskip("rasterio")
    with rasterio.open(path, "w", driver="GTiff", height=shape[0], width=shape[1], count=1, dtype="float32",
                       crs=crs, transform=rasterio.transform.from_origin(*origin, origin[2])) as dst:
        dst.write(np.full(shape, value, "float32"), 1)
    return path


def bands(path):
    rasterio = pytest.importorskip("rasterio")
    with rasterio.open(path) as src:
        return list(src.descriptions), src.read()


def test_tif_name_writes_geotiff_and_of_takes_operators(tmp_path):
    a = raster(tmp_path / "c3g_2026.09.03.tif", 3)
    for extra, out in (([], "a.tif"), (["-of", "GTiff"], "b.tif")):
        assert run(*extra, "sellonlatbox,33,48,3,15", a, tmp_path / out) == 0
        assert bands(tmp_path / out)[1].shape == (1, 12, 15)


def test_merge_of_dated_rasters(tmp_path):
    files = [raster(tmp_path / f"c3g_2026.09.0{d}.tif", d) for d in (3, 4)]
    assert run("-of", "GTiff", "merge", *files, tmp_path / "m.tif") == 0
    names, values = bands(tmp_path / "m.tif")
    assert names == ["band_1_2026-09-03", "band_1_2026-09-04"]
    assert values[:, 0, 0].tolist() == [3, 4]


def test_merge_names_layers_after_files(tmp_path):
    files = [raster(tmp_path / "rain.tif", 1), raster(tmp_path / "temp.tif", 2)]
    assert run("merge", *files, tmp_path / "m.tif") == 0
    assert bands(tmp_path / "m.tif")[0] == ["rain", "temp"]


def test_merge_refuses_other_grid_and_own_output(tmp_path, capsys):
    a = raster(tmp_path / "a_2026.09.03.tif", 1)
    lulc = raster(tmp_path / "lulc.tif", 2, (5, 6), "EPSG:32637", (500000, 1500000, 1000))
    assert run("merge", a, lulc, tmp_path / "m.tif") == 1
    assert "lulc is on a different grid" in capsys.readouterr().err
    assert not (tmp_path / "m.tif").exists()
    assert run("-O", "merge", a, lulc, lulc) == 1
    assert "both an input and the output" in capsys.readouterr().err


def test_dates_survive_geotiff(tmp_path, capsys):
    files = [raster(tmp_path / f"c3g_2026.09.0{d}.tif", d) for d in (3, 4)]
    assert run("mergetime", *files, tmp_path / "input.tif") == 0
    assert run("showtimestamp", tmp_path / "input.tif") == 0
    assert capsys.readouterr().out.split() == ["2026-09-03T00:00:00", "2026-09-04T00:00:00"]
    assert run("timsum", tmp_path / "input.tif", tmp_path / "sum.tif") == 0
    assert bands(tmp_path / "sum.tif")[1][0, 0, 0] == 7
    assert run("copy", files[0], tmp_path / "one.tif") == 0             # no date in the new name
    assert run("showtimestamp", tmp_path / "one.tif") == 0
    assert capsys.readouterr().out.split() == ["2026-09-03T00:00:00"]


def test_compact_date_and_undated_tif(tmp_path, capsys):
    assert run("showtimestamp", raster(tmp_path / "rain_20260903.tif", 1)) == 0
    assert capsys.readouterr().out.split() == ["2026-09-03T00:00:00"]
    assert run("showtimestamp", raster(tmp_path / "input.tif", 1)) == 1
    assert "from the file name" in capsys.readouterr().err


def test_output_from_scalar_and_record_variables_is_intact(tmp_path):
    """NetCDF output must keep values when the file also holds a scalar variable."""
    import pvcdo_io as io
    data = io.Data({"time": io.Var(("time",), np.arange(3.0), {"units": "days since 2000-01-01"}),
                    "crs": io.Var((), np.int32(0)),
                    "a": io.Var(("time", "x"), np.arange(6.0).reshape(3, 2))}, unlimited=["time"])
    io.write(data, tmp_path / "o.nc")
    back = io.read(tmp_path / "o.nc")
    np.testing.assert_array_equal(back.vars["a"].data, data.vars["a"].data)
    io.close_all()


def test_mergetime_grib_copies_messages(tmp_path):
    ecc = pytest.importorskip("eccodes")
    import pvcdo_cli
    names = []
    for hour in (6, 0):
        gid = ecc.codes_grib_new_from_samples("regular_ll_sfc_grib2")
        ecc.codes_set(gid, "dataTime", hour * 100)
        names.append(tmp_path / f"f{hour}")
        with open(names[-1], "wb") as fh:
            ecc.codes_write(gid, fh)
        ecc.codes_release(gid)
    out = tmp_path / "out.grib2"
    assert pvcdo_cli.run(["mergetime", *map(str, names), str(out)]) == 0
    assert out.read_bytes() == names[1].read_bytes() + names[0].read_bytes()
