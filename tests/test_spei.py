"""SPEI and PET against the R package SPEI (skipped when R or the package is missing)."""
import shutil
import subprocess

import pytest

netCDF4 = pytest.importorskip("netCDF4")     # these tests read results with it
import numpy as np

import pvcdo_cli
import pvcdo_climate as climate
import pvcdo_io as io

HAVE_R = bool(shutil.which("Rscript")) and subprocess.run(
    ["Rscript", "-e", "library(SPEI)"], capture_output=True).returncode == 0
needs_r = pytest.mark.skipif(not HAVE_R, reason="the R package SPEI is not installed")
YEARS, FIRST, LATS = 35, 1990, np.array([-35.0, 0.0, 9.0, 52.0])
MONTHS = np.arange(YEARS * 12) % 12 + 1
YEAR = FIRST + np.arange(YEARS * 12) // 12


def _r(tmp_path, code, **series):
    """Run R code; series are (time, sites) matrices read as monthly time series."""
    lines = ["suppressMessages(library(SPEI))"]
    for name, a in series.items():
        np.savetxt(tmp_path / f"{name}.csv", a, delimiter=",", fmt="%.17g")
        lines.append(f"{name} <- ts(as.matrix(read.csv('{tmp_path / name}.csv', header=FALSE)), "
                     f"start=c({FIRST},1), frequency=12)")
    lines += [f"out <- {code}", f"write.table(format(out, digits=17), '{tmp_path / 'out.csv'}', "
              "sep=',', quote=FALSE, row.names=FALSE, col.names=FALSE)"]
    subprocess.run(["Rscript", "-e", "\n".join(lines)], check=True, capture_output=True)
    return np.genfromtxt(tmp_path / "out.csv", delimiter=",")


def _balance():
    rng = np.random.default_rng(11)
    season = np.sin(np.arange(YEARS * 12) * np.pi / 6)[:, None]
    return rng.gamma(2, 35, (YEARS * 12, 5)) * (1.2 + season) - (90 + 30 * season) + rng.normal(0, 8, (YEARS * 12, 5))


def _temperatures():
    rng = np.random.default_rng(12)
    season = np.cos((MONTHS - 1) * np.pi / 6)[:, None]
    mean = np.array([17.0, 26.0, 20.0, 2.0]) + np.array([6, 1, 3, -15]) * season + rng.normal(0, 1.5, (YEARS * 12, 4))
    half = rng.uniform(2, 8, mean.shape)
    return mean - half, mean + half


@needs_r
@pytest.mark.parametrize("scale", [1, 3, 6, 12])
@pytest.mark.parametrize("base", [None, (1991, 2020)])
def test_spei_matches_r(tmp_path, scale, base):
    d = _balance()
    ref = "" if base is None else f", ref.start=c({base[0]},1), ref.end=c({base[1]},12)"
    expected = _r(tmp_path, f"spei(d, {scale}, na.rm=FALSE, verbose=FALSE{ref})$fitted", d=d)
    ours = climate.spei_values(d, MONTHS, YEAR, scale, base or (FIRST, FIRST + YEARS - 1))
    np.testing.assert_allclose(ours, np.clip(expected, -climate.LIMIT, climate.LIMIT), atol=1e-6)


def _file(path, name, values, units, times=None):
    data = io.Data({
        "time": io.Var(("time",), np.arange(YEARS * 12.0) if times is None else times,
                       {"units": f"months since {FIRST}-01-01"}),
        "lat": io.Var(("lat",), LATS, {"units": "degrees_north"}),
        "lon": io.Var(("lon",), np.array([35.0]), {"units": "degrees_east"}),
        name: io.Var(("time", "lat", "lon"), values[:, :, None], {"units": units}, fill=-9999.0),
    }, unlimited=["time"])
    io.write(data, path)
    return str(path)


def _read(path, name):
    with netCDF4.Dataset(path) as nc:
        return np.ma.filled(nc[name][:].astype(float), np.nan)[:, :, 0]


@needs_r
def test_pet_matches_r(tmp_path):
    low, high = _temperatures()
    lat = ",".join(map(str, LATS))
    mean = (low + high) / 2
    a = _file(tmp_path / "tmin.nc", "tmn", low, "degC")
    b = _file(tmp_path / "tmax.nc", "tmx", high, "degC")
    m = _file(tmp_path / "tmean.nc", "tmp", mean + 273.15, "K")
    assert pvcdo_cli.run(["pet_thornthwaite", m, str(tmp_path / "th.nc")]) == 0
    assert pvcdo_cli.run(["pet_hargreaves", a, b, str(tmp_path / "hg.nc")]) == 0
    expected = _r(tmp_path, f"thornthwaite(t, c({lat}), verbose=FALSE)", t=mean)
    np.testing.assert_allclose(_read(tmp_path / "th.nc", "pet"), expected, rtol=1e-5, atol=1e-4)
    expected = _r(tmp_path, f"hargreaves(a, b, lat=c({lat}), verbose=FALSE)", a=low, b=high)
    np.testing.assert_allclose(_read(tmp_path / "hg.nc", "pet"), expected, rtol=1e-5, atol=1e-4)


def test_spei_command_and_input_checks(tmp_path, capsys):
    d = _balance()[:, :4]
    p = _file(tmp_path / "p.nc", "ppt", d + 300, "mm")          # positive, and never (nearly) constant
    e = _file(tmp_path / "e.nc", "pet", np.full(d.shape, 80.0), "mm")
    assert pvcdo_cli.run(["spei,3,1991,2020", p, e, str(tmp_path / "o.nc")]) == 0
    expected = climate.spei_values(d + 220, MONTHS, YEAR, 3, (1991, 2020))
    np.testing.assert_allclose(_read(tmp_path / "o.nc", "spei"), expected, atol=1e-5)
    negative = _file(tmp_path / "n.nc", "pet", np.full(d.shape, -80.0), "mm")
    metres = _file(tmp_path / "m.nc", "pet", np.full(d.shape, 0.08), "m")
    short = _file(tmp_path / "s.nc", "pet", np.full(d.shape, 80.0), "mm", np.arange(YEARS * 12.0) + 1)
    for bad, message in ((negative, "negative"), (metres, "mm per month"), (short, "same months")):
        assert pvcdo_cli.run(["-O", "spei,3", p, bad, str(tmp_path / "o.nc")]) != 0
        assert message in capsys.readouterr().err
