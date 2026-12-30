"""SPI and trends against independent published implementations (skipped when those are
not installed: pip install climate-indices pymannkendall) and against SciPy."""
import pytest

netCDF4 = pytest.importorskip("netCDF4")     # these tests read results with it
import numpy as np
from scipy import stats

import pvcdo_cli
import pvcdo_climate as climate
import pvcdo_io as io

YEARS, FIRST = 35, 1990


def _monthly(cells=6, zeros=0.15, seed=5):
    rng = np.random.default_rng(seed)
    n = YEARS * 12
    season = 1 + np.sin(np.arange(n) * np.pi / 6)
    a = rng.gamma(2.0, 30, (n, cells)) * season[:, None]
    a[rng.random(a.shape) < zeros] = 0
    months = np.arange(n) % 12 + 1
    years = FIRST + np.arange(n) // 12
    return a, months, years


@pytest.mark.parametrize("scale", [1, 3, 6, 9, 12])
@pytest.mark.parametrize("base", [(FIRST, FIRST + YEARS - 1), (1991, 2020)])
def test_spi_matches_climate_indices(scale, base):
    reference = pytest.importorskip("climate_indices.indices")
    from climate_indices import compute
    a, months, years = _monthly()
    ours = climate.spi_values(a, months, years, scale, base)
    for k in range(a.shape[1]):
        ref = reference.spi(a[:, k].copy(), scale, reference.Distribution.gamma, FIRST, base[0], base[1],
                            compute.Periodicity.monthly)
        # one deliberate difference: with almost no rain in a calendar month throughout the baseline,
        # no distribution can be fitted. pvcdo gives missing; climate_indices gives -3.09.
        unfit = np.isnan(ours[:, k]) & ~np.isnan(ref)
        inside = (years >= base[0]) & (years <= base[1])
        rolled = np.convolve(a[:, k], np.ones(scale), "full")[:len(a)]
        for month in set(months[unfit]):
            assert (rolled[inside & (months == month)] > 0).sum() < climate.MIN_WET
        assert not unfit.any() or scale == 1
        np.testing.assert_allclose(ours[~unfit, k], ref[~unfit], atol=1e-6)


def test_spi_missing_month_blanks_its_windows():
    a, months, years = _monthly(cells=1, zeros=0)
    a[100] = np.nan
    out = climate.spi_values(a, months, years, 3, (FIRST, 2024))
    assert np.isnan(out[100:103]).all() and np.isfinite(out[103]) and np.isnan(out[:2]).all()


def test_trend_matches_pymannkendall_and_scipy():
    mk = pytest.importorskip("pymannkendall")
    rng = np.random.default_rng(2)
    years = np.arange(2000, 2031, dtype=float)
    y = np.round(rng.normal(0, 3, (years.size, 40)) + np.linspace(0, 6, years.size)[:, None])   # many ties
    slope, p, tau, z, n = climate.mann_kendall(y, years)
    for k in range(y.shape[1]):
        ref = mk.original_test(y[:, k])
        np.testing.assert_allclose([slope[k], p[k], z[k], tau[k]], [ref.slope, ref.p, ref.z, ref.Tau], rtol=1e-9)
        assert slope[k] == pytest.approx(stats.theilslopes(y[:, k], years).slope)


def test_trend_uses_the_year_when_values_are_missing():
    years = np.arange(2000.0, 2012)
    y = (2.0 * years)[:, None]
    y[[1, 2, 7]] = np.nan
    slope, p, tau, z, n = climate.mann_kendall(y, years)
    assert slope[0] == 2 and tau[0] == 1 and n[0] == 9 and p[0] < 0.001


def _file(tmp_path, values, units, times):
    data = io.Data({
        "time": io.Var(("time",), times, {"units": "days since 1990-01-01", "calendar": "360_day"}),
        "lat": io.Var(("lat",), np.array([5.0, 10.0]), {"units": "degrees_north"}),
        "lon": io.Var(("lon",), np.array([35.0, 36.0, 37.0]), {"units": "degrees_east"}),
        "pr": io.Var(("time", "lat", "lon"), values, {"units": units}, fill=-9999.0),
    }, unlimited=["time"])
    io.write(data, tmp_path / "in.nc")
    return str(tmp_path / "in.nc")


def test_commands(tmp_path, capsys):
    a, months, years = _monthly()
    cube = a.reshape(-1, 2, 3)
    source = _file(tmp_path, cube, "mm", np.arange(YEARS * 12) * 30.0 + 15)
    assert pvcdo_cli.run(["spi,3,1991,2020", source, str(tmp_path / "spi.nc")]) == 0
    assert pvcdo_cli.run(["trend_mk", "-yearsum", source, str(tmp_path / "t.nc")]) == 0
    with netCDF4.Dataset(tmp_path / "spi.nc") as nc:
        expected = climate.spi_values(cube, months, years, 3, (1991, 2020))
        np.testing.assert_allclose(np.ma.filled(nc["pr"][:], np.nan), expected, atol=1e-6)
    with netCDF4.Dataset(tmp_path / "t.nc") as nc:
        annual = cube.reshape(YEARS, 12, 2, 3).sum(1)
        ref = stats.theilslopes(annual[:, 1, 2], np.arange(FIRST, FIRST + YEARS))
        assert nc["pr_slope"][0, 1, 2] == pytest.approx(ref.slope)
        assert nc["pr_slope"].units == "mm year-1" and nc["pr_n"][0, 0, 0] == YEARS


@pytest.mark.parametrize("command,message", [("trend_mk", "one value per year"), ("spi,3", "consecutive monthly")])
def test_wrong_time_step_is_refused(tmp_path, capsys, command, message):
    source = _file(tmp_path, np.ones((40, 2, 3)), "mm", np.arange(40.0))
    assert pvcdo_cli.run([command, source, str(tmp_path / "o.nc")]) != 0
    assert message in capsys.readouterr().err
