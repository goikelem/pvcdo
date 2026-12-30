"""Compare pvcdo with the official CDO and NCO. Skipped where they are not installed.

    sudo apt install cdo nco        # or: conda install -c conda-forge cdo nco
    pytest tests/test_reference.py

Time statistics are compared with CDO's --timestat_date last, which is pvcdo's convention
(CDO's own default stamps the middle of the period).
"""
import shutil
import subprocess

import numpy as np
import pytest

import pvcdo_cli
import pvcdo_io

LAT, LON = np.linspace(-2.5, 17.5, 21), np.linspace(30.25, 49.75, 27)


def _make(path, seed, calendar="standard", lat=LAT):
    # over two years, so that every month of a climatology is present (see CLI.md)
    rng = np.random.default_rng(seed)
    values = rng.gamma(0.6, 6, (800, lat.size, LON.size)).astype("float32")
    values[:, :3, :4] = np.nan
    values[rng.random(values.shape) < 0.03] = np.nan
    data = pvcdo_io.Data({
        "time": pvcdo_io.Var(("time",), np.arange(800.0),
                             {"units": "days since 2023-11-15", "calendar": calendar}),
        "lat": pvcdo_io.Var(("lat",), lat, {"units": "degrees_north", "standard_name": "latitude"}),
        "lon": pvcdo_io.Var(("lon",), LON, {"units": "degrees_east", "standard_name": "longitude"}),
        "pr": pvcdo_io.Var(("time", "lat", "lon"), values, {"units": "mm/day"}, fill=-9999.0),
    }, unlimited=["time"])
    pvcdo_io.write(data, path)
    pvcdo_io.close_all()


def _result(path):
    data = pvcdo_io.read(path)
    pr, lat = data.vars["pr"], data.vars.get("lat")
    values = np.asarray(pr.data, float)
    if lat is not None and "lat" in pr.dims and lat.data.size > 1:
        values = np.take(values, np.argsort(lat.data), axis=pr.dims.index("lat"))
    stamps = pvcdo_io.dates(data)[1] if pvcdo_io.find_time(data) else None
    pvcdo_io.close_all()
    return values.squeeze(), stamps


def _check(tmp_path, reference, ours):
    ref, out = tmp_path / "ref.nc", tmp_path / "out.nc"
    subprocess.run([*reference, str(ref)], check=True, capture_output=True)
    assert pvcdo_cli.run([*ours, str(out)]) == 0
    (a, ta), (b, tb) = _result(ref), _result(out)
    np.testing.assert_allclose(b, a, rtol=2e-5, atol=2e-5)      # also compares missing cells
    assert tb == ta


@pytest.mark.skipif(not shutil.which("cdo"), reason="CDO is not installed")
@pytest.mark.parametrize("calendar,lat", [("standard", LAT), ("noleap", LAT[::-1]), ("360_day", LAT)])
@pytest.mark.parametrize("operator", ["timsum", "timmean", "timstd", "monsum", "monmean", "yearsum",
                                      "ymonmean", "fldmean", "fldsum", "zonmean", "mermean"])
def test_against_cdo(tmp_path, operator, calendar, lat):
    source = str(tmp_path / "in.nc")
    _make(source, 1, calendar, lat)
    _check(tmp_path, ["cdo", "-s", "--timestat_date", "last", operator, source], [operator, source])


@pytest.mark.skipif(not shutil.which("ncra"), reason="NCO is not installed")
@pytest.mark.parametrize("tool,options", [("ncwa", ["-a", "lat,lon"]), ("ncdiff", []), ("nces", [])])
def test_against_nco(tmp_path, tool, options):
    a, b = str(tmp_path / "a.nc"), str(tmp_path / "b.nc")
    _make(a, 1)
    _make(b, 2)
    inputs = [a] if tool == "ncwa" else [a, b]
    _check(tmp_path, [tool, "-O", *options, *inputs], [tool, *options, *inputs])


@pytest.mark.skipif(not shutil.which("cdo"), reason="CDO is not installed")
def test_compare_script_reports_agreement_and_difference(tmp_path):
    pytest.importorskip("netCDF4")
    import sys
    from pathlib import Path
    source = str(tmp_path / "in.nc")
    _make(source, 1)
    script = str(Path(__file__).resolve().parent.parent / "tools" / "compare_with_cdo.py")
    good = subprocess.run([sys.executable, script, source, "--ops", "timmean", "monsum"],
                          capture_output=True, text=True)
    assert good.returncode == 0 and "2 of 2 operations agree" in good.stdout, good.stdout + good.stderr
    strict = subprocess.run([sys.executable, script, source, "--ops", "nosuchoperator"],
                            capture_output=True, text=True)
    assert strict.returncode == 1 and "FAILED" in strict.stdout
