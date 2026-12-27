"""sinfo layout, ncdump header, outputtab and point remap. Run: python -m pytest"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import pvcdo_cli  # noqa: E402
import pvcdo_info  # noqa: E402
from pvcdo_io import Data, Var, parse_units, write  # noqa: E402

GOLDEN = (ROOT / "tests" / "golden_sinfo_gfs.txt").read_text().rstrip("\n")
STAMPS = ["2026-10-29 10:30:00", "2026-10-30 10:30:00", "2026-10-31 10:30:00", "2026-11-01 10:30:00",
          "2026-11-02 10:30:00", "2026-11-03 09:00:00", "2026-11-04 09:00:00", "2026-11-05 09:00:00",
          "2026-11-06 09:00:00", "2026-11-07 09:00:00", "2026-11-08 09:00:00", "2026-11-09 06:00:00",
          "2026-11-10 09:00:00", "2026-11-11 09:00:00", "2026-11-12 09:00:00", "2026-11-13 09:00:00",
          "2026-11-14 00:00:00"]
GFS_UNITS = "seconds since 1970-01-01 00:00:00.0 0:00"      # as written by wgrib2


def gfs_like(nx, ny, field):
    secs = np.array([(dt.datetime.strptime(s, "%Y-%m-%d %H:%M:%S") - dt.datetime(1970, 1, 1)).total_seconds()
                     for s in STAMPS])
    v = {"time": Var(("time",), secs, {"standard_name": "time", "units": GFS_UNITS, "calendar": "standard",
                                       "bounds": "time_bnds", "axis": "T"}),
         "time_bnds": Var(("time", "bnds"), np.stack([secs, secs], 1)),
         "X": Var(("X",), (19.9875 + 0.0375 * np.arange(nx)).astype("f4"),
                  {"standard_name": "longitude", "units": "degree_east", "axis": "X"}),
         "Y": Var(("Y",), (-2.025 + 0.0375 * np.arange(ny)).astype("f4"),
                  {"standard_name": "latitude", "units": "degree_north", "axis": "Y"})}
    for i in range(15):
        v[f"v{i}"] = Var(("time", "Y", "X"), field(i, len(STAMPS), ny, nx), {"units": "J/kg"}, "f4", 9.999e20)
    return Data(v, unlimited={"time"})


def test_sinfo_matches_cdo_exactly():
    zeros = lambda i, nt, ny, nx: np.broadcast_to(np.float32(0), (nt, ny, nx))     # no memory used
    text, nvars, nsteps = pvcdo_info.sinfo(gfs_like(854, 722, zeros), "")
    assert text == GOLDEN and (nvars, nsteps) == (15, 17)


def test_time_units_with_zone_suffix():
    step, ref = parse_units(GFS_UNITS)
    assert step == 1 and ref == (1970, 1, 1, 0, 0, 0)
    assert parse_units("hours since 2000-01-01 00:00:00 +03:00")[1] == (1999, 12, 31, 21, 0, 0)


@pytest.fixture
def small(tmp_path):
    ramp = lambda i, nt, ny, nx: (np.arange(nt)[:, None, None] * 1000 + i * 100
                                  + np.arange(ny)[None, :, None] * 10 + np.arange(nx)[None, None, :]).astype("f4")
    path = tmp_path / "gfs.nc"
    write(gfs_like(20, 12, ramp), str(path))
    return str(path)


def test_outputtab_point(small, capsys):
    assert pvcdo_cli.run(["-outputtab,date,value", "-remapnn,lon=20.7_lat=-1.7", small]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split() == ["#", "date", "value"]
    first = lines[1].split()
    assert first[0] == "2026-10-29" and len(lines) == 1 + 17 * 15
    # variable v0, step 0 is the first row; v1 follows with +100
    assert float(lines[2].split()[1]) - float(first[1]) == 100


def test_outputtab_selname_after_cdo_prefix_chain(small, capsys):
    # sink written in the middle of the chain: applied last
    assert pvcdo_cli.run(["cdo", "-selname,v3", "-outputtab,date,name,value", "-remapnn,lon=19.9875_lat=-2.025",
                          small]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 1 + 17 and lines[1].split()[1] == "v3" and float(lines[1].split()[2]) == 300
    assert float(lines[2].split()[2]) == 1300


def test_ncdump_header(small, capsys):
    assert pvcdo_cli.run(["-h", small]) == 0
    out = capsys.readouterr().out
    assert out.startswith("netcdf gfs {\ndimensions:\n\ttime = UNLIMITED ; // (17 currently)\n")
    assert "\tfloat v0(time, Y, X) ;" in out
    assert "\t\tv0:_FillValue = 9.999e+20f ;" in out
    assert "\t\tX:units = \"degree_east\" ;" in out and out.rstrip().endswith("}")


def test_ncdump_variables(small, capsys):
    assert pvcdo_cli.run(["ncdump", "-v", "X", small]) == 0
    out = capsys.readouterr().out
    assert "data:" in out and " X =" in out and "19.9875, 20.025," in out


def test_info_and_sinfon(small, capsys):
    assert pvcdo_cli.run(["sinfon", small]) == 0
    out = capsys.readouterr()
    assert "Parameter name" in out.out and ": v14" in out.out and "Processed 15 variables over 17" in out.err
    assert pvcdo_cli.run(["info", small]) == 0
    rows = capsys.readouterr().out.splitlines()
    assert "Minimum" in rows[0] and len(rows) == 1 + 15 * 17
