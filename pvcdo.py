#!/usr/bin/env python3
"""PyNcview Pro: interactive NetCDF / GRIB / Zarr quick-look viewer.

Usage:
    pvcdo [options] [file.nc ...]       open the viewer
    pvcdo OPERATOR[,params] in... out   data operators (no CDO/NCO needed)
    pvcdo --help                        command-line usage

Options:
    --lazy          never preload data; keep files open and read on demand
    --max-mb N      preload files whose decoded size is <= N MB (default 64);
                    larger files are read one time step at a time, so they open at once
    --no-fast-exit  skip the hard exit at shutdown (only for debugging)

Requires: xarray, numpy, matplotlib, PySide6
Optional: netCDF4 / h5netcdf, dask, cfgrib, zarr, geopandas

Shortcuts: Ctrl+Left / Ctrl+Right = previous / next frame, Ctrl+P = play/pause.
Files can also be dragged and dropped onto the window.

Why files open quickly
----------------------
The window appears first and the file is opened afterwards. Only small files are read
into memory; larger ones stay on disk and each plotted slice is read when it is shown
(the most recent slices are cached, so stepping back and forth and looping are fast).

Why the old version segfaulted on close
---------------------------------------
The native NetCDF/HDF5 handles stayed open for the whole session and were
finalised at interpreter shutdown, after Qt and the HDF5 library had already
started tearing themselves down (a classic netCDF4 / h5py / Qt ordering crash).
Files that fit in memory are loaded and closed immediately, so no native handle
exists while the GUI runs. Larger files keep one handle that shutdown() closes in a
fixed order before the hard exit, so shutdown stays deterministic.
"""
from __future__ import annotations

import os
# Avoid HDF5 lock-file problems on shared / network filesystems.
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import sys


def _conda_root(path):
    """Return the conda environment root containing *path* (has conda-meta/), else None."""
    p = os.path.realpath(path)
    while True:
        if os.path.isdir(os.path.join(p, "conda-meta")):
            return p
        parent = os.path.dirname(p)
        if parent == p:
            return None
        p = parent


def _sanitize_native_env():
    """Drop GDAL/PROJ variables that point into a *different* conda environment.

    Activating a conda env with GDAL sets GDAL_DRIVER_PATH, GDAL_DATA and PROJ_LIB.
    The GDAL bundled with pip wheels (pyogrio, rasterio, pyproj) then loads plugins
    from conda, which pull in conda's libcurl/libssl and fail with errors such as
    "libssl.so.3: version `OPENSSL_3.2.0' not found". Our own interpreter must only
    see its own native libraries.
    """
    own = _conda_root(sys.prefix)
    for var in ("GDAL_DRIVER_PATH", "GDAL_DATA", "PROJ_LIB", "PROJ_DATA"):
        val = os.environ.get(var)
        if not val:
            continue
        keep = [e for e in val.split(os.pathsep)
                if e and (_conda_root(e) is None or _conda_root(e) == own)]
        if keep:
            os.environ[var] = os.pathsep.join(keep)
        else:
            os.environ.pop(var, None)


_sanitize_native_env()

# Data commands run without loading Qt, so they work on headless machines.
if __name__ == "__main__":
    import pvcdo_cli
    _status = pvcdo_cli.run(sys.argv[1:])
    if _status is not None:
        sys.exit(_status)

import argparse
import gc
import re
import shutil
import signal
import traceback
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

from pvcdo_geo import read_geotiff
from pvcdo_io import ToolError

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor, QKeySequence, QShortcut
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout,
    QHBoxLayout, QGridLayout, QLabel, QPushButton, QComboBox, QSlider,
    QFileDialog, QMessageBox, QDockWidget, QDialog, QTabWidget, QTextEdit,
    QSpinBox, QCheckBox, QGroupBox, QStatusBar, QToolBar, QListWidget,
    QListWidgetItem, QColorDialog, QDoubleSpinBox, QLineEdit, QFormLayout,
    QDialogButtonBox, QProgressDialog)
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
from matplotlib import patheffects
from matplotlib.figure import Figure

APP_NAME = "PyNcview Pro"
DEFAULT_MAX_MB = 64     # larger files are read slice by slice instead of all at once
SLICE_CACHE = 32        # recently shown slices kept for files that stay on disk
GRIB_EXT = {".grb", ".grib", ".grb2", ".grib2"}
TIFF_EXT = {".tif", ".tiff"}
FILE_FILTER = ("Data files (*.nc *.nc4 *.cdf *.tif *.tiff *.grb *.grib *.grb2 *.grib2 *pgrb2* *pgrb2b*);;"
               "All files (*)")
TIME_NAMES = ("time", "valid_time", "forecast_time", "step")
ENGINES = (None, "netcdf4", "h5netcdf", "scipy")


# --------------------------------------------------------------------------- #
# Data access
# --------------------------------------------------------------------------- #
def pip_hint(packages: str) -> str:
    """Install command for the Python that is running now (not whichever pip is on PATH)."""
    exe = sys.executable
    if exe.lower().endswith("pythonw.exe"):        # pythonw shows no pip output
        exe = exe[:-len("w.exe")] + ".exe"
    call = "& " if os.name == "nt" else ""
    prefix = "In PowerShell:\n" if os.name == "nt" else ""
    return f'{prefix}  {call}"{exe}" -m pip install {packages}'


def is_grib(p: Path) -> bool:
    """GRIB by extension, or by its leading 'GRIB' bytes.

    Operational files such as gfs.t00z.pgrb2.0p25.f246 have no .grb/.grib suffix.
    """
    if p.is_dir():
        return False
    if p.suffix.lower() in GRIB_EXT:
        return True
    try:
        with open(p, "rb") as fh:
            return fh.read(4) == b"GRIB"
    except OSError:
        return False


def _unique_name(name, taken):
    if name not in taken:
        return name
    n = 2
    while f"{name}_{n}" in taken:
        n += 1
    return f"{name}_{n}"


def _resolve_dim(dim, size, vals, registry):
    """Name to use for a dimension: reuse an identical one, else add a _2, _3 ... suffix."""
    n = 1
    while True:
        name = dim if n == 1 else f"{dim}_{n}"
        if name not in registry:
            registry[name] = (size, vals)
            return name
        psize, pvals = registry[name]
        if psize == size and (vals is None or pvals is None or np.array_equal(vals, pvals)):
            return name
        n += 1


def merge_grib_datasets(dsets: list) -> xr.Dataset:
    """Combine the per-level-type datasets returned by cfgrib.open_datasets into one.

    A GFS file mixes isobaric levels, height-above-ground, surface, ... which cfgrib
    cannot put in a single dataset. Dimensions with the same name but different
    levels are suffixed (isobaricInhPa, isobaricInhPa_2 ...), clashing variable names
    get their level type appended, and scalar levels (surface, heightAboveGround=2)
    are kept as a 'grib_level' attribute on each variable.
    """
    if len(dsets) == 1:
        return dsets[0]
    keep_scalar = {"time", "step", "valid_time"}
    registry: dict = {}
    used_vars: set = set()
    parts = []
    for d in dsets:
        scalars = [c for c in d.coords if d[c].ndim == 0 and c not in keep_scalar]
        info = ", ".join(f"{c}={np.asarray(d[c].values).item()}" for c in scalars)
        d = d.drop_vars(scalars)
        dim_ren = {}
        for dim, size in d.sizes.items():
            vals = np.asarray(d[dim].values) if dim in d.variables else None
            new = _resolve_dim(dim, size, vals, registry)
            if new != dim:
                dim_ren[dim] = new
        if dim_ren:
            d = d.rename(dim_ren)
        var_ren = {}
        for v in list(d.data_vars):
            new = v
            if new in used_vars:
                level = str(d[v].attrs.get("GRIB_typeOfLevel", ""))
                new = _unique_name(f"{v}_{level}" if level else v, used_vars)
            used_vars.add(new)
            if new != v:
                var_ren[v] = new
            if info:
                d[v].attrs["grib_level"] = info
        if var_ren:
            d = d.rename(var_ren)
        parts.append(d)
    merged = xr.merge(parts, compat="override", join="outer")
    try:
        merged.set_close(lambda: [close_quietly(x) for x in dsets])
    except Exception:
        pass
    return merged


def open_grib(p: Path) -> xr.Dataset:
    try:
        import cfgrib
    except Exception as exc:
        raise OSError("GRIB support needs cfgrib and the ecCodes library:\n"
                      f"{pip_hint('cfgrib eccodes')}\n"
                      f"({exc})") from exc
    opener = getattr(cfgrib, "open_datasets", None)
    if opener is None:  # very old cfgrib: single-dataset files only
        return xr.open_dataset(p, engine="cfgrib", chunks=None)
    dsets = opener(str(p))
    if not dsets:
        raise OSError(f"No readable GRIB messages found in {p}")
    return merge_grib_datasets(dsets)


def open_geotiff(p: Path) -> xr.Dataset:
    """Read a (Geo)TIFF with the same reader as the command line, so that a date in the
    file name or band names becomes a time axis and time series can be plotted."""
    try:
        data = read_geotiff(p)
    except ToolError as exc:
        raise OSError(str(exc)) from exc
    ds = xr.Dataset({n: xr.Variable(v.dims, v.data, dict(v.attrs)) for n, v in data.vars.items()})
    return _decode_tolerant(ds)


_TIME_ZONE_TAIL = re.compile(r"^(.*\d{1,2}:\d{2}(?::\d{2}(?:\.\d*)?)?)\s+(Z|UTC|GMT|[+-]?\d{1,2}(?::?\d{2})?)\s*$", re.I)


def _clean_time_units(units: str) -> str:
    """'seconds since 1970-01-01 00:00:00.0 0:00' (as written by wgrib2/CDO) -> a form xarray reads."""
    m = _TIME_ZONE_TAIL.match(units.strip())
    if not m:
        return units
    zone = m.group(2)
    digits = re.sub(r"\D", "", zone)
    if zone.upper() in ("Z", "UTC", "GMT") or not digits.strip("0"):
        return m.group(1)                               # offset of zero
    sign = "-" if zone.startswith("-") else "+"
    hh, mm = (digits, "00") if len(digits) <= 2 else (digits[:-2], digits[-2:])
    return f"{m.group(1)}{sign}{int(hh):02d}:{mm}"


def _decode_tolerant(ds: xr.Dataset) -> xr.Dataset:
    """Decode a dataset opened with decode_cf=False, repairing time units that xarray rejects."""
    for var in ds.variables.values():
        units = var.attrs.get("units")
        if isinstance(units, str) and " since " in units:
            var.attrs["units"] = _clean_time_units(units)
    try:
        return xr.decode_cf(ds)
    except Exception:
        return xr.decode_cf(ds, decode_times=False)      # show raw numbers rather than fail


def _open_raw(p: Path) -> xr.Dataset:
    if p.is_dir() and p.suffix.lower() == ".zarr":
        return xr.open_zarr(p, chunks=None)
    if p.suffix.lower() in TIFF_EXT:
        return open_geotiff(p)
    if is_grib(p):
        return open_grib(p)
    errors = []
    for engine in ENGINES:
        kw = dict(chunks=None, cache=False, decode_cf=True, mask_and_scale=True)
        if engine:
            kw["engine"] = engine
        try:
            return xr.open_dataset(p, **kw)
        except Exception as exc:  # try the next backend
            errors.append(f"  [{engine or 'default'}] {exc}")
    # Every backend failed with decoding: usually unusual time units. Read undecoded and repair.
    for engine in ENGINES:
        kw = dict(chunks=None, cache=False, decode_cf=False)
        if engine:
            kw["engine"] = engine
        try:
            raw = xr.open_dataset(p, **kw)
        except Exception:
            continue
        try:
            return _decode_tolerant(raw)
        except Exception as exc:
            raw.close()
            errors.append(f"  [{engine or 'default'}, tolerant decode] {exc}")
    # HDF5 files without dimension scales
    try:
        return xr.open_dataset(p, chunks=None, cache=False, engine="h5netcdf", phony_dims="sort")
    except Exception as exc:
        errors.append(f"  [h5netcdf, phony dims] {exc}")
    raise OSError(f"Could not open {p}\n" + "\n".join(errors))


def open_dataset(path: str, max_bytes: int | None) -> tuple[xr.Dataset, bool]:
    """Open a dataset. Returns (dataset, is_lazy).

    A dataset that fits within ``max_bytes`` is read into memory and the file is closed
    straight away, so no native handle outlives this function. A larger one stays on disk:
    opening reads only the metadata and the coordinates (so it is immediate), and each
    slice is read when it is plotted.
    """
    ds = _open_raw(Path(path))
    if max_bytes is None or ds.nbytes > max_bytes:
        for name in ds.coords:                  # small, and needed on every redraw
            try:
                ds[name].variable.load()
            except Exception:
                pass
        return ds, True
    try:
        ds.load()
    finally:
        ds.close()
    return ds, False


def close_quietly(ds) -> None:
    try:
        if ds is not None:
            ds.close()
    except Exception:
        pass


def find_coord(ds: xr.Dataset, candidates: tuple[str, ...], standard: str) -> str | None:
    for group in (ds.coords, ds.variables):
        for name in group:
            c = ds[name]
            if name.lower() in candidates or str(c.attrs.get("standard_name", "")).lower() == standard:
                return name
    return None


def is_regular(v: np.ndarray) -> bool:
    """True for a numeric, strictly monotonic, evenly spaced 1-D axis."""
    if v.ndim != 1 or v.size < 2 or not np.issubdtype(v.dtype, np.number):
        return False
    d = np.diff(v.astype(float))
    if not np.all(np.isfinite(d)):
        return False
    step = d.mean()
    return step != 0 and bool(np.all(np.sign(d) == np.sign(step))) and \
        bool(np.allclose(d, step, rtol=1e-3, atol=abs(step) * 1e-3))


# --------------------------------------------------------------------------- #
# Shapefile / view helpers (pure functions, no Qt)
# --------------------------------------------------------------------------- #
LAYER_COLORS = ("#000000", "#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b")
SHAPE_EXT = {".shp", ".geojson", ".gpkg", ".json"}
MAX_LABELS = 400            # labels drawn at once; zoom in to see more
NO_LABEL = "(none)"
SHAPE_FILTER = "Vector files (*.shp *.geojson *.gpkg *.json);;Shapefile (*.shp);;All files (*)"


def looks_geographic(x, y, has_coords=True) -> bool:
    """True when the plot axes are real longitude/latitude coordinates (degrees)."""
    if not has_coords:
        return False
    try:
        x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
        x = x[np.isfinite(x)]; y = y[np.isfinite(y)]
        if x.size < 2 or y.size < 2:
            return False
        return bool(x.min() >= -361 and x.max() <= 361 and y.min() >= -91 and y.max() <= 91)
    except Exception:
        return False


def lon_offsets(xmin, xmax, bx0, bx1):
    """Multiples of 360 deg that shift [bx0, bx1] so it overlaps the data's [xmin, xmax].

    Lets a -180..180 shapefile line up with a 0..360 grid (and vice versa).
    """
    return [k * 360.0 for k in (-1, 0, 1) if bx1 + k * 360.0 >= xmin and bx0 + k * 360.0 <= xmax]


def fit_view(box, full, min_size=(0.0, 0.0), pad=0.05):
    """Fit the view to box=(x0, y0, x1, y1): clip to the data extent, pad, enforce a minimum size.

    full = (xlim, ylim) of the full map. Returns ((x0, x1), (y0, y1)), or None when the
    box does not overlap the map at all.
    """
    x0, y0, x1, y1 = box
    fx0, fx1 = sorted(full[0]); fy0, fy1 = sorted(full[1])
    x0, x1 = max(x0, fx0), min(x1, fx1)
    y0, y1 = max(y0, fy0), min(y1, fy1)
    if x0 > x1 or y0 > y1:
        return None

    def grow(a0, a1, minimum, f0, f1):
        minimum = minimum if minimum > 0 else (f1 - f0) * 0.01
        span = a1 - a0
        if span < minimum:
            c = (a0 + a1) / 2; a0, a1 = c - minimum / 2, c + minimum / 2
        else:
            a0, a1 = a0 - span * pad, a1 + span * pad
        return max(a0, f0), min(a1, f1)

    return grow(x0, x1, min_size[0], fx0, fx1), grow(y0, y1, min_size[1], fy0, fy1)


def find_ffmpeg() -> str | None:
    """System ffmpeg, else the one shipped with the imageio-ffmpeg package."""
    exe = shutil.which("ffmpeg")
    if exe:
        return exe
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except Exception:
        return None


class AnimationDialog(QDialog):
    """Options for exporting the frame dimension as an animated GIF, MP4 or PNG sequence."""

    SUFFIX = {"gif": ".gif", "mp4": ".mp4"}
    FILTER = {"gif": "Animated GIF (*.gif)", "mp4": "MP4 video (*.mp4)"}

    def __init__(self, viewer, n_frames, formats, default_stem, ffmpeg_missing):
        super().__init__(viewer)
        self.viewer, self.n, self.stem = viewer, n_frames, Path(default_stem)
        self.setWindowTitle("Export animation")
        self.setMinimumWidth(480)
        form = QFormLayout(self)
        self.fmt = QComboBox()
        for key, label in formats:
            self.fmt.addItem(label, key)
        form.addRow("Format", self.fmt)
        if ffmpeg_missing:
            note = QLabel("MP4 needs ffmpeg (not found). Install it, or run:  pip install imageio-ffmpeg")
            note.setWordWrap(True); form.addRow("", note)
        last = max(n_frames - 1, 0)
        self.start = QSpinBox(); self.start.setRange(0, last)
        self.stop = QSpinBox(); self.stop.setRange(0, last); self.stop.setValue(last)
        self.step = QSpinBox(); self.step.setRange(1, max(1, last)); self.step.setValue(1)
        self.fps = QSpinBox(); self.fps.setRange(1, 60); self.fps.setValue(viewer.fps.value())
        self.dpi = QSpinBox(); self.dpi.setRange(50, 400); self.dpi.setSingleStep(10); self.dpi.setValue(100)
        form.addRow("First frame", self.start); form.addRow("Last frame", self.stop)
        form.addRow("Every n-th frame", self.step); form.addRow("Frames per second", self.fps)
        form.addRow("Resolution (dpi)", self.dpi)
        self.fixed = QCheckBox("Fixed colour range for all frames (recommended)"); self.fixed.setChecked(True)
        form.addRow("", self.fixed)
        row = QHBoxLayout()
        self.path = QLineEdit(); row.addWidget(self.path, 1)
        browse = QPushButton("Browse…"); browse.clicked.connect(self._browse); row.addWidget(browse)
        form.addRow("Save to", row)
        self.info = QLabel(""); self.info.setWordWrap(True); form.addRow("", self.info)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self._accept); buttons.rejected.connect(self.reject)
        form.addRow(buttons)
        for w in (self.start, self.stop, self.step, self.fps, self.dpi):
            w.valueChanged.connect(self._update_info)
        self.fmt.currentIndexChanged.connect(self._format_changed)
        self._format_changed()

    def key(self):
        return self.fmt.currentData()

    def _format_changed(self, *_):
        k = self.key()
        self.path.setText(f"{self.stem}_frames" if k == "png" else f"{self.stem}{self.SUFFIX[k]}")
        self.fps.setEnabled(k != "png")
        self._update_info()

    def _browse(self, *_):
        k = self.key()
        if k == "png":
            d = QFileDialog.getExistingDirectory(self, "Folder for the PNG frames", str(Path(self.path.text()).parent))
            if d: self.path.setText(d)
        else:
            f, _ = QFileDialog.getSaveFileName(self, "Save animation", self.path.text(), self.FILTER[k])
            if f: self.path.setText(f if Path(f).suffix else f + self.SUFFIX[k])

    def frames(self):
        return list(range(self.start.value(), self.stop.value() + 1, self.step.value()))

    def _update_info(self, *_):
        v, n = self.viewer, len(self.frames())
        w, h = (float(a) * self.dpi.value() for a in v.fig.get_size_inches())
        a, b = self.start.value(), self.stop.value()
        text = f"{n} frame(s)"
        if self.key() != "png": text += f", about {n / self.fps.value():.1f} s"
        text += f", {w:.0f} × {h:.0f} px"
        ca, cb = v._coord_text(v.frame_dim, a), v._coord_text(v.frame_dim, b)
        if ca or cb: text += f"\n{v.frame_dim}: {a} {ca}  →  {b} {cb}"
        self.info.setText(text)

    def _accept(self):
        if self.start.value() > self.stop.value():
            QMessageBox.warning(self, "Export animation", "The first frame must not be after the last frame."); return
        if not self.path.text().strip():
            QMessageBox.warning(self, "Export animation", "Choose where to save the animation."); return
        self.accept()

    def values(self):
        return {"fmt": self.key(), "path": self.path.text().strip(), "frames": self.frames(),
                "fps": self.fps.value(), "dpi": self.dpi.value(), "fixed": self.fixed.isChecked()}


# --------------------------------------------------------------------------- #
# Main window
# --------------------------------------------------------------------------- #
class NetCDFViewer(QMainWindow):
    def __init__(self, files=None, max_bytes: int | None = DEFAULT_MAX_MB * 1024 ** 2):
        super().__init__()
        self.setWindowTitle(APP_NAME)
        self.resize(1450, 900)
        self.setAcceptDrops(True)
        self.max_bytes = max_bytes
        self.ds: xr.Dataset | None = None
        self._sources: list[xr.Dataset] = []
        self.lazy = False
        self.file_paths: list[str] = []
        self.var_name: str | None = None
        self.frame_dim: str | None = None
        self.dim_sliders: dict[str, tuple[QSlider, QLabel]] = {}
        self.plot_dims: list[str] = []
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.next_frame)
        self.playing = False
        self.current_frame = 0
        self.shape_layers: list[dict] = []   # loaded vector layers (see _read_layer)
        self._highlight = None     # (layer index, field, value) of the highlighted feature
        self._main_ax = None       # main map axes of the current figure
        self._plot_key = None      # identity of the plotted grid; same key -> zoom is kept
        self._plot_xy = None       # (x, y, has_coords) of the last 2-D map
        self._full_view = None     # (xlim, ylim) of the full, un-zoomed map
        self._force_view = None    # one-shot view to apply on the next redraw
        self._label_artists: list = []   # shapefile label Text artists on the current map
        self._grid = None          # (x, y, arr) of the last plotted regular grid
        self._limit_cache: dict = {}
        self._slice_cache: dict = {}         # recent slices of files that stay on disk
        self._slice_key = None
        self._closed = False
        # Multi-point time-series selection state
        self.selected_points = {}  # (iy, ix) -> metadata
        self.ts_dialog = None
        self.ts_fig = None
        self.ts_canvas = None
        self.ts_ax = None
        self._build_ui()
        if files:
            # Show the window first; reading the file happens once the event loop runs.
            self.file_label.setText("Opening…\n" + "\n".join(Path(f).name for f in files))
            self.statusBar().showMessage("Opening " + ", ".join(Path(f).name for f in files) + " …")
            QTimer.singleShot(0, lambda files=list(files): self.load_files(files))

    # ------------------------------------------------------------------ UI --
    def _build_ui(self):
        central = QWidget(); self.setCentralWidget(central)
        root = QVBoxLayout(central)
        toolbar = QToolBar("File and plot tools"); self.addToolBar(toolbar)
        for label, fn in [("Open", self.open_dialog), ("Add file", self.add_dialog),
                          ("Export PNG", self.save_png), ("Export CSV", self.save_csv),
                          ("Export NetCDF", self.save_subset), ("Export animation", self.export_animation),
                          ("Shapefile", self.open_shapefile),
                          ("Shape layers", self.toggle_shape_dock), ("Zoom in", self.zoom_in),
                          ("Zoom out", self.zoom_out), ("Full extent", self.reset_view),
                          ("Clear points", self.clear_selected_points)]:
            b = QPushButton(label); b.clicked.connect(fn); toolbar.addWidget(b)
            tip = {"Clear points": "Remove all selected points.  Tip: right-click a single point on the map to remove just that one.",
                   "Export animation": "Save the frames (e.g. time steps) as an animated GIF, MP4 or PNG sequence."}.get(label)
            if tip: b.setToolTip(tip)
        toolbar.addSeparator()
        toolbar.addWidget(QLabel("Variable: "))
        self.variable = QComboBox(); self.variable.setMinimumWidth(250)
        self.variable.currentTextChanged.connect(self.change_variable); toolbar.addWidget(self.variable)
        toolbar.addWidget(QLabel("Palette: "))
        self.cmap = QComboBox()
        self.cmap.addItems(["viridis", "RdBu_r", "BrBG", "coolwarm", "Spectral_r", "rainbow",
                            "terrain", "plasma", "inferno", "gray"])
        self.cmap.currentTextChanged.connect(self.redraw); toolbar.addWidget(self.cmap)
        self.auto_scale = QCheckBox("Autoscale frame"); self.auto_scale.setChecked(True)
        self.auto_scale.setToolTip("On: colour range per frame.  Off: one fixed range for the whole variable (best for animations).")
        self.auto_scale.stateChanged.connect(self.redraw); toolbar.addWidget(self.auto_scale)
        self.robust = QCheckBox("Robust 2–98%"); self.robust.setChecked(True)
        self.robust.stateChanged.connect(self.redraw); toolbar.addWidget(self.robust)
        self.keep_zoom = QCheckBox("Keep zoom"); self.keep_zoom.setChecked(True)
        self.keep_zoom.setToolTip("Keep the zoomed / panned map view while stepping through frames or changing variable.")
        toolbar.addWidget(self.keep_zoom)

        self.tabs = QTabWidget(); root.addWidget(self.tabs, 1)
        plot_page = QWidget(); plot_layout = QVBoxLayout(plot_page)
        self.fig = Figure(figsize=(10, 7), constrained_layout=True)
        self.canvas = FigureCanvas(self.fig); plot_layout.addWidget(self.canvas, 1)
        self.nav = NavigationToolbar2QT(self.canvas, plot_page); plot_layout.addWidget(self.nav)
        self.tabs.addTab(plot_page, "Plot")

        info_page = QWidget(); info_layout = QVBoxLayout(info_page)
        self.info = QTextEdit(); self.info.setReadOnly(True); info_layout.addWidget(self.info)
        self.tabs.addTab(info_page, "Dataset information")

        self.dock = QDockWidget("Dimensions & frame", self)
        self.dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self.dock_widget = QWidget(); self.dock_layout = QVBoxLayout(self.dock_widget)
        self.file_label = QLabel("Open (or drop) a NetCDF, GRIB, or Zarr dataset")
        self.file_label.setWordWrap(True); self.dock_layout.addWidget(self.file_label)
        self.dimension_box = QGroupBox("Slice dimensions"); self.dimension_layout = QGridLayout(self.dimension_box)
        self.dock_layout.addWidget(self.dimension_box)
        frame_row = QHBoxLayout(); frame_row.addWidget(QLabel("Frame"))
        self.frame_slider = QSlider(Qt.Horizontal); self.frame_slider.setRange(0, 0)
        self.frame_slider.valueChanged.connect(self.frame_changed)
        frame_row.addWidget(self.frame_slider, 1)
        self.frame_label = QLabel("0 / 0"); frame_row.addWidget(self.frame_label)
        self.dock_layout.addLayout(frame_row)
        playrow = QHBoxLayout()
        self.play_btn = QPushButton("▶ Play"); self.play_btn.clicked.connect(self.toggle_play); playrow.addWidget(self.play_btn)
        playrow.addWidget(QLabel("FPS"))
        self.fps = QSpinBox(); self.fps.setRange(1, 30); self.fps.setValue(5)
        self.fps.valueChanged.connect(self.update_fps); playrow.addWidget(self.fps)
        self.dock_layout.addLayout(playrow)
        self.dock_layout.addWidget(QLabel("Plot dimensions (select two)"))
        self.dim_x = QComboBox(); self.dim_y = QComboBox()
        self.dim_x.currentTextChanged.connect(self.plot_dim_changed)
        self.dim_y.currentTextChanged.connect(self.plot_dim_changed)
        self.dock_layout.addWidget(QLabel("X dimension")); self.dock_layout.addWidget(self.dim_x)
        self.dock_layout.addWidget(QLabel("Y dimension")); self.dock_layout.addWidget(self.dim_y)
        self.dock_layout.addStretch()
        self.dock.setWidget(self.dock_widget); self.addDockWidget(Qt.LeftDockWidgetArea, self.dock)
        self._build_shape_dock()

        self.setStatusBar(QStatusBar())
        self.cursor_label = QLabel(""); self.cursor_label.setMinimumWidth(320)
        self.statusBar().addPermanentWidget(self.cursor_label)

        self._map_click_cid = self.canvas.mpl_connect("button_press_event", self.on_plot_click)
        self._map_move_cid = self.canvas.mpl_connect("motion_notify_event", self.on_plot_hover)

        self.canvas.mpl_connect("scroll_event", self.on_plot_scroll)

        for keys, fn in (("Ctrl+Right", lambda: self.step_frame(+1)),
                         ("Ctrl+Left", lambda: self.step_frame(-1)),
                         ("Ctrl+P", self.toggle_play)):
            QShortcut(QKeySequence(keys), self, activated=fn)

    # ------------------------------------------------------ drag & drop ----
    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event):
        paths = [u.toLocalFile() for u in event.mimeData().urls() if u.isLocalFile()]
        shapes = [p for p in paths if Path(p).suffix.lower() in SHAPE_EXT]
        data = [p for p in paths if p not in shapes]
        if shapes:
            self.add_shapefiles(shapes)
        if data:
            self.load_files(data)

    # ------------------------------------------------------------ loading --
    def open_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open data", "", FILE_FILTER)
        if paths: self.load_files(paths)

    def add_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Add data file", "", FILE_FILTER)
        if paths: self.load_files(self.file_paths + paths)

    def _release_dataset(self):
        old_sources, old_ds = self._sources, self.ds
        self.ds, self._sources = None, []
        self._grid = None
        self._limit_cache.clear()
        self._slice_cache.clear()
        self._slice_key = None
        for s in old_sources:
            close_quietly(s)
        close_quietly(old_ds)

    def load_files(self, paths):
        opened: list[xr.Dataset] = []
        self.statusBar().showMessage("Opening " + ", ".join(Path(p).name for p in paths) + " …")
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        QApplication.processEvents()         # let the message paint before the blocking read
        try:
            paths = [str(Path(p).expanduser()) for p in paths]
            lazy = False
            try:
                for p in paths:
                    d, is_lazy = open_dataset(p, self.max_bytes)
                    opened.append(d); lazy = lazy or is_lazy
                ds = opened[0] if len(opened) == 1 else xr.merge(opened, compat="no_conflicts", join="outer")
            except Exception:
                for d in opened: close_quietly(d)
                raise
            self.timer.stop(); self.playing = False; self.play_btn.setText("▶ Play")
            self.clear_selected_points(redraw=False, status=False)
            self._release_dataset()
            self.ds, self._sources, self.lazy, self.file_paths = ds, opened, lazy, paths
            names = [n for n, v in ds.data_vars.items() if v.ndim >= 1]
            self.variable.blockSignals(True); self.variable.clear(); self.variable.addItems(names)
            self.variable.blockSignals(False)
            self.file_label.setText("\n".join(Path(p).name for p in paths))
            self.var_name = None
            if names:
                self.variable.setCurrentIndex(0); self.configure_variable(names[0])
            else:
                self.fig.clear(); self._main_ax = None; self._plot_key = None; self.canvas.draw_idle()
            self.populate_info()
            mode = "on-demand" if lazy else "in memory"
            self.statusBar().showMessage(f"Loaded {len(paths)} file(s), {len(names)} data variables ({mode})")
        except Exception as e:
            self.file_label.setText("Open (or drop) a NetCDF, GRIB, or Zarr dataset")
            QMessageBox.critical(self, "Cannot open dataset", f"{e}\n\n{traceback.format_exc()}")
        finally:
            QApplication.restoreOverrideCursor()

    # ---------------------------------------------------- variable / dims --
    def change_variable(self, name):
        if self.ds is not None and name in self.ds.data_vars:
            self.configure_variable(name)

    def _pick_frame_dim(self, da):
        rest = [d for d in da.dims if d not in self.plot_dims]
        for d in rest:
            if d.lower() in TIME_NAMES:
                return d
        return rest[0] if rest else None

    def _set_frame_range(self, da):
        self.frame_slider.blockSignals(True)
        self.frame_slider.setMaximum(max(0, da.sizes.get(self.frame_dim, 1) - 1) if self.frame_dim else 0)
        self.frame_slider.setValue(0); self.frame_slider.blockSignals(False)
        self.current_frame = 0
        self.frame_label.setText(f"0 / {self.frame_slider.maximum()}")

    def configure_variable(self, name):
        if name != self.var_name:
            self.clear_selected_points(redraw=False, status=False)
        self.var_name = name; da = self.ds[name]
        lon = find_coord(self.ds, ("lon", "longitude", "xlon", "nav_lon"), "longitude")
        lat = find_coord(self.ds, ("lat", "latitude", "ylat", "nav_lat"), "latitude")
        preferred = [d for d in (lat, lon) if d in da.dims]
        if len(preferred) == 2: self.plot_dims = preferred
        elif da.ndim >= 2: self.plot_dims = list(da.dims[-2:])
        elif da.ndim == 1: self.plot_dims = [da.dims[0]]
        else: self.plot_dims = []
        dims = list(da.dims)
        self.dim_x.blockSignals(True); self.dim_y.blockSignals(True)
        self.dim_x.clear(); self.dim_y.clear(); self.dim_x.addItems(dims); self.dim_y.addItems(dims)
        if self.plot_dims:
            self.dim_x.setCurrentText(self.plot_dims[-1]); self.dim_y.setCurrentText(self.plot_dims[0])
        self.dim_x.blockSignals(False); self.dim_y.blockSignals(False)
        self.frame_dim = self._pick_frame_dim(da)
        self._set_frame_range(da)
        self.rebuild_dim_sliders(); self.redraw()

    def rebuild_dim_sliders(self):
        while self.dimension_layout.count():
            item = self.dimension_layout.takeAt(0)
            if item.widget(): item.widget().deleteLater()
        self.dim_sliders.clear()
        da = self.ds[self.var_name]
        for row, dim in enumerate(da.dims):
            if dim in self.plot_dims or dim == self.frame_dim: continue
            n = da.sizes[dim]
            label = QLabel(f"{dim}: 0 / {n - 1} {self._coord_text(dim, 0)}")
            slider = QSlider(Qt.Horizontal); slider.setRange(0, max(0, n - 1)); slider.valueChanged.connect(self.redraw)
            self.dimension_layout.addWidget(label, row, 0); self.dimension_layout.addWidget(slider, row, 1)
            self.dim_sliders[dim] = (slider, label)

    def plot_dim_changed(self, *_):
        if self.ds is None or not self.var_name: return
        x, y = self.dim_x.currentText(), self.dim_y.currentText()
        if not x or not y: return
        if x == y:
            self.statusBar().showMessage("Choose two different dimensions for a 2D plot", 3000); return
        self.plot_dims = [y, x]
        da = self.ds[self.var_name]
        self.frame_dim = self._pick_frame_dim(da)
        self._set_frame_range(da)
        self.rebuild_dim_sliders(); self.redraw()

    def _coord_text(self, dim, idx):
        """Human-readable coordinate value for index ``idx`` of ``dim`` ('' if none)."""
        try:
            if self.ds is not None and dim in self.ds.coords and self.ds[dim].ndim == 1:
                v = self.ds[dim].values[idx]
                if np.issubdtype(np.asarray(v).dtype, np.datetime64):
                    return f"({np.datetime_as_string(v, unit='m')})"
                if isinstance(v, (float, np.floating)):
                    return f"({v:.6g})"
                return f"({v})"
        except Exception:
            pass
        return ""

    def selected_data(self):
        da = self.ds[self.var_name]
        indexers = {}
        for dim, (slider, label) in self.dim_sliders.items():
            indexers[dim] = slider.value()
            label.setText(f"{dim}: {slider.value()} / {slider.maximum()} {self._coord_text(dim, slider.value())}")
        if self.frame_dim and self.frame_dim not in self.plot_dims:
            indexers[self.frame_dim] = self.frame_slider.value()
        if indexers: da = da.isel(indexers)
        da = da.squeeze(drop=True)
        if len(self.plot_dims) == 2:
            wanted = [d for d in self.plot_dims if d in da.dims]
            if len(wanted) == 2: da = da.transpose(*wanted)
        self._slice_key = (self.var_name, tuple(sorted(indexers.items())), tuple(self.plot_dims))
        return da

    def _slice_values(self, da):
        """Values of the selected slice. For files that stay on disk the last few are cached."""
        key = self._slice_key if self.lazy else None
        if key is not None and key in self._slice_cache:
            self._slice_cache[key] = values = self._slice_cache.pop(key)      # most recent last
            return values
        values = np.asarray(da.values)
        if key is not None:
            self._slice_cache[key] = values
            while len(self._slice_cache) > SLICE_CACHE:
                self._slice_cache.pop(next(iter(self._slice_cache)))
        return values

    # ------------------------------------------------------------ colours --
    @staticmethod
    def _limits_from(vals, robust):
        if vals.size == 0: return None, None
        if robust: vmin, vmax = np.percentile(vals, [2, 98])
        else: vmin, vmax = float(vals.min()), float(vals.max())
        if not np.isfinite(vmin + vmax) or vmin >= vmax: return None, None
        return float(vmin), float(vmax)

    def _global_limits(self, robust):
        key = (self.var_name, robust)
        if key not in self._limit_cache:
            da = self.ds[self.var_name]
            if da.size > 4_000_000:  # sample on a strided grid to keep this fast
                s = int(np.ceil((da.size / 4e6) ** (1 / max(da.ndim, 1))))
                da = da.isel({d: slice(None, None, s) for d in da.dims})
            vals = np.asarray(da.values, dtype=float).ravel()
            self._limit_cache[key] = self._limits_from(vals[np.isfinite(vals)], robust)
        return self._limit_cache[key]

    def _color_limits(self, arr):
        robust = self.robust.isChecked()
        if self.auto_scale.isChecked():
            return self._limits_from(arr.compressed(), robust)
        return self._global_limits(robust)

    # -------------------------------------------------------------- redraw --
    def redraw(self, *_):
        if self.ds is None or not self.var_name or self._closed: return
        try:
            da = self.selected_data()
            prev_view = None           # zoom of the previous map, restored below when the grid is unchanged
            if self._main_ax is not None and self._plot_key is not None:
                try: prev_view = (self._main_ax.get_xlim(), self._main_ax.get_ylim())
                except Exception: prev_view = None
            self.fig.clear(); ax = self.fig.add_subplot(111)
            self._main_ax = ax
            self._grid = None
            arr = np.ma.masked_invalid(np.asarray(self._slice_values(da), dtype=float))
            attrs = self.ds[self.var_name].attrs
            if arr.ndim != 2: self._plot_key = None
            if arr.ndim == 2:
                xname, yname = da.dims[-1], da.dims[-2]
                x = np.asarray(self.ds[xname].values) if xname in self.ds.variables else np.arange(arr.shape[1])
                y = np.asarray(self.ds[yname].values) if yname in self.ds.variables else np.arange(arr.shape[0])
                if x.ndim > 1: x = x[0, :]
                if y.ndim > 1: y = y[:, 0]
                vmin, vmax = self._color_limits(arr)
                kw = dict(cmap=self.cmap.currentText(), vmin=vmin, vmax=vmax)
                if is_regular(x) and is_regular(y):
                    # Fast path: regular grid -> image (much quicker than pcolormesh)
                    a, xs, ys = arr, x.astype(float), y.astype(float)
                    if xs[0] > xs[-1]: a, xs = a[:, ::-1], xs[::-1]
                    if ys[0] > ys[-1]: a, ys = a[::-1, :], ys[::-1]
                    dx, dy = (xs[-1] - xs[0]) / (xs.size - 1), (ys[-1] - ys[0]) / (ys.size - 1)
                    extent = (xs[0] - dx / 2, xs[-1] + dx / 2, ys[0] - dy / 2, ys[-1] + dy / 2)
                    mesh = ax.imshow(a, origin="lower", extent=extent, aspect="auto",
                                     interpolation="nearest", **kw)
                    self._grid = (x, y, arr)
                else:
                    mesh = ax.pcolormesh(x, y, arr, shading="auto", **kw)
                self.fig.colorbar(mesh, ax=ax, label=f"{self.var_name} ({attrs.get('units', '')})")
                xlab = f"{xname} {self.ds[xname].attrs.get('units', '')}" if xname in self.ds.variables else xname
                ylab = f"{yname} {self.ds[yname].attrs.get('units', '')}" if yname in self.ds.variables else yname
                if xname in self.ds.variables and (xname.lower() in ("lon", "longitude")
                        or "longitude" in str(self.ds[xname].attrs.get("standard_name", ""))):
                    xlab, ylab = "Longitude", "Latitude"
                ax.set_xlabel(xlab.strip()); ax.set_ylabel(ylab.strip())
                self._plot_xy = (x, y, xname in self.ds.variables and yname in self.ds.variables)
                self._draw_shapes(ax)
                self._full_view = (ax.get_xlim(), ax.get_ylim())
                for point in self.selected_points.values():
                    ax.plot(point["map_x"], point["map_y"], marker="o", markersize=8,
                            markerfacecolor=point["color"], markeredgecolor="white",
                            markeredgewidth=1.2, linestyle="none", zorder=20)
                key = (xname, yname, arr.shape, str(x[0]), str(x[-1]), str(y[0]), str(y[-1]))
                if self._force_view is not None: view = self._force_view
                elif prev_view is not None and key == self._plot_key and self.keep_zoom.isChecked(): view = prev_view
                else: view = None
                self._force_view = None; self._plot_key = key
                self._sync_nav(ax, view)
            elif arr.ndim == 1:
                dim = da.dims[0]
                x = self.ds[dim].values if dim in self.ds.variables else np.arange(arr.size)
                ax.plot(x, arr, linewidth=1.6); ax.set_xlabel(dim)
                ax.set_ylabel(f"{self.var_name} {attrs.get('units', '')}".strip()); ax.grid(True, alpha=.25)
            elif arr.ndim == 0:
                ax.text(.5, .5, f"{float(arr):.6g}", ha="center", va="center", fontsize=22); ax.set_axis_off()
            else:
                ax.text(.5, .5, f"Selected data has {arr.ndim} dimensions.\nChoose plot dimensions in the left panel.",
                        ha="center", va="center"); ax.set_axis_off()
            title = str(attrs.get("long_name", self.var_name))
            if self.frame_dim:
                idx = self.frame_slider.value()
                title += f" | {self.frame_dim} {idx} {self._coord_text(self.frame_dim, idx)}".rstrip()
            ax.set_title(title); self.canvas.draw_idle()
            finite = arr.compressed() if np.ma.isMaskedArray(arr) else arr[np.isfinite(arr)]
            if finite.size:
                self.statusBar().showMessage(
                    f"Shape: {arr.shape} | min {finite.min():.5g} | max {finite.max():.5g} | mean {finite.mean():.5g}")
        except Exception as e:
            self.statusBar().showMessage(f"Plot error: {e}", 8000)

    # ----------------------------------------------------------- animation --
    def frame_changed(self, value):
        self.current_frame = value
        self.frame_label.setText(f"{value} / {self.frame_slider.maximum()}")
        self.redraw()

    def toggle_play(self):
        self.playing = not self.playing
        if self.playing:
            self.timer.start(max(30, int(1000 / self.fps.value()))); self.play_btn.setText("❚❚ Pause")
        else:
            self.timer.stop(); self.play_btn.setText("▶ Play")

    def update_fps(self, value):
        if self.playing: self.timer.start(max(30, int(1000 / value)))

    def step_frame(self, delta):
        m = self.frame_slider.maximum()
        if m > 0: self.frame_slider.setValue((self.frame_slider.value() + delta) % (m + 1))

    def next_frame(self):
        self.step_frame(+1)

    def _show_frame(self, f):
        """Display frame ``f`` synchronously (also when it is already the current one)."""
        self.frame_slider.blockSignals(True); self.frame_slider.setValue(f); self.frame_slider.blockSignals(False)
        self.frame_changed(f)
        self._flush_labels()

    def export_animation(self, *_args):
        if self.ds is None or not self.var_name:
            QMessageBox.information(self, "Export animation", "Open a file and choose a variable first."); return
        n = self.frame_slider.maximum() + 1
        if not self.frame_dim or n < 2:
            QMessageBox.information(self, "Export animation",
                "The selected variable has no dimension to animate (for example time).\n"
                "Choose a variable with at least two time steps or levels."); return
        ffmpeg = find_ffmpeg()
        formats = [("gif", "Animated GIF (.gif)")] + ([("mp4", "MP4 video (.mp4)")] if ffmpeg else []) \
                  + [("png", "PNG frames (folder)")]
        base = Path(self.file_paths[0]).parent if self.file_paths else Path.home()
        dlg = AnimationDialog(self, n, formats, base / f"{self.var_name}_animation", ffmpeg is None)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._render_animation(dlg.values(), ffmpeg)

    def _render_animation(self, o, ffmpeg):
        from matplotlib import animation
        import matplotlib
        frames, fmt, path, dpi = o["frames"], o["fmt"], Path(o["path"]), o["dpi"]
        if self.playing: self.toggle_play()
        orig_frame, orig_auto = self.frame_slider.value(), self.auto_scale.isChecked()
        progress = QProgressDialog("Rendering frames…", "Cancel", 0, len(frames), self)
        progress.setWindowTitle("Export animation"); progress.setWindowModality(Qt.WindowModality.WindowModal)
        progress.setMinimumDuration(0); progress.setValue(0)
        cancelled = False
        try:
            if o["fixed"]:
                self.auto_scale.blockSignals(True); self.auto_scale.setChecked(False); self.auto_scale.blockSignals(False)
            if fmt == "png":
                path.mkdir(parents=True, exist_ok=True)
                for i, f in enumerate(frames):
                    if progress.wasCanceled(): cancelled = True; break
                    self._show_frame(f)
                    self.fig.savefig(path / f"{self.var_name}_{i:04d}.png", dpi=dpi)
                    progress.setValue(i + 1); QApplication.processEvents()
            else:
                if fmt == "mp4":
                    matplotlib.rcParams["animation.ffmpeg_path"] = ffmpeg
                    writer = animation.FFMpegWriter(fps=o["fps"], codec="libx264", extra_args=[
                        "-pix_fmt", "yuv420p", "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2"])   # H.264 needs even sizes
                else:
                    writer = animation.PillowWriter(fps=o["fps"])
                with writer.saving(self.fig, str(path), dpi):
                    for i, f in enumerate(frames):
                        if progress.wasCanceled(): cancelled = True; break
                        self._show_frame(f)
                        writer.grab_frame()
                        progress.setValue(i + 1); QApplication.processEvents()
                if cancelled:
                    path.unlink(missing_ok=True)
            self.statusBar().showMessage("Animation export cancelled" if cancelled
                                         else f"Saved {len(frames)} frame(s) to {path}", 10000)
        except Exception as e:
            QMessageBox.critical(self, "Animation export failed", f"{e}\n\n{traceback.format_exc()}")
        finally:
            progress.close()
            self.auto_scale.blockSignals(True); self.auto_scale.setChecked(orig_auto); self.auto_scale.blockSignals(False)
            self._show_frame(orig_frame)

    # -------------------------------------------------------------- export --
    def save_png(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save plot", "plot.png", "PNG (*.png);;PDF (*.pdf);;SVG (*.svg)")
        if path:
            self._flush_labels()
            try: self.fig.savefig(path, dpi=300, bbox_inches="tight"); self.statusBar().showMessage(f"Saved {path}")
            except Exception as e: QMessageBox.warning(self, "Export failed", str(e))

    def save_csv(self):
        if self.ds is None or not self.var_name: return
        path, _ = QFileDialog.getSaveFileName(self, "Export selected data", "selected_data.csv", "CSV (*.csv)")
        if path:
            try:
                self.selected_data().to_dataframe(name=self.var_name).reset_index().to_csv(path, index=False)
                self.statusBar().showMessage(f"Saved {path}")
            except Exception as e: QMessageBox.warning(self, "CSV export failed", str(e))

    def save_subset(self):
        if self.ds is None or not self.var_name: return
        path, _ = QFileDialog.getSaveFileName(self, "Export selected variable", "selected_data.nc", "NetCDF (*.nc)")
        if path:
            try:
                self.selected_data().to_dataset(name=self.var_name).to_netcdf(path)
                self.statusBar().showMessage(f"Saved {path}")
            except Exception as e: QMessageBox.warning(self, "NetCDF export failed", str(e))

    # ----------------------------------------------- map view / zoom state --
    def _sync_nav(self, ax, view):
        """Keep the Matplotlib toolbar history valid after the figure was rebuilt.

        Home always returns to the full extent; Back/Forward work from the restored zoom.
        """
        try:
            self.nav.update(); self.nav.push_current()
        except Exception: pass
        if view is not None:
            ax.set_xlim(view[0]); ax.set_ylim(view[1])
            try: self.nav.push_current()
            except Exception: pass

    def reset_view(self, *_args):
        """Back to the full map extent."""
        self._plot_key = None
        self.redraw()

    def zoom_by(self, factor, center=None):
        """factor > 1 zooms out, also beyond the data; center is (x, y) in map coordinates."""
        ax = self._main_ax
        if ax is None or self._plot_key is None: return
        (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        cx, cy = center if center else ((x0 + x1) / 2, (y0 + y1) / 2)
        ax.set_xlim(cx + (x0 - cx) * factor, cx + (x1 - cx) * factor)
        ax.set_ylim(cy + (y0 - cy) * factor, cy + (y1 - cy) * factor)
        try: self.nav.push_current()
        except Exception: pass
        self.canvas.draw_idle()

    def zoom_in(self, *_args):
        self.zoom_by(0.8)

    def zoom_out(self, *_args):
        self.zoom_by(1.25)

    def on_plot_scroll(self, event):
        if event.inaxes is not None and event.inaxes is self._main_ax:
            self.zoom_by(1.25 ** -event.step, (event.xdata, event.ydata))

    def _apply_view(self, view, redraw=False):
        if self._main_ax is None: return
        if redraw:                       # redraw rebuilds the figure; hand it the view to apply
            self._force_view = view; self.redraw(); return
        ax = self._main_ax
        xlo, xhi = sorted(view[0]); ylo, yhi = sorted(view[1])
        ax.set_xlim((xhi, xlo) if ax.get_xlim()[0] > ax.get_xlim()[1] else (xlo, xhi))
        ax.set_ylim((yhi, ylo) if ax.get_ylim()[0] > ax.get_ylim()[1] else (ylo, yhi))
        try: self.nav.push_current()
        except Exception: pass
        self.canvas.draw_idle()

    # -------------------------------------------------- shapefile layers --
    def _build_shape_dock(self):
        self.shape_dock = QDockWidget("Shapefile layers", self)
        self.shape_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        w = QWidget(); lay = QVBoxLayout(w)
        self.shape_list = QListWidget()
        self.shape_list.itemChanged.connect(self._shape_item_changed)
        self.shape_list.currentRowChanged.connect(self._shape_selected)
        lay.addWidget(self.shape_list, 1)
        row = QHBoxLayout()
        for label, fn in (("Add…", self.open_shapefile), ("Remove", self.remove_shapefile),
                          ("Reload", self.reload_shapefile)):
            b = QPushButton(label); b.clicked.connect(fn); row.addWidget(b)
        lay.addLayout(row)
        row = QHBoxLayout()
        b = QPushButton("Zoom to layer"); b.clicked.connect(lambda *_: self.zoom_to_layer()); row.addWidget(b)
        b = QPushButton("Full extent"); b.clicked.connect(self.reset_view); row.addWidget(b)
        lay.addLayout(row)
        self.sf_autozoom = QCheckBox("Zoom to newly added layers"); self.sf_autozoom.setChecked(True)
        lay.addWidget(self.sf_autozoom)
        style = QHBoxLayout()
        self.sf_color_btn = QPushButton("Colour…"); self.sf_color_btn.clicked.connect(self._pick_shape_color)
        style.addWidget(self.sf_color_btn); style.addWidget(QLabel("Width"))
        self.sf_width = QDoubleSpinBox(); self.sf_width.setRange(0.1, 6.0)
        self.sf_width.setSingleStep(0.1); self.sf_width.setValue(0.7)
        self.sf_width.valueChanged.connect(self._shape_width_changed); style.addWidget(self.sf_width)
        lay.addLayout(style)
        lbox = QGroupBox("Labels"); ll = QGridLayout(lbox)
        self.sf_label_field = QComboBox(); self.sf_label_field.currentTextChanged.connect(self._label_field_changed)
        self.sf_label_size = QSpinBox(); self.sf_label_size.setRange(5, 30); self.sf_label_size.setValue(8)
        self.sf_label_size.valueChanged.connect(self._label_size_changed)
        ll.addWidget(QLabel("Label with"), 0, 0); ll.addWidget(self.sf_label_field, 0, 1)
        ll.addWidget(QLabel("Font size"), 1, 0); ll.addWidget(self.sf_label_size, 1, 1)
        hint = QLabel(f"Labels follow the zoom; up to {MAX_LABELS} are drawn at once, so zoom in on dense layers.")
        hint.setWordWrap(True); ll.addWidget(hint, 2, 0, 1, 2)
        lay.addWidget(lbox)
        self._label_timer = QTimer(self); self._label_timer.setSingleShot(True); self._label_timer.setInterval(80)
        self._label_timer.timeout.connect(self._refresh_labels)
        box = QGroupBox("Zoom to a feature"); fl = QGridLayout(box)
        self.sf_field = QComboBox(); self.sf_field.currentTextChanged.connect(self._fill_feature_values)
        self.sf_value = QComboBox(); self.sf_value.setEditable(True)
        fl.addWidget(QLabel("Field"), 0, 0); fl.addWidget(self.sf_field, 0, 1)
        fl.addWidget(QLabel("Value"), 1, 0); fl.addWidget(self.sf_value, 1, 1)
        b = QPushButton("Zoom + highlight"); b.clicked.connect(self.zoom_to_feature); fl.addWidget(b, 2, 0, 1, 2)
        b = QPushButton("Clear highlight"); b.clicked.connect(self.clear_highlight); fl.addWidget(b, 3, 0, 1, 2)
        lay.addWidget(box)
        self.sf_note = QLabel(""); self.sf_note.setWordWrap(True); lay.addWidget(self.sf_note)
        self.shape_dock.setWidget(w)
        self.addDockWidget(Qt.RightDockWidgetArea, self.shape_dock)
        self.shape_dock.hide()

    def toggle_shape_dock(self, *_args):
        self.shape_dock.setVisible(not self.shape_dock.isVisible())

    def _cur_layer(self):
        row = self.shape_list.currentRow()
        return (row, self.shape_layers[row]) if 0 <= row < len(self.shape_layers) else (None, None)

    def _read_layer(self, gpd, path, like=None):
        gdf = gpd.read_file(path)
        gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty].reset_index(drop=True)
        if gdf.empty: raise ValueError("the file contains no geometries")
        n = len(self.shape_layers)
        return {"path": path, "name": Path(path).name, "gdf": gdf, "cache": {}, "visible": True,
                "color": like["color"] if like else LAYER_COLORS[n % len(LAYER_COLORS)],
                "lw": like["lw"] if like else 0.7,
                "label_field": like.get("label_field") if like else None,
                "label_size": like.get("label_size", 8) if like else 8, "label_cache": {}}

    def open_shapefile(self, *_args):
        paths, _ = QFileDialog.getOpenFileNames(self, "Open shapefile(s)", "", SHAPE_FILTER)
        if paths: self.add_shapefiles(paths)

    def add_shapefiles(self, paths):
        try:
            import geopandas as gpd
        except Exception as e:
            QMessageBox.warning(self, "Shapefile unavailable",
                                "Install the GIS packages, then restart the viewer.\n"
                                f"{pip_hint('geopandas shapely pyproj pyogrio')}\n\n{e}")
            return
        added = None
        for p in paths:
            try:
                self.shape_layers.append(self._read_layer(gpd, p)); added = len(self.shape_layers) - 1
            except Exception as e:
                QMessageBox.warning(self, "Cannot read shapefile", f"{p}\n\n{e}")
        if added is None: return
        self._refresh_shape_list(select=added); self.shape_dock.show()
        self.redraw()
        if self.sf_autozoom.isChecked(): self.zoom_to_layer(added)
        else: self.statusBar().showMessage(f"Loaded {len(paths)} layer(s)", 4000)

    def _refresh_shape_list(self, select=None):
        self.shape_list.blockSignals(True); self.shape_list.clear()
        for layer in self.shape_layers:
            item = QListWidgetItem(layer["name"])
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked if layer["visible"] else Qt.CheckState.Unchecked)
            self.shape_list.addItem(item)
        if select is not None and 0 <= select < len(self.shape_layers):
            self.shape_list.setCurrentRow(select)
        self.shape_list.blockSignals(False)
        self._shape_selected(self.shape_list.currentRow())

    def _shape_item_changed(self, item):
        row = self.shape_list.row(item)
        if 0 <= row < len(self.shape_layers):
            self.shape_layers[row]["visible"] = item.checkState() == Qt.CheckState.Checked
            self.redraw()

    def _shape_selected(self, row):
        layer = self.shape_layers[row] if 0 <= row < len(self.shape_layers) else None
        self.sf_field.blockSignals(True); self.sf_field.clear(); self.sf_value.clear()
        if layer is not None:
            gdf = layer["gdf"]
            self.sf_field.addItems([str(c) for c in gdf.columns if c != gdf.geometry.name])
            self.sf_color_btn.setStyleSheet(f"QPushButton {{ border-left: 14px solid {layer['color']}; padding-left: 6px; }}")
            self.sf_width.blockSignals(True); self.sf_width.setValue(layer["lw"]); self.sf_width.blockSignals(False)
        self.sf_label_field.blockSignals(True); self.sf_label_field.clear()
        if layer is not None:
            self.sf_label_field.addItems([NO_LABEL] + [str(c) for c in layer["gdf"].columns if c != layer["gdf"].geometry.name])
            idx = self.sf_label_field.findText(layer.get("label_field") or NO_LABEL)
            self.sf_label_field.setCurrentIndex(max(idx, 0))
            self.sf_label_size.blockSignals(True); self.sf_label_size.setValue(int(layer.get("label_size", 8)))
            self.sf_label_size.blockSignals(False)
        self.sf_label_field.blockSignals(False)
        self.sf_field.blockSignals(False)
        self._fill_feature_values(self.sf_field.currentText())

    def _fill_feature_values(self, field):
        _, layer = self._cur_layer()
        self.sf_value.clear()
        if layer is None or not field or field not in layer["gdf"].columns: return
        vals = sorted({str(v) for v in layer["gdf"][field].dropna().unique()})
        self.sf_value.addItems(vals[:5000])

    def _pick_shape_color(self, *_args):
        _, layer = self._cur_layer()
        if layer is None: return
        c = QColorDialog.getColor(QColor(layer["color"]), self, "Layer colour")
        if c.isValid():
            layer["color"] = c.name()
            self.sf_color_btn.setStyleSheet(f"QPushButton {{ border-left: 14px solid {layer['color']}; padding-left: 6px; }}")
            self.redraw()

    def _shape_width_changed(self, value):
        _, layer = self._cur_layer()
        if layer is not None:
            layer["lw"] = float(value); self.redraw()

    def remove_shapefile(self, *_args):
        row, layer = self._cur_layer()
        if layer is None: return
        self.shape_layers.pop(row)
        if self._highlight is not None:
            if self._highlight[0] == row: self._highlight = None
            elif self._highlight[0] > row: self._highlight = (self._highlight[0] - 1,) + self._highlight[1:]
        self._refresh_shape_list(select=min(row, len(self.shape_layers) - 1))
        self.redraw()

    def reload_shapefile(self, *_args):
        """Re-read the selected layer from disk (e.g. after editing it in QGIS)."""
        row, layer = self._cur_layer()
        if layer is None: return
        try:
            import geopandas as gpd
            self.shape_layers[row] = self._read_layer(gpd, layer["path"], like=layer)
            self.shape_layers[row]["visible"] = layer["visible"]
            self._refresh_shape_list(select=row); self.redraw()
            self.statusBar().showMessage(f"Reloaded {layer['name']}", 4000)
        except Exception as e:
            QMessageBox.warning(self, "Cannot reload shapefile", str(e))

    def _projected(self, layer, crs):
        """Layer GeoDataFrame in the map's CRS (lon/lat) when the axes are geographic."""
        gdf = layer["gdf"]
        if crs is None or gdf.crs is None: return gdf
        if crs not in layer["cache"]:
            try: layer["cache"][crs] = gdf.to_crs(crs)
            except Exception as e:
                layer["cache"][crs] = gdf
                self.statusBar().showMessage(f"Could not reproject {layer['name']}: {e}", 8000)
        return layer["cache"][crs]

    def _plot_layer(self, ax, gdf, color, lw, zorder, geographic, xmin, xmax):
        if gdf.empty: return
        b = gdf.total_bounds
        offsets = lon_offsets(xmin, xmax, float(b[0]), float(b[2])) if geographic else [0.0]
        for off in offsets:
            geoms = gdf.geometry if off == 0 else gdf.geometry.translate(xoff=off)
            try:
                poly = geoms.geom_type.isin(("Polygon", "MultiPolygon"))
                if poly.any(): geoms[poly].boundary.plot(ax=ax, color=color, linewidth=lw, zorder=zorder)
                if (~poly).any():
                    geoms[~poly].plot(ax=ax, color=color, linewidth=lw, markersize=max(lw * 6, 2), zorder=zorder)
            except Exception: pass

    def _draw_shapes(self, ax):
        self._label_artists = []        # the figure was rebuilt, old label artists are gone
        if not self.shape_layers or self._plot_xy is None:
            self.sf_note.setText(""); return
        x, y, coords = self._plot_xy
        geo = looks_geographic(x, y, coords); crs = "EPSG:4326" if geo else None
        xl, yl = ax.get_xlim(), ax.get_ylim()
        xmin, xmax = min(xl), max(xl)
        for i, layer in enumerate(self.shape_layers):
            if not layer["visible"]: continue
            gdf = self._projected(layer, crs)
            self._plot_layer(ax, gdf, layer["color"], layer["lw"], 10, geo, xmin, xmax)
            if self._highlight is not None and self._highlight[0] == i:
                _, field, value = self._highlight
                if field in layer["gdf"].columns:
                    mask = (layer["gdf"][field].astype(str) == value).to_numpy()
                    self._plot_layer(ax, gdf[mask], "#e41a1c", layer["lw"] + 1.4, 12, geo, xmin, xmax)
        ax.set_aspect("auto"); ax.set_xlim(xl); ax.set_ylim(yl)
        self.sf_note.setText("Map axes are lon/lat: layers are reprojected to EPSG:4326 and wrapped at ±360°." if geo
                             else "Map axes are not lon/lat: layers are drawn in their own coordinates (no reprojection).")
        # Labels depend on the visible region: refresh them (debounced) whenever the view changes.
        for ev in ("xlim_changed", "ylim_changed"):
            ax.callbacks.connect(ev, lambda _a: self._label_timer.start())
        self._label_timer.start()

    def _label_field_changed(self, text):
        _, layer = self._cur_layer()
        if layer is None: return
        layer["label_field"] = None if text in ("", NO_LABEL) else text
        self._label_timer.start()

    def _label_size_changed(self, value):
        _, layer = self._cur_layer()
        if layer is None: return
        layer["label_size"] = int(value); self._label_timer.start()

    def _label_points(self, layer, crs, geo, field, fx0, fx1):
        """(x, y, text) arrays with one label anchor per feature (cached per layer/field/CRS)."""
        key = (crs, field, round(float(fx0), 6), round(float(fx1), 6))
        hit = layer["label_cache"].get(key)
        if hit is not None: return hit
        empty = (np.empty(0), np.empty(0), np.empty(0, dtype=object))
        gdf = self._projected(layer, crs)
        if field not in gdf.columns:
            return empty
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            pts = gdf.geometry.representative_point()      # always inside the polygon, unlike the centroid
        px, py = pts.x.to_numpy(dtype=float), pts.y.to_numpy(dtype=float)
        vals = gdf[field]
        ok = np.isfinite(px) & np.isfinite(py) & vals.notna().to_numpy()
        txt = np.array([t if len(t) <= 28 else t[:27] + "…" for t in vals.astype(str)], dtype=object)
        px, py, txt = px[ok], py[ok], txt[ok]
        b = gdf.total_bounds
        offs = lon_offsets(fx0, fx1, float(b[0]), float(b[2])) if geo else [0.0]
        if offs:
            out = (np.concatenate([px + o for o in offs]), np.tile(py, len(offs)), np.tile(txt, len(offs)))
        else:
            out = empty
        layer["label_cache"][key] = out
        return out

    def _refresh_labels(self):
        """Redraw the labels of every visible, labelled layer for the current map view."""
        for t in self._label_artists:
            try: t.remove()
            except Exception: pass
        self._label_artists = []
        ax = self._main_ax
        if (self._closed or ax is None or self._plot_key is None or self._plot_xy is None
                or self._full_view is None): return
        wanted = [l for l in self.shape_layers if l["visible"] and l.get("label_field")]
        if not wanted:
            self.canvas.draw_idle(); return
        x, y, coords = self._plot_xy
        geo = looks_geographic(x, y, coords); crs = "EPSG:4326" if geo else None
        fx0, fx1 = sorted(self._full_view[0])
        x0, x1 = sorted(ax.get_xlim()); y0, y1 = sorted(ax.get_ylim())
        crowded = []
        try:
            for layer in wanted:
                xs, ys, ts = self._label_points(layer, crs, geo, layer["label_field"], fx0, fx1)
                m = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)
                n = int(m.sum())
                if n > MAX_LABELS:
                    crowded.append(f"{layer['name']} ({n} features in view)"); continue
                color = layer["color"] if layer["color"].lower() != "#ffffff" else "black"
                for xv, yv, tv in zip(xs[m], ys[m], ts[m]):
                    self._label_artists.append(ax.text(
                        xv, yv, tv, fontsize=layer["label_size"], color=color, ha="center", va="center",
                        clip_on=True, zorder=15,
                        path_effects=[patheffects.withStroke(linewidth=2.5, foreground="white")]))
        except Exception as e:
            self.statusBar().showMessage(f"Labelling error: {e}", 8000)
        if crowded:
            self.statusBar().showMessage(f"Zoom in to show labels (limit {MAX_LABELS}): " + "; ".join(crowded), 8000)
        self.canvas.draw_idle()

    def _flush_labels(self):
        """Make sure labels are on the figure now (before saving or grabbing a frame)."""
        if self._label_timer.isActive():
            self._label_timer.stop(); self._refresh_labels()

    def _layer_view(self, layer, mask=None):
        """View ((x0, x1), (y0, y1)) that frames a layer (or a subset of its features)."""
        if (self._main_ax is None or self._plot_key is None or self._plot_xy is None
                or self._full_view is None):
            self.statusBar().showMessage("Plot a 2-D map first, then zoom to a shapefile", 5000); return None
        x, y, coords = self._plot_xy
        geo = looks_geographic(x, y, coords)
        gdf = self._projected(layer, "EPSG:4326" if geo else None)
        sel = gdf if mask is None else gdf[mask]
        if sel.empty:
            self.statusBar().showMessage("No matching features", 5000); return None
        bx0, by0, bx1, by1 = (float(v) for v in sel.total_bounds)
        fx, fy = self._full_view
        off = 0.0
        if geo:
            xmin, xmax = min(fx), max(fx)
            offs = lon_offsets(xmin, xmax, bx0, bx1)
            if not offs:
                self.statusBar().showMessage("The shapefile does not overlap the plotted map", 6000); return None
            off = max(offs, key=lambda o: min(bx1 + o, xmax) - max(bx0 + o, xmin))
        try:
            dx = float(np.median(np.abs(np.diff(np.asarray(x, dtype=float))))) if len(x) > 1 else 0.0
            dy = float(np.median(np.abs(np.diff(np.asarray(y, dtype=float))))) if len(y) > 1 else 0.0
        except Exception:
            dx = dy = 0.0
        view = fit_view((bx0 + off, by0, bx1 + off, by1), self._full_view, (2 * dx, 2 * dy))
        if view is None:
            self.statusBar().showMessage("The shapefile does not overlap the plotted map", 6000)
        return view

    def zoom_to_layer(self, row=None, mask=None, redraw=False):
        if row is None: row, layer = self._cur_layer()
        else: layer = self.shape_layers[row] if 0 <= row < len(self.shape_layers) else None
        if layer is None:
            self.statusBar().showMessage("Select a shapefile layer first", 4000); return
        view = self._layer_view(layer, mask)
        if view is not None:
            self._apply_view(view, redraw=redraw)
            self.statusBar().showMessage(f"Zoomed to {layer['name']}", 4000)

    def zoom_to_feature(self, *_args):
        row, layer = self._cur_layer()
        field, value = self.sf_field.currentText(), self.sf_value.currentText()
        if layer is None or not field or not value:
            self.statusBar().showMessage("Choose a layer, a field and a value", 4000); return
        mask = (layer["gdf"][field].astype(str) == value).to_numpy()
        if not mask.any():
            self.statusBar().showMessage(f"No feature with {field} = {value}", 5000); return
        view = self._layer_view(layer, mask)
        self._highlight = (row, field, value)
        if view is not None: self._apply_view(view, redraw=True)
        else: self.redraw()

    def clear_highlight(self, *_args):
        self._highlight = None; self.redraw()

    # --------------------------------------------------- mouse interaction --
    def _nav_active(self):
        m = getattr(self.nav, "mode", "")
        return bool(getattr(m, "value", m))  # zoom / pan active -> don't treat clicks as picks

    def on_plot_hover(self, event):
        if self._grid is None or event.inaxes is None or event.xdata is None or event.ydata is None:
            self.cursor_label.setText(""); return
        x, y, arr = self._grid
        try:
            ix = int(np.argmin(np.abs(x.astype(float) - event.xdata)))
            iy = int(np.argmin(np.abs(y.astype(float) - event.ydata)))
            v = arr[iy, ix]
            vs = "masked" if v is np.ma.masked else f"{float(v):.5g}"
            self.cursor_label.setText(f"x={x[ix]:.5g}  y={y[iy]:.5g}  value={vs}")
        except Exception:
            self.cursor_label.setText("")

    def on_plot_click(self, event):
        """Left-click adds a grid point to the time-series comparison; right-click removes one."""
        if event.button == 3 and event.inaxes is not None and event.inaxes is self._main_ax and not self._nav_active():
            self._remove_point_at(event); return
        if (event.button != 1 or self._nav_active() or event.inaxes is None
                or event.xdata is None or event.ydata is None or self.ds is None or not self.var_name):
            return
        try:
            da = self.selected_data()
            if da.ndim != 2: return
            ydim, xdim = da.dims[-2], da.dims[-1]
            xcoord = self.ds[xdim] if xdim in self.ds.variables else None
            ycoord = self.ds[ydim] if ydim in self.ds.variables else None
            xv = np.asarray(xcoord.values) if xcoord is not None else np.arange(da.sizes[xdim])
            yv = np.asarray(ycoord.values) if ycoord is not None else np.arange(da.sizes[ydim])
            if xv.ndim == 1 and yv.ndim == 1:
                ix = int(np.nanargmin(np.abs(xv.astype(float) - float(event.xdata))))
                iy = int(np.nanargmin(np.abs(yv.astype(float) - float(event.ydata))))
                map_x, map_y = float(xv[ix]), float(yv[iy])
            else:
                if xv.ndim == 1: xv = np.broadcast_to(xv[None, :], (da.sizes[ydim], da.sizes[xdim]))
                if yv.ndim == 1: yv = np.broadcast_to(yv[:, None], (da.sizes[ydim], da.sizes[xdim]))
                distance = (xv.astype(float) - float(event.xdata)) ** 2 + (yv.astype(float) - float(event.ydata)) ** 2
                iy, ix = np.unravel_index(np.nanargmin(distance), distance.shape)
                map_x, map_y = float(xv[iy, ix]), float(yv[iy, ix])
            key = (int(iy), int(ix))
            if key not in self.selected_points:
                colors = ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple",
                          "tab:brown", "tab:pink", "tab:gray", "tab:olive", "tab:cyan"]
                self.selected_points[key] = {
                    "ix": int(ix), "iy": int(iy), "xdim": xdim, "ydim": ydim,
                    "xval": xv[ix] if xv.ndim == 1 else xv[iy, ix],
                    "yval": yv[iy] if yv.ndim == 1 else yv[iy, ix],
                    "map_x": map_x, "map_y": map_y,
                    "color": next((c for c in colors if c not in {q["color"] for q in self.selected_points.values()}),
                                  colors[len(self.selected_points) % len(colors)]),
                }
            point = self.selected_points[key]
            self.redraw()
            self.update_multi_timeseries()
            self.statusBar().showMessage(
                f"Selected {len(self.selected_points)} point(s): {xdim}={point['xval']} | {ydim}={point['yval']}", 10000)
        except Exception as e:
            self.statusBar().showMessage(f"Point selection error: {e}", 8000)

    # ---------------------------------------------------------- time series --
    def _dispose_ts_dialog(self):
        dialog = self.ts_dialog
        self.ts_dialog = self.ts_fig = self.ts_canvas = self.ts_ax = None
        if dialog is not None:
            try:
                dialog.close(); dialog.deleteLater()
            except RuntimeError:
                pass

    def clear_selected_points(self, *_args, redraw=True, status=True):
        """Clear all selected points and close the comparison window.

        Keyword-only options: a Qt button passes its 'checked' flag positionally, which used to
        land in ``redraw`` as False, so the markers stayed on the map after clicking.
        """
        self.selected_points.clear()
        self._dispose_ts_dialog()
        if redraw and self.ds is not None and not self._closed:
            self.redraw()
        if status and not self._closed:
            self.statusBar().showMessage("Cleared all selected points", 3000)

    def _remove_point_at(self, event):
        """Remove the selected point whose marker is under a right-click."""
        if not self.selected_points or self._main_ax is None:
            self.statusBar().showMessage("There are no selected points to remove", 3000); return
        ax, best, best_d = self._main_ax, None, 16.0      # pick radius in screen pixels
        for key, pt in self.selected_points.items():
            try: px, py = ax.transData.transform((pt["map_x"], pt["map_y"]))
            except Exception: continue
            d = float(np.hypot(px - event.x, py - event.y))
            if d <= best_d: best, best_d = key, d
        if best is None:
            self.statusBar().showMessage("Right-click directly on a point marker to remove it", 4000); return
        self.selected_points.pop(best)
        self.redraw()
        if self.selected_points: self.update_multi_timeseries()
        else: self._dispose_ts_dialog()
        self.statusBar().showMessage(f"Removed a point; {len(self.selected_points)} left", 4000)

    def _extract_point_series(self, point):
        source = self.ds[self.var_name]

        def is_time_dimension(dim):
            if dim.lower() in TIME_NAMES: return True
            coord = source.coords[dim] if dim in source.coords else None
            return bool(coord is not None and (
                str(coord.attrs.get("standard_name", "")).lower() == "time"
                or " since " in str(coord.attrs.get("units", "")).lower()))

        time_dim = next((d for d in source.dims if is_time_dimension(d)), None) or self.frame_dim
        xdim, ydim = point["xdim"], point["ydim"]
        if time_dim is None or time_dim not in source.dims or time_dim in (xdim, ydim):
            raise ValueError("This variable has no usable time dimension.")
        indexers = {xdim: point["ix"], ydim: point["iy"]}
        for dim, (slider, _l) in self.dim_sliders.items():
            if dim not in (xdim, ydim, time_dim): indexers[dim] = int(slider.value())
        if self.frame_dim and self.frame_dim not in (xdim, ydim, time_dim):
            indexers[self.frame_dim] = int(self.frame_slider.value())
        series = source.isel(indexers)
        series = series.squeeze([d for d in series.dims if d != time_dim and series.sizes[d] == 1], drop=True)
        if time_dim not in series.dims:
            raise ValueError("The selected dimensions removed the time axis.")
        series = series.transpose(time_dim)
        vals = np.asarray(series.values, dtype=float)
        if vals.ndim != 1:
            raise ValueError(f"Expected a 1-D series, got shape {vals.shape}.")
        times = np.asarray(series[time_dim].values) if time_dim in series.coords else np.arange(vals.size)
        return time_dim, times, vals

    def _ts_finished(self, dialog):
        if self.ts_dialog is dialog:  # user closed the window; keep the selected points
            self.ts_dialog = self.ts_fig = self.ts_canvas = self.ts_ax = None
        try: dialog.deleteLater()
        except RuntimeError: pass

    def update_multi_timeseries(self):
        """Create or refresh the shared comparison chart for all clicked points."""
        if not self.selected_points: return
        if self.ts_dialog is None:
            dlg = QDialog(self)
            dlg.setWindowTitle(f"{self.var_name} — multi-point time series")
            dlg.resize(1050, 650)
            layout = QVBoxLayout(dlg)
            self.ts_fig = Figure(figsize=(11, 6), constrained_layout=True)
            self.ts_canvas = FigureCanvas(self.ts_fig)
            bar = QHBoxLayout()
            bar.addWidget(NavigationToolbar2QT(self.ts_canvas, dlg), 1)
            export_btn = QPushButton("Export points CSV")
            export_btn.setToolTip("Save the time series of all selected points to a CSV file")
            export_btn.clicked.connect(self.export_points_csv)
            bar.addWidget(export_btn)
            layout.addLayout(bar)
            layout.addWidget(self.ts_canvas, 1)
            dlg.finished.connect(lambda *_, d=dlg: self._ts_finished(d))
            self.ts_dialog = dlg
        if not self.ts_dialog.isVisible(): self.ts_dialog.show()
        self.ts_fig.clear()
        self.ts_ax = self.ts_fig.add_subplot(111)
        units = self.ds[self.var_name].attrs.get("units", "")
        title = self.ds[self.var_name].attrs.get("long_name", self.var_name)
        xlabel = "Time"
        for point in self.selected_points.values():
            try:
                time_dim, times, vals = self._extract_point_series(point)
                xlabel = time_dim
                label = f"{point['ydim']}={point['yval']}, {point['xdim']}={point['xval']}"
                self.ts_ax.plot(times, np.ma.masked_invalid(vals), color=point["color"], linewidth=1.6, label=label,
                                marker="o" if len(vals) <= 60 else None)
            except Exception as e:
                self.statusBar().showMessage(f"Time series error: {e}", 6000)
                self.ts_ax.text(.5, .5, f"{e}\nFor GeoTIFF, put the date in the file name "
                                "(rain_2026.09.03.tif) and open several files together.",
                                ha="center", va="center", transform=self.ts_ax.transAxes, wrap=True)
        self.ts_ax.set_title(f"{title} — selected grid points")
        self.ts_ax.set_xlabel(xlabel)
        self.ts_ax.set_ylabel(f"{self.var_name} ({units})" if units else self.var_name)
        self.ts_ax.grid(True, alpha=0.3)
        if self.ts_ax.get_legend_handles_labels()[0]: self.ts_ax.legend(loc="best", fontsize="small")
        self.ts_fig.autofmt_xdate()
        self.ts_canvas.draw_idle()
        self.ts_dialog.raise_(); self.ts_dialog.activateWindow()

    def export_points_csv(self):
        """Write the time series of every selected point to one CSV (time + one column per point)."""
        if not self.selected_points or self.ds is None or not self.var_name:
            QMessageBox.information(self, "Export points", "Click one or more points on the map first.")
            return
        default = f"{self.var_name}_points.csv"
        path, _ = QFileDialog.getSaveFileName(self.ts_dialog or self, "Export selected points",
                                              default, "CSV (*.csv)")
        if not path: return
        try:
            import csv
            columns, times, time_name = [], None, "time"
            for point in self.selected_points.values():
                time_name, t, vals = self._extract_point_series(point)
                if times is None: times = t
                n = min(len(times), len(vals))
                header = (f"{self.var_name}[{point['ydim']}={point['yval']},"
                          f"{point['xdim']}={point['xval']}]")
                columns.append((header, vals[:n]))
            n = min(len(c[1]) for c in columns)

            def fmt_time(v):
                if np.issubdtype(np.asarray(v).dtype, np.datetime64):
                    return str(np.datetime_as_string(v, unit="s"))
                return str(v)

            with open(path, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow([time_name] + [c[0] for c in columns])
                for i in range(n):
                    w.writerow([fmt_time(times[i])] +
                               ["" if not np.isfinite(c[1][i]) else repr(float(c[1][i])) for c in columns])
            self.statusBar().showMessage(f"Saved {len(columns)} point(s), {n} rows to {path}", 8000)
        except Exception as e:
            QMessageBox.warning(self, "Points CSV export failed", str(e))

    # ----------------------------------------------------------------- info --
    def populate_info(self):
        if self.ds is None: return
        mode = "on-demand (file kept open)" if self.lazy else "loaded in memory (file closed)"
        lines = [f"Files: {', '.join(self.file_paths)}", f"Data access: {mode}", "", "Global attributes:"]
        lines.extend(f"  {k}: {v}" for k, v in self.ds.attrs.items())
        lines += ["", "Dimensions:"]
        lines.extend(f"  {k}: {v}" for k, v in self.ds.sizes.items())
        lines += ["", "Variables:"]
        for name, da in self.ds.variables.items():
            lines.append(f"  {name} {da.dims} shape={da.shape} dtype={da.dtype}")
            for k, v in da.attrs.items(): lines.append(f"      {k}: {v}")
        self.info.setPlainText("\n".join(lines))

    # ------------------------------------------------------------- shutdown --
    def shutdown(self):
        """Idempotent, ordered teardown: GUI callbacks first, native handles last."""
        if self._closed: return
        self._closed = True
        self.timer.stop(); self.playing = False
        try: self._label_timer.stop()
        except Exception: pass
        for cid in (self._map_click_cid, self._map_move_cid):
            try: self.canvas.mpl_disconnect(cid)
            except Exception: pass
        self._dispose_ts_dialog()
        self.selected_points.clear()
        self._release_dataset()
        self.shape_layers.clear(); self._highlight = None

    def closeEvent(self, event):
        try: self.shutdown()
        finally: event.accept()


# --------------------------------------------------------------------------- #
def main(argv=None):
    parser = argparse.ArgumentParser(description="NetCDF / GRIB / Zarr quick-look viewer")
    parser.add_argument("files", nargs="*", help="data files to open")
    parser.add_argument("--lazy", action="store_true", help="never preload data into memory")
    parser.add_argument("--max-mb", type=float, default=DEFAULT_MAX_MB,
                        help=f"preload files up to this decoded size in MB (default {DEFAULT_MAX_MB}); "
                             "larger files are read slice by slice")
    parser.add_argument("--no-fast-exit", action="store_true", help="do not hard-exit after cleanup")
    args, qt_args = parser.parse_known_args(sys.argv[1:] if argv is None else argv)

    app = QApplication([sys.argv[0], *qt_args])
    app.setApplicationName(APP_NAME)
    app.setQuitOnLastWindowClosed(True)

    # Let Ctrl+C quit cleanly: Python only runs signal handlers while it has control,
    # so a periodic no-op timer wakes the interpreter inside the Qt event loop.
    signal.signal(signal.SIGINT, lambda *_: app.quit())
    wake = QTimer(); wake.timeout.connect(lambda: None); wake.start(250)

    max_bytes = None if args.lazy else int(args.max_mb * 1024 ** 2)
    win = NetCDFViewer(args.files, max_bytes=max_bytes)
    win.show()
    code = app.exec()

    # Deterministic teardown before the interpreter starts finalising libraries.
    wake.stop()
    win.shutdown()
    win.deleteLater()
    app.processEvents()
    del win
    gc.collect()
    if not args.no_fast_exit:
        # Everything is released; skip interpreter finalisation, where the
        # netCDF4/HDF5/Qt destructor-order crash used to happen.
        for stream in (sys.stdout, sys.stderr):  # None under pythonw / GUI launchers
            if stream is not None:
                try: stream.flush()
                except Exception: pass
        os._exit(code)
    return code


if __name__ == "__main__":
    sys.exit(main())
