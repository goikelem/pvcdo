# pvcdo — Extended User Guide

**Pvcdo**: an interactive NetCDF / GRIB / Zarr viewer and a self-contained command line for CDO/NCO-style data processing.

Version 1.1 · Author of the software: Goitom Kelem · This guide explains every feature of the project as shipped in `pvcdo.zip`.

---

## About this guide

This guide is written for two kinds of readers at once:

- **If you are new** to NetCDF tools, read it front to back. Part 0 gets you installed and productive, Part A walks through the viewer screen by screen, and Part B teaches the command line step by step. Nothing is assumed beyond basic use of a terminal.
- **If you already know CDO or NCO**, skim Part 0, then go straight to the worked examples in Parts A and B and keep Part C (the complete operator and tool reference) on hand as a desk reference. Chapter 23 lists exactly where pvcdo behaves differently from the real CDO and NCO, so you will never be surprised.

Conventions used throughout:

| Convention | Meaning |
|---|---|
| `pvcdo timmean in.nc mean.nc` | Commands to type in a terminal (Linux/macOS shell or Windows PowerShell / cmd) |
| *output.nc* | Placeholder you replace with your own file name |
| **Tip:** | A hint that saves time or avoids trouble |
| **Warning:** | behaviour that can surprise you — read before you run |

Everything documented here was checked against the source code (`pvcdo.py`, `pvcdo_cli.py`, `pvcdo_io.py`, `pvcdo_ops.py`, `pvcdo_cdo.py`, `pvcdo_nco.py`, and the newer `pvcdo_info.py`, `pvcdo_dump.py`, `pvcdo_table.py`) and the test suites in `tests/test_cli.py` and `tests/test_cdo_compat.py`.

The viewer changes in 1.1 (fast opening) could not be run in the environment where this guide was written; they are described from the code. Everything else in the "What is new" box below was run.

---

## What is new in 1.1

| Change | Where |
|---|---|
| The viewer opens at once: window first, then the file; large files are read one slice at a time | Chapter 10 |
| `pvcdo -h file.nc` and `pvcdo ncdump` print an `ncdump`-style header, with optional data | Chapter 12 |
| `sinfo`, `sinfon`, `info`, `infon` print in **CDO's layout** (`info` now means statistics; structure is `sinfo`) | Chapter 12 |
| `outputtab` prints a text table; `remapnn,lon=..._lat=...` extracts one point | Chapters 12 and 17 |
| A printing operator may stand anywhere in a chain (`cdo -selname,v -outputtab,date,value -remapnn,... in.nc`) | Chapter 11 |
| Command-line reads are on demand; point extraction reads only the cells it needs | Chapters 17 and 23 |
| HDF5 / NetCDF-4: every installed reader is tried, plain HDF5 included | Chapter 20 |
| Time units with a zone suffix (`... 00:00:00.0 0:00`, `+03:00`, `UTC`) are accepted | Chapter 24 |

---

## Table of contents

- **Part 0 — Getting started**
  - 1. Welcome to pvcdo
  - 2. Installing pvcdo
  - 3. Your first session in ten minutes
- **Part A — The viewer**
  - 4. Starting the viewer and the window layout
  - 5. Exploring variables and dimensions
  - 6. Animation: play, pause and export
  - 7. Exporting plots and data
  - 8. Selecting points and comparing time series
  - 9. Shapefile overlays and map navigation
  - 10. Memory handling, large files and viewer options
- **Part B — Command-line data processing**
  - 11. How a command is built and how pvcdo reads it
  - 12. Inspecting files
  - 13. Selecting data
  - 14. Statistics over time, space and files
  - 15. Combining files
  - 16. Arithmetic and expressions
  - 17. Regridding to a new grid
  - 18. Metadata: attributes, names and record dimensions
  - 19. Output files, formats and safety
  - 20. GRIB, Zarr and GeoTIFF files
- **Part C — Reference**
  - 21. Operator reference
  - 22. NCO-style tool reference
  - 23. How pvcdo differs from real CDO / NCO
  - 24. Troubleshooting and FAQ
  - Appendix A — Cheat sheet
  - Appendix B — Keyboard shortcuts and toolbar

---

# Part 0 — Getting started

## 1. Welcome to pvcdo

### 1.1 What is pvcdo?

pvcdo is two tools in one small package for people who work with weather and climate data:

1. **A viewer** ("PyNcview Pro"). Open a file, click through its variables, flip through time steps like a film, draw 1-D lines, overlay shapefile boundaries, and export maps, animations, CSV tables or NetCDF subsets — all with a few clicks.
2. **A command line** that speaks the CDO and NCO languages. Commands like `pvcdo timmean in.nc mean.nc` or `pvcdo ncra -O -y avg in1.nc in2.nc out.nc` work the way you expect — **without CDO or NCO being installed**. pvcdo does its own processing with numpy/xarray; the external programs are never needed and never called.

Both halves accept the same file types: classic and HDF5 **NetCDF** (`.nc`, `.nc4`, `.cdf`), **Zarr** stores (a directory), **GRIB 1/2** (`.grb`, `.grib`, `.grb2`, `.grib2`, including operational names such as `gfs.t00z.pgrb2.0p25.f246` that carry no suffix at all), and **GeoTIFF** (`.tif`, `.tiff`, e.g. CHIRPS rainfall) in the viewer and via the `formats` extra.

### 1.2 Why use it?

- **One dependency-free workflow.** Installing CDO and NCO with all their libraries on a cluster, a Windows laptop or a CI container is famously painful. pvcdo needs only Python 3.10+ with numpy, xarray, scipy and netCDF4 — four pip packages — and even that list shrinks for basic tasks.
- **Familiar commands.** Operator names, option letters and file layouts follow CDO and NCO, so your scripts and muscle memory transfer.
- **Safe to script.** Unsupported options are rejected with clear messages instead of being silently ignored, output files are written atomically (never half-written), and every command records itself in the output file's `history` attribute.
- **Quick looks are one command away.** `pvcdo in.nc` opens the file in the viewer; the same binary that crunches numbers also draws maps.

### 1.3 What is inside the box?

The project ships these files:

| File | Role |
|---|---|
| `pvcdo.py` | The viewer application (PySide6 + matplotlib) |
| `pvcdo_cli.py` | The command router: decides whether your command line means the viewer, a CDO operator chain or an NCO tool |
| `pvcdo_cdo.py` | The CDO-style operators |
| `pvcdo_nco.py` | The NCO-style tools |
| `pvcdo_io.py` | Reading/writing NetCDF (and friends), CF time handling |
| `pvcdo_ops.py` | Array algorithms shared by the operators |
| `install.sh` / `install.bat` / `install.ps1` | Installers for Linux and Windows |
| `environment.yml`, `pyproject.toml` | conda / pip packaging |
| `CLI.md`, `INSTALL.md` | The original short docs |
| `tests/test_cli.py` | End-to-end tests (`python -m pytest`) |

### 1.4 Requirements

- Python **3.10 or newer** (3.10–3.13 are declared supported).
- An internet connection during installation (to download packages).
- For the viewer: a desktop session. Linux needs a glibc-based distribution; on Alpine/musl systems or headless servers install the command line only (`--cli-only`) — it works perfectly there.
- Disk space is modest; files themselves are loaded into RAM when processed (see Chapter 10 and 23 for what that means for big files).

---

## 2. Installing pvcdo

**What you will learn:** the four installation routes (script, Windows script, conda, pip), which optional extras matter, and how to verify and remove an installation.

### 2.1 Linux — `install.sh`

Unzip the project, open a terminal in that folder, then:

```bash
sh install.sh              # viewer + command line
sh install.sh --cli-only   # command line only: servers, clusters, Alpine
sh install.sh --uninstall  # remove everything again
```

- **No root is needed.** Everything goes into a fresh virtual environment at `~/.local/share/pvcdo`, and the commands are linked into `~/.local/bin`.
- The script picks a suitable `python3` automatically; you can force one with `PVCDO_PYTHON=/path/to/python sh install.sh`. `PVCDO_HOME` and `PVCDO_BIN` override the two directories.
- If the Qt viewer cannot be installed on your system, the script says so and falls back to a command-line-only installation — nothing else breaks.
- If your `PATH` does not yet contain `~/.local/bin`, the script prints the exact `export PATH=...` line to add to your shell profile.

**Viewer system libraries.** If Qt later fails to load or complains about a missing "xcb" plugin, install these packages once with your distribution's package manager:

| Distribution | Command |
|---|---|
| Debian, Ubuntu, Mint | `sudo apt install libgl1 libegl1 libxkbcommon-x11-0 libxcb-cursor0` |
| Fedora, RHEL, Rocky, Alma | `sudo dnf install mesa-libGL mesa-libEGL libxkbcommon-x11 xcb-util-cursor` |
| Arch, Manjaro | `sudo pacman -S libglvnd libxkbcommon-x11 xcb-util-cursor` |
| openSUSE | `sudo zypper install Mesa-libGL1 Mesa-libEGL1 libxkbcommon-x11-0 libxcb-cursor0` |

### 2.2 Windows — `install.bat`

1. Install Python 3.10 or newer from python.org (tick "Add to PATH" during setup).
2. Open a terminal in the project folder and run:
   ```powershell
   .\install.bat            # viewer + command line
   .\install.bat -CliOnly   # command line only
   .\install.bat -Uninstall
   ```
3. **Open a new terminal** and check: `pvcdo --help`. The viewer command is `pvcdo-gui`.

No administrator rights are needed; files go to `%LOCALAPPDATA%\pvcdo`.

> **Warning:** In PowerShell, always quote arguments that contain commas:
> ```powershell
> pvcdo -O fldmean "-subc,273.15" "-selname,t2m" in.nc series.nc
> pvcdo -v "T2,RAINNC" -d "Time,0,23" wrfout.nc subset.nc
> ```
> PowerShell otherwise splits them into separate arguments. (In cmd.exe the quotes are not needed.)

Windows wildcard patterns such as `day*.nc` are expanded by pvcdo itself, so `pvcdo timmean day*.nc mean.nc` works even though cmd.exe never expands wildcards.

### 2.3 conda — any Linux or Windows

For systems whose own Python or system libraries are too old (or when you want GRIB/ecCodes binaries from conda-forge):

```bash
conda env create -f environment.yml
conda activate pvcdo
```

This installs everything — viewer, formats, GRIB, GIS — and puts pvcdo on the path inside the environment. The install is *editable*, so keep the project folder in place.

### 2.4 pip — pick your extras

```bash
pip install .                     # command line, NetCDF only (smallest)
pip install ".[gui,formats]"      # + viewer, Zarr, GeoTIFF  (what install.sh uses)
pip install ".[all]"              # + GRIB and shapefile support
```

The extras and what each one unlocks:

| Extra | Packages pulled in | Unlocks |
|---|---|---|
| *(core)* | numpy, xarray, scipy, netCDF4 | All operators and tools; NetCDF 3/4 read and write |
| `gui` | PySide6, matplotlib, imageio-ffmpeg | The viewer; MP4 animation export |
| `formats` | h5netcdf, zarr, dask, bottleneck, cftime, rasterio | Zarr and GeoTIFF input, HDF5 NetCDF, non-standard calendars |
| `grib` | cfgrib, eccodes | GRIB 1/2 files |
| `gis` | geopandas, shapely, pyproj, pyogrio | Shapefile/GeoJSON/GeoPackage overlays |
| `test` | pytest | The test suite |

> **Tip:** Added the installer script first and now need GRIB? Install into the script's own environment:
> - Linux: `~/.local/share/pvcdo/venv/bin/pip install cfgrib eccodes`
> - Windows: `%LOCALAPPDATA%\pvcdo\venv\Scripts\pip install cfgrib eccodes`

### 2.5 Verify and run without installing

```bash
pvcdo --help          # usage text
pvcdo --operators     # the full operator and tool list
```

You can also skip installation entirely and run from the project folder:

```bash
python pvcdo.py sinfo in.nc     # data commands work without Qt
python pvcdo.py in.nc           # viewer, if PySide6 is installed
```

Data commands never import Qt, which is why they run unchanged on headless machines.

### 2.6 Uninstalling

Linux: `sh install.sh --uninstall` (removes the links and `~/.local/share/pvcdo`).
Windows: `.\install.bat -Uninstall`. conda: `conda env remove -n pvcdo`.

---

## 3. Your first session in ten minutes

**What you will learn:** the five commands that cover 80 % of daily work — inspect, mean, subset, view, chain.

For this tour, any gridded NetCDF file will do; call it `in.nc`. (If you have a WRF `wrfout` file, replace variable names like `t2` with `T2` and dimensions like `time` with `Time` — pvcdo finds them either way.)

**1. Look before you leap.**

```bash
pvcdo -h in.nc
pvcdo sinfo in.nc
```

`pvcdo -h` prints the file's dimensions, every variable with its type and attributes, and the global attributes — the same listing `ncdump -h` gives. `pvcdo sinfo` prints the structure in CDO's layout (variables, grid, levels, time steps). Lighter variants: `pvcdo showname in.nc` (variable names, one line) and `pvcdo ntime in.nc` (number of time steps).

**2. Your first statistic.**

```bash
pvcdo timmean in.nc mean.nc
```

computes the mean over the whole time axis and writes `mean.nc`. If `mean.nc` already exists, the command stops with *"mean.nc exists; use -O to overwrite"* — nothing is ever clobbered silently:

```bash
pvcdo -O timmean in.nc mean.nc
```

**3. Cut out your region of interest.**

```bash
pvcdo sellonlatbox,35,41,10,15 in.nc region.nc
```

keeps only the part of the grid between 35–41 °E and 10–15 °N. Chapter 13 explains every selection operator.

**4. Open the result in the viewer.**

```bash
pvcdo region.nc
```

The window from Chapter 4 appears; drag the frame slider to animate, hover over the map to read values, click points to compare time series.

**5. Chain operators like CDO.**

```bash
pvcdo -O fldmean -subc,273.15 -selname,t2m in.nc series.nc
```

One line, three operators. They are applied **right to left**: first only `t2m` is kept (`selname`), then 273.15 is subtracted (`subc` — Kelvin to °C), and finally the horizontal field is averaged into a single time series (`fldmean`). The result is a small file whose values are the spatial-mean temperature in °C for every time step.

That is the whole mental model: **inspect → select → transform → summarise → view**. The same workflow drawn end to end:

![A typical pvcdo workflow: inspect, select, transform, summarise, export](images/fig3_processing_pipeline.png)

The rest of this guide fills in the details, one feature at a time.

---

# Part A — The viewer (PyNcview Pro)

## 4. Starting the viewer and the window layout

**What you will learn:** four ways to open the viewer, what every part of the window does, and how to load one or many files.

### 4.1 Four ways to start

```bash
pvcdo                       # empty viewer, then use Open / drag & drop
pvcdo in.nc                 # open one file
pvcdo a.nc b.nc c.nc        # open several files (merged)
pvcdo-gui                   # the dedicated viewer launcher (no console window on Windows)
```

Files can also be **dragged and dropped** onto the window — data files load as datasets, and shapefile-type files (`.shp`, `.geojson`, `.gpkg`, `.json`) are added as map overlays automatically (Chapter 9).

Two viewer-specific options exist (they are recognised by the router and send the command to the viewer):

| Option | Effect |
|---|---|
| `--lazy` | Never preload data; keep files open on disk and read each frame on demand (Chapter 10) |
| `--max-mb N` | Read into RAM only files whose decoded size is ≤ N megabytes. Default 64. Larger files stay on disk and are read one slice at a time |
| `--no-fast-exit` | Skip the fast shutdown path — for debugging only |

### 4.2 The window at a glance

![The PyNcview Pro main window: toolbar, dimensions dock, plot and information tabs, shapefile dock, status bar](images/fig4_viewer_layout.png)

The window has five regions:

1. **Toolbar** (top). Buttons: **Open**, **Add file**, **Export PNG**, **Export CSV**, **Export NetCDF**, **Export animation**, **Shapefile**, **Shape layers**, **Full extent**, **Clear points**. On the same bar sit the **Variable** selector, the **Palette** selector, and three checkboxes: *Autoscale frame*, *Robust 2–98 %*, *Keep zoom* (all explained in Chapter 5).
2. **Left dock — "Dimensions & frame".** Shows the loaded file name(s), one **slider per sliced dimension**, the **Frame** slider with **Play / FPS** controls, and two combo boxes that choose which dimensions are drawn as X and Y.
3. **Centre — two tabs.** *Plot* holds the map/line figure and the standard matplotlib navigation toolbar (Home, Pan, Zoom, Back/Forward, Save). *Dataset information* shows the complete text description of the loaded dataset: files, data-access mode, global attributes, dimensions, and every variable with shape, dtype and attributes.
4. **Right dock — "Shapefile layers"** (hidden until you first use it). Chapter 9 is devoted to it.
5. **Status bar.** Left: shape plus min / max / mean of the current frame. Right: live cursor position and value while you hover over a regular grid.

### 4.3 Loading files

- **Open** replaces everything currently loaded; **Add file** appends to it.
- Multiple files are **merged into one dataset** (variables combined; shared coordinates must agree). This is an easy way to view, say, `T2` from one file and `RAINNC` from another side by side — both appear in the Variable list.
- One file at a time is drawn; switch with the Variable combo.
- When a file cannot be opened, a dialog shows the full error and traceback (for example when GRIB support is missing — Chapter 20 tells you what to install).

> **Tip:** If the status bar says *"Loaded 1 file(s), N data variables (on-demand)"* your file was too big to preload and is being read frame by frame from disk. That is fine — see Chapter 10 for the trade-offs.

---

## 5. Exploring variables and dimensions

**What you will learn:** how pvcdo decides what to draw, how to slice any dimension with sliders, how colour scaling works, and how to read values precisely.

### 5.1 What gets plotted

When you pick a variable, pvcdo inspects its dimensions:

- If the variable sits on two horizontal dimensions (a `lat`/`lon` pair — including WRF's `south_north`/`west_east` with 2-D `XLAT`/`XLONG`), you get a **map**.
- A one-dimensional variable (or anything you slice down to 1-D) is drawn as a **line plot** with grid.
- A single number is shown as a large value in the middle of the canvas.
- Variables with more than two remaining dimensions show a hint: *"Selected data has N dimensions. Choose plot dimensions in the left panel."*

You are never stuck with the defaults: the **X dimension** and **Y dimension** combos in the left dock let you draw *any* two dimensions against each other (e.g. `lon` against `time` for a Hovmöller-style slice). The two must differ — picking the same one twice just prompts you.

### 5.2 The frame dimension and sliders

After choosing the plot dimensions, the remaining dimensions are handled like this:

- The **frame dimension** is the dimension you flip through — usually `time` (the viewer recognises `time`, `valid_time`, `forecast_time`, `step`, plus WRF-style calendars). It gets the **Frame slider** and the Play button.
- Every *other* leftover dimension (level, soil layer, ensemble member, …) gets its **own slider** under "Slice dimensions". The slider label shows the index and, when a coordinate exists, its value in brackets — e.g. `bottom_top: 2 / 19 (850.2)`.

Every slider move redraws immediately. The map title always shows the current variable, long name, and the frame dimension index with its time stamp.

### 5.3 Colours and scaling

| Control | Behaviour |
|---|---|
| **Palette** | Any of `viridis`, `RdBu_r`, `BrBG`, `coolwarm`, `Spectral_r`, `rainbow`, `terrain`, `plasma`, `inferno`, `gray`. The colour bar carries the variable's units |
| **Autoscale frame** (on) | Colour range recomputed per frame — good for exploring one field |
| **Autoscale frame** (off) | One fixed colour range for the whole variable — essential for animations, otherwise the colours flicker |
| **Robust 2–98 %** (on) | Range from the 2nd–98th percentiles so a few outliers cannot wash out the map |
| **Keep zoom** (on) | Your zoom/pan survives stepping through frames and switching variables |

> **Tip:** Before exporting an animation, uncheck *Autoscale frame* (or leave it to the export dialog — it does this for you when "Fixed colour range" is ticked).

Regular grids (evenly spaced monotonic 1-D coordinates) are drawn with a fast image path; curvilinear grids such as WRF fall back to a pcolormesh — both look identical, the regular path is just quicker. Longitude/latitude axis labels are recognised and prettified automatically.

### 5.4 Reading values

- **Hover** over a regular-grid map: the right side of the status bar shows `x=… y=… value=…` for the nearest grid cell. Masked (missing) cells read `value=masked`.
- The status bar always shows the frame's **shape, min, max, mean** (missing values ignored).
- For exact numbers over the whole frame, the *Dataset information* tab and the exports (Chapter 7) are your friends.

### 5.5 Navigating the map

Use the matplotlib toolbar under the plot: **Home** (full extent), **Pan**, **Zoom rectangle**, **Back/Forward** through your view history, and **Save**. The **Full extent** toolbar button does the same as Home. With *Keep zoom* enabled your view survives frame changes; pvcdo also keeps the toolbar history consistent so Back/Forward still work after a redraw.

---

## 6. Animation: play, pause and export

**What you will learn:** animating the frame dimension on screen, the keyboard shortcuts, and producing GIF / MP4 / PNG-sequence exports with a fixed colour range.

### 6.1 Play on screen

- Press **Play** (left dock) or **Ctrl+P**. The button turns into **Pause**.
- **Ctrl+Right** / **Ctrl+Left** step one frame forward/backward (wrapping around at the ends).
- **FPS** (frames per second, 1–30, default 5) controls the on-screen speed; the timer restarts live when you change it.

### 6.2 Export an animation

Click **Export animation** in the toolbar. A dialog collects:

| Field | Meaning |
|---|---|
| **Format** | Animated **GIF** (always available), **MP4** (needs ffmpeg — see below), or **PNG frames** into a folder |
| **First / Last frame** | Restrict the run (defaults: all frames) |
| **Every n-th frame** | Decimate, e.g. every 6th hourly step for a daily animation |
| **Frames per second** | 1–60, initialised from the on-screen FPS |
| **Resolution (dpi)** | 50–400, default 100; the dialog shows the resulting pixel size |
| **Fixed colour range for all frames** | Recommended and on by default — unchecking it would let each frame scale independently and flicker |
| **Save to** | File name for GIF/MP4, or a folder for PNG frames |

The dialog reports the frame count, the resulting clip length and the time range being rendered. A progress bar with **Cancel** appears; cancelling deletes the half-written GIF/MP4. The viewer restores your previous frame and autoscale setting afterwards.

**About ffmpeg:** MP4 uses H.264 (libx264) with sizes padded to even dimensions as the codec requires. pvcdo looks for a system `ffmpeg` first, then the one bundled with the `imageio-ffmpeg` package (installed with the `gui` extra). If neither exists, MP4 is simply not offered and the dialog suggests `pip install imageio-ffmpeg`. GIF export never needs ffmpeg.

Exported PNG frames are named `<variable>_0000.png`, `<variable>_0001.png`, … inside the folder you chose — handy for slides or further editing.

---

## 7. Exporting plots and data

**What you will learn:** the four export buttons, and exactly which slice of data each one writes.

Every export works on **what you currently see**: the selected variable, at the current slider positions, cropped to the chosen plot dimensions and your map zoom does *not* crop the data — zoom changes the view, not the selection.

| Button | Format | What is written |
|---|---|---|
| **Export PNG** | `.png`, `.pdf` or `.svg` | The current figure exactly as displayed (colour bar, shapefile layers, labels), at 300 dpi |
| **Export CSV** | `.csv` | The currently selected data flattened to a table: one column per remaining dimension, plus the variable column. E.g. after slicing to `(time)` you get a 1-column time series |
| **Export NetCDF** | `.nc` | The currently selected data as a proper NetCDF file — the viewer's own "subset and save" |
| **Export animation** | GIF / MP4 / PNG frames | Chapter 6 |

> **Tip:** To export a sub-region, don't zoom — use the command line first (`pvcdo sellonlatbox,... in.nc box.nc`), then open `box.nc` and export. Zoom is only cosmetic.

The **Dataset information** tab text can be selected and copied straight into reports or issues.

---

## 8. Selecting points and comparing time series

**What you will learn:** the click-to-compare workflow — pick map points, watch their time series together, export them.

This is the viewer's power feature for "what happened at these stations?" questions:

1. **Left-click** anywhere on a 2-D map. pvcdo snaps to the **nearest grid point** (it works on regular grids and on curvilinear WRF grids, where it finds the physically closest cell), drops a coloured marker, and opens the **multi-point time series** window.
2. Click more points — up to ten distinguishable colours — and every one is added to the same comparison chart. The status bar confirms the coordinates of each pick.
3. In the comparison window you get a proper matplotlib chart: one line per point, a legend like `lat=11.25, lon=38.75`, the time dimension on the x-axis, and the same navigation toolbar. Points are read at the *current* slider positions of all other dimensions — move a level slider and the series update on the next click/refresh.
4. **Right-click a marker** on the map to remove just that point (or press **Clear points** to remove all and close the window). The dialog's close button keeps the markers, so you can re-open by clicking again.
5. **Export points CSV** (button in the comparison window) writes one CSV with a time column followed by one column per point, headers like `T2[lat=11.25,lon=38.75]` — ready for a spreadsheet.

Which dimension is treated as "time" for the series? pvcdo picks the dimension named `time`/`valid_time`/`XTIME`-style, one whose coordinate has `standard_name = time` or units containing `" since "`, or the WRF character variable `Times`. If the variable has no usable time axis, an explanatory message appears instead of a broken plot.

---

## 9. Shapefile overlays and map navigation

**What you will learn:** overlaying vector boundaries on your maps, styling and labelling them, zooming to countries/districts, and the geographic-wrapping rules.

### 9.1 Loading layers

Requires the `gis` extra (`pip install "automation-utility-scripts[gis]"` or conda's geopandas). Then either:

- click **Shapefile** (or **Add…** in the dock) and choose one or more files — `.shp`, `.geojson`, `.gpkg` and `.json` are accepted; or
- **drag the files onto the window**.

The **Shape layers** dock appears on the right (toggle it any time with the **Shape layers** button). Each layer is a check-list entry: untick to hide, tick to show.

### 9.2 Styling

Per selected layer:

- **Colour…** opens a colour picker (the button itself shows the current colour as a stripe; new layers cycle through a tasteful default palette).
- **Width** sets line thickness, 0.1–6.0 (default 0.7).
- Polygons are drawn as outlines; lines and points are drawn in their own way, so administrative boundaries and river networks both work.

### 9.3 Labels

- **Label with** selects an attribute column (e.g. country or district names); **Font size** adjusts 5–30 pt.
- Labels are placed at a representative interior point of each feature, drawn in the layer colour with a white halo for readability, and **follow the zoom**: they are recomputed whenever the view changes.
- At most **400 labels** are drawn at once. Dense layers (thousands of districts) show a status-bar hint to zoom in — labels reappear for the zoomed region.

### 9.4 Zoom to a layer or a feature

- **Zoom to layer** frames the selected layer's extent (with a little padding, clipped to the data's extent).
- **Zoom to a feature:** choose a **Field** (e.g. `ADM0_EN`) and a **Value** (e.g. `Ethiopia`) from the dropdowns — the value list is filled from the file — then press **Zoom + highlight**. The matching feature is framed **and highlighted in red** so you can see it across frames; **Clear highlight** removes the colour again.
- **Full extent** returns to the whole map. **Reload** re-reads the selected file from disk — handy after you edited it in QGIS.

### 9.5 Geographic honesty

- If the map axes are recognised as longitude/latitude, layers are **reprojected to EPSG:4326** on the fly (cached per layer) and **wrapped at ±360°** so a −180…180 country file still lines up with a 0…360 model grid — the dock shows a note telling you which mode is active.
- On non-geographic axes (e.g. a y/x projected grid or a Hovmöller slice), layers are drawn in their own coordinates without reprojection, and the note says so. Zooming to features compares against the plot extent and refuses politely when a layer does not overlap the current map.

---

## 10. Memory handling, large files and viewer options

**What you will learn:** the two data-access modes, how to control them, and why the viewer closes files early.

### 10.1 In memory or on demand?

The window appears first. The file is opened a moment later (the status bar says "Opening …" and the cursor shows a busy symbol), so the viewer never looks frozen at start-up.

pvcdo then measures the file's **decoded size**:

- **≤ `--max-mb` (default 64 MB):** the data are fully loaded into RAM and the file is closed immediately. Fast frame flipping; no file handles stay open.
- **Bigger, or `--lazy` given:** the file stays open and **only the slice you are looking at is read**. Opening reads just the metadata and the coordinates, so a 600 MB file opens as fast as a small one. The 32 most recently shown slices are kept in a cache, so stepping back and forth, and looping an animation a second time, do not read the disk again.

Which mode you are in is reported in the status bar and the *Dataset information* tab. If one file in a multi-file load needs the on-demand path, the whole session goes on-demand.

Example: a GFS file with 15 variables, 17 time steps and 854 × 722 points is about 630 MB. It opens at once; showing one variable at one time step reads about 2.4 MB.

> **Tip:** Fixing the colour range over the *whole* variable (instead of per slice) reads that variable once. The result is remembered, so do it once per variable, not once per frame.

Practical guidance:

| Situation | Recommended setting |
|---|---|
| Small files, or files that fit comfortably in RAM and that you flip through a lot | `--max-mb 2000` (reads everything once, then every frame is instant) |
| Typical WRF domain, reanalysis cut, GFS output | defaults (read on demand) |
| Multi-GB `wrfout` archives, huge zarr stores on slow disks | `--lazy` |

### 10.2 Why files are closed early (crash-proofing)

Native NetCDF/HDF5 handles that stay open for a whole GUI session are a classic source of **crashes at shutdown** (the HDF5 and Qt libraries tear each other down in the wrong order). Because preloaded files are closed immediately and lazy sources are released in a fixed order before the window dies, pvcdo's shutdown is deterministic. If you ever debug the viewer itself, `--no-fast-exit` skips the final fast-exit so normal Python error reporting works.

> **Tip:** On shared or network filesystems, pvcdo sets `HDF5_USE_FILE_LOCKING=FALSE` for you, so read-only access to files another process has open does not trip over HDF5 lock files.

---

# Part B — Command-line data processing

## 11. How a command is built and how pvcdo reads it

**What you will learn:** the three command forms, how the router picks an engine, overwrite protection, quoting rules and error behaviour.

### 11.1 The three command forms

![Anatomy of a pvcdo command: CDO-style operators, NCO-style tools, and short options -s / -a](images/fig1_command_anatomy.png)

**Form 1 — CDO-style.** One or more *operators*, then inputs, then the output:

```bash
pvcdo [-O] [-f nc|nc4] OPERATOR[,params] [-OPERATOR ...] infile... outfile
```

The leading dash on an operator is optional (`timmean` and `-timmean` are the same). Parameters follow the name after a comma. When several operators are given they are chained **right to left** — the rightmost one touches the data first, like in CDO.

**Form 2 — NCO-style.** Name one of the NCO tools and use its own options:

```bash
pvcdo ncra -O -y avg -v t2m in1.nc in2.nc out.nc
pvcdo ncks -O --mk_rec_dmn T input.nc output.nc
```

The optional `cdo` prefix is accepted too: `pvcdo cdo timmean in.nc out.nc` behaves exactly like `pvcdo timmean in.nc out.nc` — old habits cost nothing.

**Form 3 — short options.** Three classic one-letter shortcuts:

| Option | Meaning | Routed to |
|---|---|---|
| `-s "new=expression"` | arithmetic, one or more `;`-separated statements | `ncap2` |
| `-a DIM1,DIM2,...` | average over those dimensions | `ncwa` |
| `-a att,var,mode,type,value` (five fields) | edit an attribute | `ncatted` |
| `-v VARS -d DIM,min,max` | subset variables / hyperslab | `ncks` |

```bash
pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc
pvcdo -a lat,lon in.nc point.nc            # spatial average
pvcdo -a units,T2,o,c,K wrfout.nc out.nc   # attribute edit
```

### 11.2 The router: how pvcdo decides

You never declare which style you are using. The router inspects the command line:

![How pvcdo reads your command line: decision flow of the router](images/fig2_command_routing.png)

The two rules worth memorising:

- **An operator name or an NCO tool name first** selects that engine. Anything else starting with a dash does too — `-s` always means ncap2; a five-field `-a` means ncatted; a shorter `-a` means ncwa. Mixing attribute edits and dimension averages in one `-a` list is rejected.
- **Bare file names** have special behaviour: three or more names ending in a *new* `.nc/.nc4/.cdf/.zarr` file concatenate (`ncrcat`); if every name already exists they open in the **viewer** instead. To force concatenation over an existing file, add `-O`.

Three more things the router recognises:

- `pvcdo -h file.nc` (one existing file after `-h`) prints the file header like `ncdump -h`. `pvcdo -h` alone prints the help.
- `pvcdo ncdump ...` is the ncdump-style listing with its own options (Chapter 12).
- A **printing operator** (`outputtab`, `sinfo`, `info`, `ntime`, …) writes to the terminal and produces no file. Written first it takes everything after it as input. Written *after* other operators it is moved to the front, so the others still apply before it. These two commands are the same:

```bash
pvcdo -outputtab,date,value -selname,t2 in.nc
pvcdo -selname,t2 -outputtab,date,value in.nc
```

```bash
pvcdo day1.nc day2.nc both.nc     # both.nc is new  -> concatenate
pvcdo day1.nc day2.nc             # both exist      -> viewer
pvcdo -O day1.nc day2.nc both.nc  # -O              -> concatenate over both.nc
```

### 11.3 Overwrite protection

Without `-O`, writing to an existing output file is an **error** — your results are never silently destroyed. `-O` (and `-A` for appending, Chapter 19) live in the leading-switches zone and work with every engine:

```bash
pvcdo -O timmean in.nc mean.nc       # CDO-style
pvcdo ncwa -O -a time in.nc out.nc   # NCO-style
```

### 11.4 Errors that help you

Mistyped names stop with a guess instead of a traceback:

```text
$ pvcdo timmen in.nc x.nc
pvcdo: 'timmen' is not an operator or an existing file; did you mean timmean, timmin, timmax?
```

Anything unsupported is refused loudly (`ncks: option '--no_such_option' is not supported`), and every failing command exits with status 1 so scripts can detect it; success is 0.

### 11.5 Wildcards and quoting

- **Windows:** pvcdo expands `*`, `?` and `[...]` patterns itself (cmd.exe and PowerShell pass them through untouched). Values that belong to `-s`, `-a`, `-d` or `-v` are never treated as patterns, so `pvcdo -s "x=T2*U10" a.nc b.nc` is safe.
- **PowerShell:** quote anything containing a comma (see the warning in Chapter 2). On Linux shells, quote expressions with spaces: `pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc`.

### 11.6 Discovering what exists

```bash
pvcdo --operators          # every operator + every NCO tool and its options
pvcdo ncwa --help          # option summary of one tool
pvcdo --help               # general usage
```

---

## 12. Inspecting files

**What you will learn:** how to look inside a file, print values as text, and pull a time series for one point, all without writing a file.

### 12.1 Overview

| Command | Prints |
|---|---|
| `pvcdo -h file.nc` | header in `ncdump -h` layout |
| `pvcdo ncdump [-h] [-c] [-v VARS] [-k] [-n NAME] file.nc` | header, and data when asked |
| `pvcdo sinfo file.nc` | structure in CDO's layout |
| `pvcdo sinfon file.nc` | same, with variable names instead of parameter IDs |
| `pvcdo info file.nc` | minimum, mean and maximum of every field and time step |
| `pvcdo infon file.nc` | same, with variable names |
| `pvcdo showname file.nc` | variable names on one line |
| `pvcdo ntime file.nc` | number of time steps |
| `pvcdo showtimestamp file.nc` | every time stamp as `YYYY-MM-DDTHH:MM:SS` |
| `pvcdo outputtab,KEYS file.nc` | a text table of values (section 12.5) |

> **Warning (changed in 1.1):** `info` used to print the file structure. It now prints statistics, as in CDO. For the structure use `sinfo` or `-h`.

### 12.2 `pvcdo -h`: the header, as ncdump prints it

```bash
pvcdo -h GFS_20261029_00.nc
```

```text
netcdf GFS_20261029_00 {
dimensions:
	time = UNLIMITED ; // (17 currently)
	bnds = 2 ;
	X = 854 ;
	Y = 722 ;
variables:
	double time(time) ;
		time:standard_name = "time" ;
		time:units = "seconds since 1970-01-01 00:00:00.0 0:00" ;
	float CAPE_surface(time, Y, X) ;
		CAPE_surface:units = "J/kg" ;
		CAPE_surface:_FillValue = 9.999e+20f ;
...
// global attributes:
		:Conventions = "COARDS" ;
}
```

The listing shows the **stored** types and attributes, nothing decoded: `float`, `double`, `short` …, the suffixes `f`, `s`, `b`, `LL` on attribute values, `_FillValue` and `scale_factor` as written, and `UNLIMITED` for the record dimension. Long text attributes are split at line breaks the way ncdump does. The lines are indented with tab characters.

Options of `pvcdo ncdump` (see the NetCDF utilities guide, <https://docs.unidata.ucar.edu/nug/current/netcdf_utilities_guide.html>, for the original):

| Option | Effect |
|---|---|
| `-h` | header only (the default of `pvcdo -h file`) |
| `-c` | also print the data of the coordinate variables |
| `-v A,B` | also print the data of the listed variables |
| `-k` | print the file kind: `classic`, `64-bit offset`, `cdf5` or `netCDF-4` |
| `-n NAME` | use NAME in the first line instead of the file name |

Without `-h`, `-c` or `-v`, the data of every variable are printed, as ncdump does. Avoid that on big files. Data lines wrap near 80 columns, missing values print as `_`, and floating-point values have no type suffix in the data section.

Only the **root group** is listed. Reading works for classic NetCDF-3, NetCDF-4 and HDF5 files (Chapter 20).

### 12.3 `sinfo`: the structure, CDO style

`sinfo` reads **no field data**, only metadata and coordinates, so it answers at once even for files of many gigabytes.

```bash
pvcdo sinfo GFS_20261029_00.nc
```

```text
   File format : NetCDF
    -1 : Institut Source   T Steptype Levels Num    Points Num Dtype : Parameter ID
     1 : unknown  unknown  v instant       1   1    616588   1  F32  : -1
     2 : unknown  unknown  v instant       1   1    616588   1  F32  : -2
     ...
   Grid coordinates :
     1 : lonlat                   : points=616588 (854x722)
                                X : 19.9875 to 51.975 by 0.0375 degree_east
                                Y : -2.025 to 25.0125 by 0.0375 degree_north
   Vertical coordinates :
     1 : surface                  : levels=1
   Time coordinate :
                             time : 17 steps
     RefTime =  1970-01-01 00:00:00  Units = seconds  Calendar = standard  Bounds = true
  YYYY-MM-DD hh:mm:ss  YYYY-MM-DD hh:mm:ss  YYYY-MM-DD hh:mm:ss  YYYY-MM-DD hh:mm:ss
  2026-10-29 10:30:00  2026-10-30 10:30:00  2026-10-31 10:30:00  2026-11-01 10:30:00
  ...
```

How to read it:

| Column | Meaning |
|---|---|
| first number | variable number |
| `T` / Steptype | `v instant` varies with time; `c constant` has no time axis |
| Levels / Num | number of levels and the number of the vertical axis it uses |
| Points / Num | grid cells and the number of the grid it uses |
| Dtype | stored type: `F32`, `F64`, `I8`, `I16`, `I32`, `I64`, `U8` … |
| last column | `Parameter ID` (negative variable number, as CDO prints for files without codes). `sinfon` prints the variable name here |

The last line, `pvcdo sinfo: Processed 15 variables over 17 timesteps [0.00s]`, goes to the error stream like CDO's, so `> file.txt` does not capture it.

The output for a regular lon/lat grid matches CDO exactly (tested against a real `cdo sinfo` listing). Some parts are written from CDO's documented behaviour and are approximate: the vertical-coordinate lines of files with a level axis, and curvilinear grids (the corner values of the 2-D coordinates are printed instead of CDO's longer description).

### 12.4 `info`: statistics

```bash
pvcdo info in.nc
```

```text
    -1 :       Date     Time   Level Gridsize    Miss :     Minimum        Mean     Maximum : Parameter ID
     1 : 2026-10-29 10:30:00       0   616588       0 :      270.1       291.3       311.9 : -1
```

One row for every time step, variable and level. `Miss` counts missing cells. `infon` puts the variable name in the last column. The column widths follow CDO's layout closely but were not compared with real CDO output.

### 12.5 `outputtab`: values as text

```bash
pvcdo -outputtab,date,time,lon,lat,value -selname,t2m in.nc > t2m.txt
```

```text
#       date     time         lon         lat         value
  2026-10-29 10:30:00        38.5        13.5      298.4117
```

- The first line starts with `#` and names the columns, so `pandas.read_csv(sep=r"\s+", comment="#")`, `awk` and `gnuplot` skip it.
- **Keys:** `date time timestep year month day hour minute second level lon lat x y name value`. Without keys you get `date time lon lat level value`.
- `x` and `y` are 1-based cell indices.
- **Row order:** time step, then variable, then level, then grid cell (rows then columns). With several variables in the file add `name` or select one with `selname`.
- Missing values are written as `nan`. Floating-point values print with 7 significant digits for 32-bit data and 15 for 64-bit data.
- A field with a dimension other than time, level, latitude and longitude must be reduced first (for example with `sellevidx,1`); `outputtab` says so.
- Fields without a time axis are listed once.
- Printing a whole grid prints one row per cell. To pull one location, use section 17.1.

### 12.6 The NCO way

```bash
pvcdo ncks -m in.nc          # metadata: every variable with its attributes
pvcdo ncks -M in.nc          # global attributes only
pvcdo ncks -H -m -v t2 in.nc # metadata plus the actual values of t2
```

> **Tip:** `showtimestamp` is the quickest way to check a file's time axis before `seldate`/`seltimestep` — it decodes the CF units and calendars exactly like the selection operators will.

---

## 13. Selecting data

**What you will learn:** subsetting by variable, time, level and area — in CDO style and NCO style.

### 13.1 By variable

```bash
pvcdo selname,t2m,RAINNC in.nc two.nc      # keep only these variables
pvcdo delname,RAINNC in.nc one.nc          # drop these variables
pvcdo chname,T2,t2m in.nc renamed.nc       # rename OLD,NEW,OLD,NEW, ...
```

`selname` carries along the coordinates the chosen variables sit on, plus bounds and grid-mapping variables, so outputs stay CF-clean.

### 13.2 By time

```bash
pvcdo seltimestep,1,2,3 in.nc first3.nc        # 1-based; negative counts from the end
pvcdo seltimestep,1/24 in.nc one_day.nc        # range: start/stop[/step]
pvcdo seldate,2020-01-01,2020-12-31 in.nc y2020.nc   # whole days, inclusive
pvcdo seldate,2020-03-01 in.nc one_day.nc      # a single day
pvcdo selyear,1990/2020 in.nc thirty.nc        # year range (or a list: selyear,2000,2010)
pvcdo selmon,6,7,8 in.nc summer.nc             # months by number
```

All of them decode the file's CF time axis (`units` + `calendar`, including `noleap`, `360_day`, `all_leap`) or WRF's character `Times` variable. The time dimension itself is *kept* in the output — only shorter.

### 13.3 By level

```bash
pvcdo sellevel,850,500 in.nc levels.nc    # by coordinate value
pvcdo sellevidx,3,5 in.nc levels.nc       # by position (1-based)
```

`sellevel` needs the vertical dimension to have coordinate values; otherwise use `sellevidx`. Recognised vertical dimensions include `lev`, `level`, `plev`, `height`, `depth`, `pressure`, `isobaricInhPa`, WRF's `bottom_top` (and staggered/soil variants), or any dimension whose coordinate declares `axis = "Z"`.

### 13.4 By area — the sellonlatbox workhorse

```bash
pvcdo sellonlatbox,35,41,10,15 largeareainputfile.nc smallareaoutfile.nc
```

Parameter by parameter:

| Position | Value | Meaning |
|---|---|---|
| 1 | `35` | westernmost longitude (°E) |
| 2 | `41` | easternmost longitude |
| 3 | `10` | southernmost latitude (°N) |
| 4 | `15` | northernmost latitude |

The command keeps every grid point inside the box and rewrites the coordinate arrays — a real spatial cut, not a zoom. Details that matter in practice:

- **Dateline-proof.** A box like `sellonlatbox,-60,60,0,90` correctly grabs longitudes on both sides of 0° (and works across 180° too); output longitudes are shifted into the box's own frame.
- **WRF-ready.** On curvilinear grids (2-D `XLAT`/`XLONG`) the box selects the bounding rectangle of cells whose latitude *and* longitude fall inside, and staggered dimensions (`_stag`) are trimmed to match so staggered variables stay consistent.
- If no grid point falls inside the box you get an error rather than an empty file.

### 13.4a By shapefile — maskregion

```bash
pvcdo -O maskregion,Jeffara_tba.shp Jeffara_cropped.nc Jeffara_masked.nc
```

Keeps the values inside the polygons and sets every cell outside them to missing. The grid itself is not cut, so combine it with `sellonlatbox` first when you also want a smaller file (`pvcdo -O sellonlatbox,... in.nc box.nc`, then `maskregion`), or chain them: `pvcdo -O maskregion,area.shp -sellonlatbox,9.5,14,31.7,34.2 in.nc out.nc`.

- Plain longitude/latitude `.shp` files are read directly; no extra packages are needed. Projected shapefiles (`.prj` starting with `PROJCS`), GeoJSON and GeoPackage need `geopandas`, which reprojects them.
- Holes and multi-part polygons work; with several features a cell is kept if it is inside any of them.
- Works on regular grids, WRF-style curvilinear grids, and 0–360 longitudes against a −180–180 shapefile.
- Cells exactly on a polygon edge may fall either way.
- If no cell is inside, you get an error instead of an all-missing file. Variables on a different (staggered) grid are left untouched, with a warning.

### 13.5 The NCO way: -v and -d

```bash
pvcdo ncks -O -v T2,RAINNC -d Time,0,23 wrfout.nc subset.nc
```

- `-v` selects variables; add `-x` to *exclude* them instead (`-x` needs `-v`).
- `-d dim,min[,max[,stride]]` is a hyperslab. **Integers are 0-based indices** (inclusive on both ends); **decimals are coordinate values**; a single decimal value snaps to the **nearest** grid point:

```bash
pvcdo ncks -O -d time,1,2 -d lat,-30.0,30.0 -v t2 in.nc band.nc   # index+coordinate mix
pvcdo ncks -O -d lon,38.75 -v t2 in.nc nearest.nc                 # nearest point to 38.75
pvcdo ncks -O -d time,0,,2 in.nc every2nd.nc                      # stride 2
```

An out-of-range hyperslab is an error and the output file is not created.

---

## 14. Statistics over time, space and files

**What you will learn:** the statistics family — prefixes, the nine statistics, mean-vs-avg missing-value semantics, weighting, and grouping by calendar period.

### 14.1 The pattern: prefix + statistic

Every statistic is `<prefix><stat>`. The prefixes answer "over what?":

| Prefix | Reduces over | Notes |
|---|---|---|
| `tim` | the record/time dimension | e.g. `timmean in.nc mean.nc` |
| `fld` | the horizontal field (lat+lon) | area-weighted on regular grids |
| `zon` | longitude (zonal average) | needs a regular lon/lat grid |
| `mer` | latitude (meridional average) | latitude-weighted |
| `vert` | the vertical dimension | unweighted |
| `ens` | across input files | files must share the grid and variable shapes |
| `year`/`mon`/`day` | calendar groups | one output step per group |
| `ymon`/`yday` | month-of-year / day-of-year | the "climatology" prefixes |

And the statistics are `mean`, `avg`, `min`, `max`, `sum`, `std`, `std1`, `var`, `var1` — 9 × 7 prefixes, all registered (see Chapter 21 for the full table).

### 14.2 mean vs avg — missing values

This is the subtle one, and it is CDO semantics:

- **`mean`** ignores missing cells: a grid box that is missing for 3 of 100 days still contributes its 97 valid values.
- **`avg`** produces missing if *any* contributor is missing. Use `avg` when a partially-sampled average would be misleading (e.g. rain rates), `mean` when gaps are normal.

The same distinction applies to `std`/`std1`, `var`/`var1`: the `1` variants are the sample (N−1) versions, the plain ones are the population (N) versions — `timstd1` matches `numpy.std(ddof=1)`.

### 14.3 Weighting

- `fld*` and `mer*` on **regular lon/lat grids** weight each row of cells by its latitude band (`sin` of the band edges) — a `fldmean` is a true area mean. Curvilinear grids (WRF) cannot be weighted this way, so cells are weighted **equally** and a warning is printed to the terminal the first time.
- `vert*` is unweighted (it does not know layer thickness).
- For custom weights use `ncwa -w` (Chapter 22).

### 14.4 Time stamping of results

A `timmean` output is stamped with the **last contributing time step** — so `pvcdo timmean 2024.nc year.nc` produces a file whose single step carries the 31 Dec 23:00 stamp. Coordinates along a reduced dimension other than time are averaged. Reduced dimensions are kept with length 1 (like CDO), so a `fldmean` result has shape `(time, 1, 1)`.

### 14.5 Calendar grouping: the climatology prefixes

```bash
pvcdo ymonmean in.nc monthly_clim.nc   # 12 steps: mean January, mean February, ...
pvcdo ydaymean in.nc daily_clim.nc     # 365/366 steps: mean day-of-year
pvcdo monmean in.nc per_month.nc       # one step per (year, month) actually present
pvcdo daymean in.nc per_day.nc         # one step per calendar day present
pvcdo yearmean in.nc per_year.nc
```

`ymonmin/ymax/sum/std...` combine with all nine statistics. Groups that do not occur in the input simply do not appear in the output, and outputs are sorted by group.

---

## 15. Combining files

**What you will learn:** concatenating, merging, ensembling and differencing multiple files.

### 15.1 Concatenate along time

```bash
pvcdo cat day1.nc day2.nc both.nc        # or copy; also implied by bare file names:
pvcdo day1.nc day2.nc both.nc
pvcdo mergetime jan.nc feb.nc mar.nc sorted.nc   # concatenate, then sort by time
```

Inputs must hold the **same variables on the same grid**. Time units may differ between files (`days since 2000-01-01` in one, `hours since 2001-01-02` in another): pvcdo converts them onto a common axis. Different *calendars* are refused (except `standard`/`gregorian`, which are the same thing).

`mergetime` is the one to reach for when stitching monthly model dumps that may arrive out of order.

### 15.2 Merge variables

```bash
pvcdo merge t.nc q.nc u.nc v.nc combined.nc     # variables of several files into one
```

Shared variable names must be *identical* between files (they are checked value-for-value); different variables are copied in.

### 15.3 Ensemble statistics across files

```bash
pvcdo ensmean m1.nc m2.nc m3.nc emean.nc   # also ensavg, ensmin, ensmax, enssum,
                                           # ensstd, ensstd1, ensvar, ensvar1
```

All inputs must sit on the same grid and have the same shapes — otherwise an error names the offending variable.

### 15.4 The NCO toolkit for combining

```bash
pvcdo ncrcat -O d1.nc d2.nc d3.nc all.nc    # concatenate records (also implied by bare names)
pvcdo ncra  -O -y avg d1.nc d2.nc all_mean.nc   # average over the record dim of all inputs
pvcdo nces  -O e1.nc e2.nc emean.nc             # ensemble statistics (alias: ncea)
pvcdo ncecat -O -u member e1.nc e2.nc stack.nc  # stack files along a NEW dimension
pvcdo ncdiff new.nc old.nc change.nc            # file1 - file2
pvcdo ncbo -O --op_typ=add a.nc b.nc sum.nc     # add, sbt, mlt, dvd (or -y)
pvcdo ncflint -O -w 0.25,0.75 a.nc b.nc blend.nc # weighted sum w1*a + w2*b
pvcdo ncwa  -O -a lat,lon in.nc point.nc        # average over named dimensions
```

Notes:

- `ncra` concatenates its inputs first, then averages over the record dimension — one command replaces cat + timmean.
- `ncecat` creates a new record dimension (`-u member`, default name `record`); each input becomes one slice. Time labels of the stacked file come from the first input, like NCO.
- `ncwa` squeezes the averaged dimensions out of the output entirely (a `-a lat,lon` result is a 1-D time series) and supports a weight variable with `-w` that must conform to the variables being averaged.
- `ncflint -w w1` alone uses `w2 = 1 − w1`.
- All of them accept the common subset options `-v/-x/-d` first, e.g. `pvcdo ncra -O -v t2 -d time,0,11 d*.nc winter.nc`.

---

## 16. Arithmetic and expressions

**What you will learn:** constants and unary maths, two-file arithmetic, and the `-s`/`expr` expression language — safely sandboxed.

### 16.1 Constants and unary operators

```bash
pvcdo subc,273.15 in.nc celsius.nc     # subtract a constant (addc, mulc, divc too)
pvcdo sqrt in.nc sq.nc                 # abs, sqr, sqrt, exp, ln, log10
```

### 16.2 Two files

```bash
pvcdo sub forecast.nc observed.nc bias.nc     # add, sub, mul, div
```

Variables are paired **by name**; if the names differ but both files hold the same number of fields, they are paired in file order (CDO behaviour). A second file with a single time step is broadcast against every step of the first (climatology minus weather). Grids must agree — a file whose `lat` differs by even a little is refused.

### 16.3 Missing-value swiss army knife

```bash
pvcdo setctomiss,-9999 in.nc clean.nc     # constant -> missing
pvcdo setmisstoc,0 in.nc filled.nc        # missing -> constant
pvcdo setrtomiss,1e36,1e37 in.nc clean.nc # value range -> missing
```

### 16.4 Expressions: -s and expr

```bash
pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc          # keep old + new variables
pvcdo -s "tc=t2-273.15; tk=tc+273.15" in.nc out.nc           # several statements
pvcdo expr,'tc=t2-273.15' in.nc only_tc.nc                   # output holds ONLY the new variables
pvcdo ncap2 -O -s "double_t=t2*2" in.nc out.nc               # the NCO form of the same engine
```

The language in a nutshell:

- Statements are `name = expression`, separated by `;`. `^` is power (`U10^2`).
- Available functions: `abs, sqrt, exp, log (ln), log10, sin, cos, tan, pow, min, max, where`.
- Comparisons (`<`, `<=`, `>`, `>=`, `==`, `!=`) yield 1.0 / 0.0; combine with `where` for masks:
  ```bash
  pvcdo -s "hot=where(t2>305,t2,0)" in.nc mask.nc
  ```
- New variables inherit grid attributes from the fields they are computed from, so outputs stay plot-ready.
- Missing in → missing out; non-finite results are turned into missing values.

**Safety:** expressions are parsed with Python's AST, not `eval()`. Anything that is not arithmetic on existing variables — function definitions, imports, attribute access — is rejected with *"unsupported syntax"* (the test suite checks that `expr,x=__import__('os')` fails). `ncap2 -v` keeps only the new variables plus coordinates, exactly like `expr`.

---

## 17. Regridding to a new grid

**What you will learn:** the two remapping operators, their grid syntax, and their limits.

```bash
pvcdo remapbil,r360x180 in.nc regridded.nc
pvcdo remapnn,30:40:0.5/5:15:0.5 in.nc fine.nc
```

**Target grid syntax** (identical to CDO's):

| Spec | Meaning |
|---|---|
| `r360x180` | global regular grid: 360 × 180 cells; longitudes 0…360, latitudes as cell centres from −90…90 |
| `lon0:lon1:dlon/lat0:lat1:dlat` | an explicit window, e.g. `30:40:0.5/5:15:0.5` |

**Methods:** `remapbil` interpolates bilinearly between the four surrounding cells; `remapnn` takes the nearest neighbour. Requirements and limits:

- The **source** grid must be a regular 1-D lon/lat grid (curvilinear WRF input is refused — regrid after `remapbil`-ing or use another tool).
- Global source grids wrap around in longitude; target points outside the source grid become missing.
- There is **no conservative remapping** — for flux budgets, keep that in mind (Chapter 23).

### 17.1 One point: time series at a location

Instead of a grid, the target can be a single point, written `lon=LON_lat=LAT` as in CDO:

```bash
# nearest grid cell, as a table
pvcdo -outputtab,date,value -remapnn,lon=38.5_lat=13.5 inputfile.nc > point.txt

# one variable, with its coordinates
pvcdo cdo -selname,TMP_2maboveground -outputtab,date,time,lon,lat,value \
          -remapnn,lon=38.5_lat=13.5 inputfile.nc > t2.txt

# bilinear interpolation, written to a NetCDF file
pvcdo remapbil,lon=38.5_lat=13.5 inputfile.nc point.nc
```

- Exactly **one** point per command. For several points run the command once per point.
- `remapnn` takes the nearest cell; `remapbil` interpolates between the four surrounding cells. A point outside the source grid gives missing values (`nan` in a table).
- **Speed:** only the rows and columns around the point are read from the file. The same command on a 630 MB, 17-step GFS file reads a few thousand values. This holds whenever the target touches little of the source, not only for points.
- A leading `cdo` word and a trailing backslash line break work as in CDO; the printing operator `outputtab` is applied last wherever you write it (Chapter 11).
- Read the table in Python:

```python
import pandas as pd
df = pd.read_csv("t2.txt", sep=r"\s+", comment="#",
                 names=["date", "time", "lon", "lat", "value"])
```

---

## 18. Metadata: attributes, names and record dimensions

**What you will learn:** editing attributes with ncatted, renaming anything with ncrename or chname, fixing variable/dimension layout with ncpdq, and controlling the record (unlimited) dimension.

### 18.1 Attributes with ncatted

The full spec is `-a attribute,variable,mode,type,value`:

| Field | Values |
|---|---|
| attribute | any name; `_FillValue` and `missing_value` are special (see below) |
| variable | a variable name, `global` for global attributes, or empty to hit **all** variables |
| mode | `a` append · `c` create only if absent · `d` delete · `m` modify only if present · `o` overwrite (create if needed) |
| type | `c` text · `f` float32 · `d` float64 · `i`/`l` int32 · `s` int16 · `b` int8 |
| value | the text, or comma-separated numbers for numeric types |

```bash
pvcdo ncatted -O -a units,T2,o,c,K wrfout.nc out.nc          # set a units attribute
pvcdo ncatted -O -a title,global,o,c,My run out.nc           # global text attribute
pvcdo ncatted -O -a newvals,T2,o,f,1.5,2.5,3.0 out.nc        # numeric array attribute
```

**Deleting an attribute.** Mode `d` needs no type or value — write empty fields after the commas. The guide's signature example:

```bash
pvcdo ncatted -h -O -a history,global,d,, inputfile.nc outputfile.nc
```

explained piece by piece:

| Piece | Meaning |
|---|---|
| `ncatted` | the attribute-editing tool |
| `-h` | do **not** write a new entry into the `history` attribute while doing this |
| `-O` | overwrite `outputfile.nc` if it exists |
| `-a history,global,d,,` | attribute `history`, variable `global`, mode `d` (delete), empty type, empty value |
| `inputfile.nc outputfile.nc` | read one file, write the other (omit `outputfile.nc` to edit in place) |

The result is `outputfile.nc` with its global `history` attribute removed — a clean file for publishing or for comparing runs without a growing history trail.

**`_FillValue` and `missing_value`** get special handling: setting one sets the file's fill value (existing missing cells follow along), and deleting one is refused while the data actually contain missing values — because a float file without a fill value would be ambiguous.

### 18.2 Renaming with ncrename

```bash
pvcdo ncrename -O -v t2,temp -a temp@units,unit in.nc out.nc   # rename variable and attribute
pvcdo ncrename -O -d time,t in.nc out.nc                        # rename a dimension
```

- Pairs are `old,new`; several may be given per flag.
- Prefix an old name with a dot (`.t2`) to make that rename **optional** — no error when absent (useful in batch scripts).
- Attribute renames use `var@attribute`; without a variable part, global attributes *and* every variable's attributes are searched.

### 18.3 Variable names the CDO way

```bash
pvcdo chname,T2,t2m in.nc out.nc    # OLD,NEW pairs
pvcdo delname,RAINNC in.nc out.nc   # delete variables (see Chapter 13)
```

### 18.4 Dimension order and the record dimension

```bash
pvcdo ncpdq -O -a lon,lat in.nc swapped.nc    # reorder dimensions
pvcdo ncpdq -O -a -lat in.nc flipped.nc       # prefix '-' reverses a dimension
```

```bash
pvcdo ncks -O --mk_rec_dmn T input.nc output.nc
```

That last command — a very common repair for files written by other tools — makes the dimension **T** the *record* (unlimited) dimension and moves it to the **first** position of every variable that has it. Why you want that:

- The record dimension is the one that grows and that `ncrcat`/`ncra`/`-A` append along;
- Many readers (and pvcdo's concatenation) expect the record dimension outermost;
- Its opposite, `--fix_rec_dmn T` (or `--fix_rec_dmn all`), converts the record dimension back into a fixed one.

`ncpdq` also watches the record dimension: if a reorder leaves it no longer outermost, it is fixed automatically so the file stays valid.

---

## 19. Output files, formats and safety

**What you will learn:** controlling output format, appending, what ends up in your files, and the guarantees pvcdo makes when writing.

### 19.1 Format selection

| Switch | Effect |
|---|---|
| `-f nc` / `-f nc2` | write classic NetCDF-3 (64-bit offset) |
| `-f nc4` | write NetCDF-4 (HDF5) |
| `-4` / `-3` | the NCO-flavoured versions of the same switches (per tool) |
| output name ends in `.zarr` | write a Zarr store (needs xarray + zarr) |

Without any switch, classic NetCDF-3 is written when only scipy is available, and a sensible default (NetCDF via xarray) otherwise. Without xarray, only classic NetCDF-3 can be read *or* written — an attempt to write NetCDF-4 explains exactly that.

### 19.2 What gets written

- **Dtypes are preserved** where possible; if a float result must go into an integer variable but values are not integral, the variable is widened to float64 rather than corrupted.
- **Missing values** are written as a proper `_FillValue` (the NetCDF default fill constant for floats, or the integer minimum), never as bare garbage.
- **Packed inputs** (short files with `scale_factor`/`add_offset`) are decoded on read and written back **unpacked** — values are correct, but the output may be larger than the input (see Chapter 23).
- **`history`** is extended, not replaced: every command prepends a line like `Wed Dec  3 10:14:02 2026: pvcdo timmean in.nc mean.nc`. Suppress with `-h` (NCO tools) — this is exactly why the Chapter 18 example uses `-h` when deleting `history`.
- **Unlimited dimensions** are carried over; concatenation marks the record dimension unlimited in the output.

### 19.3 Appending with -A

```bash
pvcdo ncrcat -A more_data.nc existing.nc     # append records to an existing file
pvcdo ncks  -O -A -v newvar in.nc existing.nc # add/replace variables in an existing file
```

`-A` reads the target, checks that shared dimensions match (a mismatch is an error), then updates variables, attributes and unlimited dims. Combined with `--mk_rec_dmn` (Chapter 18) it is the standard "grow a time series file" workflow.

### 19.4 Atomic writes

Every output is written to a temporary file in the destination directory first and moved into place only when complete. A command that fails halfway (bad hyperslab, full disk, Ctrl-C) **never leaves a half-written output behind** — the tests assert exactly this. Writing to an existing Zarr store refuses to destroy a directory that is not itself a Zarr store.

---

## 20. GRIB, Zarr and GeoTIFF files

**What you will learn:** what each format needs, and where the GRIB single-grid rule applies.

### 20.1 GRIB

- Needs the `grib` extra: `cfgrib` + ECMWF's `eccodes` (pip wheels or conda; see Chapter 2).
- Files are detected by extension **or** by their `GRIB` leading bytes, so operational names like `gfs.t00z.pgrb2.0p25.f246` work.
- **Command line:** a GRIB file must hold a **single grid / level type**. Multi-message files (e.g. a GFS download mixing surface and pressure levels) stop with *"GRIB file holds N different grids/level types; split it first or use the real cdo"*.
- **Viewer:** multi-type GRIB files *are* supported — all message groups are merged into one dataset; clashing dimensions get numeric suffixes (`isobaricInhPa`, `isobaricInhPa_2`, …), clashing variables are suffixed with their level type, and scalar level info is kept as a `grib_level` attribute on each variable. You can browse a whole GFS file interactively.

### 20.2 Zarr

- Read and write: a `.zarr` directory behaves like a file everywhere — `pvcdo sinfo store.zarr`, `pvcdo timmean store.zarr out.nc`, `pvcdo in.nc store.zarr` all work.
- Writing needs xarray + zarr (the `formats` extra).

### 20.3 GeoTIFF

- Read (viewer and command line) via rasterio (`formats` extra): typical CHIRPS rainfall `.tif` files open with `lon`/`lat` coordinates, nodata cells (e.g. −9999) become missing values, and latitude is sorted so maps draw north-up.
- Rotated/sheared TIFF grids are not supported.
- Bands become variables named after their descriptions (`band_1`, `band_2`, … when absent).

### 20.4 NetCDF and HDF5 details

- NetCDF-3 and NetCDF-4 (HDF5) are read through xarray when present; scipy alone handles classic NetCDF-3.
- The file type is recognised from its first bytes, not from the extension. `pvcdo ncdump -k file` prints it.
- For HDF5-based files pvcdo tries every installed reader in turn: xarray's default, `netCDF4`, `h5netcdf`, then `h5netcdf` with `phony_dims="sort"`, which also opens plain HDF5 files that carry no dimension scales (their dimensions get generated names such as `phony_dim_0`).
- If none of them can open the file, the message lists what each reader said. For an HDF5 file with no suitable reader installed it prints the command to fix that:

```bash
python -m pip install xarray netCDF4 h5netcdf h5py
```

- **Groups** (NetCDF-4 hierarchical groups) are not read — only the root group.
- **Time units** with a zone suffix, such as `seconds since 1970-01-01 00:00:00.0 0:00` (written by wgrib2) or `hours since 2000-01-01 00:00:00 +03:00`, are understood; the offset is applied.
- Non-standard calendars (`noleap`, `360_day`, `all_leap`, …) are decoded correctly for selection, statistics and concatenation (tested round-trip).
- Large variables are read **on demand**: opening a file reads the metadata and small variables only. A variable is read when an operator needs its values, and an operator that selects first (`selname`, `sellonlatbox`, a point remap) reads only what it selects.

---

# Part C — Reference

## 21. Operator reference

**What you will learn:** every CDO-style operator in one place, grouped the way you think about tasks. Run `pvcdo --operators` any time to see the same list live.

### 21.1 The statistics matrix

Most operators are a *prefix* (what to reduce over) combined with a *statistic*. One row per statistic, one column per prefix:

| Statistic | `tim`<br>(time) | `fld`<br>(lat+lon) | `zon`<br>(lon) | `mer`<br>(lat) | `vert`<br>(levels) | `ens`<br>(files) | `year` | `mon` | `day` | `ymon` | `yday` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| mean | `timmean` | `fldmean` | `zonmean` | `mermean` | `vertmean` | `ensmean` | `yearmean` | `monmean` | `daymean` | `ymonmean` | `ydaymean` |
| avg (any missing → missing) | `timavg` | `fldavg` | `zonavg` | `meravg` | `vertavg` | `ensavg` | `yearavg` | `monavg` | `dayavg` | `ymonavg` | `ydayavg` |
| min | `timmin` | `fldmin` | `zonmin` | `mermin` | `vertmin` | `ensmin` | `yearmin` | `monmin` | `daymin` | `ymonmin` | `ydaymin` |
| max | `timmax` | `fldmax` | `zonmax` | `mermax` | `vertmax` | `ensmax` | `yearmax` | `monmax` | `daymax` | `ymonmax` | `ydaymax` |
| sum | `timsum` | `fldsum` | `zonsum` | `mersum` | `vertsum` | `enssum` | `yearsum` | `monsum` | `daysum` | `ymonsum` | `ydaysum` |
| std (population) | `timstd` | `fldstd` | `zonstd` | `merstd` | `vertstd` | `ensstd` | `yearstd` | `monstd` | `daystd` | `ymonstd` | `ydaystd` |
| std1 (sample, N−1) | `timstd1` | `fldstd1` | `zonstd1` | `merstd1` | `vertstd1` | `ensstd1` | `yearstd1` | `monstd1` | `daystd1` | `ymonstd1` | `ydaystd1` |
| var (population) | `timvar` | `fldvar` | `zonvar` | `mervar` | `vertvar` | `ensvar` | `yearvar` | `monvar` | `dayvar` | `ymonvar` | `ydayvar` |
| var1 (sample, N−1) | `timvar1` | `fldvar1` | `zonvar1` | `mervar1` | `vertvar1` | `ensvar1` | `yearvar1` | `monvar1` | `dayvar1` | `ymonvar1` | `ydayvar1` |

Weighting recap: `fld*`/`mer*` are latitude-band weighted on regular grids; `zon*` and `mer*` require a regular lon/lat grid; `vert*` is unweighted; `ens*` requires identical grids and shapes. Time outputs are stamped with the last contributing time step; reduced dimensions remain with length 1.

### 21.2 Information (no output file)

| Operator | Description |
|---|---|
| `sinfo` | structure of a file in CDO's layout; reads no field data |
| `sinfon` | same, variable names in the last column |
| `info` | minimum, mean and maximum of every field, time step and level (CDO layout) |
| `infon` | same, variable names in the last column |
| `outputtab,KEY,...` | text table of values; keys `date time timestep year month day hour minute second level lon lat x y name value` |
| `showname` | list the data-variable names |
| `showtimestamp` | list every time stamp as `YYYY-MM-DDTHH:MM:SS` |
| `ntime` | number of time steps |

Outside the operator list: `pvcdo -h file` and `pvcdo ncdump` print the header of a file in ncdump layout (Chapter 12). `remapnn` and `remapbil` also accept `lon=LON_lat=LAT` (Chapter 17.1).

### 21.3 Selection and names

| Operator | Parameters | Description |
|---|---|---|
| `selname` | `VAR,...` | keep only these variables (coordinates travel along) |
| `delname` | `VAR,...` | delete these variables |
| `chname` | `OLD,NEW,...` | rename variables in pairs |
| `seltimestep` | `1,2` or `1/10[/step]` | 1-based; negative counts from the end |
| `seldate` | `YYYY-MM-DD[,YYYY-MM-DD]` | whole days, inclusive |
| `selyear` | `Y,...` or `Y1/Y2` | by year |
| `selmon` | `M,...` | by month number |
| `sellevel` | `VALUE,...` | levels by coordinate value |
| `sellevidx` | `N,...` | levels by position (1-based) |
| `sellonlatbox` | `lon1,lon2,lat1,lat2` | spatial cut; dateline-aware; works on WRF curvilinear grids |
| `maskregion` | `FILE.shp` | cells outside the shapefile polygons → missing; grid is not cut (see 13.4a) |

### 21.4 Arithmetic

| Operator | Parameters | Description |
|---|---|---|
| `addc` / `subc` / `mulc` / `divc` | `CONSTANT` | add / subtract / multiply / divide by a constant |
| `abs`, `sqr`, `sqrt`, `exp`, `ln`, `log10` | — | element-wise maths on every field |
| `add` / `sub` / `mul` / `div` | two files | binary arithmetic, paired by name (order pairing as fallback) |
| `setctomiss` | `C` | values equal to C → missing |
| `setmisstoc` | `C` | missing → C |
| `setrtomiss` | `MIN,MAX` | a value range → missing |
| `expr` | `'new=a*2;...'` | expressions; output holds only the new variables |
| `-s "new=expression"` | (option) | same engine via ncap2; keeps old variables too |

### 21.5 Combining files

| Operator | Inputs | Description |
|---|---|---|
| `cat` / `copy` | any | concatenate along the record (time) dimension |
| `mergetime` | any | concatenate **and sort by time** |
| `merge` | any | merge variables of several files into one |
| `remapbil` | `GRID` | bilinear remap to a new regular grid |
| `remapnn` | `GRID` | nearest-neighbour remap |

`GRID` is `rNXxNY` (global) or `lon0:lon1:dlon/lat0:lat1:dlat`.

---

## 22. NCO-style tool reference

**What you will learn:** all thirteen tools, their options, and the small print that differs between them. `pvcdo TOOL --help` prints a one-line summary live; unsupported options are always rejected, never ignored.

### 22.1 Common options (all tools)

| Option | Effect |
|---|---|
| `-O` | allow overwriting the output |
| `-A` | append to an existing output (dimensions must match) |
| `-h` | do not prepend an entry to the `history` attribute |
| `-4` / `-3` | force NetCDF-4 / classic NetCDF-3 output |
| `-o FILE`, `--output FILE` | output file (alternative to the last positional argument) |
| `-v VAR,...` | operate on these variables only (repeatable) |
| `-x` | with `-v`: exclude those variables instead |
| `-d dim,min[,max[,stride]]` | hyperslab: integers = 0-based indices, decimals = coordinate values, single decimal = nearest point (repeatable) |

### 22.2 The tools

| Tool | Purpose | Extra options |
|---|---|---|
| `ncks` | subset, append, print | `-m` metadata, `-M` global metadata, `-H` values (printing needs no output file), `--mk_rec_dmn DIM`, `--fix_rec_dmn DIM\|all` |
| `ncra` | average (etc.) over the record dimension of one or more files | `-y avg\|mean\|min\|max\|ttl\|total\|rms\|sdn` |
| `ncrcat` | concatenate records | — |
| `nces` | ensemble statistics across files (alias `ncea`) | `-y ...` as ncra |
| `ncecat` | stack files along a **new** record dimension | `-u NAME` (default `record`) |
| `ncdiff` | file1 − file2 | — |
| `ncbo` | binary operation between two files | `--op_typ add\|sbt\|mlt\|dvd` (or `-y`) |
| `ncwa` | (weighted) average over named dimensions — output loses those dims | `-a DIM,...`, `-w WEIGHTVAR`, `-y ...` |
| `ncflint` | weighted sum of two files | `-w W1[,W2]` (default `0.5` → `0.5,0.5`) |
| `ncrename` | rename variables (`-v`), dimensions (`-d`), attributes (`-a var@old,new`) | in place when no output is given; `.old` = optional match |
| `ncatted` | edit attributes | `-a att,var,mode,type,value` (repeatable; see Chapter 18) |
| `ncpdq` | reorder dimensions; prefix `-` reverses | `-a ORDER,...` |
| `ncap2` | arithmetic expressions | `-s "script"` (repeatable), `-v` output only new variables |

Single-input tools: `ncks`, `ncwa`, `ncpdq`, `ncap2` take exactly one input file. `ncra`/`ncrcat`/`nces`/`ncecat`/`ncdiff`/`ncbo`/`ncflint` take two or more (ncdiff/ncbo/ncflint exactly two). `ncrename`/`ncatted` edit one file, optionally writing to a second.

### 22.3 Router shortcuts for NCO-style work

Without naming the tool, the router infers it from the options: `-s` → `ncap2`; five-field `-a` → `ncatted`; shorter `-a` → `ncwa`; `--op_typ` → `ncbo`; `-u` → `ncecat`; `-w` → `ncflint`; anything else (`-v`, `-x`, `-d`, `-m`, `-M`, `-H`) → `ncks`. `-y` alone is ambiguous on purpose (it means different things per tool) and is refused with the instruction to name the tool.

---

## 23. How pvcdo differs from real CDO / NCO

Read this once — it prevents every "why is my output different?" surprise.

1. **Coverage.** Only the operators and options listed in Part C exist. Anything else stops with an error naming the closest match — pvcdo never silently ignores an option it does not know.
2. **Memory.** Variables are read when an operator needs their values, and operators that select first read only the selection. Operators that combine everything (`timmean`, `mergetime`, `ensmean` …) still hold the variables they work on in memory. A 50 GB file will not fit; select variables or a region first, or process per variable.
3. **Packed data.** Variables stored with `scale_factor`/`add_offset` (packed shorts) are decoded on read and written back **unpacked** — values are identical, files can be larger.
4. **Time stamping.** Time statistics carry the time stamp of the **last contributing time step**, not an interval midpoint.
5. **Spatial weighting.** `fld*` and `mer*` weights come from latitude on **regular** grids. Curvilinear grids (WRF) are weighted equally (with a warning). `vert*` ignores layer thickness.
6. **Remapping.** Bilinear or nearest-neighbour from a regular grid only; no conservative remapping.
7. **NetCDF groups** are not read (root group only); a **GRIB** file must hold a single grid/level type for the command line.
8. **Without xarray** only classic NetCDF-3 can be read and written. HDF5 / NetCDF-4 needs xarray plus `netCDF4` or `h5netcdf`.
9. **Information output.** `sinfo` matches CDO exactly for regular lon/lat files. `info` and `outputtab` follow CDO's layout closely but are not byte-for-byte identical (column widths, the numbering in the first column of `info`). `outputtab` writes a `#` header line and `nan` for missing values; the number of significant digits is 7 for 32-bit data. `pvcdo ncdump` follows ncdump for the header; the data section's line wrapping is close but not identical.
10. **Point remapping** takes exactly one point and picks the nearest cell separately in longitude and latitude (not by great-circle distance).
11. **In-place edits** are possible on purpose: `ncatted`/`ncrename` with a single file edit that file, and `ncap2 -O -s ... in.nc in.nc` rewrites it. Inputs are never touched implicitly.

---

## 24. Troubleshooting and FAQ

### 24.1 Messages and their fixes

| Message (abridged) | Cause and fix |
|---|---|
| `ncks: option '-r' is not supported` (when you typed `-outputtab,...` or `-remapnn,...`) | Version 1.0 read the line as an `ncks` call. In 1.1 both are operators: update |
| `'outputtab' produces no data and cannot be chained` | Version 1.0. In 1.1 a printing operator can stand anywhere in the chain |
| `remap to a point needs exactly one location` | Write one pair: `lon=38.5_lat=13.5` |
| `outputtab: unknown key 'x'` | Use one of `date time timestep year month day hour minute second level lon lat x y name value` |
| `outputtab: 'VAR' has the dimension 'lev'` | Select one value of that dimension first (`sellevidx,1`) |
| `... is an HDF5 / NetCDF-4 file. Reading it needs xarray with netCDF4 or h5netcdf` | `python -m pip install xarray netCDF4 h5netcdf h5py` |
| `cannot open FILE:` followed by one line per reader | None of the installed readers could open it. Check the file (`h5dump -H`, `ncdump -h`) and the first line of each reader's message |
| `unsupported time units` | The units are not `UNIT since DATE`. A zone suffix (` 0:00`, ` +03:00`, ` UTC`) is accepted |
| `ncdump: option '-x' is not supported` | `pvcdo ncdump` knows `-h -c -k -v -n` |
| `no such variable: NAME` (from `ncdump -v`) | Check names with `pvcdo showname file` |
| The viewer shows raw time numbers | The time units could not be decoded even after repair; use `pvcdo -h` to read the units and report them |
| The viewer takes long to open a big file | Make sure you run 1.1 (`--max-mb` default 64). Force on-demand reading with `--lazy` |
| `... exists; use -O to overwrite` | Output protection. Add `-O`, or delete the file, or pick another name |
| `'...' is not an operator or an existing file; did you mean ...?` | Typo — use the suggestion or check `pvcdo --operators` |
| `ncks: option '...' is not supported` | That NCO option is not implemented; see Chapter 22 for the supported set |
| `-y is ambiguous: name the tool` | Give the tool explicitly: `pvcdo ncra -y max ...` |
| `cannot mix attribute edits and dimension names in -a` | One command, one meaning of `-a`; split into two commands |
| `no usable time coordinate found` | The file has no CF time axis / WRF `Times`; time operators and grouping need one |
| `inputs do not hold the same variables` / `coordinate '...' differs between inputs` | Concatenation/ensemble inputs disagree; select variables first (`selname`) or fix the grid |
| `zonal and meridional statistics need a regular lon/lat grid` | `zon*`/`mer*` on curvilinear input; remap first or use `fld*` |
| `remapping needs a regular 1-D lon/lat source grid` | WRF-style 2-D coordinates cannot be remapped; see Chapter 17 |
| `GRIB file holds N different grids/level types` | Command line wants one grid type; split the file (or view it in the viewer, which merges) |
| `GRIB support needs cfgrib and the ecCodes library` | `pip install "automation-utility-scripts[grib]"` (Chapter 2) |
| `the viewer cannot start (...)` | Install the GUI extra: `pip install "automation-utility-scripts[gui]"` or re-run the installer without `--cli-only` |
| Qt "xcb" plugin error | Install the Linux system libraries from the table in Chapter 2 |
| `MP4 needs ffmpeg (not found)` | `pip install imageio-ffmpeg` or install system ffmpeg — GIF export works regardless |
| `Install the GIS extras` | `pip install "automation-utility-scripts[gis]"` for shapefile overlays |
| `cannot delete _FillValue while data are missing` | Fill missing values first (`setmisstoc`) or keep the fill value |
| `level index out of range` / `index out of range for '...'` | 1-based levels / 0-based hyperslab indices exceeded the dimension size |

### 24.2 FAQ

**Do I need CDO or NCO installed?** No. pvcdo is self-contained; the real tools are never called even if present.

**Which file types can I open?** NetCDF-3/4, Zarr stores, GRIB 1/2, and GeoTIFF. Everything the viewer opens, the operators can read.

**Will it use my whole RAM?** Operators load whole files. For huge inputs, process per variable (`selname`) or per period (`seldate`) first. The viewer alone has a lazy mode (Chapter 10).

**Does a failed command leave junk files?** No — outputs are written atomically. A command that fails or is interrupted never leaves a half-written file.

**Can I use it in scripts and cron jobs?** Yes. Exit status 0 = success, 1 = failure; `--cli-only` installs run on headless servers; `history` attributes record every command in the output files.

**How do I append to a file over months?** Make sure the target's record dimension is unlimited (`ncks --mk_rec_dmn`), then `ncrcat -A new.nc target.nc` each period.

**Why does `pvcdo a.nc b.nc` open a window instead of concatenating?** With only file names, two existing files mean "show me both". Add `-O` and a third (new) file name to concatenate: `pvcdo -O a.nc b.nc both.nc`.

---

# Appendix A — Cheat sheet

| Task | Command |
|---|---|
| Look at a file's header (ncdump style) | `pvcdo -h in.nc` |
| Look at a file's structure (CDO style) | `pvcdo sinfo in.nc` |
| Min, mean, max of every field | `pvcdo info in.nc` |
| Time series at one point | `pvcdo -outputtab,date,value -remapnn,lon=38.5_lat=13.5 in.nc > point.txt` |
| One variable at a point, with coordinates | `pvcdo cdo -selname,t2m -outputtab,date,time,lon,lat,value -remapnn,lon=38.5_lat=13.5 in.nc > t2m.txt` |
| Print some variables' values | `pvcdo ncdump -v time,X in.nc` |
| Open the viewer | `pvcdo in.nc` |
| Monthly means | `pvcdo monmean in.nc monthly.nc` |
| Long-term monthly climatology | `pvcdo ymonmean in.nc clim.nc` |
| Time mean | `pvcdo timmean in.nc mean.nc` |
| Area mean time series | `pvcdo -O fldmean -subc,273.15 -selname,t2m in.nc series.nc` |
| Cut a region | `pvcdo sellonlatbox,35,41,10,15 largeareainputfile.nc smallareaoutfile.nc` |
| Pick a period | `pvcdo seldate,2020-01-01,2020-12-31 in.nc y2020.nc` |
| Keep variables | `pvcdo selname,t2m,RAINNC in.nc two.nc` |
| WRF subset by steps | `pvcdo -v T2,RAINNC -d Time,0,23 wrfout.nc subset.nc` |
| Wind speed from WRF | `pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc` |
| Kelvin → Celsius | `pvcdo subc,273.15 in.nc celsius.nc` |
| Regrid to 1° global | `pvcdo remapbil,r360x180 in.nc regridded.nc` |
| Concatenate months | `pvcdo mergetime jan.nc feb.nc sorted.nc` |
| Ensemble mean | `pvcdo ensmean m1.nc m2.nc emean.nc` |
| Difference of two files | `pvcdo ncdiff new.nc old.nc change.nc` |
| Average over dims (NCO) | `pvcdo ncwa -O -a lat,lon in.nc point.nc` |
| Delete global history | `pvcdo ncatted -h -O -a history,global,d,, inputfile.nc outputfile.nc` |
| Set units attribute | `pvcdo ncatted -O -a units,T2,o,c,K in.nc out.nc` |
| Make T the record dimension | `pvcdo ncks -O --mk_rec_dmn T input.nc output.nc` |
| Append records to a series | `pvcdo ncrcat -A new.nc target.nc` |
| List all operators | `pvcdo --operators` |

# Appendix B — Keyboard shortcuts and toolbar

### Viewer shortcuts

| Keys | Action |
|---|---|
| `Ctrl+Right` | next frame |
| `Ctrl+Left` | previous frame |
| `Ctrl+P` | play / pause the animation |

Matplotlib toolbar (Plot tab): Home, Pan, Zoom rectangle, Back/Forward, Save — plus click-to-select points (left) and remove (right-click) on 2-D maps.

### Toolbar buttons

| Button | Chapter |
|---|---|
| Open / Add file | 4 |
| Export PNG / CSV / NetCDF | 7 |
| Export animation | 6 |
| Shapefile / Shape layers | 9 |
| Full extent | 5, 9 |
| Clear points | 8 |

### Command-line summary

```
pvcdo [file ...]                        open the viewer
pvcdo [-O] [-f nc|nc4] OPERATOR[,params] [-OPERATOR ...] infile... [outfile]
pvcdo [-O] -v VARS | -d DIM,MIN,MAX in out        subset
pvcdo [-O] in1 in2 [...] out                      concatenate records
pvcdo [-O] -a DIM,... in out                      average over dimensions
pvcdo [-O] -s "new=expression" in out             arithmetic
pvcdo [-O] -a att,var,mode,type,value in [out]    edit attributes
pvcdo ncra|nces|ncecat|ncdiff|ncbo|ncflint|ncrename|ncpdq|ncks|ncrcat|ncwa|ncatted|ncap2 ...

pvcdo -h file.nc                        header of a file, like ncdump -h
pvcdo ncdump [-h] [-c] [-v VARS] file   CDL listing (NetCDF-3, NetCDF-4, HDF5)
pvcdo sinfo|sinfon|info|infon file.nc   structure / statistics in CDO's layout
pvcdo -outputtab,KEYS -remapnn,lon=LON_lat=LAT in.nc > point.txt

pvcdo --operators          list the operators
pvcdo TOOL --help          options of one tool, e.g. pvcdo ncwa --help
```
