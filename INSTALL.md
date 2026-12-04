# Installing pvcdo

Needs Python 3.10 or newer and an internet connection. Unzip the project, open a terminal in
that folder, then follow your system below.

## Linux

```
sh install.sh              # viewer + command line
sh install.sh --cli-only   # command line only: servers, clusters, Alpine
sh install.sh --uninstall
```

No root needed. It installs into `~/.local/share/pvcdo` and links `pvcdo` into `~/.local/bin`.
If the viewer cannot be installed, the script installs the command line alone and says so.

### Viewer: system libraries

If Qt fails to load or reports a missing "xcb" plugin, install:

| Distribution | Command |
|---|---|
| Debian, Ubuntu, Mint | `sudo apt install libgl1 libegl1 libxkbcommon-x11-0 libxcb-cursor0` |
| Fedora, RHEL, Rocky, Alma | `sudo dnf install mesa-libGL mesa-libEGL libxkbcommon-x11 xcb-util-cursor` |
| Arch, Manjaro | `sudo pacman -S libglvnd libxkbcommon-x11 xcb-util-cursor` |
| openSUSE | `sudo zypper install Mesa-libGL1 Mesa-libEGL1 libxkbcommon-x11-0 libxcb-cursor0` |

### Limits

- The viewer needs a glibc-based system, glibc 2.28 or newer for older Qt releases (newer
  releases need more; pip picks one that fits). Alpine and other musl systems get the command
  line only.
- On older systems, or without Python 3.10, use conda (below).

## Windows

1. Install Python 3.10 or newer from python.org.
2. In a terminal in the project folder, run `.\install.bat`. `.\install.bat -CliOnly` and
   `.\install.bat -Uninstall` also work.
3. Open a new terminal: `pvcdo --help`. The viewer is `pvcdo-gui`.

No administrator rights needed. It installs into `%LOCALAPPDATA%\pvcdo`.

In PowerShell, quote arguments that contain commas:

```
pvcdo -O fldmean "-subc,273.15" "-selname,t2m" in.nc series.nc
pvcdo -v "T2,RAINNC" -d "Time,0,23" wrfout.nc subset.nc
```

## conda (any Linux or Windows)

```
conda env create -f environment.yml
conda activate pvcdo
```

This installs in editable mode, so keep the folder.

## pip

```
pip install .                       # command line, NetCDF
pip install ".[gui,formats,gis]"    # plus viewer, Zarr, GeoTIFF, shapefiles
pip install ".[all]"                # plus GRIB and shapefiles
```

For GRIB after using an installer script:

- Linux: `~/.local/share/pvcdo/venv/bin/pip install cfgrib eccodes`
- Windows: `%LOCALAPPDATA%\pvcdo\venv\Scripts\pip install cfgrib eccodes`

## "No module named 'geopandas'"

Shapefile overlays need the GIS packages in the same Python that runs pvcdo. Close the viewer,
run the command for your setup, then start it again.

- Linux installer: `~/.local/share/pvcdo/venv/bin/python -m pip install geopandas shapely pyproj pyogrio`
- Windows installer (PowerShell):
  `& "$env:LOCALAPPDATA\pvcdo\venv\Scripts\python.exe" -m pip install geopandas shapely pyproj pyogrio`
- conda: `conda install -c conda-forge geopandas shapely pyproj pyogrio`
- pip install from the project folder: `python -m pip install ".[gis]"`
