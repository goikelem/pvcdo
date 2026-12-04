<div align="center">

<img src="docs/banner.svg" alt="pvcdo: view and process weather and climate data" width="100%">

[![Install and test](https://github.com/goikelem/pvcdo/actions/workflows/test.yml/badge.svg)](https://github.com/goikelem/pvcdo/actions/workflows/test.yml)
![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Linux](https://img.shields.io/badge/Linux-installer-FCC624?logo=linux&logoColor=black)
![Windows](https://img.shields.io/badge/Windows-installer-0078D6)
![GUI](https://img.shields.io/badge/GUI-Qt%20(PySide6)-41CD52?logo=qt&logoColor=white)
![CDO and NCO](https://img.shields.io/badge/CDO%20%2F%20NCO-not%20required-8E44AD)

**An interactive viewer and a command-line toolkit for NetCDF data, built with WRF users in mind.**

[🚀 Quick start](#-quick-start) •
[🖥️ Viewer](#️-viewer) •
[⌨️ Command line](#️-command-line) •
[📚 Operators](#-operator-families) •
[⚠️ Limits](#️-know-the-limits) •
[❓ FAQ](#-faq)

</div>

---

## ✨ What you get

| 🖥️ **Look** | ⌨️ **Process** | 🧩 **Stay light** |
|:---|:---|:---|
| Maps, animations and point time series in a desktop window | CDO-style operators and NCO-style tools in one `pvcdo` command | Its own Python code: no CDO or NCO installation |

```mermaid
flowchart LR
    A[("📦 NetCDF · Zarr · GRIB")] --> P{{"pvcdo"}}
    T[("🗺️ GeoTIFF · Shapefile")] --> V
    P -->|"pvcdo file.nc"| V["🖥️ Viewer"]
    P -->|"pvcdo timmean in out"| C["⌨️ Command line"]
    V --> E["🎞️ PNG · GIF · MP4 · CSV · NetCDF"]
    C --> N["💾 NetCDF · Zarr"]

    classDef data fill:#0b1f4d,stroke:#74add1,color:#fff
    classDef core fill:#8e44ad,stroke:#5e2d79,color:#fff
    classDef gui fill:#16a085,stroke:#0e6655,color:#fff
    classDef cli fill:#d35400,stroke:#873600,color:#fff
    class A,T data
    class P core
    class V,E gui
    class C,N cli
```

## 🚀 Quick start

```bash
git clone https://github.com/goikelem/pvcdo.git
cd pvcdo
```

<details open>
<summary><b>🐧 Linux</b></summary>

```bash
sh install.sh              # viewer + command line
sh install.sh --cli-only   # servers, clusters, Alpine
```

No root needed.

</details>

<details>
<summary><b>🪟 Windows</b></summary>

Install [Python 3.10 or newer](https://www.python.org/downloads/), then run:

```powershell
.\install.bat              # viewer + command line
.\install.bat -CliOnly     # command line only
```

No administrator rights needed. Open a new terminal afterwards.

</details>

<details>
<summary><b>🐍 conda (older systems)</b></summary>

```bash
conda env create -f environment.yml
conda activate pvcdo
```

</details>

<details>
<summary><b>📦 pip</b></summary>

```bash
pip install .                    # command line, NetCDF
pip install ".[gui,formats]"     # + viewer, Zarr, GeoTIFF
pip install ".[all]"             # + GRIB, shapefiles
```

</details>

Then check it:

```bash
pvcdo --help
```

📖 System libraries, uninstalling and troubleshooting: **[INSTALL.md](INSTALL.md)**

## 🖥️ Viewer

```bash
pvcdo wrfout.nc      # or just: pvcdo
```

| Feature | What it does |
|:---|:---|
| 📂 **Open** | NetCDF, GRIB, Zarr and GeoTIFF; drag and drop works |
| 🎚️ **Slice** | Pick plot dimensions, step through levels and times |
| 🎨 **Style** | Colour palettes, robust 2–98 % scaling, zoom that stays put |
| 🗺️ **Overlay** | Shapefile layers with labels and feature highlighting |
| 📈 **Probe** | Click points on the map to compare their time series |
| 💾 **Export** | PNG, PDF, SVG, CSV, NetCDF, and GIF / MP4 / PNG-sequence animations |

> [!TIP]
> `Ctrl` + `←` / `→` steps between frames. `Ctrl` + `P` plays and pauses.

GRIB needs the `grib` extra. Shapefiles need the `gis` extra.

## ⌨️ Command line

```text
pvcdo [-O] OPERATOR[,params] [-OPERATOR ...] input... output
```

### 🍳 Recipes

Click a task to see the command.

<details>
<summary>🕒 <b>Average over time</b></summary>

```bash
pvcdo timmean in.nc mean.nc
```
</details>

<details>
<summary>🌡️ <b>Area-mean series in °C (chained operators)</b></summary>

```bash
pvcdo -O fldmean -subc,273.15 -selname,t2m in.nc series.nc
```

Chains run from right to left: select, convert, then average.
</details>

<details>
<summary>📅 <b>Monthly means over a region</b></summary>

```bash
pvcdo monmean -sellonlatbox,34,43,3,15 in.nc monthly.nc
```

The box is `lon1,lon2,lat1,lat2`.
</details>

<details>
<summary>🌐 <b>Regrid to a 1° global grid</b></summary>

```bash
pvcdo remapbil,r360x180 in.nc regridded.nc
```
</details>

<details>
<summary>✂️ <b>Extract variables and time steps</b></summary>

```bash
pvcdo -v T2,RAINNC -d Time,0,23 wrfout.nc subset.nc
```
</details>

<details>
<summary>🔗 <b>Join files in time</b></summary>

```bash
pvcdo day1.nc day2.nc both.nc
```
</details>

<details>
<summary>📉 <b>Average over chosen dimensions</b></summary>

```bash
pvcdo -a lat,lon in.nc series.nc
```
</details>

<details>
<summary>💨 <b>Compute wind speed</b></summary>

```bash
pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc
```
</details>

<details>
<summary>🏷️ <b>Edit an attribute</b></summary>

```bash
pvcdo -a units,T2,o,c,K in.nc out.nc
```
</details>

> [!IMPORTANT]
> `-O` overwrites an existing output. With `pvcdo -O a.nc b.nc c.nc`, **`c.nc` is replaced** by `a` and `b` joined.

> [!NOTE]
> In PowerShell, quote arguments that contain commas: `pvcdo "timmean" "-selname,t2m" in.nc out.nc`

## 📚 Operator families

| Family | Examples |
|:---|:---|
| 🔍 Information | `sinfo` `showname` `showtimestamp` `ntime` |
| ✂️ Selection | `selname` `sellevel` `seltimestep` `selyear` `selmon` `seldate` `sellonlatbox` |
| ➗ Arithmetic | `add` `sub` `mul` `div` `addc` `mulc` `sqrt` `expr` |
| 🕒 Time statistics | `timmean` `daymax` `monsum` `yearmean` `ymonmean` |
| 🌍 Spatial statistics | `fldmean` `zonmean` `mermean` `vertmax` |
| 🎲 Ensembles | `ensmean` `ensmin` `ensstd` |
| 🔗 Combining | `merge` `mergetime` `cat` |
| 🌐 Regridding | `remapbil` `remapnn` |
| 🛠️ NCO-style tools | `ncks` `ncra` `ncrcat` `nces` `ncecat` `ncdiff` `ncbo` `ncwa` `ncflint` `ncrename` `ncatted` `ncpdq` `ncap2` |

```bash
pvcdo --operators      # the full list
pvcdo ncwa --help      # options of one tool
```

📖 Full guide: **[CLI.md](CLI.md)**

## ⚠️ Know the limits

> [!WARNING]
> pvcdo is an independent re-implementation of a **subset** of CDO and NCO. Its results have not been compared with theirs. Check important numbers before relying on them.

- No conservative remapping, `ncremap` or `ncclimo`.
- Whole files are loaded into memory by the command line.
- WRF (curvilinear) grid cells are weighted equally in field means.
- Packed variables are written back unpacked.
- The viewer is not available on Alpine and other musl-based systems.

## ❓ FAQ

<details>
<summary><b>Do I need CDO or NCO installed?</b></summary>

No. pvcdo does not use them, even if they are installed.
</details>

<details>
<summary><b>Why did the viewer open instead of joining my files?</b></summary>

All the files already existed, so nothing was overwritten. Choose a new output name, or add `-O`.
</details>

<details>
<summary><b>Qt reports a missing "xcb" plugin. What now?</b></summary>

Install the system libraries for your distribution, listed in [INSTALL.md](INSTALL.md).
</details>

<details>
<summary><b>Can I use it on a server without a display?</b></summary>

Yes. Install with `--cli-only`.
</details>

## 🤝 Contributing

Found a bug or need an operator? [Open an issue](https://github.com/goikelem/pvcdo/issues) with the command you ran and the full message.

```bash
pip install -e ".[test]"
python -m pytest
```

## 🙏 Acknowledgements

Operator names and syntax follow [CDO](https://code.mpimet.mpg.de/projects/cdo) (Max Planck Institute for Meteorology) and [NCO](https://nco.sourceforge.net/). pvcdo is not affiliated with or endorsed by either project.

<div align="center">

**Made by [Goitom Kelem](https://github.com/goikelem)** · ⭐ Star the repository if it helps you

</div>