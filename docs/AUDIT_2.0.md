# PVCdo 2.0 audit, test and benchmark report (development release 2.0.0.dev1)

## Scope
Phases I to III of the v2.0 specification, plus output formats and viewer requests from the earlier
round. The CLI, I/O, operator, NCO, GeoTIFF, shapefile and viewer code was read and/or exercised.
`pvcdo_dump`, `pvcdo_table`, `pvcdo_text`, `pvcdo_info` and the Windows scripts were not audited in detail.

## Fixed findings

| Severity | Where | Problem and cause | Fix |
|---|---|---|---|
| Critical | pvcdo_io.write (no netCDF4) | Wrong values, no error: SciPy places scalars after record variables | Own SciPy writer with correct order; unlimited dimension kept |
| High | pvcdo_ops._align | `sub a -timmean a` and other single-step operands crashed | Broadcast size-1 dimensions |
| High | pvcdo_ops.reduce_array, reduce_stored | Out of memory on large files: whole variable plus several float64 copies | Read in slabs with running totals; block-wise reduction |
| High | pvcdo_nco.compute | ncra/ncwa took the last time; NCO averages it | Mean time coordinate |
| High | pvcdo_ops.reduce_data | time_bnds after a time statistic covered only the last step | Bounds span the period (CDO) or are averaged (NCO) |
| Medium | pvcdo_nco ncwa -w | A missing weight made the whole result missing | Cell is skipped, as NCO |
| Medium | pvcdo_nco.subset | Repeated -d on one dimension applied one after another | Slabs are combined |
| Medium | vertstd, vertvar | A 2-D field passed through unchanged, looking like a spread | 0 (or missing for n-1), as CDO |
| High | pvcdo_io.encode | A real result equal to the input's missing-value code was read back as missing | A safe fill value is used when they collide |
| High | pvcdo_ops, pvcdo_io | Arithmetic on large files built full-size copies in memory | Computed and written in slabs |
| High | pvcdo_ops.binary, map_fields | With a scalar variable such as `crs`, `sub` and similar crashed and `mulc` changed the scalar (present in the uploaded code) | CDO-style operators leave scalars unchanged; NCO tools operate on them, as NCO does |
| High | pvcdo_ops.area_weights, _conservative | CF cell bounds ignored: area means differed from CDO by up to 24% on a test grid with uneven bounds | Bounds used when present |
| Medium | setctomiss | Tolerance removed values near the constant | Exact comparison |
| Medium | pvcdo_io time handling | `months since`, `years since`, Julian calendar rejected | Supported |
| Medium | pvcdo_io.write | NetCDF-3 became NetCDF-4; compression was dropped | Flavour and zlib of the first input kept |

`ncwa -a lat,lon` itself and `pvcdo -O -a lat,lon` (which runs ncwa; it is not CDO syntax) were
correct for all records.

## Open findings (not fixed)

| Severity | Where | Problem | Proposed solution |
|---|---|---|---|
| High | pvcdo_io, pvcdo_ops | Statistics, arithmetic, selections and joining in time (mergetime, cat, ncrcat, ncra) stream. nces, ncecat, merge, expr, SPI, SPEI, trends, and GeoTIFF, GRIB and Zarr output still hold whole variables; so do input files below 100,000 values each | Stream those too |
| Medium | pvcdo_io.decode_plan | Packed integers are written unpacked as float64 (larger files) | Keep or re-apply packing |
| Medium | pvcdo_io | Chunk sizes are not preserved | Carry chunking into the encoding |
| Medium | pvcdo_ops.reduce_data | No time_bnds are created when the input has none | Add bounds, as CDO does |
| Low | pvcdo_ops.area_weights | Longitude bounds are not used for area means (matters only for uneven longitude spacing) | Two-dimensional weights |
| Low | period statistics | Date is the last step; CDO's default is the middle | Documented; `--timestat_date` option |

Missing operators are listed in COMPATIBILITY.md.

## Test results
- Uploaded code: 49 passed with netCDF4; 3 failed without it (the SciPy writer).
- This release: 216 passed (Python 3.12, fresh virtual environment with declared dependencies, Linux).
- Without netCDF4/h5netcdf: 86 passed; 4 test groups that need netCDF4 are skipped. mergetime, monsum, ncra,
  mulc, anomaly subtraction and copy on NetCDF-3 files with a scalar matched NumPy.
- The SPI and trend comparisons need `pip install climate-indices pymannkendall`; otherwise they are skipped.
- Linux installer: `install.sh --cli-only` installed and ran in an empty HOME.
- Not run: Windows, Conda, Debian, viewer on a real display, the full installer with the viewer, real datasets.

## Benchmark
Synthetic 724 MB file (730 x 361 x 720, float32), one run each, shared container. Indicative only.

| Command | Uploaded algorithm | This release | CDO 2.4.0 |
|---|---|---|---|
| timmean | killed, about 3.9 GB | 4.6 s, 373 MB | 0.6 s, 72 MB |
| fldmean | killed, about 3.9 GB | 3.5 s, 352 MB | 0.6 s, 75 MB |
| monsum | 3.6 s, 418 MB | 2.2 s, 319 MB | 0.4 s, 90 MB |

Doubling the file to 1460 steps (1.5 GB) left peak memory unchanged: timmean 373 MB, fldmean 352 MB.
The file was uncompressed; compressed files were not benchmarked.

Streamed arithmetic on the 724 MB file (values agree with CDO within 1e-4):

| Command | Time | Peak memory |
|---|---|---|
| sub a -timmean a | 8.5 s | 404 MB |
| ymonsub a -ymonmean a | 8.3 s | 422 MB |
| mulc,86400 | 3.2 s | 357 MB |
| fldmean -sub a -timmean a | 8.8 s | 374 MB |

Joining ten files (498 MB in all; values agree with CDO within 1e-3):

| Command | Time | Peak memory with HDF5's default cache | With 4 MB cache |
|---|---|---|---|
| mergetime | 2.2 s | 769 MB | 258 MB |

Commands with more than four input files use the 4 MB cache.

## Not started
Phases IV (rest) to X of the specification: remaining operators, reprojection and zonal statistics,
seasonal and modified Mann-Kendall, FAO-56 Penman-Monteith, regression, correlation, EOF, Dask, new GUI features,
dependency diagnostics.

## Climate tools (first part of Phase VII)
`spi` matched climate_indices 3.4.1 (scales 1, 3, 6, 9, 12; two baselines; 15% zeros) within 1e-6,
except months that are always dry (missing here, -3.09 there). `trend_mk` matched pymannkendall 1.4.3
(slope, p, Z, tau, with ties) and SciPy's Theil-Sen slope. Both load the whole input into memory.
Neither was checked on real station or satellite data.

`spei` (scales 1, 3, 6, 12; two baselines), `pet_thornthwaite` and `pet_hargreaves` (latitudes -35 to 52)
matched the R package SPEI 1.9.0, built from the CRAN mirror, on synthetic series. Differences by design:
PVCdo limits SPEI to +/-3.09. When nearly all baseline values of a calendar month are identical, the
fit is unstable and the index is not meaningful. The R comparison tests are skipped without R and SPEI.
