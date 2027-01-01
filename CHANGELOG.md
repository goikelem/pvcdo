# Changelog

## 2.0.0.dev1
### Added
- `extractbymask`: mask by shapefile and crop to its extent.
- `remapdis`, `setgrid`, `griddes`, `showvar`, `log`; remap targets may be CDO grid files or NetCDF files.
- `timcor`, `timcovar`, `selindexbox` / `sellonlatidxbox`.
- `spei,SCALE[,FIRST,LAST]`, `pet_thornthwaite`, `pet_hargreaves`.
- `spi,SCALE[,FIRST,LAST]` and `trend_mk` (Theil-Sen slope, Mann-Kendall test).
- Output format follows the file name (.nc, .tif, .grib2, .zarr); GRIB2 writing.
- Operators: seasmean and the other seas* statistics, selday, ymonadd, ymonsub, showlevel; `--version`.
- Viewer: zoom in/out, time series from dated GeoTIFF files.
- Comparison tests with CDO and NCO; regression tests.

### Changed (check your scripts)
- ncra and ncwa now average the time coordinate, as NCO does, instead of taking the last time.
- NetCDF output keeps the NetCDF flavour and compression of the first input.
- setctomiss compares exactly.

### Fixed
- Area means and conservative remapping use CF cell bounds when the file has them.
- Arithmetic no longer crashes on files with scalar variables, and CDO-style operators no longer change them.
- mergetime, cat, ncrcat and ncra over large files no longer load everything into memory.
- Statistics of large non-float32 variables no longer reload the whole variable after streaming.
- A result equal to the input's missing-value code is no longer read back as missing.
- Arithmetic and selections on large files are written in slabs.
- Time and space statistics of large files read in slabs instead of running out of memory.
See docs/AUDIT_2.0.md.
