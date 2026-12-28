# Changelog

## 2.0.0.dev1
### Added
- Output format follows the file name (.nc, .tif, .grib2, .zarr); GRIB2 writing.
- Operators: seasmean and the other seas* statistics, selday, ymonadd, ymonsub, showlevel; `--version`.
- Viewer: zoom in/out, time series from dated GeoTIFF files.
- Comparison tests with CDO and NCO; regression tests.

### Changed (check your scripts)
- ncra and ncwa now average the time coordinate, as NCO does, instead of taking the last time.
- NetCDF output keeps the NetCDF flavour and compression of the first input.
- setctomiss compares exactly.

### Fixed
- Time and space statistics of large files read in slabs instead of running out of memory.
See docs/AUDIT_2.0.md.
