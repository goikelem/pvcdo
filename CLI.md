# pvcdo command line

pvcdo does its own processing. CDO and NCO are not needed, and are not used if installed.

```
  pvcdo [file ...]                        open the viewer
  pvcdo [-O] [-f nc|nc4] OPERATOR[,params] [-OPERATOR ...] infile... [outfile]
  pvcdo [-O] -v VARS | -d DIM,MIN,MAX in out        subset
  pvcdo [-O] in1 in2 [...] out                      concatenate records
  pvcdo [-O] -a DIM,... in out                      average over dimensions
  pvcdo [-O] -s "new=expression" in out             arithmetic
  pvcdo [-O] -a att,var,mode,type,value in [out]    edit attributes

Other tools are called by name:
  pvcdo ncra|nces|ncecat|ncdiff|ncbo|ncflint|ncrename|ncpdq ...

  pvcdo --operators          list the operators
  pvcdo TOOL --help          options of one tool, e.g. pvcdo ncwa --help
```

See [INSTALL.md](INSTALL.md) to install. `python pvcdo.py ...` also works without installing.

## Examples

```
pvcdo timmean in.nc mean.nc
pvcdo -O fldmean -subc,273.15 -selname,t2m in.nc series.nc
pvcdo monmean -sellonlatbox,34,43,3,15 in.nc monthly.nc
pvcdo -O maskregion,region.shp in.nc masked.nc
pvcdo remapbil,r360x180 in.nc regridded.nc
pvcdo -v T2,RAINNC -d Time,0,23 wrfout.nc subset.nc
pvcdo day1.nc day2.nc both.nc
pvcdo -a lat,lon in.nc series.nc
pvcdo -s "wspd=sqrt(U10^2+V10^2)" wrfout.nc wind.nc
pvcdo -a units,T2,o,c,K in.nc out.nc
```

## How pvcdo chooses

- An operator name (`timmean`, `-subc,273.15`) selects that operator.
- `-s` is arithmetic. `-a` with five fields (`att,var,mode,type,value`) edits attributes;
  otherwise `-a` averages over dimensions. To delete an attribute write `-a units,T2,d,,`.
- Other options (`-v`, `-d`, `-x`, `-m`) subset or print.
- File names only: three or more, ending in a new `.nc`/`.nc4`/`.cdf`/`.zarr` file, are concatenated.
  If every file exists they open in the viewer; add `-O` to overwrite the last one instead.
- `-O` allows overwriting. Without it an existing output is an error.

## How results can differ from real CDO / NCO

- `maskregion` reads plain lon/lat `.shp` files itself; projected shapefiles, GeoJSON and GeoPackage need geopandas.
- It covers the lists below only. Anything else stops with an error.
- Whole files are loaded into memory.
- Packed variables (scale_factor / add_offset) are written back unpacked.
- Time statistics are stamped with the last contributing time step.
- `fld*` and `mer*` weights come from latitude on regular grids. Curvilinear grids (WRF) are
  weighted equally. `vert*` ignores layer thickness.
- Remapping is bilinear or nearest neighbour from a regular grid. There is no conservative remapping.
- NetCDF groups are not read.
- GRIB (needs cfgrib): level types are combined; the valid time becomes the `time` dimension.
- GeoTIFF (needs rasterio): a date such as `2001.01.22` in the file name becomes the time step.
  Output is NetCDF or Zarr, never GeoTIFF or GRIB.
- Without xarray only classic NetCDF-3 can be read and written.

## Operators

```
  abs            abs of every value
  add            add two files
  addc           addc,CONSTANT
  cat            concatenate in time
  chname         chname,OLD,NEW,...
  copy           copy / concatenate in time
  dayavg         day avg
  daymax         day max
  daymean        day mean
  daymin         day min
  daystd         day std
  daystd1        day std1
  daysum         day sum
  dayvar         day var
  dayvar1        day var1
  delname        delname,VAR,...
  div            div two files
  divc           divc,CONSTANT
  ensavg         avg across files
  ensmax         max across files
  ensmean        mean across files
  ensmin         min across files
  ensstd         std across files
  ensstd1        std1 across files
  enssum         sum across files
  ensvar         var across files
  ensvar1        var1 across files
  exp            exp of every value
  expr           expr,'new=a*2;...'  (output holds only the new variables)
  fldavg         avg over the horizontal field
  fldmax         max over the horizontal field
  fldmean        mean over the horizontal field
  fldmin         min over the horizontal field
  fldstd         std over the horizontal field
  fldstd1        std1 over the horizontal field
  fldsum         sum over the horizontal field
  fldvar         var over the horizontal field
  fldvar1        var1 over the horizontal field
  info           structure of a file
  ln             ln of every value
  log10          log10 of every value
  maskregion     maskregion,SHAPEFILE: cells outside the polygons -> missing
  meravg         meridional avg
  merge          merge variables of several files
  mergetime      merge files and sort by time
  mermax         meridional max
  mermean        meridional mean
  mermin         meridional min
  merstd         meridional std
  merstd1        meridional std1
  mersum         meridional sum
  mervar         meridional var
  mervar1        meridional var1
  monavg         mon avg
  monmax         mon max
  monmean        mon mean
  monmin         mon min
  monstd         mon std
  monstd1        mon std1
  monsum         mon sum
  monvar         mon var
  monvar1        mon var1
  mul            mul two files
  mulc           mulc,CONSTANT
  ntime          number of time steps
  remapbil       remapbil,GRID: bilinear (GRID = rNXxNY or lon0:lon1:d/lat0:lat1:d)
  remapnn        remapnn,GRID: nearest neighbour
  seldate        seldate,YYYY-MM-DD[,YYYY-MM-DD]  (whole days)
  sellevel       sellevel,VALUE,...
  sellevidx      sellevidx,N,...  (1-based)
  sellonlatbox   sellonlatbox,lon1,lon2,lat1,lat2
  selmon         selmon,M,...
  selname        selname,VAR,...
  seltimestep    seltimestep,1,2 or 1/10[/step]  (1-based, negative from end)
  selyear        selyear,Y,... or Y1/Y2
  setctomiss     setctomiss,C: C -> missing
  setmisstoc     setmisstoc,C: missing -> C
  setrtomiss     setrtomiss,MIN,MAX: range -> missing
  showname       list variable names
  showtimestamp  list time stamps
  sinfo          structure of a file
  sqr            sqr of every value
  sqrt           sqrt of every value
  sub            sub two files
  subc           subc,CONSTANT
  timavg         avg over time
  timmax         max over time
  timmean        mean over time
  timmin         min over time
  timstd         std over time
  timstd1        std1 over time
  timsum         sum over time
  timvar         var over time
  timvar1        var1 over time
  vertavg        avg over levels (unweighted)
  vertmax        max over levels (unweighted)
  vertmean       mean over levels (unweighted)
  vertmin        min over levels (unweighted)
  vertstd        std over levels (unweighted)
  vertstd1       std1 over levels (unweighted)
  vertsum        sum over levels (unweighted)
  vertvar        var over levels (unweighted)
  vertvar1       var1 over levels (unweighted)
  ydayavg        yday avg
  ydaymax        yday max
  ydaymean       yday mean
  ydaymin        yday min
  ydaystd        yday std
  ydaystd1       yday std1
  ydaysum        yday sum
  ydayvar        yday var
  ydayvar1       yday var1
  yearavg        year avg
  yearmax        year max
  yearmean       year mean
  yearmin        year min
  yearstd        year std
  yearstd1       year std1
  yearsum        year sum
  yearvar        year var
  yearvar1       year var1
  ymonavg        ymon avg
  ymonmax        ymon max
  ymonmean       ymon mean
  ymonmin        ymon min
  ymonstd        ymon std
  ymonstd1       ymon std1
  ymonsum        ymon sum
  ymonvar        ymon var
  ymonvar1       ymon var1
  zonavg         zonal avg
  zonmax         zonal max
  zonmean        zonal mean
  zonmin         zonal min
  zonstd         zonal std
  zonstd1        zonal std1
  zonsum         zonal sum
  zonvar         zonal var
  zonvar1        zonal var1
```

## Tools

```
ncks: subset, append, print
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -m -M -H --mk_rec_dmn ARG --fix_rec_dmn ARG

ncra: average (etc.) over records of one or more files
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -y ARG

ncrcat: concatenate records
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG

nces: ensemble statistics (alias: ncea)
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -y ARG

ncecat: stack files along a new record dimension
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -u ARG

ncdiff: file1 - file2
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG

ncbo: add, sbt, mlt, dvd
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG --op_typ ARG -y ARG

ncwa: (weighted) average over dimensions
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -a ARG -w ARG -y ARG

ncflint: weighted sum of two files
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -w ARG

ncrename: rename variables, dimensions, attributes
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -d ARG -a ARG

ncatted: edit attributes
options: -O -A -h -4 -3 -o ARG --output ARG -a ARG

ncpdq: reorder or reverse dimensions
options: -O -A -h -4 -3 -o ARG --output ARG -v ARG -x -d ARG -a ARG

ncap2: arithmetic expressions
options: -O -A -h -4 -3 -o ARG --output ARG -s ARG -v
```

## Looking at files and extracting points (CDO/ncdump compatible)

```bash
pvcdo -h file.nc                    # header, like ncdump -h  (NetCDF-3, NetCDF-4, HDF5)
pvcdo ncdump -v time,X file.nc      # header + selected variables;  -c = coordinate variables,  -k = file kind
pvcdo sinfo file.nc                 # structure, in CDO's layout (reads no field data, so it is quick)
pvcdo sinfon file.nc                # same, variable names instead of parameter IDs
pvcdo info file.nc                  # min / mean / max for every field and time step (also infon)

# time series at one point, to a text file
pvcdo -outputtab,date,value -remapnn,lon=38.5_lat=13.5 input.nc > point.txt
pvcdo cdo -selname,t2m -outputtab,date,time,lon,lat,value -remapnn,lon=38.5_lat=13.5 input.nc > t2m.txt
```

`outputtab` keys: `date time timestep year month day hour minute second level lon lat x y name value`.
The first line starts with `#` and names the columns. Missing values are written as `nan`.
An operator that only prints (`outputtab`, `sinfo`, ...) may be written anywhere in the chain; it is
applied last. `remapnn`/`remapbil` accept a single point as `lon=LON_lat=LAT`.
Files are read on demand: a point is extracted by reading only the few cells it needs.

HDF5: NetCDF-4 files work through `netCDF4` or `h5netcdf`; plain HDF5 files without dimension
scales are opened with `h5netcdf` (`phony_dims="sort"`). Install with
`pip install netCDF4 h5netcdf h5py`.

Time units that carry a zone suffix, such as `seconds since 1970-01-01 00:00:00.0 0:00` (wgrib2), are accepted.
