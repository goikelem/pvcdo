# Compatibility matrix

Compared with CDO 2.4.0 and NCO 5.2.1 on synthetic regular grids (values, missing cells and,
for time statistics with `--timestat_date last`, dates). This is not a certification: attributes,
other grid types and most parameter combinations were not compared.

## CDO-style operators

| Operator | Status | Note |
|---|---|---|
| abs | Matched |  |
| add | Matched |  |
| addc | Matched |  |
| cat | Matched |  |
| chname | Matched |  |
| copy | Matched |  |
| dayavg | Matched |  |
| daymax | Matched |  |
| daymean | Matched |  |
| daymin | Matched |  |
| daystd | Matched |  |
| daystd1 | Matched |  |
| daysum | Matched |  |
| dayvar | Matched |  |
| dayvar1 | Matched |  |
| delname | Matched |  |
| div | Matched |  |
| divc | Matched |  |
| ensavg | Matched |  |
| ensmax | Matched |  |
| ensmean | Matched |  |
| ensmin | Matched |  |
| ensstd | Matched |  |
| ensstd1 | Matched |  |
| enssum | Matched |  |
| ensvar | Matched |  |
| ensvar1 | Matched |  |
| exp | Matched |  |
| expr | Matched |  |
| fldavg | Matched |  |
| fldmax | Matched |  |
| fldmean | Matched |  |
| fldmin | Matched |  |
| fldstd | Matched |  |
| fldstd1 | Matched |  |
| fldsum | Matched |  |
| fldvar | Matched |  |
| fldvar1 | Matched |  |
| info | Not compared |  |
| infon | Not compared |  |
| ln | Matched |  |
| log10 | Matched |  |
| maskregion | Matched | Same cells as CDO; pvcdo takes a shapefile, CDO a text polygon. |
| meravg | Matched |  |
| merge | Matched |  |
| mergetime | Matched |  |
| mermax | Matched |  |
| mermean | Matched |  |
| mermin | Matched |  |
| merstd | Matched |  |
| merstd1 | Matched |  |
| mersum | Matched |  |
| mervar | Matched |  |
| mervar1 | Matched |  |
| monavg | Matched |  |
| monmax | Matched |  |
| monmean | Matched |  |
| monmin | Matched |  |
| monstd | Matched |  |
| monstd1 | Matched |  |
| monsum | Matched |  |
| monvar | Matched |  |
| monvar1 | Matched |  |
| mul | Matched |  |
| mulc | Matched |  |
| ntime | Not compared |  |
| outputtab | Not compared |  |
| remapbil | Matched | Verified inside the source grid. One boundary cell differed on a global target. |
| remapcon | Matched | Verified on regular lon/lat grids. |
| remapnn | Matched | Verified inside the source grid. Outside it pvcdo gives missing, CDO extrapolates; halfway ties may differ. |
| seasavg | Matched |  |
| seasmax | Matched |  |
| seasmean | Matched |  |
| seasmin | Matched |  |
| seasstd | Matched |  |
| seasstd1 | Matched |  |
| seassum | Matched |  |
| seasvar | Matched |  |
| seasvar1 | Matched |  |
| seldate | Matched |  |
| selday | Matched |  |
| sellevel | Matched |  |
| sellevidx | Matched |  |
| sellonlatbox | Matched |  |
| selmon | Matched |  |
| selname | Matched |  |
| seltimestep | Matched |  |
| selyear | Matched |  |
| setctomiss | Matched |  |
| setmisstoc | Matched |  |
| setrtomiss | Matched |  |
| showlevel | Not compared |  |
| showname | Not compared |  |
| showtimestamp | Not compared |  |
| sinfo | Not compared |  |
| sinfon | Not compared |  |
| sqr | Matched |  |
| sqrt | Matched |  |
| sub | Matched |  |
| subc | Matched |  |
| timavg | Matched |  |
| timmax | Matched |  |
| timmean | Matched |  |
| timmin | Matched |  |
| timstd | Matched |  |
| timstd1 | Matched |  |
| timsum | Matched |  |
| timvar | Matched |  |
| timvar1 | Matched |  |
| vertavg | Matched |  |
| vertmax | Matched |  |
| vertmean | Matched |  |
| vertmin | Matched |  |
| vertstd | Matched |  |
| vertstd1 | Matched |  |
| vertsum | Matched |  |
| vertvar | Matched |  |
| vertvar1 | Matched |  |
| ydayavg | Matched |  |
| ydaymax | Matched |  |
| ydaymean | Matched |  |
| ydaymin | Matched |  |
| ydaystd | Matched |  |
| ydaystd1 | Matched |  |
| ydaysum | Matched |  |
| ydayvar | Matched |  |
| ydayvar1 | Matched |  |
| yearavg | Matched |  |
| yearmax | Matched |  |
| yearmean | Matched |  |
| yearmin | Matched |  |
| yearstd | Matched |  |
| yearstd1 | Matched |  |
| yearsum | Matched |  |
| yearvar | Matched |  |
| yearvar1 | Matched |  |
| ymonadd | Matched |  |
| ymonavg | Matched | With under a year of data CDO may order months differently. |
| ymonmax | Matched | With under a year of data CDO may order months differently. |
| ymonmean | Matched | With under a year of data CDO may order months differently. |
| ymonmin | Matched | With under a year of data CDO may order months differently. |
| ymonstd | Matched | With under a year of data CDO may order months differently. |
| ymonstd1 | Matched | With under a year of data CDO may order months differently. |
| ymonsub | Matched |  |
| ymonsum | Matched | With under a year of data CDO may order months differently. |
| ymonvar | Matched | With under a year of data CDO may order months differently. |
| ymonvar1 | Matched | With under a year of data CDO may order months differently. |
| zonavg | Matched |  |
| zonmax | Matched |  |
| zonmean | Matched |  |
| zonmin | Matched |  |
| zonstd | Matched |  |
| zonstd1 | Matched |  |
| zonsum | Matched |  |
| zonvar | Matched |  |
| zonvar1 | Matched |  |
| selindexbox | Matched | `sellonlatidxbox` is accepted as the same operator. |
| timcor | Matched | With one valid pair CDO gives -1; pvcdo gives missing. |
| timcovar | Matched | |
| remapdis | Matched | Inside the source grid. CDO also fills points outside it. |
| setgrid | Matched | lonlat and gaussian grid descriptions, or a NetCDF file. |
| griddes | Compared by use | Its output is accepted by CDO as a target grid. |
| showvar | Alias | Same as showname. |
| log | Alias | Same as ln. |

`spi` and `trend_mk` are PVCdo operators with no CDO counterpart; see AUDIT_2.0.md.

Requested but not implemented: setgridtype, genbil, gennn, gengrid, ymonpctl, selgrid, ninfo.

## NCO-style tools

| Tool | Compared | Not compared or unsupported |
|---|---|---|
| ncks | -d (values, stride, multi-slab), -x -v | printing, -A, record-dimension options |
| ncra | mean, ttl, -d, packed input | other -y operations |
| ncwa | -a, -w, -y ttl/max/min/rms | masks, other -y operations |
| nces / ncea | mean, max | |
| ncrcat | two files | differing time units |
| ncecat | two files | -u |
| ncdiff / ncbo | subtract, add | other --op_typ |
| ncflint | -w | -i |
| ncpdq | reverse, permute | packing and unpacking: **unsupported** |
| ncap2 | simple arithmetic | most of the ncap2 language: **unsupported** |
| ncrename | -v, -d | -a |
| ncatted | overwrite attribute | other modes |
| ncdump | covered by existing tests only | |
| nccopy | | **not implemented** (use `pvcdo -f nc4 copy`) |

`-y sdn` is a pvcdo extension; NCO 5.2.1 rejects it.
