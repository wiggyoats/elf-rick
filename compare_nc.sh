#!/bin/bash
# usage: compare_nc.sh [-h] <fortran.nc> <port.nc>
# With -h only the header is compared (dimensions, variables, attributes), not the values: for a file whose values
# tools (compare_nc_bits) compare bitwise, as NaNs cannot be compared by their text.
# Compares two NetCDF files value for value (full precision) and attribute
# for attribute. Ignored: the creation time stamp, the file's UUID and the
# value of the UGRID topology variable Mesh2d. XIOS never writes that value
# and the variable has no fill value, so each read returns whatever memory the
# library hands back (two ncdumps of one file disagree).
dump_opts=(-p 9,17)
if [ "$1" = "-h" ]; then dump_opts=(-h -p 9,17); shift; fi
filter() { ncdump "${dump_opts[@]}" "$1" | sed -e '/:timeStamp = /d' -e '/:uuid = /d' -e 's/^ Mesh2d = -\?[0-9]* ;$/ Mesh2d = _ ;/' -e '1d'; }
if diff <(filter "$1") <(filter "$2") > /dev/null; then
  echo "NetCDF: IDENTICAL ($(ncdump -h "$2" | grep -c '(time,') time-dependent variables)"
else
  echo "NetCDF: DIFFERENT"; diff <(filter "$1") <(filter "$2") | head -20; exit 1
fi
