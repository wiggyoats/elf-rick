#!/bin/bash
# Sets up a Fortran lfric_atm reference run directory under reference/atm from
# the canned example in lfric_apps (the BOMEX single-column case), with the two
# run-configuration changes used for every reference here: no XIOS server
# process (using_server false) and no diagnostic files (write_diag false;
# the serial-NetCDF XIOS cannot write UGRID). The model reads ../metadata, so
# reference/atm/metadata links to the app's metadata directory.
#   make_atm_case.sh <name>     then run:  scripts/run_atm.sh <name> [binary]
source "$(dirname "$0")/env.sh"
name=${1:?case name}
A=$R/atm; mkdir -p "$A/$name"
ln -sfn ../src/lfric_apps/applications/lfric_atm/metadata "$A/metadata"
cp "$R/src/lfric_apps/applications/lfric_atm/example/"{configuration.nml,iodef.xml,mesh_BiP2x2-50000x50000.nc} "$A/$name/"
sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' "$A/$name/iodef.xml"
sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$A/$name/configuration.nml"
