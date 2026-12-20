#!/bin/bash
# Runs install/lfric_atm.dbg (build_lfric_atm_dbg.sh) on reference/atm/<case> in a scratch copy, writing the
# argument dumps to <out>.   run_lfric_atm_dbg.sh <case> <out>
source "$(dirname "$0")/env.sh"
name=${1:?case name}; out=$(realpath -m "${2:?dump file}")
C=$R/atm/$name; T=$R/atm/.dbg-$name
rm -rf "${T:?}"; mkdir -p "$T"
cp "$C/configuration.nml" "$C"/*.nc "$T/" 2>/dev/null
[ -e "$C/spec" ] && cp -P "$C/spec" "$T/"
cp "$R/src/lfric_apps/applications/lfric_atm/example/iodef.xml" "$T/"
sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' "$T/iodef.xml"
ln -sfn ../src/lfric_apps/applications/lfric_atm/metadata "$R/atm/metadata"
cd "$T" || exit 1
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$R/install/shumlib/lib:$LD_LIBRARY_PATH
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1
F2C_DBG_FILE="$out" "$R/install/lfric_atm.dbg" configuration.nml > run.log 2>&1 || { tail run.log; exit 1; }
cmp lfric_atm-checksums.txt "$C/lfric_atm-checksums.txt" || echo "dbg run checksums differ from the reference"
[ -z "$F2C_DBG_KEEP" ] && cd "$R" && rm -rf "${T:?}"
ls -la "$out"
