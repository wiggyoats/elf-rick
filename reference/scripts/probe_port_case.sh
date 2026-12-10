#!/bin/bash
# Run the C++ port on one generated lfric_atm case and print where it stops.
#   probe_port_case.sh <case dir with configuration.nml> [port build dir]
# The case dir comes from make_rose_stem_atm_case.py (optionally patched with nml_patch.py to an analytic
# start). The run goes in <build>/survey/<case name>; the mesh is generated if reference/mesh-* lacks it.
# Prints "<case> | rc=<exit code> | <first refusal or error, or 'ran to the end'>".
R=$(cd "$(dirname "$0")/.." && pwd)
B=${2:-$R/../port/build/thr}
src=$1; name=$(basename "$src"); W=$B/survey/$name
mkdir -p "$W"; ln -sfn "$R/src/lfric_apps/applications/lfric_atm/metadata" "$B/survey/metadata"
cp "$src/configuration.nml" "$W/"
mesh=$(grep -m1 -o "file_prefix='[^']*'" "$W/configuration.nml" | cut -d"'" -f2); mesh=${mesh##*/}
[ -f "$R/mesh-${mesh#mesh_}/$mesh.nc" ] || nice -n 19 bash "$R/scripts/make_rose_stem_mesh.sh" "${mesh#mesh_}" >/dev/null 2>&1
cp "$R/mesh-${mesh#mesh_}/$mesh.nc" "$W/" 2>/dev/null || { echo "$name | no mesh $mesh"; exit; }
sed -i "s|file_prefix='[^']*'|file_prefix='$mesh'|" "$W/configuration.nml"
cp "$R/atm/scm-bomex/iodef.xml" "$W/"; ln -sfn "$R/src/socrates/data/spectra/ga9" "$W/spec"
sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$W/configuration.nml"
cd "$W" && timeout 900 nice -n 19 "$B/gungho_model" configuration.nml --program-name=lfric_atm > run.log 2>&1; rc=$?
msg=$(grep -m1 'failed:' run.log | sed 's/.*failed: //;s/gungho_model port: //')
[ -z "$msg" ] && msg=$(grep -m1 -i 'error\|abort\|double free' run.log | cut -c1-160)
echo "$name | rc=$rc | ${msg:-ran to the end}"
