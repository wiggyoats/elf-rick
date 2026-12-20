#!/bin/bash
# Run the C++ port on one generated lfric_atm case and print where it stops.
#   [NP=6] probe_port_case.sh <case dir with configuration.nml> [port build dir]
# NP runs that many MPI ranks (each rank's stderr kept in rank<N>.err, since MPI_Abort can kill the ranks
# before mpiexec passes their output on).
# The case dir comes from make_rose_stem_atm_case.py (optionally patched with nml_patch.py to an analytic
# start). The run goes in <build>/survey/<case name>; the mesh is generated if reference/mesh-* lacks it.
# Runs with --reference-order, as the regression tests do, so the checksums can be compared with the Fortran's.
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
cd "$W" || exit 1
if [ "${NP:-1}" = 1 ]; then
  timeout 900 nice -n 19 "$B/gungho_model" configuration.nml --program-name=lfric_atm --reference-order > run.log 2>&1; rc=$?
else
  timeout 1800 nice -n 19 mpiexec -n "$NP" bash -c '"$0" configuration.nml --program-name=lfric_atm --reference-order > /dev/null 2> rank$OMPI_COMM_WORLD_RANK.err' "$B/gungho_model" > run.log 2>&1
  rc=$?; cat rank*.err >> run.log
fi
msg=$(grep -m1 'failed:' run.log | sed 's/.*failed: //;s/gungho_model port: //')
[ -z "$msg" ] && msg=$(grep -m1 -i 'error\|abort\|double free' run.log | cut -c1-160)
echo "$name | rc=$rc | ${msg:-ran to the end}"
