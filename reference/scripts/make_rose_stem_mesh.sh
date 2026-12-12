#!/bin/bash
# Generate a rose-stem mesh (its opt in lfric_apps/rose-stem/app/mesh) with
# LFRic's own generators: make_rose_stem_mesh.sh <resolution>, e.g. BiP300x8-1000x2000.
# The mesh goes to reference/mesh-<resolution>/mesh_<resolution>.nc.
set -e
H=$(cd "$(dirname "$0")/.." && pwd)
R=$1; D=$H/mesh-$R
mkdir -p "$D"
python3 -I "$H/scripts/rose_app_to_namelist.py" "$H/src/lfric_apps/rose-stem/app/mesh" "$R" |
  sed "s/\$OUTPUT_FILE_PREFIX/mesh_$R/" > "$D/mesh_generation.nml"
# (the opt's [env] mesh_generator wins: spherical LAMs such as seuk_MG use the planar generator)
O=$H/src/lfric_apps/rose-stem/app/mesh/opt/rose-app-$R.conf
if grep -q '^mesh_generator=Planar' "$O" 2>/dev/null || grep -q "geometry='planar'" "$D/mesh_generation.nml"; then
  G=planar_mesh_generator; else G=cubedsphere_mesh_generator; fi
cd "$D" && HWLOC_COMPONENTS=-gl "$H/src/lfric_core/mesh_tools/bin/$G" mesh_generation.nml > gen.log 2>&1
ls "$D/mesh_$R.nc"
