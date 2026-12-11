#!/bin/bash
# Runs the coverage build of lfric_atm on one reference case and keeps its gcov tree in
# reference/coverage/<case> (the .gcno files from the coverage working tree plus this run's .gcda).
#   case_coverage.sh <case dir under reference/atm>   (e.g. scm-bomex, glob-gal10-glomap)
# Then COVCASE=<case> annotate_case.sh <file stem>.
set -e
R=$(cd "$(dirname "$0")/.." && pwd)
name=$1; [ -d "$R/atm/$name" ] || name=scm-${1#scm-}   # any case under reference/atm; a bare SCM name gets scm-
C=$R/atm/$name; T=$R/atm/.cov-$name; G=$R/coverage/$name.gcda-tmp
W=$(realpath "$R/src/lfric_apps/applications/lfric_atm/working-coverage")   # (src may be a link; gcda paths are real)
rm -rf $T $G; mkdir -p $T $G; cp $C/configuration.nml $C/*.nc $T/; [ -e $C/spec ] && cp -P $C/spec $T/
cp $R/src/lfric_apps/applications/lfric_atm/example/iodef.xml $T/
sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' $T/iodef.xml
ln -sfn ../src/lfric_apps/applications/lfric_atm/metadata $R/atm/metadata 2>/dev/null || true
cd $T
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$R/install/shumlib/lib:$LD_LIBRARY_PATH
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 GCOV_PREFIX=$G GCOV_PREFIX_STRIP=0
$R/install/lfric_atm.coverage configuration.nml > run.log 2>&1
# gcno files from the working tree, gcda files from this run, side by side
rm -rf $R/coverage/$name; mkdir -p $R/coverage/$name
(cd $W && find . -name "*.gcno" | cpio -pdm --quiet $R/coverage/$name)
(cd $G$W && find . -name "*.gcda" | cpio -pdm --quiet $R/coverage/$name)
# the Fortran sources beside them (gcov reads them), as links
(cd $W && find . -name "*.f90" | while read f; do mkdir -p "$R/coverage/$name/$(dirname "$f")"; ln -sf "$W/$f" "$R/coverage/$name/$f"; done)
rm -rf $G $T
echo "coverage tree in reference/coverage/$name"
