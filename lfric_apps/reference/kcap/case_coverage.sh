#!/bin/bash
# Runs the coverage build of lfric_atm on one reference case and keeps its gcov tree in
# reference/coverage/<case> (the .gcno files from the coverage working tree plus this run's .gcda).
#   case_coverage.sh <case dir under reference/atm>   (e.g. scm-bomex, glob-gal10-glomap)
#   COV_ALSO="<case> ..." case_coverage.sh <name> <case>: also runs those cases into the same counts, so the
#   tree reference/coverage/<name> holds the union (lines run by any of them).
# Then COVCASE=<case> annotate_case.sh <file stem>.
set -e
R=$(cd "$(dirname "$0")/.." && pwd)
if [ -n "$COV_ALSO" ]; then name=$1; shift; else name=$1; [ -d "$R/atm/$name" ] || name=scm-${1#scm-}; fi
first=$1; [ -d "$R/atm/$first" ] || first=scm-${1#scm-}   # any case under reference/atm; a bare SCM name gets scm-
G=$R/coverage/$name.gcda-tmp
W=$(realpath "$R/src/lfric_apps/applications/lfric_atm/working-coverage")   # (src may be a link; gcda paths are real)
rm -rf "${G:?}"; mkdir -p $G
ln -sfn ../src/lfric_apps/applications/lfric_atm/metadata $R/atm/metadata 2>/dev/null || true
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$R/install/shumlib/lib:$LD_LIBRARY_PATH
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 GCOV_PREFIX=$G GCOV_PREFIX_STRIP=0
for c in $first $COV_ALSO; do
  C=$R/atm/$c; T=$R/atm/.cov-$c
  rm -rf "${T:?}"; mkdir -p $T; cp $C/configuration.nml $C/*.nc $T/; for l in spec lut precalc dump fastj; do [ -e $C/$l ] && cp -P $C/$l $T/; done; [ -d $C/ancil ] && ln -s $C/ancil $T/ancil; true
  cp $R/src/lfric_apps/applications/lfric_atm/example/iodef.xml $T/
  grep -q 'lfric_cosp\|read_lfric_fd_dump_field_group\|id="lfric_comorph"' $C/iodef.xml && cp $C/iodef.xml $T/   # the COSP case samples its COSP diagnostics through its own iodef; the start-dump case reads the dump's fields through its; the optional CoMorph outputs (coma9-opt-out)
  sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' $T/iodef.xml
  (cd $T && $R/install/lfric_atm.coverage configuration.nml > run.log 2>&1)
  rm -rf "${T:?}"
done
# gcno files from the working tree, gcda files from this run, side by side
rm -rf $R/coverage/$name; mkdir -p $R/coverage/$name
(cd $W && find . -name "*.gcno" | cpio -pdm --quiet $R/coverage/$name)
(cd $G$W && find . -name "*.gcda" | cpio -pdm --quiet $R/coverage/$name)
# the Fortran sources beside them (gcov reads them), as links
(cd $W && find . -name "*.f90" | while read f; do mkdir -p "$R/coverage/$name/$(dirname "$f")"; ln -sf "$W/$f" "$R/coverage/$name/$f"; done)
rm -rf "${G:?}"
echo "coverage tree in reference/coverage/$name"
