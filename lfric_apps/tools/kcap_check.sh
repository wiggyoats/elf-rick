#!/bin/bash
# Builds a standalone kcap test for one ported physics kernel and runs it on
# the captured Fortran calls (no CMake, so several kernels can be worked on at
# once without one unfinished file breaking another's build).
#   tools/kcap_check.sh <kernel> [more .cpp files ...] [-- kcap_tests options]
# Compiles tests/kcap_main.cpp, the kcap harness (lfric_core support/kcap.cpp and
# interfaces/physics_schemes_interface/kcap/kcap_sites.cpp), the namelist reader,
# interfaces/*/kernel/<kernel>.cpp and the extra files with the release flags
# (-O3, -ffp-contract=off) into build/kcap/<kernel>, then runs it on
# reference/atm/scm-bomex/kcap and reference/atm/scm-bomex-rand/kcap (the same
# case with randomly perturbed theta, so the four columns differ and column
# indexing mistakes show); KCAP_CASE=<case dir> runs one case only.
set -e
P=$(cd "$(dirname "$0")/.." && pwd)
C=${LFRIC_CORE_DIR:-$P/../lfric_core}; X=$(cd "$P/.." && pwd)
k=${1:?kernel}; shift
extra=(); opts=()
while [ $# -gt 0 ]; do
  if [ "$1" = "--" ]; then shift; opts=("$@"); break; fi
  extra+=("$1"); shift
done
mkdir -p "$P/build/kcap"
kf=$(ls "$P"/interfaces/*/kernel/"$k".cpp | head -1)
g++ -std=c++20 -O3 -DNDEBUG -ffp-contract=off -Wall -Wextra -I"$P" -I"$C" -I"$X/jules" -I"$X/socrates" -I"$X/ukca" -I"$X/casim" \
  "$P/tests/kcap_main.cpp" "$C/support/kcap.cpp" "$P/interfaces/physics_schemes_interface/kcap/kcap_sites.cpp" \
  "$C/infrastructure/namelist.cpp" "$kf" "${extra[@]}" -o "$P/build/kcap/$k"
cases=("$P/reference/atm/scm-bomex" "$P/reference/atm/scm-bomex-rand")
[ -n "$KCAP_CASE" ] && cases=("$KCAP_CASE")
rc=0
for CASE in "${cases[@]}"; do
  echo "--- $(basename "$CASE")"
  "$P/build/kcap/$k" --dir "$CASE/kcap" --config "$CASE/configuration.nml" --kernel "$k" "${opts[@]}" || rc=1
done
exit $rc
