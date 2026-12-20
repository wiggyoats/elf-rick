#!/bin/bash
# Builds a standalone kcap test for one ported physics kernel and runs it on
# the captured Fortran calls (no CMake, so several kernels can be worked on at
# once without one unfinished file breaking another's build).
#   tools/kcap_check.sh <kernel> [more .cpp files ...] [-- kcap_tests options]
# Compiles tests/kcap_main.cpp, src/physics/kcap.cpp, the namelist reader,
# src/physics/kernels/<kernel>.cpp and the extra files with the release flags
# (-O3, -ffp-contract=off) into build/kcap/<kernel>, then runs it on
# reference/atm/scm-bomex/kcap and reference/atm/scm-bomex-rand/kcap (the same
# case with randomly perturbed theta, so the four columns differ and column
# indexing mistakes show); KCAP_CASE=<case dir> runs one case only.
set -e
P=$(cd "$(dirname "$0")/.." && pwd)
k=${1:?kernel}; shift
extra=(); opts=()
while [ $# -gt 0 ]; do
  if [ "$1" = "--" ]; then shift; opts=("$@"); break; fi
  extra+=("$1"); shift
done
mkdir -p "$P/build/kcap"
g++ -std=c++20 -O3 -DNDEBUG -ffp-contract=off -Wall -Wextra -I"$P/src" \
  "$P/tests/kcap_main.cpp" "$P/src/physics/kcap.cpp" "$P/src/infrastructure/namelist.cpp" \
  "$P/src/physics/kernels/$k.cpp" "${extra[@]}" -o "$P/build/kcap/$k"
cases=("$P/../reference/atm/scm-bomex" "$P/../reference/atm/scm-bomex-rand")
[ -n "$KCAP_CASE" ] && cases=("$KCAP_CASE")
rc=0
for CASE in "${cases[@]}"; do
  echo "--- $(basename "$CASE")"
  "$P/build/kcap/$k" --dir "$CASE/kcap" --config "$CASE/configuration.nml" --kernel "$k" "${opts[@]}" || rc=1
done
exit $rc
