#!/bin/bash
# Prints a Fortran source of lfric_atm annotated with how often each line ran
# in the BOMEX reference run (gcov; reference/atm/scm-bomex/coverage.txt is the
# summary). "#####" = executable but never run, "-" = not executable.
#   annotate.sh <name>      e.g. annotate.sh pc2_checks  or  annotate.sh bl_exp_kernel_mod
W=$(cd "$(dirname "$0")/../src/lfric_apps/applications/lfric_atm/working-coverage" && pwd)
cd "$W" || exit 1
g=$(find . -name "$1.gcno" | head -1)
[ -n "$g" ] || { echo "no coverage data for $1 (not compiled into lfric_atm)" >&2; exit 1; }
d=$(dirname "$g")
[ -f "$d/$1.gcda" ] || echo "!! $1 never ran in the reference run" >&2
gcov -t -o "$d" "$g" 2>/dev/null | sed '1,4d'
