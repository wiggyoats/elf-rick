#!/bin/bash
# Like annotate.sh, but for one single-column case: COVCASE=<case, e.g. coma9_bomex or scm-coma9_bomex>
#   COVCASE=coma9_bomex annotate_case.sh <file stem>
# Reads reference/coverage/scm-<case>, made by case_coverage.sh. f2c_soc.py's SOC_ANNOTATE can point here.
c=${COVCASE:?set COVCASE}; [ -d "$(dirname "$0")/../coverage/$c" ] || c=scm-${c#scm-}
M=$(cd "$(dirname "$0")/../coverage/$c" 2>/dev/null && pwd) || { echo "no coverage tree for $c (run case_coverage.sh $c)" >&2; exit 1; }
cd "$M"
g=$(find . -name "$1.gcno" | head -1)
[ -n "$g" ] || { echo "no coverage data for $1" >&2; exit 1; }
d=$(dirname "$g")
[ -f "$d/$1.gcda" ] || echo "!! $1 never ran in $c" >&2
gcov -t -o "$d" "$g" 2>/dev/null | sed '1,4d'
