#!/bin/bash
# Executed-line sets (reference/coverage/lines/<case>.txt.gz) for the single-column survey cases and the global
# cases, two cases at a time (each: 1 process, then gcov with 3 workers).
#   atm_lines_all.sh [case ...]   (default: scm-bomex, the scm-* survey cases, glob-*)
source "$(dirname "$0")/env.sh"
cases=${@:-$(cd $R/atm; ls -d scm-bomex scm-* glob-* | grep -v -e 'scm-bomex-' -e ukca_land | awk '!s[$0]++')}
printf '%s\n' $cases | xargs -P 2 -I{} python3 -I $R/scripts/atm_case_lines.py {}
