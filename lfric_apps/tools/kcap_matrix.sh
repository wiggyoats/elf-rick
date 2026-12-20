#!/bin/bash
# Runs every ported kernel (or the ones named) on every captured single-column case and prints one line
# per kernel x case: "<case> <kernel> | <result>", then for failures the first exception message.
#   tools/kcap_matrix.sh [-b kcap_tests binary] [kernel ...]
# Uses port/build/release/tests/kcap_tests unless -b is given (e.g. a kcap_check.sh binary from build/kcap/<k>).
P=$(cd "$(dirname "$0")/.." && pwd); R=$P/../reference/atm
T=$P/build/release/tests/kcap_tests
[ "$1" = "-b" ] && { T=$(realpath "$2"); shift 2; }
ks=("$@"); [ ${#ks[@]} -eq 0 ] && ks=($(ls $P/src/physics/kernels/*.cpp | xargs -n1 basename | sed 's/\.cpp$//'))
for c in $(ls $R | grep -E '^(scm|glob)-'); do
  d=$R/$c/kcap; [ -d $d ] || continue
  for k in "${ks[@]}"; do
    ls $d/${k}[_.][0-9]*_in.bin >/dev/null 2>&1 || continue
    out=$(cd $R/$c && timeout 600 $T --dir $d --config $R/$c/configuration.nml --kernel $k 2>&1)
    last=$(echo "$out" | tail -1)
    ex=$(echo "$out" | grep -m1 -i "exception\|missing\|no argument" | cut -c1-120)
    if echo "$last" | grep -q ', 0 failed'; then echo "$c $k | $last"; else echo "$c $k | $last  ## $ex"; fi
  done
done
