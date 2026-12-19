#!/bin/bash
# Fails when a kernel header calls a libm function directly (Kokkos::exp, std::tanh, cbrt(...), ...) instead of through
# psy:: / lfric::dlibm. On a CUDA device CUDA's libm would run, and it differs from glibc's in the last bits; dlibm calls
# the ported glibc routines (device_libm.hpp). usage: check_device_libm.sh <port/src>
src="${1:-$(dirname "$0")/../src}"
pat='(Kokkos|std)::(exp|log|log10|log2|pow|sin|cos|tan|asin|acos|atan|atan2|cbrt|sinh|cosh|tanh|erf|erfc|expm1|log1p|exp2|hypot|fmod|asinh|acosh|atanh|lgamma|tgamma)\b|[^:A-Za-z_.>](cbrt|sinh|cosh|tanh|erf|erfc|expm1|log1p|exp2|log2|hypot)\('
bad=$(grep -rnE "$pat" "$src/apps" "$src/science" --include=*.hpp | grep -vE "^[^:]*:[0-9]+:\s*//")
if [ -n "$bad" ]; then echo "libm called directly in kernel code (use psy:: / lfric::dlibm):"; echo "$bad"; exit 1; fi
echo "no direct libm calls in kernel headers"
