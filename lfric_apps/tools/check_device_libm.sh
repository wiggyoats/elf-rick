#!/bin/bash
# Fails when a kernel header calls a libm function directly (Kokkos::exp, std::tanh, cbrt(...), ...) instead of through
# psy:: / lfric::dlibm. On a CUDA device CUDA's libm would run, and it differs from glibc's in the last bits; dlibm calls
# the ported glibc routines (lfric_core's support/device_libm.hpp, and device_libm_*.hpp for the later ones). The rules:
#   - a kernel calls libm only through psy:: / lfric::dlibm, whatever space it runs in;
#   - a function that dlibm lacks is ported there first. Failing that, the kernel declares host_libm (infrastructure/psy.hpp), which
#     runs its loop on the host, with the function and the reason beside it, and needs an exemption here: this check has none for
#     host_libm kernels, because no kernel declares it (2026-12-22);
#   - in single precision dlibm has fewer functions; calling one it lacks is a compile error in the CUDA build, not found here.
# What it scans: the .hpp files of the applications and the dynamics (applications, science/gungho, components/science) of
# lfric_apps and lfric_core. Not scanned: the physics (interfaces/, science/physics_schemes, the physics libraries), which
# mostly runs on the host and may call std::exp there; its device kernels must follow the same rules but are not checked here.
# Without a namespace only the names in the second half of the pattern are caught (a bare exp( or sin( is not).
# usage: check_device_libm.sh [<lfric_apps> [<lfric_core>]]
apps="${1:-$(dirname "$0")/..}"
core="${2:-$apps/../lfric_core}"
pat='(Kokkos|std)::(exp|log|log10|log2|pow|sin|cos|tan|asin|acos|atan|atan2|cbrt|sinh|cosh|tanh|erf|erfc|expm1|log1p|exp2|hypot|fmod|asinh|acosh|atanh|lgamma|tgamma)\b|[^:A-Za-z_.>](cbrt|sinh|cosh|tanh|erf|erfc|expm1|log1p|exp2|log2|hypot)\('
bad=$(grep -rnE "$pat" "$apps/applications" "$apps/science/gungho" "$core/applications" "$core/components/science" --include=*.hpp | grep -vE "^[^:]*:[0-9]+:\s*//")
if [ -n "$bad" ]; then echo "libm called directly in kernel code (use psy:: / lfric::dlibm):"; echo "$bad"; exit 1; fi
echo "no direct libm calls in kernel headers"
