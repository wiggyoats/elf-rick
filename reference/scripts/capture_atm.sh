#!/bin/bash
# Captures the arguments of every physics kernel call (reference/kcap) for the
# lfric_atm reference run in reference/atm/<case>, into reference/atm/<case>/kcap:
# <key>_<n>_in.bin / _out.bin for calls n in KCAP_CALLS (default 1,2,3,36,72)
# and <key>.args (the call site's argument list, from kcap/manifest.json).
# Runs install/lfric_atm.capture (build_lfric_atm_capture.sh) in a scratch copy
# of the case, so the case's own log and checksums are left alone; checks the
# copy's checksums equal the case's.   capture_atm.sh <case>
# Env: KCAP_NO_OMP=1 (leave OMP_NUM_THREADS unset), KCAP_NP=<ranks> (mpirun; files then are <key>_<n>_r<rank>_{in,out}.bin), KCAP_BIN=<binary>,
# KCAP_MERGE=1 (keep the case's kcap/ and only add files that are not there yet).
source "$(dirname "$0")/env.sh"
name=${1:?case name}
C=$R/atm/$name; T=$R/atm/.capture-$name
rm -rf "$T"; mkdir -p "$T/kcap"
cp "$C/configuration.nml" "$C"/*.nc "$T/"
for l in spec lut precalc; do [ -e "$C/$l" ] && cp -P "$C/$l" "$T/"; done
for l in dump ancil fastj iau; do [ -e "$C/$l" ] && ln -sfn "$(readlink -f "$C/$l")" "$T/$l"; done   # (start dump and ancillaries: linked, not copied)   # SOCRATES spectral files (radiation cases); RADAER look-up tables and precalculated data
cp "$R/src/lfric_apps/applications/lfric_atm/example/iodef.xml" "$T/"
{ grep -q lfric_cosp "$C/iodef.xml" || [ -e "$C/dump" ]; } && cp "$C/iodef.xml" "$T/"   # (a case started from a dump has its own iodef too)
#   # the COSP case (make_glob_cases.sh gal10-clim-cosp) samples its COSP diagnostics through its own iodef
sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' "$T/iodef.xml"
ln -sfn ../src/lfric_apps/applications/lfric_atm/metadata "$R/atm/metadata"
cd "$T" || exit 1
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$R/install/shumlib/lib:$LD_LIBRARY_PATH
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1
[ -n "$KCAP_NO_OMP" ] && unset OMP_NUM_THREADS   # (the CASIM + murk cases stop with SIGFPE in XIOS when OMP_NUM_THREADS is set; the checksums do not depend on the thread count)
KCAP_KERNELS=${KCAP_KERNELS:-all} KCAP_DIR=kcap KCAP_CALLS=${KCAP_CALLS:-1,2,3,36,72} \
  ${KCAP_NP:+mpirun --oversubscribe -n $KCAP_NP} "${KCAP_BIN:-$R/install/lfric_atm.capture}" configuration.nml > run.log 2>&1 || { tail run.log; exit 1; }
cmp lfric_atm-checksums.txt "$C/lfric_atm-checksums.txt" || { echo "capture run differs from the reference"; exit 1; }
python3 - "$R/kcap/manifest.json" kcap <<'PY'
import json, os, sys
m = json.load(open(sys.argv[1]))
import re
keys = {re.sub(r"_\d+(_r\d+)?_(in|out)\.bin$", "", f) for f in os.listdir(sys.argv[2]) if f.endswith(".bin")}
for k in keys:
    with open(os.path.join(sys.argv[2], k + ".args"), "w") as fh:
        for a in m[k]["args"]:
            fh.write(f"L|{a['expr']}\n" if a["literal"] else f"A|{a['name']}|{a['expr']}\n")
PY
if [ -n "$KCAP_MERGE" ]; then mkdir -p "$C/kcap"; cp -n kcap/* "$C/kcap/"; else rm -rf "$C/kcap"; mv kcap "$C/kcap"; fi; cd "$R" && rm -rf "$T"
echo "captured $(ls "$C/kcap" | grep -c _in.bin) calls of $(ls "$C/kcap" | grep -c '\.args') call sites into $C/kcap"
