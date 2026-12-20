#!/bin/bash
# Run the port on a reference case and compare it with the Fortran.
# usage: compare_run.sh <program> <reference dir name> <ranks> [threads] [flag]
# The run goes to run-port/manual-<case>-n<ranks>-t<threads>. A reference made
# with the 64-bit-solver Fortran (a file rsolver64 in it) is run with the
# port built by the release-rsolver64 preset.
L=$(cd "$(dirname "$0")/../.." && pwd)
P=$1; R=$L/reference/$2; N=$3; T=${4:-1}; F=${5---reference-order}
W=$L/run-port/manual-$2-n$N-t$T
B=release; [ -e "$R/rsolver64" ] && B=rsolver64
rm -rf "$W"; mkdir -p "$W"
cp "$R"/configuration.nml "$R"/mesh_*.nc "$W"/
cp -r "$R"/*.xml "$R"/metadata "$W"/ 2>/dev/null
cd "$W" || exit 1
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=$T OMP_PROC_BIND=false
if [ "$N" = 1 ]; then
  "$L"/port/build/$B/"$P" configuration.nml $F > run.log 2> run.err || { echo RUN FAILED; tail -5 run.err; exit 1; }
  RL=$R/fortran_run.log; PL=run.log
else
  mpirun --oversubscribe -n "$N" "$L"/port/build/$B/"$P" configuration.nml $F > run.log 2> run.err ||
    { echo RUN FAILED; tail -5 run.err; exit 1; }
  # LFRic pads the rank in the log name to the width of the largest rank.
  RL=$(ls "$R"/PET0*."$P".Log | head -1); PL=$(ls PET0*."$P".Log | head -1)
fi
python3 -I "$L"/compare.py "$RL" "$R/$P-checksums.txt" "$PL" "$P-checksums.txt" | tail -12
