#!/bin/bash
# Do the port and the Fortran share the meshes of a multigrid chain between the processes in the same way? The case of gm-baroclinic-c24 (C24
# with the chain C24, C12, C6, C3; 3 steps) on 18 processes, three to a panel. No other case shows it: there the port used to choose each
# mesh's shares separately, C6 in 3 x 1 pieces and the others in 1 x 3, where the Fortran has 1 x 3 throughout (enforce_constraints).
#
#   partition_check.sh [-n] [--chain3] [--control DIR] [STEP ...]
#
# Steps (default: setup shares fortran port compare):
#   setup     make reference/gm-baroclinic-c24-mpi18 (configuration and mesh, from gm-baroclinic-c24)
#   shares    one step of the Fortran with run_log_level 'debug', which prints rank 0's share of each mesh; compared with the expected ones
#   fortran   the reference run; its log and checksums go into the case directory only when it has finished
#   port      the port, build/release/gungho_model
#   compare   the port's last run against the reference, by compare.py
#   control   an older port, --control <lfric_apps/build/release of a tree without the change>: it should NOT match. If it does, the case
#             does not show the difference and a match of the new port says nothing about it
# Options:
#   -n        print the commands, run nothing
#   --chain3  the chain without C3 (case ...-chain3-mpi18), if the Fortran does not accept C3 in pieces of 3 x 1 cells. The shares are
#             3 x 1 throughout there, where the old port had 1 x 3 on C24 and C12
#
# 18 processes are more than this kind of PC has cores. So: one run at a time, under the ctest lock (it waits for a running suite), at the
# lowest priority, unbound, with waiting processes giving up the processor, stopped after an hour or above 12 GB. It does not start with less
# than 16 GB of memory free or while the machine is busy (load above 6; it waits ten minutes for that). Host build only: 18 processes do not fit on an 8 GB GPU.
# Exit: 0 all steps passed; 1 a difference; 2 something did not run. Runs are kept in run-port/partition-check/.
source "$(dirname "$0")/env.sh"
export LD_LIBRARY_PATH=$R/install/shumlib/lib:$LD_LIBRARY_PATH
set -uo pipefail
L=$(cd "$R/.." && pwd)
NP=18; DRY=; CHAIN=4; CONTROL=; STEPS=()
die() { echo "partition_check.sh: $*" >&2; exit 2; }
while [ $# -gt 0 ]; do
  case $1 in
    -h|--help) sed -n '2,/^source /{/^source /d;s/^# \{0,1\}//;p}' "$0"; exit 0 ;;
    -n) DRY=1 ;;
    --chain3) CHAIN=3 ;;
    --control) CONTROL=$(readlink -f "${2:?--control DIR}"); shift ;;
    setup|shares|fortran|port|compare|control) STEPS+=("$1") ;;
    *) die "unknown argument $1 (--help)" ;;
  esac
  shift
done
[ ${#STEPS[@]} -gt 0 ] || STEPS=(setup shares fortran port compare)
if [ "$CHAIN" = 4 ]; then case=gm-baroclinic-c24-mpi18; expected="24 X 8, 12 X 4, 6 X 2, 3 X 1"
else case=gm-baroclinic-c24-chain3-mpi18; expected="8 X 24, 4 X 12, 2 X 6"; fi
base=$R/gm-baroclinic-c24; D=$R/$case; RUNS=$L/run-port/partition-check
FORTRAN=$R/install/gungho_model.fast-debug; PORT=$L/build/release/gungho_model
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 OMP_PROC_BIND=false OMPI_MCA_mpi_yield_when_idle=1

if [ -z "$DRY" ]; then
  mkdir -p "$RUNS"
  exec 9> "${LFRIC_CTEST_LOCK:-$L/build/.ctest.lock}"  # (set it to share the machine with other test runs)
  flock -n 9 || { echo "waiting for the ctest lock (a test suite is running)"; flock 9; }
fi

room() {  # is there room for a run now?
  local free load
  free=$(awk '/^MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
  [ "$free" -ge 16 ] || die "only $free GB of memory free, 16 wanted (is a language model loaded?)"
  for _ in {1..20}; do  # the step before leaves a load of its own: give it ten minutes to fall
    load=$(awk '{print int($1)}' /proc/loadavg)
    [ "$load" -le 6 ] && return
    sleep 30
  done
  [ "$load" -le 6 ] || die "the machine is busy (load $load): run this when nothing else is"
}

# run NAME BINARY [ARGS]: configuration.nml and the mesh of $D (or the configuration $CFG) on 18 processes, in a new directory, named in $W
run() {
  local name=$1 bin=$2 cmd rc; shift 2
  W=$RUNS/$case-$name-$(date +%Y%m%d-%H%M%S)
  cmd=(timeout -k 30 3600 nice -n 19 ionice -c3 mpirun --oversubscribe --bind-to none -n $NP "$bin" configuration.nml "$@")
  [ -x /usr/bin/time ] && cmd=(/usr/bin/time -f "%e s, largest process %M kB" -o time.txt "${cmd[@]}")
  command -v systemd-run > /dev/null && cmd=(systemd-run --user --scope --quiet -p MemoryMax=12G -p MemorySwapMax=0 "${cmd[@]}")
  if [ -n "$DRY" ]; then echo "+ cd $W && ${cmd[*]}"; return 0; fi
  [ -x "$bin" ] || die "$bin is not there"
  room
  mkdir -p "$W" || die "cannot make $W"
  cp "${CFG:-$D/configuration.nml}" "$W/configuration.nml" && cp "$D"/mesh_*.nc "$W/" || die "no case in $D: run the step setup"
  cp -rL "$base"/*.xml "$base/metadata" "$W/" || die "no XIOS files (iodef.xml, metadata) in $base"  # the Fortran does not start without them
  echo "$name: running in $W"
  (cd "$W" && "${cmd[@]}" > run.log 2> run.err)
  rc=$?
  [ -f "$W/time.txt" ] && echo "$name: $(tail -1 "$W/time.txt") (times $NP is the most it can have used)"
  if [ $rc -ne 0 ]; then
    echo "$name: exit $rc$([ $rc = 124 ] && echo ' (stopped after an hour)'); the end of its messages:"
    tail -5 "$W/run.err"; grep -h ERROR "$W"/PET*.Log 2> /dev/null | head -3
  fi
  return $rc
}
log_of() { ls "$1"/PET0*.gungho_model.Log 2> /dev/null | head -1; }  # rank 0's (PET00 on 18 processes)

# compared RUN: the last run called RUN against the reference
compared() {
  local last; last=$(ls -d "$RUNS/$case-$1-"* 2> /dev/null | tail -1)
  if [ -n "$DRY" ]; then echo "+ compare.py the reference in $D, the last run $RUNS/$case-$1-*"; return 0; fi
  [ -f "$D/gungho_model-checksums.txt" ] || die "no reference in $D: run the step fortran"
  [ -n "$last" ] && [ -f "$last/gungho_model-checksums.txt" ] || { echo "$1: no finished run"; return 2; }
  python3 -I "$L/compare.py" "$(log_of "$D")" "$D/gungho_model-checksums.txt" "$(log_of "$last")" "$last/gungho_model-checksums.txt" | tail -12
  return "${PIPESTATUS[0]}"
}

setup() {
  if [ -n "$DRY" ]; then echo "+ make $D from $base"; return 0; fi
  [ -f "$D/gungho_model-checksums.txt" ] && { echo "setup: $D has a reference already, left as it is"; return 0; }
  mkdir -p "$D" && cp "$base/configuration.nml" "$base/mesh_C24_MG.nc" "$D/" || die "cannot make $D"
  if [ "$CHAIN" = 3 ]; then
    sed -i "s/^chain_mesh_tags=.*/chain_mesh_tags='dynamics','multigrid_l1','multigrid_l2',/; s/^multigrid_chain_nitems=.*/multigrid_chain_nitems=3,/" "$D/configuration.nml"
    grep -q "^multigrid_chain_nitems=3,$" "$D/configuration.nml" || die "the chain in $D/configuration.nml did not change"
  fi
  echo "setup: $D"
}

shares() {
  local CFG= found
  if [ -z "$DRY" ]; then
    [ -f "$D/configuration.nml" ] || die "no case in $D: run the step setup"
    CFG=$RUNS/$case-shares.nml
    sed "s/^run_log_level=.*/run_log_level='debug',/; s/^timestep_end=.*/timestep_end='1',/" "$D/configuration.nml" > "$CFG"
  fi
  run shares "$FORTRAN" || return 2
  [ -n "$DRY" ] && { echo "+ expect the shares $expected"; return 0; }
  found=$(grep -ho 'Number of cells in partition [0-9]* X [0-9]*' "$(log_of "$W")" | awk '{s = $6 " X " $8; if (!seen[s]++) print s}' | paste -sd, | sed 's/,/, /g')
  echo "shares: the Fortran's rank 0 has ${found:-none printed}; expected $expected"
  [ "$(tr ',' '\n' <<< "${found// /}" | sort)" = "$(tr ',' '\n' <<< "${expected// /}" | sort)" ]
}

fortran() {
  if [ -z "$DRY" ] && [ -f "$D/gungho_model-checksums.txt" ]; then echo "fortran: $D has a reference already"; return 0; fi
  run fortran "$FORTRAN" || return 2
  [ -n "$DRY" ] && return 0
  [ -f "$W/gungho_model-checksums.txt" ] && [ -f "$(log_of "$W")" ] || { echo "fortran: no checksums or log in $W"; return 2; }
  cp "$(log_of "$W")" "$D/" && cp "$W/run.log" "$D/fortran_run.log" && cp "$W/gungho_model-checksums.txt" "$D/"
}

port() { run port "$PORT" --reference-order || return 2; }
compare() { compared port; }
control() {
  [ -n "$CONTROL" ] || die "control needs --control <build directory of an older port>"
  [ -n "$DRY" ] || [ -f "$D/gungho_model-checksums.txt" ] || die "no reference in $D: run the step fortran"
  run control "$CONTROL/gungho_model" --reference-order || { echo "control: the older port did not finish, which also shows the difference (read the messages above)"; return 0; }
  [ -n "$DRY" ] && return 0
  if compared control; then echo "control: the older port matches too: THIS CASE DOES NOT SHOW THE CHANGE"; return 1; fi
  echo "control: the older port differs, as it should"
}

worst=0
for s in "${STEPS[@]}"; do
  echo "== $s"
  $s; rc=$?
  [ $rc -eq 0 ] && continue
  echo "== $s: FAILED ($rc)"; [ $rc -gt $worst ] && worst=$rc
  [ $rc -eq 2 ] && break  # nothing to compare after a run that failed
done
[ $worst -eq 0 ] && echo "partition_check.sh: ${STEPS[*]}: passed${DRY:+ (dry run: nothing was run)}"
exit $worst
