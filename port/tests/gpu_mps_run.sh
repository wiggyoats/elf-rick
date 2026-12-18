#!/bin/bash
# Runs a command with a private NVIDIA MPS daemon around it, so the ranks of a multi-process GPU run share the card
# instead of time-slicing it (6 ranks: glob_aqua 82 s -> 31 s). Use it inside the GPU queue:
#   flock <mpi lock> gpu_run.py -- port/tests/gpu_mps_run.sh ctest -R regression_atm_glob_aqua_mpi6
# The pipe and log directories are private (under $TMPDIR), nothing else on the card is affected, no root is needed and
# the compute mode is not changed. The daemon is stopped on every exit path.
D="${TMPDIR:-/tmp}/lfric-mps-$(id -u)"
mkdir -p "$D/pipe" "$D/log"
export CUDA_MPS_PIPE_DIRECTORY="$D/pipe" CUDA_MPS_LOG_DIRECTORY="$D/log"
stop() { echo quit | nvidia-cuda-mps-control >/dev/null 2>&1; }
trap stop EXIT
trap 'exit 130' INT TERM HUP
nvidia-cuda-mps-control -d || exit 1
"$@"
