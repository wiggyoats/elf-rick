#!/usr/bin/env python3
"""Runs a command while MB megabytes of device memory are held, to test the port with the card nearly full.

  gpu_run.py -- tests/gpu_hold_memory.py MB COMMAND...      (inside the GPU queue, like every GPU test)

  LFRIC_BL2_DEVICE=1 LFRIC_CONV_DEVICE=1 gpu_run.py -- tests/gpu_hold_memory.py 5300 ctest --test-dir build/cuda -R 'regression_atm_glob_aqua$'

Managed memory then has to be evicted all the time, which showed wrong results that no test with a free card did (JOURNAL.md,
2026-12-23). On an 8 GB card with a desktop on it: 5100 to 5300 is tight; at 6200 the model does not fit and stops.
"""
import ctypes
import subprocess
import sys

if len(sys.argv) < 3 or not sys.argv[1].isdigit():
    sys.exit(__doc__)
size = ctypes.c_size_t(int(sys.argv[1]) << 20)
cuda = ctypes.CDLL("libcuda.so.1")


def check(status, what):
    if status:
        sys.exit(f"gpu_hold_memory.py: {what}: CUDA error {status}")


device, context, memory = ctypes.c_int(), ctypes.c_void_p(), ctypes.c_uint64()
check(cuda.cuInit(0), "cuInit")
check(cuda.cuDeviceGet(ctypes.byref(device), 0), "cuDeviceGet")
check(cuda.cuCtxCreate_v2(ctypes.byref(context), 0, device), "cuCtxCreate")
check(cuda.cuMemAlloc_v2(ctypes.byref(memory), size), f"cannot hold {sys.argv[1]} MB")
print(f"gpu_hold_memory.py: holding {sys.argv[1]} MB", flush=True)
sys.exit(subprocess.run(sys.argv[2:]).returncode)
