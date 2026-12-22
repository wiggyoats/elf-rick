# Prompt: benchmark the C++/Kokkos LFRic port on an HPC system

Paste everything below the line into a Claude Code session on a machine that can
reach the HPC system. Fill in the `<...>` placeholders first.

---

## Who you're working for and what this is

I have a personal project: a C++20/Kokkos port of the Met Office LFRic atmosphere
model. I want a fair, like-for-like performance comparison against the Fortran
LFRic on this HPC system. Correctness comes first. A speed number from a run whose
answers don't match is worthless.

The port lives in the public GitHub repo `wiggyoats/elf-rick`
(https://github.com/wiggyoats/elf-rick; it was called `lfric-kokkos` before). Clone it,
or use the copy at `<PATH>` if this system cannot reach GitHub. Before writing anything,
read these files in the repo's `lfric_apps/` folder (the paths below are relative to it; the other
folders, `lfric_core`, `jules`, `socrates`, `ukca` and `casim`, hold the code it is built with):

- `README.md`: what is ported, what isn't, and how to run. Its "What is not
  established" section is authoritative. Don't benchmark anything it says is unported.
- `ATM_SUITE_ROADMAP.md`: each `lfric_atm` configuration and whether it matches.
- `TESTING.md`: how results are checked, and which tests depend on the machine.
- `JOURNAL.md`: the running log. Read the newest entries, and skim the findings
  about LFRic itself.
- `CMakeLists.txt`, `CMakePresets.json`: the build and its options.
- `reference/scripts/compare_run.sh`, `compare.py`: how a run is checked against
  the Fortran.

### What the port claims, and what that means here

On the PC where it was written (AMD Ryzen 7 5700X3D, gfortran, Open MPI), the port
reproduces the Fortran **bit for bit**: every number in the logs and every
checksum. Three apps are covered: `simple_diffusion`, `gravity_wave` and
`gungho_model`, the dynamical core, with moisture and simple physics. The
`reference/` folder holds that PC's Fortran output for about 140 test cases.

Those reference files come from **that PC's compiler and CPU**. On a different CPU
or compiler they may not match exactly, even when both codes are correct. The port
mimics gfortran's runtime `MATMUL`, whose summation order depends on the CPU (see
the `LFRIC_PLAIN_MATMUL` option and the JOURNAL). So on this system, the real
correctness check is the port against a Fortran build **made here**. Mismatches
against the shipped PC references are information, not a verdict.

The Fortran was built from `lfric_core` commit
`09be4966f7b383b80fd57ab705e015805216c19a` and `lfric_apps` commit
`614dccfdccbef465f009b59bc2f7a64ee88bf2ce` (November 2026). Use those exact
commits for every Fortran build you make. A newer LFRic is a different model and
the comparison stops being like for like.

## Ground rules

- Follow this site's HPC rules. Run compute through the batch scheduler, never on
  login nodes. Use the project/account code `<ACCOUNT>` and the queue
  `<QUEUE>`. Keep each job's node-hours modest, and tell me before submitting
  anything bigger than `<N>` node-hours in total.
- Don't change the port's numerics to make results match or to make it faster.
  Build options already in `CMakeLists.txt` are fine, and so is adding
  architecture flags. If you think a code change is needed, stop and describe it
  to me.
- Don't push to the GitHub repo and don't open PRs. Keep all results in a local
  working directory `<WORKDIR>` and tell me where they are.
- Don't send any of this code, its results, or anything about this project to an
  outside service, mailing list or issue tracker.
- Report honestly. If a step fails, show the error. If you skipped or couldn't
  verify something, say so. Never report a speed-up from runs whose results don't
  match.
- Keep a dated log of everything you do (`<WORKDIR>/BENCHMARK_LOG.md`): commands,
  modules loaded, job scripts, job IDs, and anything surprising.

## Step 1: record the environment

Record the node types (CPU model, cores per socket, sockets, memory and memory
bandwidth if you can find it, interconnect, any GPUs), the OS, and the available
compiler, MPI, NetCDF, HDF5 and Kokkos modules. Also check whether the site
already provides LFRic build environments or rose-stem setups. If it does, they
show how the Met Office-style production Fortran is meant to be built here, so
note their compiler and flags.

## Step 2: build the port

Requirements: CMake ≥ 3.25, a C++20 compiler, MPI, NetCDF-C, and
Kokkos ≥ 4.5. If no Kokkos is installed, CMake fetches Kokkos 5.3.0. If the compute
nodes can't reach the internet, fetch it on a login node first or use a Kokkos
module. XIOS is optional: leave `LFRIC_XIOS_DIR` empty for no file output, which
is right for benchmarking.

Make two builds, each with the OpenMP and Serial Kokkos backends:

1. **check build**: `CMAKE_BUILD_TYPE=Release`, `LFRIC_STRICT_FP=ON` (the
   default). Used for correctness.
2. **fast build**: the same, plus the right `Kokkos_ARCH_<CPU>` and
   `-march=<cpu>`. Keep `LFRIC_STRICT_FP=ON` at first. If the fast build's answers
   still match the check build, benchmark with it. A `LFRIC_STRICT_FP=OFF` build
   is allowed only as a separately labelled extra.

Try both GCC and the site's preferred compiler if they differ, and record which
one works.

## Step 3: check the port

1. Run `ctest --preset release` (or the equivalent in your build directory) on a
   compute node. Record the pass count. Failures here may be CPU/compiler
   differences against the PC's references (see above). Note which tests fail and
   by how much (`compare.py` prints the first differing line), but don't try to
   "fix" them.
2. Build the Fortran `gungho_model` from the pinned commits, as described in
   Step 4, and compare the port against it **on this system** for several cases:
   `gm-mbo-c48-mpi6` (moist baroclinic wave, C48),
   `gm-robert-moist-smag-bip100x8-mpi5` (planar bubble with Smagorinsky mixing),
   `gm-dcmip200-c24-mpi6`, and `gm-g2-si-mpi6`. Each `reference/<case>/` folder
   holds `configuration.nml` and its mesh file(s). `reference/scripts/compare_run.sh`
   shows how to run a case and compare. Adapt it for the scheduler's MPI launcher
   (`srun`/`aprun`/`mpiexec`).
3. Correctness runs use `--reference-order`, one thread per process. That runs
   shared-write loops in the Fortran's order. Without it, the port colours those
   loops for threading and the last bits can change, which the README describes.
   Record whether the non-reference-order run still matches.

Bit-for-bit against this system's Fortran is the goal. If it isn't bit for bit,
measure how far apart the two codes are (which log lines, how many digits) and
report that. Don't benchmark a case whose answers differ by more than the last
few bits without asking me first.

## Step 4: build the Fortran fairly

Build `gungho_model` from the pinned commits in two ways:

- **production Fortran**: LFRic's `PROFILE=production`, with PSyclone's `cpu`
  optimisation scripts (`PSYCLONE_TRANSFORMATION=cpu`) so the Fortran gets its
  OpenMP threading. Use the site's usual LFRic compiler (likely Cray `crayftn` or
  Intel) and its usual flags. This is the number that matters to an LFRic user.
- **same-compiler Fortran**: gfortran (or the same compiler family as the port),
  `PROFILE=production`, `PSYCLONE_TRANSFORMATION=cpu`. This is the cleanest
  "language/implementation" comparison.

The PC used `reference/scripts/build_gungho_model.sh` (`make build
PSYCLONE_TRANSFORMATION=minimum`, the fast-debug profile). Use it as a guide to the
build. Its dependencies (YAXT, XIOS, PSyclone in a venv) are listed in
`reference/scripts/build_reference.sh`. Don't use fast-debug for timing: it is
`-Og` with full runtime checks and no OpenMP. Any Fortran run times in the repo's notes were
measured against fast-debug, so they **overstate** the port's advantage. Saying
that is part of the job.

## Step 5: benchmark

Measure **time per timestep**, excluding start-up and I/O. The simplest code-neutral
method: run each case for N and 2N timesteps (set the step count in
`configuration.nml`; check the README/JOURNAL for the namelist entry). Then take
(t(2N) − t(N)) / N from job wall-clock, three repeats each, and report the median.
If either code has internal timers (LFRic writes `timer.txt` when timers are on),
record those too.

Cases, smallest first:

1. `gm-mbo-c48` (moist baroclinic, C48, the Met Office test settings), and
   `gm-dcmip200-c24`.
2. Bigger cubed-sphere meshes for strong and weak scaling: C96, C192, C384, and
   higher if the node-hours allow. Generate them with LFRic's
   `cubedsphere_mesh_generator`, including the multigrid levels the
   configuration needs. The rank count must divide the cell count of every
   multigrid level; the JOURNAL explains this. Check the port's compile-time
   limits (e.g. 512 levels) and the README's and roadmap's lists of what isn't ported before
   choosing settings. Keep the physics settings identical between the codes.
3. A planar case, e.g. `gm-robert-moist-smag-l300-bip200x8-mpi10` (300 levels),
   to show column-heavy behaviour.

Layouts, run for both codes:

- one node: 1 rank; 1 rank per core; and ranks × OpenMP threads (e.g. 1 per NUMA
  domain × cores per domain), with the binding (`OMP_PROC_BIND`, `OMP_PLACES`,
  launcher binding flags) recorded;
- strong scaling: a fixed mesh on 1, 2, 4, 8, … nodes until efficiency falls
  below about 50%;
- weak scaling: a fixed number of cells per node as the mesh grows.

Before every timed configuration, check that both codes produce the same final
checksums (`gungho_model-checksums.txt`), or record that they don't.

**Optional, only if time and node-hours allow:** a Kokkos CUDA or HIP build on GPU
nodes. The port has only been run on CPUs and may fail to build or run on GPUs. If
it does, record the first errors and stop. Don't spend long on it.

## Step 6: report

Write `<WORKDIR>/RESULTS.md` containing:

- the environment (nodes, compilers, flags, modules, Kokkos version and backends,
  MPI);
- the correctness results: ctest pass count, port-vs-Fortran on this system, and
  which cases are bit for bit;
- tables of time per step and speed-up (port vs production Fortran, port vs
  same-compiler Fortran) for each case and layout, plus scaling efficiency plots
  or tables;
- what the numbers do **not** show, and any caveats (different compilers,
  unported options, cache effects at small sizes);
- the exact commands and job scripts to reproduce every number.

Send me a short summary when you're done: the headline speed-up range, whether the
port stays bit for bit on this hardware, and anything that failed.
