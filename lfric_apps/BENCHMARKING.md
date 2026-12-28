# Benchmarking the port against the Fortran

No fair performance comparison has been made yet. This is how to make one on an HPC system. Correctness comes
first: a time from a run whose answers do not match says nothing.

Paths are relative to `lfric_apps/`.

## What has to be the same

- **The model version.** The port was made from `lfric_core` commit `09be4966f7b383b80fd57ab705e015805216c19a`
  and `lfric_apps` commit `614dccfdccbef465f009b59bc2f7a64ee88bf2ce` (November 2026). Build the Fortran from
  those commits; a newer LFRic is a different model.
- **The configuration**: mesh, levels, time step, physics options, and output switched off in both.
- **The answers.** The Fortran output in `reference/` was made on one PC (AMD Ryzen 7 5700X3D, gfortran 15.2).
  Another CPU, compiler or maths library changes the Fortran's own last bits (gfortran's `MATMUL`, glibc's
  `erf`), so compare the port with a Fortran built on the machine being measured. A mismatch with the
  committed references there does not by itself mean a fault.

## 1. Build the port

Requirements are in `README.md`. If the compute nodes have no internet access, fetch Kokkos beforehand or use
an installed one. Leave `LFRIC_XIOS_DIR` empty: without XIOS there is no file output, which is what a
benchmark wants.

Make two builds:

- **check**: the `release` preset as it is (`LFRIC_STRICT_FP=ON`);
- **fast**: the same with `Kokkos_ARCH_<CPU>` and `-march=<cpu>`. Use it only if its answers equal the check
  build's. `LFRIC_STRICT_FP=OFF` gives up bit-for-bit agreement, so report such a build separately.

For a GPU see "On the GPU" in `TESTING.md`. The port has run on one NVIDIA card (RTX 3070) and on no AMD or
Intel GPU. Most of the physics runs on the CPU there unless its device switches are set.

## 2. Build the Fortran

The reference builds here are `fast-debug`: `-Og`, full run-time checks, no OpenMP. **Do not time those**; they
flatter the port. Any Fortran run time quoted in this repository comes from such a build.

Build `PROFILE=production` with `PSYCLONE_TRANSFORMATION=cpu`, which gives the Fortran its OpenMP threading,
twice:

- with the site's usual LFRic compiler and flags: the number that matters to someone who runs LFRic;
- with the same compiler family as the port: the cleaner comparison of the two codes.

`reference/scripts/build_reference.sh` and `build_gungho_model.sh` show the dependencies and the steps.

## 3. Check the answers

1. Run `ctest --preset release` on a compute node and record what fails, bearing in mind the note above.
2. Run port and Fortran on the same cases and compare them with `compare.py`;
   `reference/scripts/compare_run.sh` does both. Good first cases: `gm-mbo-c48-mpi6` (moist baroclinic wave,
   C48), `gm-dcmip200-c24-mpi6`, `gm-g2-si-mpi6`, and `gm-robert-moist-smag-bip100x8-mpi5` (planar bubble).
3. Use `--reference-order` and one thread per process here. Without it, threaded loops sum in their own order
   and the last bits differ, as LFRic's own serial and OpenMP builds differ from each other.

If a case is not bit for bit, record how far apart the codes are, and do not time it if they differ by more
than the last few bits.

## 4. Measure

Time per time step, without start-up: run N and 2N steps and take (t(2N) - t(N)) / N, three times each, and
report the median.

Cases:

- `gm-mbo-c48` and `gm-dcmip200-c24` as they are;
- larger cubed-sphere meshes (C96, C192, C384) for scaling, made with LFRic's `cubedsphere_mesh_generator`,
  with the multigrid levels the configuration needs. The number of processes must divide the cells of every
  multigrid level;
- a planar case with many levels, `gm-robert-moist-smag-l300-bip200x8-mpi10`.

Layouts, the same for both codes: one process; one process per core; processes times threads, with the binding
recorded; then more nodes, with the mesh fixed (strong scaling) and with the cells per node fixed (weak
scaling). The port's MPI set-up is simple and has not been tried on large meshes.

## 5. Report

Give the nodes, compilers, flags, library versions and commands; which cases matched, and how closely; times
and speed-ups against **both** Fortran builds; and what the numbers do not show.
