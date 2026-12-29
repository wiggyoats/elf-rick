# Journal

The finished plan files this log mentions (`ALT1_PLAN.md`, `FFSL_PLAN.md`, `LAM_PLAN.md`, `MOIST_PLAN.md`,
`P1_PLAN.md`) and the notes `PSY_REMAINING.md`, `PSY_RISK_VERDICTS.md` and `TESTS_PENDING.md` were deleted on
2026-12-18; they are in the git history.

A running record of the LFRic → C++/Kokkos pilot: what worked, what went wrong, and
what is still open. Newest entries are at the bottom. The README has the summary;
this is the detail.

## 2026-11-24 — Stage 1: single-process port

### Achievements

- **Fortran reference built from source.** XIOS2, YAXT 0.11.5.2, PSyclone 3.3.1 and
  rose_picker, then the unmodified `simple_diffusion` app, all with the system
  gfortran 15.2 and OpenMPI 5. LFRic documents gfortran 12.2; 15.2 compiled it without
  changes.
- **Port written**: about 2,150 lines of C++20 on Kokkos 5.3.0, covering mesh reading,
  extrusion, dof numbering, four function spaces, cross stencils, fields, the loop
  layer that replaces PSyclone's generated code, and five kernels.
- **Bit-for-bit agreement with the Fortran** on the Met Office regression
  configuration (C24, 10 layers, 10 steps): all 20 min/max log lines and the checksum
  `41EA61FC1683B987`. It matched on the first run.
- **Same result on 1, 8 and 16 threads** using coloured Kokkos loops, and over a
  300-step run (600 log lines, checksum `41EA5A1D7DA77EB3`).
- **17 tests** (14 unit, 3 regression against the Fortran run) pass in the optimised
  build and in a debug build with Kokkos bounds checking.

### Problems and how they were handled

- **XIOS source host unreachable.** `forge.ipsl.fr` (Subversion) did not respond and no
  `svn` client is installed. Used the IPSL GitLab mirror, branch `XIOS2`, instead.
- **XIOS cannot write UGRID output with serial NetCDF.** The system NetCDF has no
  parallel support, XIOS falls back to one-file-per-process mode, and that mode is not
  implemented for UGRID. The run aborted at the first diagnostic write. Worked around
  by `write_diag = .false.`, which is also what the Met Office test uses. Consequence:
  no field-level output from the Fortran, so comparison is by checksum and log lines.
- **The shipped example configuration is numerically unstable.** With native
  coordinates the Fortran run overflows to infinity at step 220 of 300 and writes a NaN
  checksum. Switched to the Met Office regression configuration (xyz coordinates,
  10 steps), which is stable.
- **Random initial field.** The app fills its field with the Fortran intrinsic
  `RANDOM_NUMBER`. To get the same field, the port reimplements gfortran's generator
  (xoshiro256** with gfortran's seed scrambling), checked against gfortran output.
- **Thread-count-dependent checksum.** A parallel sum gave a checksum differing in the
  last bits on 8 threads (4e-15 relative) although the field was identical. The
  regression checksum is now summed in dof order on one thread.
- **Test fixture crash at exit.** A cached mesh outlived Kokkos and aborted during
  shutdown; fixed with a Kokkos finalize hook. Test-only.

### Open

- **Met Office's published checksum is not reproduced.** Theirs is `41EA6211F0487165`;
  the Fortran built here gives `41EA61FC1683B987` (1.3e-5 relative). Ruled out: the mesh
  (regenerated with LFRic's own generator, same result) and the build profile
  (`full-debug` gives the same result). Not ruled out: compiler version (they use
  gfortran 12.2), library versions, or a stale reference file. Unexplained.
- No GPU run, no performance measurement, native coordinates not ported.

### Corrections to things said earlier in the session

- I said bit-for-bit agreement across the two languages was not achievable. On CPU with
  GCC on both sides it is.
- I said no GPU support existed in LFRic. There is no GPU optimisation target, but there
  are offload build flags, one PSyclone script that can emit offload directives, and an
  experimental `ngarch` app.

## 2026-11-24 — Stage 2: MPI decomposition and halo exchange

Goal: run on several MPI processes and match the Fortran run on the same number.

Reference checksums from the Fortran: `41EA6837601E2DF7` on 6 processes,
`41EA5D878E999C11` on 2. They differ from the single-process value because each
process seeds the same random stream and fills its own cells from it.

### Achievements

- **Bit-for-bit agreement with the Fortran on every process count tried**, on the
  Met Office regression configuration:

  | MPI processes | Layout | Checksum (both codes) |
  |---|---|---|
  | 1 | whole sphere | `41EA61FC1683B987` |
  | 2 | three panels each | `41EA5D878E999C11` |
  | 3 | two panels each | `41EA6228828BC889` |
  | 6 | one panel each | `41EA6837601E2DF7` |
  | 12 | half a panel each | `41EA60D8C82C3508` |
  | 24 | quarter of a panel each | `41EA5D927B8719D0` |

  The 2- and 6-process runs matched on the first run after the code compiled.
- **Also identical**: 300 steps on 6 processes (`41EA60DA57912BC9`), and MPI combined
  with Kokkos threads (6 processes × 2 threads, 2 processes × 8 threads).
- **Halo exchange written from scratch on plain MPI**, replacing the YAXT library.
- **27 tests**, passing in the optimised and bounds-checked builds: 18 unit tests,
  the halo-exchange tests under 1, 2 and 6 processes, and 6 regression tests against
  the Fortran (1, 2 and 6 processes, with and without threads).
- **Negative control**: with the halo exchange switched off, the 6-process run differs
  from the Fortran at the first time step (checksum off by 1.2e-2), so the comparison
  does detect a broken exchange. Restored afterwards.
- The port is now about 2,770 lines of C++ plus 510 lines of tests.

### Problems and how they were handled

- **Test binary hung at start-up, which hung the build.** An MPI program started
  without `mpirun` never returned from `MPI_Init`. The build runs the test binary once
  to list its tests, so the build itself stalled for over ten minutes. Cause: hwloc,
  the hardware-discovery library inside Open MPI, has a "gl" component that asks the
  display server about GPUs, and that call blocks on this machine. Narrowed down by
  disabling components one at a time. Fix: the port sets `HWLOC_COMPONENTS` to switch
  off GPU probing before starting MPI, unless the caller has set it. Side benefit: MPI
  no longer touches the shared GPU.
- **I killed my own shell while cleaning up the hung build.** A `pkill -f` pattern
  matched the command that contained it. No harm done; noted to avoid repeating.
- **Per-process log file names did not match for 10 or more processes.** LFRic
  zero-pads the rank to the width of the highest rank (`PET00`…`PET11`). Fixed, including
  the edge case of exactly 10 processes, which my first fix got wrong.
- **CMake test-case list syntax.** Escaped semicolons inside list items did not survive
  `foreach`; switched the separator. Build-file only.
- **Field sizing.** LFRic sizes a field to the deepest halo, not to every dof the
  process can see; dofs met only on ghost cells are numbered but never stored. The
  single-process port had the two equal and allocated the larger. Corrected before the
  first parallel run.
- **A prediction that was wrong**: I expected the first parallel run to mismatch, most
  likely in halo ordering. It matched.

### Limits of the MPI port

- Only the automatic panel decomposition; 2, 3 or a multiple of 6 processes.
- Only halo depth 1 has been exercised (the stencil depth this app uses). The
  partitioner and routing take a depth, but deeper halos and inner-halo rings are
  untested.
- Halo values are packed and unpacked on the host. A GPU build would need device-side
  packing or GPU-aware MPI.
- Set-up does not scale: see the design notes below.
- All runs were on one 16-core machine. 24 processes were oversubscribed.

### Design notes

- The Fortran partitioner builds linked lists and then sorts each section by global
  cell id. Only the sorted sections survive, so the port builds them as sets.
- LFRic finds the owners of halo cells by a halo exchange of cell ids. The port has
  every process publish its owned cells and takes the owner map from that. Simpler,
  but it holds one integer per global cell on every process.
- The halo routing is built by every process announcing the global dof ids it needs;
  owners reply with which they hold. Setup cost grows with processes × halo size.
  Fine for a pilot, not how a production code would do it.

## 2026-11-24 — Stage 3: native cubed-sphere coordinates

Goal: support LFRic's native coordinates (two angles on a cube panel plus height),
which the full atmosphere model uses and which the app's shipped example needs.

### Achievements

- **Bit-for-bit agreement with the Fortran in native coordinates**, on a freshly
  generated C24 mesh:

  | Configuration | Checksum (both codes) |
  |---|---|
  | Coordinates in Wtheta, 10 steps | `41EA61FD968B25BD` |
  | Coordinates in Wchi, 10 steps | `41EA61FD968B25BD` |
  | Wtheta, 300 steps, 8 threads | `41EA5A1EDAA8C3E3` |
  | Wtheta, 6 MPI processes (also × 2 threads) | `41EA6839CF358249` |

  The two unstretched cases matched on the first run.
- **The shipped example is reproduced exactly, bad behaviour included**: 600 of 600
  log lines through overflow to infinity at step 220, and the NaN checksum
  `FFF8000000000000`. This needed the mesh-stretch (Schmidt) transform ported too.
- **Found why the shipped example blows up** (see below). This is a defect in LFRic's
  example data and missing-value check, not in the port.
- **Found that gfortran's `MATMUL` result depends on the CPU** (see below).
- **36 tests**, passing in the optimised and bounds-checked builds. New: coordinate
  transforms checked bit for bit against values produced by LFRic's own Fortran
  routines, and four native-coordinate regression tests.
- The port is now about 3,110 lines of C++ plus 650 lines of tests.

### Finding 1: the shipped example runs with an accidental mesh stretch

Verified, not inferred:

- `applications/simple_diffusion/example/mesh_C24.nc` has no `equatorial_latitude`
  attribute (it has an older `stretch_factor = 1.` instead).
- LFRic starts that value at its missing-data marker (−32768 × 32768) and, finding no
  attribute, leaves it. The global mesh then converts it from degrees to radians.
- `init_chi_transforms` checks for the missing-data marker, but the converted value no
  longer equals it, so the check passes.
- The value is then used. The Fortran's own debug log prints
  `Stretching to equator latitude = -0.18740E+08`, giving a stretch factor of 4.33.
- In native coordinates that stretch enters the geometry. The grid spacing comes out
  wrong, the explicit diffusion step is unstable, and the field overflows at step 220.
- With a mesh regenerated by LFRic's own generator (which writes
  `equatorial_latitude = 0.`), the same configuration is stable and agrees closely with
  the Cartesian-coordinate run.

In Cartesian coordinates the stretch is computed but not used, which is why the Met
Office regression test, which uses them, is unaffected.

Worth reporting upstream: regenerate the example mesh, and make the missing-data check
happen before the unit conversion.

### Finding 2: gfortran's MATMUL is fused on this CPU

- The stretch Jacobian differed from the Fortran in the last few bits. A small Fortran
  driver linked against LFRic's compiled modules showed every transform routine agreed
  with the port except the one ending in a 3×3 `matmul`.
- gfortran does not inline `matmul` at the optimisation levels used here. It calls its
  runtime library, which chooses a routine for the CPU at run time. On this CPU (AVX2
  and FMA) that routine fuses each multiply and add into one rounding.
- Measured: over 2,000 random 3×3 products, the library result equalled a fused sum
  every time and a plain sum 39 times.
- The port now uses a fused step wherever the Fortran uses `matmul`. A build option
  (`LFRIC_PLAIN_MATMUL`) selects the unfused form.
- Consequence: the Fortran's own answers depend on the processor it runs on. "Bit for
  bit" in this pilot means against the Fortran on this machine.
- Not explained: in the Cartesian runs, switching the one affected sum between fused
  and plain made no difference at all to the face areas, although for random inputs
  the two differ about a fifth of the time. I did not find out why.

### Finding 3: one kernel's result depends on loop order

- `calc_dA_at_w2` writes a face area to a dof shared by two cells. Each cell computes
  it from its own geometry and the later cell overwrites the earlier.
- On a consistent mesh the two cells agree to the last bit, so order does not matter;
  every well-formed case gave identical results in Fortran order and in coloured
  (threaded) order.
- With the accidental stretch the two sides of a cube-panel edge disagree, so the
  answer depends on which cell runs last. The port's coloured loop then gives a
  different result from the Fortran (−498 against −566 for the first step's minimum),
  identically on 1 and 8 threads. Only Fortran cell order reproduces the Fortran there.
- LFRic's own threaded build would have the same sensitivity. Not a threading bug.

### Problems and how they were handled

- **Blocked `rm -rf`.** A clean-up line using a shell variable for the path was stopped
  by a safety check. Rewrote the helper to create fresh directories and skip existing
  ones.
- **Min/max of a field containing NaN.** gfortran's `MIN`/`MAX` give an
  order-dependent answer when NaN is present (the shipped example's last lines report
  the value of the final dof). The ordered path in the port now uses the same
  comparison so those lines match; the parallel path ignores NaN, which is arguably
  more useful but is not what the Fortran prints.

### Limits

- Rotated meshes are not ported in native coordinates; the port stops with a message.
- The stretch transform is tested only through the accidental stretch above, not on a
  mesh generated as stretched.
- Native coordinates are exercised with first-order coordinate spaces only.

## 2026-11-24 — Stage 4: a real dynamics app (gravity_wave)

Goal: port `gravity_wave` from `lfric_apps`, the linear core of LFRic's semi-implicit
dynamics: mixed finite elements, assembled operators, and nested iterative solvers.

### Reference build

- **Built the unmodified Fortran app** from `lfric_apps` (601 files compiled) against
  the same `lfric_core` checkout. `reference/scripts/build_gravity_wave.sh` rebuilds it.
- **Problem: the build fetches JULES metadata over SSH**, which is not set up here, and
  failed twice (the second time because the half-made checkout kept the SSH address).
  JULES is public, so the dependency was pointed at its https address in this copy of
  `dependencies.yaml`. Build configuration only; no science source changed.
- **The shipped example runs** (C16 with four-level multigrid, 36 steps, 35 s).
- **Wrote `reference/scripts/rose_app_to_namelist.py`** to turn the Met Office test
  suite's Rose configurations into namelist files, so their official test cases can
  be run directly.

### Finding 4: the Met Office's gravity_wave checksums are reproduced to ~9 digits

Their `default-C24` test, run here with the Fortran built here:

| Field | This machine | Met Office (gnu, fast-debug) |
|---|---|---|
| wind | `4332D71A7702851C` | `4332D71A902CC471` |
| buoyancy | `3F969B98A5FDF167` | `3F969B989F041FA6` |
| pressure | `41182ED0EEA7F003` | `41182ED0B917F63D` |

The first eight hex digits agree in each, about nine significant decimal digits. This
app has no random numbers and uses iterative solvers with loose tolerances, so
last-bit differences between machines (compiler version, CPU, maths library) are
expected to grow to about this size. It supports two earlier conclusions: this
environment is equivalent to theirs to solver noise, and their checksums cannot be
matched bit for bit from a different machine. It does not explain the much larger
(1.3e-5) gap seen for `simple_diffusion`, which remains open.

### Plan

The app is ported in three steps of increasing difficulty, each checked against the
unmodified Fortran with only namelist changes:

1. **T1** — `default-C24` with the pressure solve preconditioned by a diagonal.
   Needs quadrature, assembled (cell-local) operators, mass matrices, divergence,
   boundary conditions, field vectors, the GCR and BiCGStab solvers and the Schur
   preconditioner. Reference: `reference/gw-t1-diag-4` (4 steps, debug log with every
   solver residual). Checksums: wind `4330F283603B2EC1`, buoyancy `3F938F2B3FB04C6D`,
   pressure `4100E8D3C2BA1847`.
2. **T2** — the official `default-C24` test, whose preconditioner is a vertical
   (tridiagonal) solve. Adds column-assembled operators and the W2V/W2H spaces.
3. **T3** — the multigrid test and the shipped example. Adds mesh hierarchies,
   inter-grid maps, restriction and prolongation.

### T1 result: bit for bit, 36 steps (single process, reference order)

The port of `gravity_wave` with the diagonal pressure preconditioner reproduces the
unmodified Fortran exactly: all 412 numeric log lines (every GCR and BiCGStab residual
of every step, and the field ranges) and the three checksums.

| Run | wind | buoyancy | pressure | Result |
|---|---|---|---|---|
| 4 steps | `4330F283603B2EC1` | `3F938F2B3FB04C6D` | `4100E8D3C2BA1847` | identical |
| 36 steps | `4332D71AA8DB68CC` | `3F969B98C4C357C8` | `41182ECF86D9837D` | identical |

Port run time for 36 steps on one thread is 45 s; the Fortran (a debug-optimised
build with run-time checks) takes about 140 s. Not a fair timing comparison.

This holds only with `--reference-order` on one process. Threaded and MPI runs of
this app are not yet matched; see "Open" below.

### What was ported for T1

- Gaussian quadrature and basis functions evaluated at quadrature points.
- Cell-local assembled operators: W2, W3 and Wtheta mass matrices, the divergence
  operator, the buoyancy coupling operator Q, an LU inverse of the W3 mass matrix,
  operator-times-operator, lumped (diagonal) mass matrices.
- Kernels that apply them: matrix-vector, transpose matrix-vector, discontinuous
  matrix-vector, boundary conditions.
- Field vectors, the GCR and BiCGStab solvers with the Fortran's log messages, the
  mixed operator, the Schur-complement preconditioner and the pressure operator.
- The analytic initial buoyancy and the time-stepping algorithm.

Supported configuration only: lowest order, buoyancy in Wtheta, no multigrid,
pressure preconditioner `diagonal` or `none`, GCR outer solver.

### Finding 5: LFRic's solvers run in single precision by default

The first run agreed with the Fortran to only about 7 digits. The cause: LFRic builds
with `R_SOLVER_PRECISION ?= 32`, so everything inside the iterative solvers (fields,
operators, the scalars passed to them) is 32-bit, while the model state is 64-bit.
The state is converted on the way in and the increment on the way out.

The port now does the same. Fields, operators, kernels, built-ins and solvers are
templates on the precision. Three details had to match exactly:

- Dot products and norms add up in 64 bits, but each product is formed in 32 bits.
- Solver scalars are computed in 64 bits and rounded to 32 on each use.
- The kernel that builds a 32-bit mass matrix from 64-bit geometry rounds each
  quadrature term to 32 bits **before** adding it, not the finished sum.

### Finding 6: MATMUL's summation order depends on precision, length and call form

This is an extension of Finding 2, and it cost the most time in this stage.

After Finding 5 was handled the port matched for 22 steps and then drifted at step
23. One element of the solver's right-hand side differed by one unit in the last
place of a 32-bit number. Its cause was upstream, in 64-bit arithmetic: the two codes
had been computing that 64-bit right-hand side with last-bit differences from step 1,
and the differences had been invisible because the values are rounded to 32 bits
before the solver sees them. At step 23 one value landed close enough to a rounding
boundary for the last-bit difference to tip it. The odds of that are about 1 in
500 million per value, which is why it took 22 steps.

The 64-bit difference is in `transpose_matrix_vector_kernel`, which calls
`MATMUL(TRANSPOSE(matrix), x)`. Measured with a standalone Fortran program
(gfortran 15.2, this AMD CPU, 1 to 17 terms, 300 random cases each, every case
reproduced exactly by the rule below):

| Call | Precision | Terms | How the library sums |
|---|---|---|---|
| `MATMUL(a, x)` | either | any | in order, fused multiply-add |
| `MATMUL(TRANSPOSE(a), x)` | double | 1–2 | in order, fused |
| | double | 3 or more | two lanes (even and odd terms), unfused; lanes added; a last odd term fused |
| | single | 1–9 | in order, fused |
| | single | 10 or more | two lanes, as above |

So the same kernel, same source line, sums six terms one way in 32 bits and another
way in 64 bits. The port had used the in-order fused sum for both, which was right
for the 32-bit solver and wrong for the 64-bit right-hand side.

`coords::matmul_transposed_dot` now reproduces the table. It is a measured rule for
this compiler and CPU, not derived from the library's source. The library chooses
its MATMUL variant by CPU vendor and features at run time (AMD here gets a 128-bit
AVX and FMA variant), so a different CPU can give different last bits from the same
executable. That is a plausible contributor to Finding 4.

Consequence for checking: a checksum that matches does not prove every intermediate
matches. Here 64-bit intermediates were wrong in the last bit for 22 steps with
every output identical.

### How the step-23 difference was found

- **Fingerprints.** `LFRIC_TRACE=1` makes the port log `DBG <name> <hex>`, the bit
  pattern of a field's sum of squares, at chosen points. The same lines were added
  to copies of the Fortran sources. Comparing the two streams (111,280 lines to the
  first difference) placed it in the third pressure solve of step 23.
- **Finer fingerprints** in the outer solver, mixed operator and Schur preconditioner
  narrowed it to one dot product, `res . v`.
- **Whole-vector dumps** (`LFRIC_DUMP_GCR=first,last` in the port, the same in the
  Fortran) showed a single element of the residual differing before the solve began.
  A sum-of-squares fingerprint cannot see one element changing by one unit in the
  last place when the element is small beside the total, so fingerprints alone were
  not enough.
- The standalone MATMUL program then gave the rule.

### Problems and how they were handled

- **First instrumented Fortran build failed** on `-Werror=conversion`: a debug scalar
  was declared in solver precision but received a 64-bit sum. Declared 64-bit.
- **Second instrumentation edited the wrong routine**: the solver file declares each
  solver twice (interface and implementation) and the edit landed on the interface.
  Also two modules lacked imports the debug lines needed. Sources restored from
  `reference/instrumented-backup/` and redone against the implementation.
- **Adding a debug routine to a widely-used module broke the incremental build**
  ("mismatch in components of derived type"): modules compiled before and after the
  change disagreed. The routine was moved inside the solver file, which nothing else
  depends on, and the stale compiled files were deleted.
- **The Fortran log sometimes goes to standard output instead of a `PET` file**
  depending on the configuration; fingerprints are taken from whichever exists.
- After every instrumented build the Fortran sources are restored and `git status`
  checked. The reference binary `reference/install/gravity_wave.fast-debug` was built
  before any instrumentation and has not been rebuilt.

Instrumented binaries kept for reuse: `gravity_wave.instrumented` (pressure operator
and BiCGStab fingerprints), `.instrumented2` (GCR, mixed operator, Schur
fingerprints), `.instrumented3` (GCR vector dumps for inner iterations 166–167).

### T1 on MPI: bit for bit on 2, 3, 6, 12 and 24 processes

| Processes | Steps | Numeric log lines identical | Checksums |
|---|---|---|---|
| 2 | 4 | 3112 / 3112 | identical |
| 3 | 4 | 3121 / 3121 | identical |
| 6 | 4 | 3085 / 3085 | identical |
| 12 | 4 | 3138 / 3138 | identical |
| 24 | 4 | 3134 / 3134 | identical |
| 6 | 36 | 412 / 412 | identical |

Each is compared with a Fortran run on the same number of processes (the Fortran's
own results differ between process counts, as expected).

**Problem: on 6 processes the port's outer solver stopped converging at step 4.**
Fingerprints against the instrumented Fortran on 6 processes put the first difference
in the Schur preconditioner's back-substitution, right after a field copy. Cause: the
port's copy built-in (`setval_X`) copied the depth-1 halo too and marked it up to
date, as `setval_c` does. The generated Fortran copies owned and annexed values only
and marks the halo stale, because the source's halo may itself be stale. The port
was therefore using stale pressure values at process boundaries. Fixed in
`builtins.hpp`. `simple_diffusion` had not shown it because it never copies a field
whose halo is stale.

### T2 result: the Met Office `default-C24` test, bit for bit

T2 swaps the pressure preconditioner for the one the official test uses: a vertical
(tridiagonal) solve built from column-assembled operators.

| Run | Processes | Steps | Numeric log lines identical | Checksums |
|---|---|---|---|---|
| Cartesian coordinates | 1 | 4 | 1547 / 1547 | identical |
| Native coordinates | 1 | 4 | 1572 / 1572 | identical |
| Cartesian | 2 | 4 | 1540 / 1540 | identical |
| Cartesian | 6 | 4 | 1533 / 1533 | identical |
| `default-C24` as shipped | 1 | 36 | 412 / 412 | identical |
| `default-C24` as shipped | 6 | 36 | 412 / 412 | identical |

`default-C24` checksums (1 process): wind `4332D71A7702851C`, buoyancy
`3F969B98A5FDF167`, pressure `41182ED0EEA7F003` — the values this machine's Fortran
gives in Finding 4. It matched on the first run; the T1 work had already removed
the precision and summation-order traps.

Ported for T2:

- The W2V and W2H function spaces (vertical and horizontal parts of W2).
- `ColumnwiseOperator`, LFRic's column-assembled banded matrix, with the band
  arithmetic for products and sums.
- The columnwise kernels: assemble, assemble the lumped inverse of the vertical mass
  matrix, assemble the horizontal Helmholtz term, multiply, scaled add, and the
  tridiagonal (Thomas) solve.
- Operator transpose and operator boundary conditions.
- The preconditioner itself (`gw_pressure_precon_alg_mod`).

### Finding 7: an argument is passed without being set

`gw_pressure_precon_alg_mod` declares a logical `extend_mesh`, never assigns it, and
passes it to the W3 mass-matrix kernel, where it chooses which cubed-sphere panel the
cell's geometry is computed on. (The sister module `gw_pressure_operator_alg_mod`
sets its own copy to `.false.` before the same call.) The debug builds initialise
logicals to true, so in the reference the kernel takes every cell's panel from the
first cell on the process; an optimised build would use whatever is in memory.

Measured effect: none. With the flag forced either way the port's output is
identical to the Fortran's, in both Cartesian and native coordinates. The kernel
only uses the determinant of the Jacobian, which a rotation between panels does not
change, and the result is rounded to 32 bits. So it is a latent defect, not one that
changes today's answers. The port passes `true`, matching the reference build.

### T3 result: multigrid, bit for bit

T3 adds the multigrid preconditioner: a V-cycle over a hierarchy of meshes, smoothed
on each level by the T2 vertical solve.

| Run | Meshes | Processes | Steps | Numeric log lines identical | Checksums |
|---|---|---|---|---|---|
| One level (smoother only) | C16 | 1 | 2 | 520 / 520 | identical |
| Two levels | C16, C8 | 1 | 2 | 354 / 354 | identical |
| Shipped example | C16, C8, C4, C2 | 1 | 36 | 408 / 408 | identical |
| Shipped example | same | 2 | 36 | 408 / 408 | identical |
| Shipped example | same | 6 | 36 | 408 / 408 | identical |
| Met Office `multigrid-C24_MG` | C24, C12, C6, C3 | 1 | 36 | 142 / 142 | identical |
| Met Office `multigrid-C24_MG` | same | 6 | 36 | 142 / 142 | identical |

The mesh for the Met Office test was generated here with LFRic's own mesh generator
from their configuration (`reference/mesh-C24_MG`). That test applies the V-cycle
once per pressure solve with no Krylov iteration (`prec_only`).

Ported for T3:

- Reading any named mesh from the file, so a chain of meshes can be built; each is
  partitioned and extruded like the prime mesh, with its own coordinate fields
  (using `coord_order_nonprime`) and its own operators.
- The coarse-to-fine cell maps from the mesh file, converted to this process's local
  cell numbers.
- The restriction and prolongation kernels and their loops.
- The pressure operator and the vertical preconditioner on any level.
- The V-cycle and smoother (`multigrid_preconditioner_alg_mod`).
- The precondition-only solver.
- List values in namelists (`chain_mesh_tags = 'C16','C8','C4','C2'`).

The multigrid code matched the first time it had the right input. The one problem was
upstream of it:

### Finding 8: the shipped example's perturbation is centred on a "missing data" value

The first multigrid run differed from the Fortran by about 1% before any pressure
solve, and the same happened with multigrid switched off, so the cause was in the
example's configuration. It omits `pert_centre`, the longitude of the initial
buoyancy perturbation. LFRic does not default a missing namelist value or stop: the
variable keeps its "real missing data" marker, -32768 x 32768 = -1073741824, and the
code uses it as a longitude in degrees. Reduced modulo 360 that is 296 degrees east,
so the example runs, with its perturbation 176 degrees away from the 120 degrees the
Met Office test configurations set.

The port had assumed 120. It now does what LFRic does (`lfric::RMDI`), which is what
made the example match.

This is the same class of defect as Finding 1 (a missing mesh attribute left at the
same marker and then used): missing inputs pass through as a large number instead of
being rejected.

### Met Office multigrid checksums

| Field | This machine, 1 process | This machine, 6 processes | Met Office (azspice) | Met Office (ex1a) |
|---|---|---|---|---|
| wind | `43339A6A2662E7C6` | `43338349D39F7C22` | `433371463944E73C` | `43337CFD0675A410` |
| buoyancy | `3F968C19EBD42270` | `3F9688F965542805` | `3F9688E1FBBC4398` | `3F968A504A000610` |
| pressure | `413E0C517B2170F9` | `413E30AB6F8D408F` | `413E49DBD0794CB4` | `413AD98954E36182` |

Agreement is about three significant digits everywhere, including between the Met
Office's own two platforms and between 1 and 6 processes here. This test does a fixed
amount of work per pressure solve instead of iterating to a tolerance, so its result
depends on the decomposition and platform much more than `default-C24` does. Nothing
here contradicts Finding 4, and nothing here could be matched to their numbers.

### Threaded runs

`default-C24`, 36 steps, without `--reference-order` (coloured loops, Kokkos OpenMP):

| Threads | Wall time | Checksums vs the serial Fortran |
|---|---|---|
| 1 (reference order) | 26 s | identical |
| 1 (coloured) | 29 s | wind 7e-8, buoyancy 2e-7, pressure 4e-6 relative |
| 8 (coloured) | 6.9 s | the same differences as 1 thread |

The coloured order changes the order in which neighbouring cells add into shared
values, in 32 bits, and the Krylov solvers amplify that. The Fortran has the same
property between its serial and OpenMP builds. The result did not change between 1
and 8 threads. Not compared against a Fortran OpenMP build, so "the threaded port
equals the threaded Fortran" is not established for this app. Timings were taken
while other jobs were running and are indicative only.

### Open

- Threaded `gravity_wave` is not checked against a threaded Fortran run.
- Not ported: limited-area (masked) multigrid transfers, tiled colouring, the other
  Krylov solvers, higher-order elements, buoyancy in W0 or W3, an initial wind, the
  rotating reference state. The app stops with a message if asked for one of these.
- The multigrid levels' partitions are assumed to nest (each coarse cell's fine
  cells on the same process). LFRic checks this; the port does not.

### Tests

`ctest` has 57 cases (was 36):

- Fifteen `gravity_wave` regressions covering the diagonal, tridiagonal and multigrid
  preconditioners, native and Cartesian coordinates, 1, 2 and 6 processes, and
  36-step runs.
- Six unit tests for the new pieces: the W2V and W2H spaces, the band arithmetic of
  columnwise operators, the tridiagonal solve (checked by multiplying back), 32-bit
  dot products summed in 64 bits, the MATMUL summation rule, and list-valued
  namelist entries.

All 57 pass in the release build (86 s).

**Problem: the debug build is too slow for the solver tests.** At `-O0` with bounds
checking `gravity_wave` takes minutes per time step, so the full debug suite was
stopped after five minutes on its first solver case. A third preset, `checked`
(optimised, with Kokkos bounds checking), was added for this: all 57 tests pass in
it in 9 minutes, with no out-of-bounds access and the same bit-for-bit results. The
`debug` preset still passes its 42 non-solver tests (37 s).

Also added: the app now refuses any initial wind profile other than `none`, the one
profile ported, instead of silently ignoring the setting.

The Fortran build tree was rebuilt from the restored sources at the end and
reproduces the reference checksums, so it no longer holds an instrumented build.

## 2026-11-24 — Stage 5: the nonlinear dynamical core (gungho_model) — in progress

Goal: start on `gungho_model`, LFRic's full compressible dynamical core without
physics. Its science library is 440 files and 127,000 lines of Fortran before code
generation, against 4,000 for `gravity_wave`, so this stage is taken one Met Office
test at a time and only the code each test runs through is ported.

### Reference build

- **Built the unmodified Fortran `gungho_model`** (1,148 source files after code
  generation, 2 minutes on this machine). `reference/scripts/build_gungho_model.sh`
  rebuilds it; the executable is `reference/install/gungho_model.fast-debug`.
- Generated the C12 mesh the small tests use with LFRic's mesh generator
  (`reference/mesh-C12`) and the test namelists from the Met Office Rose
  configurations.

### Plan

Three of the Met Office's own tests, in order of how much of the model they use:

1. **G0** — `no-timestep-method-C12`: builds the initial state and stops. Tests the
   mesh in native coordinates with quadratic horizontal coordinate fields, the
   idealised gravity-wave state, hydrostatic balance and the equation of state.
2. **G1** — `runge-kutta-for-linear-C12`: 30 explicit Runge-Kutta steps of the
   nonlinear equations. Adds the transport scheme (method of lines), the pressure
   gradient, Coriolis, the Chebyshev mass-matrix solver.
3. **G2** — `semi-implicit-for-linear-C12`: 3 semi-implicit steps. Adds the
   nonlinear residuals and the mixed solver around the Helmholtz solve.

### G0 result: the initial state, bit for bit

| Field | Checksum (both codes) |
|---|---|
| rho | `40C40D2C36000B8A` |
| theta | `41DAFF7C0FCF8CFC` |
| u | `0` |

It matched on the first run. Ported: potential temperature sampled from the analytic
test state (with the rotating background), height fields, the hydrostatic Exner
pressure integration, and density from the equation of state. The analytic profiles
moved to `science/idealised.hpp` so both apps can use them.

Small things fixed on the way: Fortran's `Z16` prints zero as a blank-padded `0`,
not sixteen zeros, and the port's checksum file now does the same; `compare.py`
reads it and also compares the transport and Chebyshev log lines.

### G1 progress: the Runge-Kutta step without advection

Ported so far for G1 and checked against the Fortran's log to all eight printed
digits (not yet a bit-for-bit result; the checksums need the advection terms):

- The Runge-Kutta driver (`rk_alg_timestep_mod`), the boundary and volume parts of
  the pressure gradient (face quadrature, cross stencil), the geopotential, the
  Coriolis operator, the Chebyshev mass-matrix solver and the Exner pressure
  projected from the equation of state. First-stage wind increment: Fortran
  `-0.11833687E+06 0.11833687E+06`, port the same.
- The transport controller's diagnostics from the wind: 3D Lipschitz number,
  horizontal, vertical and total Courant numbers (which need the upwind face
  volumes and the vertical departure distance). Second-stage values, both codes:
  `0.18272157E-09`, `0.18563078E-09`, `0.66190637E-16`, `0.18563080E-09`.

The mesh-operator cache (`FemConstants`) and the mass-matrix solver moved out of
`gravity_wave` into `science/` so both apps share them; all 57 existing tests still
pass after the move.

### Finding 9: the "ssp4" Runge-Kutta scheme does not combine its stages

`rk_alg_timestep_mod` stores a tendency for each stage and a table of weights
`ak(stage, s)`, then forms each stage's right-hand side with

    do stages = 1, stage
      call bundle_axpy( self%ak(stage,stages), self%rhs_prediction(:,stage), &
                        self%rhs, self%rhs, bundle_size )

The tendency index is `stage`, the current stage, on every pass; the loop variable
`stages` only selects the weight. So each stage uses its own tendency multiplied by
the sum of its row of weights (1/2, 1, 1/2, 1 for "ssp4"), and the tendencies of
earlier stages, which the scheme stores, are never used. A four-stage SSP scheme
needs them. As coded the step is a second-order midpoint-like method with four
evaluations. The port reproduces the code as written. Status: read from the source
and consistent with the matching increments above; whether it is intended is for
the Met Office to say. It affects only the explicit Runge-Kutta option, not the
semi-implicit scheme used operationally.

## 2026-11-27 — Stage 5 continued: G1, the explicit nonlinear step, bit for bit

### G1 result

The Met Office `runge-kutta-for-linear-C12` test: 30 Runge-Kutta steps of the
nonlinear compressible equations on a C12 cubed sphere, 5 layers, native
coordinates, rotating.

| Run | Numeric log lines identical | Checksums |
|---|---|---|
| 30 steps (the test as shipped) | 1082 / 1082 | identical |
| 1 step | all | identical |
| 1 step, not rotating | 38 / 38 | identical |
| 2 forward-Euler steps | 20 / 20 | identical |

Checksums after 30 steps, both codes: rho `40A3EC6B5F76F0CA`, theta
`41BEDEE1B8CBB56F`, u `43A9CD8E7B0FA0C0`.

**This machine reproduces two of the Met Office's three published checksums
exactly.** Their known-good values for this test (azspice, GNU) are rho
`40A3EC6B5F76F0CA`, theta `41BEDEE1B8CBB56F`, u `43A9CD8E7B6B721B`: density and
potential temperature agree to the last bit and the wind to nine digits. That is the
first exact agreement with a published value in this project, and it narrows
Finding 4: what differs between the machines is in the wind's path (the mass-matrix
solve or the MATMUL-dependent operators), not in the model as a whole.

Single process, reference order only. MPI and threads are not yet tried for this
app.

### What was ported for G1

- The transport scheme for this configuration ("method of lines", finite-volume
  operators, one forward-Euler stage): the controller's wind diagnostics; density
  in flux form; potential temperature and the three Cartesian wind components in
  advective form.
- Reconstruction weights: the 2D least-squares polynomial fit over a 3 x 3 block of
  columns (for W3 and Wtheta, with Gaussian, Gauss-Lobatto, face and edge
  quadrature), and the vertical weights (two-cell "reversible", three-cell upwind,
  and derivative weights).
- Region stencils, with LFRic's cell order and the 8-cell case at cube corners.
- The wind converted to Cartesian components at cell centres and projected back.
- From the earlier G1 entry: the Runge-Kutta driver, pressure gradient, Coriolis,
  geopotential, Chebyshev solver, Exner projection.

`gungho_model` in the port is now about 2,000 lines; it stops with a message for any
option outside this configuration.

### Finding 10: MATMUL of two matrices sums differently in each part of the result

The reconstruction weights come from a least-squares fit that calls
`MATMUL` on a (6 x 9)(9 x 6) and a (7 x 7)(7 x 9) product. For two matrices
gfortran's library uses a blocked routine, and measuring it (200 random cases per
shape, every element reproduced) shows four different summation rules depending on
where the element sits: inside the largest block of four rows and columns, in a
leftover row, in a leftover column, or in both. They differ in the number of lanes,
in which additions are fused, and in whether products are paired first.
`science/gfortran_matmul.hpp` reproduces the rule for these two shapes and refuses
others. Like Finding 6 it is a property of this compiler library on this CPU.

### Finding 11: three formulas for one Jacobian

LFRic computes the derivative of Cartesian position with respect to cubed-sphere
coordinates in three places, each factored differently: `jacobian_abr2XYZ` (used
point by point), `jacobian_abr2XYZ_vec` (used inside quadrature loops) and a third
inside `sci_native_jacobian_mod` (used when converting the wind). Mathematically
identical; they round differently in the last bit or two. So the same geometry
gives slightly different numbers depending on which kernel asks.

The port had used the first form everywhere. That was invisible in `gravity_wave`,
whose operators are rounded to 32 bits before use, and showed here as a wind
checksum wrong in the 12th digit.

### Problems and how they were handled

- **The wind was wrong in the 12th digit after two steps while density and
  temperature were exact.** The first suspect was the newest code, wind transport.
  Dumping the transport fields from both codes showed the wind already differed by
  a few units in the last place after step one, where its checksum had matched:
  again a sum-of-squares checksum hiding last-bit differences. A second dump of the
  first stage showed the residual identical and the result of the mass-matrix
  solve different, which pointed at the 64-bit mass matrix and so at Finding 11.
- **Bisecting with namelist changes was quick and useful**: forward Euler for one
  step (matched), two steps (did not), rotation off (did not) separated the
  mass-matrix problem from Coriolis and transport before any instrumentation.
- **A unit test I wrote for the MATMUL rule had the wrong expected value** (my
  arithmetic, not the code); corrected.
- The Fortran sources were restored after each of the two instrumented builds
  (`gungho_model.instrumented`, `.instrumented2`; the second deliberately zeroes a
  field to isolate one kernel and is only valid for its first-stage dumps).

### Open

- G2, the semi-implicit step, is not started.
- `gungho_model` has not been run on MPI or threads. Its transport reads neighbour
  cells' reconstructions and wider stencils, so halo depths and the generated
  loop bounds need porting first (`get_required_stencil_depth`).
- The app's own debug-level transport diagnostics are not reproduced, only the
  info-level lines.

### Tests

`ctest` has 62 cases (was 57): four `gungho_model` regressions and a unit test of
the matrix-product rule. All pass in the release build (112 s).

### Repository

On 2026-11-27 the project became a git repository, pushed to a private GitHub
repository at the owner's request. Third-party sources, toolchains, build output and
the port's run output are git-ignored; the reference run configurations, logs and
checksums the tests compare against are included.

## 2026-11-27 — Stage 5 continued: G2, the semi-implicit step, bit for bit

### G2 result

The Met Office test `semi-implicit-for-linear-C12` (cubed sphere C12, 5 layers,
dt = 10 s, 3 steps, 2 outer x 2 inner iterations per step) run by the port against
the unmodified Fortran, single process, Fortran loop order:

| Run | Numeric log lines identical | Checksums |
|---|---|---|
| 3 steps, info log | 128 of 128 | rho, theta, u identical |
| 1 step, debug log (residuals of each equation, increments) | all | identical |
| Runge-Kutta stepping with five-stage transport, 5 steps | 182 of 182 | identical |
| Tolerances tightened so the solvers iterate, 2 steps | 217 of 217 | identical |

Checksums after 3 steps: rho `40A3EC6A14AC65B7`, theta `41BEDEE1880FB537`,
u `4316C180C0B73001`.

This is the time-stepping scheme LFRic uses operationally, in its simplest
setting: dry, no physics, flat surface, lowest-order elements.

**It matched on the first run.** The transport change (below) and then the whole
solver, about 1,600 new lines, each gave identical checksums the first time they
were compiled and run. Nothing had to be instrumented or bisected. The reasons, as
far as I can tell: every rule that caused trouble earlier (32-bit arithmetic,
MATMUL orders, loop bounds, built-in semantics) was already written down and
encoded in shared helpers, and I read the generated PSy layer for loop bounds
before writing instead of after a mismatch.

### What was ported for G2

- **Multi-stage transport.** The method-of-lines scheme now takes any of LFRic's
  Runge-Kutta schemes (this test uses the five-stage one). Every stage but the last
  uses an upwind-biased vertical reconstruction and advances in advective form; the
  last uses the centred "reversible" one and, for density, forms the flux. That
  needed the upwind vertical-derivative weights for Wtheta (two sets, one per wind
  direction). The semi-implicit scheme transports with the mean of the winds at the
  start and latest end of the step.
- **Residuals of the nonlinear equations** (`rhs_alg`, lowest-order form): a
  pressure-gradient kernel that averages theta across faces, the sampled
  equation-of-state residual, and Exner pressure recovered from the equation of
  state after each solve.
- **The linearised operators** (`si_operators_alg_mod`): eight cell-local
  operators and several fields built about a reference state, all in 32 bits:
  equation-of-state derivatives, the weighted divergence and its boundary term
  (face quadrature and neighbour cells), buoyancy and theta-advection projections,
  the lumped inverse of the wind operator, and from those the nine-point pressure
  ("Helmholtz") operator and its tridiagonal part.
- **The solvers**: block GCR (convergence judged per field) on the mixed system of
  horizontal wind, vertical wind and pressure; its preconditioner, which eliminates
  the wind with a lumped mass matrix, solves the pressure equation by BiCGStab with
  a column tridiagonal preconditioner, and substitutes back; the "optimised" split
  form of the mixed operator.
- **The time step itself**: outer loop (transport), inner loop (residual, solve,
  update), reference state refreshed on its timer.

New files: `apps/gungho_model/si_operators.cpp` (operators), `semi_implicit.cpp`
(solvers and the step), `semi_implicit.hpp`. `solver.hpp` gained block GCR.

### Measured, not assumed

One new MATMUL shape appears, in the W2 normalisation: `MATMUL(TRANSPOSE(J), J)`
and `MATMUL(JTJ, v)` on 3 x 3 matrices in 64 bits. A 200-case test program built
with the reference flags showed both are summed in order with fused multiply-adds
(1800 of 1800 and 600 of 600 elements), unlike the transposed matrix-vector form
of Finding 6. The port uses that.

### Notes

- **The linear system is solved loosely.** With these settings block GCR stops
  after one iteration every time, because each field's residual is already below
  the absolute tolerance of 1e-3; the pressure solve inside it converges in one
  BiCGStab iteration. So this test exercises one pass through every operator and
  preconditioner but little of the iteration logic (restarts, orthogonalisation
  against earlier directions). So I made a second reference with the absolute
  tolerances lowered to 1e-12 and the relative one to 1e-5 (`gm-g2-si-tight`):
  block GCR then runs up to six restart cycles of four directions each, and the
  port still matches every line and checksum.
- **The Met Office's stored checksums for this test** are rho `...65B5` / `...65B4`
  and theta `...B536` / `...B538` on their two platforms (ours end `65B7` and
  `B537`), and wind agreeing with ours to nine digits. Their files are labelled
  64-bit; this build's solver is 32-bit. As before, the port matches the Fortran
  as built here.
- Splitting the wind into horizontal and vertical parts: LFRic picks, with "face
  selector" fields, one cell to copy each shared face from. The port copies from
  both cells, which gives the same values on one process. On several processes
  the two may not be equivalent at partition edges; to check when MPI is done.

### Problems

- Only build errors: two brace-initialiser lists mixing const and non-const
  pointers.
- The debug-level reference showed one debug line the port did not print
  ("Lipschitz diagnostics for splitting None"); added. The per-direction Lipschitz
  statistics LFRic prints at debug level are still not reproduced; `compare.py`
  does not look at them.

### Open

- `gungho_model` on MPI and threads: done the same day, next entry.
- Options not ported stop with a message: moisture, physics, orography, damping
  layer, multigrid pressure preconditioner, analytic elimination, other mixed and
  pressure solvers, the "cheap update" and consistent-metric transport options.

### Tests

`ctest` has 67 cases (was 62): four more `gungho_model` regressions (five-stage
transport, one semi-implicit step at debug level, three steps, tight tolerances)
and a unit test of block GCR.

## 2026-11-27 — Stage 5 continued: gungho_model on MPI and threads, bit for bit

### Result

Each process count gets its own Fortran reference, because the Fortran's answers
change in the last digits with the number of processes (sums in a different order).

| Run | Processes x threads | Log lines identical | Checksums |
|---|---|---|---|
| Runge-Kutta, 1 step | 6 | 38 of 38 | identical |
| Runge-Kutta, 30 steps | 2; 6 | 1082 of 1082 | identical |
| Semi-implicit, 3 steps | 2, 3, 6, 12, 24 | 128 of 128 | identical |
| Semi-implicit, tight tolerances | 6 | 217 of 217 | identical |
| Semi-implicit, reference order | 1 x 8; 6 x 2 | all | identical |

(24 processes on this 16-core machine is oversubscribed; it is a correctness run.)

In fully parallel mode (coloured loops, parallel reductions), 1 and 8 threads give
the same answers as each other. Against the serial Fortran, rho and theta are
unchanged and the wind checksum moves by about 5e-9 (semi-implicit) or 1e-16
(Runge-Kutta). That is the expected effect of summation order in the 32-bit
solver; it was not compared with a threaded Fortran build.

### What had to change: three halo exchanges

1. **Transport reconstructions.** The Fortran holds the reconstructed face values
   as a multi-valued field and exchanges it before kernels read a neighbour's
   values. The horizontal flux kernel also runs over the first halo layer. The port
   kept them in a plain array with nothing in the halo; theta's increment went
   negative at partition edges. Now the array is exchanged face by face through
   ordinary fields, and the flux loop covers the depth-1 halo. One Runge-Kutta step
   and then 30 matched.
2. **The broken wind in the mixed operator.** Same pattern: the Fortran exchanges
   its W2Hbroken field and assembles over the depth-1 halo. Missing this changed the
   wind by 1e-3 on 6 processes; with it, by 1e-9.
3. **Two exchanges the Fortran does not do.** The remaining 1e-9 came from the port
   exchanging fields the Fortran leaves alone: the Schur preconditioner's wind
   right-hand side, and the three inputs of the mixed operator. Those kernels read
   only their own cells' values, so the generated code exchanges nothing. The
   port's extra exchange replaced this process's annexed values with the owning
   process's copies, and the two are not the same (Finding 12).

The rule that came out of it: copy the generated code's exchanges exactly,
neither more nor fewer, even ones that look harmless.

### Finding 12: one value, two copies, two answers

A W2 dof on a partition edge (an "annexed" dof) is computed on both processes that
hold a cell touching it. Assembled values such as the lumped inverse mass matrix
are sums over the two cells' contributions, six terms each, added in local cell
order. That order is owned cell first, so the two processes add the halves in
opposite orders. Their copies of the same value differ in the last bit. LFRic
never reconciles them: each process keeps using its own. Halo exchanges refresh
halo values, not annexed ones.

It is harmless for the model, but it is one reason results depend on the number
of processes. And a port that "tidies up" with an extra exchange gets a different
answer.

### How it was found

- Log comparison put the first difference inside the first pressure solve, after
  four identical residuals.
- A Fortran copy instrumented with fingerprints (`gungho_model.instrumented3`)
  showed everything identical, including all nine pressure-operator fields, up to
  the Schur preconditioner's pressure right-hand side, which was off by one unit in
  the last place.
- Fingerprints cover owned values only, so the next instrumented copy
  (`.instrumented4`, `.instrumented5`) dumped the preconditioner's inputs and
  outputs per process, raw. The inputs matched everywhere, including annexed
  values. Their product did not, at annexed values only. The only thing between
  the two was the port's exchange.
- The Fortran sources were restored after each instrumented build; `git status` in
  `lfric_apps` shows only `dependencies.yaml`, as before.

The face-selector worry from the G2 entry was unfounded: every face of an owned
cell is still written by an owned cell, with the same value either way.

### Problems

- The instrumented Fortran first failed to build twice. PSyclone recognises a field
  only by the literal type name `field_type`, so a renamed import is rejected. The
  logging constant had to be imported explicitly.
- The first instrumented run wrote nothing: the run directory lacked the XIOS
  `iodef.xml`. Now the whole reference directory is copied.
- With 10 or more processes the Fortran names its logs `PET00...`; the comparison
  script was pointed at the right file.

### Open

- Threaded Fortran: not built, so threaded runs are compared with the serial order.
- Options not ported (moisture, physics, orography, multigrid pressure solver and
  the rest) still stop with a message.

### Tests

`ctest` has 75 cases (was 67): eight `gungho_model` regressions on 2, 3 and 6
processes and on 2 and 8 threads.

## 2026-11-27 — Stage 5 continued: gungho_model with orography, bit for bit

Goal: terrain-following levels over an analytic mountain, the smallest step that
changes the geometry without bringing in physics.

### What was ported

- `setup_orography_alg` / `assign_orography_field` for analytic orography in native
  coordinates (`analytic_orography_spherical_native`), with the DCMIP 2.0.0 mountain
  (`dcmip200_orography_spherical`) and both ways the levels follow the surface:
  `linear` and `smooth` (with a stretching height). Each coordinate point keeps its
  alpha and beta; its height is moved. Applied before the FEM constants are built,
  as in the Fortran.
- Nothing else needed changing. Every kernel already took its geometry from the
  coordinate fields, and those were only ever constant horizontally in a cell
  before; they now are not.

### Tests

The Met Office's `dcmip200` test also needs an initial state (`const_lapse_rate`)
and wind profile (`constant_uv`) that are not ported, so these are the existing
gravity-wave tests with the mountain added (2 km high, as in the Met Office's
settings):

| Configuration | Processes x threads | Lines identical |
|---|---|---|
| Initial state | 1 | all, checksums identical |
| Runge-Kutta, 30 steps | 1; 6 | 1082 of 1082 |
| Semi-implicit, 3 steps (`lagged_orog` on, as in the Met Office test) | 1; 1 x 8; 6 x 2 | 131 of 131 |
| Same with `lagged_orog` off | 1 | 131 of 131 |
| Same with smooth stretching (6 km) | 1 | 131 of 131 |

The mountain changes the semi-implicit wind checksum from `4316C180C0B73001` to
`433056AC03EE8B26`, so the geometry is really exercised.

### Problems

- **The first port run was off by 3% in density.** On the host, Kokkos's
  `create_mirror_view` returns the field's own memory, so the "copy" of the input
  heights was the field being written. Coordinates live in Wtheta, where the top
  point of one layer is the bottom point of the next, so those points were moved
  twice. A Fortran copy that logged the coordinate fields' sums before and after
  (`gungho_model.instrumented6`) showed the input sums differed, which pointed
  straight at it. Fixed with a real copy. Fortran source restored afterwards.
- The Fortran runs hung at start-up until `HWLOC_COMPONENTS=-gl` was set again
  (the Open MPI singleton hang noted before).

### Finding 13: the planet's radius added twice

`analytic_orography_spherical_native` passes `chi_3 + domain_surface` (height
plus planet radius) to `chi2llr`, which takes a height and adds the radius again.
Only longitude and latitude are used, so there is no visible effect. The port has
to copy it, because the larger radius changes the last bits of the angles.

### Tests

`ctest` has 82 cases (was 75): seven orography regressions.

## 2026-11-27 — Stage 5 continued: the DCMIP 2.0.0 state, a projected wind, full buoyancy terms

Goal: the pieces of the Met Office `dcmip200` test that sit on top of the mountain.

### Scoping correction

I had described the Met Office mountain test as "an initial state and a wind
away". Generating its namelist showed more: it also uses the FFSL transport scheme
(flux-form semi-Lagrangian, not the method of lines ported so far), the multigrid
pressure solver inside `gungho_model`, `p2theta_vert = false`, and a C24 mesh with
30 levels for 864 steps. This entry does the parts that do not need FFSL or
multigrid; those two are the next, larger steps.

### What was ported

- **`const_lapse_rate`** (the DCMIP 2.0.0 state): temperature falling 6.5 K/km from
  `theta_surf`, pressure in hydrostatic balance (`reference_profile`).
- **Wind by projection** (`init_u_field`, `initial_u_code`): the right-hand side
  integrates J b . u over each cell for the `constant_uv` profile, converted from
  east/north to Cartesian components, then the W2 mass-matrix solve.
- **Full buoyancy operators** for `p2theta_vert = false`:
  `weighted_proj_2theta`, `weighted_proj_theta2` and their face terms
  (`..._bd`, with the mean of the two cells' values on each side face).
- **The mixed operator's general path**, which LFRic uses whenever its optimised
  set-up does not apply: the wind recombined into one W2 field, the implied theta
  increment formed explicitly, then `apply_mixed_lu_operator` and
  `apply_elim_mixed_lp_operator`, with the generated code's halo exchanges.

### Results

The mountain configuration with `test = const_lapse_rate`, `constant_uv` (10 m/s
east, 5 m/s north), `rotating` and `p2theta_vert` off. All bit for bit, first try:

| Run | Processes x threads | Lines identical |
|---|---|---|
| Initial state (wind checksum nonzero) | 1 | all |
| Runge-Kutta, 30 steps | 1 | 1082 of 1082 |
| Semi-implicit, 3 steps | 1; 6 x 2 | 134 of 134 |
| Semi-implicit, tolerances tightened (solvers iterate) | 1 | 258 of 258 |

The Met Office's own setting has zero wind; a nonzero one was used so the
projection is really tested.

### Finding 14: `constant_uv` on the sphere ignores `v0`

`initial_u_code` passes `[u0, sbr_angle_lat, sbr_angle_lon]` to the wind profile
on the sphere, so `constant_uv`'s northward wind is `sbr_angle_lat`, an angle meant
for solid-body rotation; `v0` is used only on planar meshes. The port copies it.

### Estimate given to the owner (asked mid-session)

Rough, from the pace so far (about 12,000 lines of C++ in three and a half days,
covering the 15,000–20,000 lines of Fortran the ported tests run):

- The dry dynamical core with all its options (FFSL, multigrid, moist transport,
  limited area, I/O, restarts): one to two months.
- The open-source physics libraries and LFRic's physics glue (JULES, SOCRATES,
  CASIM, UKCA and the interfaces, about 530,000 + 430,000 lines): another 6 to 12
  months, with bit-for-bit harder to keep.
- UM physics: not on this machine (licensed Met Office code, likely over a million
  lines); years, not estimated.
- GPU performance work is separate and not started.

### Tests

`ctest` has 87 cases (was 82): five new regressions.

## 2026-11-27 — Stage 5 continued: the multigrid pressure preconditioner in gungho_model

Goal: the solver set-up the Met Office's `dcmip200` test uses: `l_multigrid`, with a
V-cycle over four meshes as the pressure solver's preconditioner (or as the whole
pressure solve, `prec_only`).

### What was ported

- **The mesh chain:** each coarser mesh gets its own coordinates (with
  `coord_order_nonprime`), orography, FEM constants and cell map to the next finer
  mesh, as in the `gravity_wave` port.
- **Semi-implicit operators on every level** (`si_operators_alg_mod`'s level loop):
  the reference theta, moisture factor, density and Exner pressure are restricted
  level by level and every operator is rebuilt from them. With `l_multigrid` the
  density at W2 nodes comes from `mg_flux_kernel` (half of each cell) on every
  level, the finest included. The Helmholtz operator, its tridiagonal part and the
  lumped wind inverse are built per level from that level's mass matrices and
  normalisations.
- **The V-cycle** (`multigrid_preconditioner_alg_mod`), the same algorithm as the
  `gravity_wave` port's, around gungho's own pressure operator and tridiagonal
  solve; and the `prec_only` pressure solver.

One detail mattered: LFRic normalises the Helmholtz rows only when the
preconditioner is tridiagonal. With multigrid the rows are left as they are even
though `normalise` is set. The port does the same.

### Results

C24 mesh with three coarser levels (C12, C6, C3), 5 levels in the vertical. All bit
for bit, first try:

| Run | Processes x threads | Lines identical |
|---|---|---|
| Gravity-wave test, BiCGStab with multigrid, 3 steps | 1 | 128 of 128 |
| Same, multigrid alone (`prec_only`, the Met Office's choice) | 1 | 104 of 104 |
| Same, tolerances tightened | 1 | 231 of 231 |
| Mountain, lapse-rate state, wind, full buoyancy, `prec_only` multigrid | 1; 6 x 2 | 104 of 104 |

### What is left for the Met Office's `dcmip200` test

The FFSL transport scheme (`scheme = 3`, flux-form semi-Lagrangian, used for all
four transported fields), and then the test itself: C24, 30 levels, 864 steps of
600 s, which needs a long Fortran run for the reference.

### Tests

`ctest` has 92 cases (was 87): five multigrid regressions.

## 2026-11-27 — Stage 5 continued: FFSL transport, in progress

Goal: the flux-form semi-Lagrangian (FFSL) transport the Met Office's `dcmip200`
test uses: Strang V-H-V splitting, FFSL in both directions, SWIFT horizontal
splitting, "3D unity" reference masses, special panel-edge treatment.
`FFSL_PLAN.md` holds the detailed plan and notes.

### Reference

`reference/gm-fa2-si(-debug)`: the C12 mountain case with the lapse-rate state and
a 10 m/s wind, all three fields on split FFSL in the Met Office's equation forms
(density conservative, theta consistent, wind advective), limiters off. The debug
copy (one step, debug logging) shows every split step's departure distances and
field ranges, so it serves as a line-by-line ladder.

### Done so far (port/src/apps/gungho_model/ffsl.cpp)

- Infrastructure: face selectors, panel-edge distances, CROSS2D stencils, the FFSL
  halo depth (5, as LFRic's get_required_stencil_depth gives), per-face multi-data
  integer fields for the departure-cell ranges.
- The lazily built flux precomputations (unity, and the dry density's for theta),
  in the same order of first use as the Fortran.
- Vertical and cubed-sphere horizontal departure distances; vertical PPM (density)
  and Nirvana (wind) fluxes; the horizontal SWIFT inner and outer steps with the
  special-edge flux kernel; conservative and advective end-of-step logic.

### Result so far

Against the debug reference every log line matches through the whole density
transport (three split steps and the final rebuild from the summed flux), the
reference-field check, and the whole wind transport (three components, three
split steps each, and the resulting increment). Theta is next: it is transported
on LFRic's shifted mesh (an extra half layer at the bottom and top), which the
port does not have yet.

### Problems

- The first attempt at the stage-A configuration failed in the Fortran: 3D unity
  transport requires every field to use the same splitting, so the stage starts
  with all three fields on FFSL rather than density alone.
- The gravity-wave case starts at rest, so its first transport step tests nothing;
  the reference was rebuilt on the windy mountain case.
- I first set up the reference with LFRic's simpler sphere edge kernel, then
  switched to the "special edges" kernel the Met Office test uses, so as not to
  port a path it never takes.

## 2026-11-27 — FFSL stage A complete: all three fields, bit for bit

The split FFSL transport now covers theta as well, so the stage-A configuration
(density conservative, theta consistent, wind advective; V-H-V splitting; SWIFT
horizontal steps; special panel edges; limiters off) runs end to end.

### Theta on the shifted mesh

LFRic transports Wtheta fields as cell values of a SHIFTED mesh: one more layer,
levels half way between the prime ones plus the bottom and top. Ported: the
shifted extrusion, its coordinates (coord_order_nonprime, with the mountain
applied), FEM constants, the shifted-mesh precomputations (masses shifted from the
prime mesh, fluxes moved onto its faces), injection of theta onto it and back, the
theta dispersion correction and the consistent end-of-step update.

### Results

| Run | Processes x threads | Lines identical |
|---|---|---|
| gm-fa2-si, 3 semi-implicit steps | 1; 1 x 8; 6 x 1; 6 x 2 | 122 of 122, checksums identical |

Without the Fortran loop order the wind checksum moves by 1.6e-11 relative, from
the order of shared-face sums, as in the other configurations.

### How the last differences were found

- **One step identical, two steps not.** A difference of one unit in the last place
  appeared in step 2. Fingerprints of every split step's output matched; theta's
  vertical flux on the shifted mesh did not. A raw dump of that flux's inputs from
  an instrumented Fortran copy showed one input differing: the shifted mesh's layer
  depths. LFRic computes heights at W2 nodes by adding each cell's weighted
  contribution (height_continuous_kernel); the port evaluated them directly. The
  two agree exactly on the prime mesh's quadratic coordinates (only one basis
  function is non-zero at a face centre) but not on the shifted mesh's linear ones.
  The kernel is now ported exactly.
- **Six processes.** Three halo problems: the panel-edge distances are read through
  stencils from halo cells, so they are now exchanged (integer halo exchange added);
  the theta dispersion factor is averaged onto faces in a loop over the first halo
  cells, so it is exchanged first. Two exchanges the Fortran does not make were
  removed: of the wind before its conversion to Cartesian components, and of the
  transporting wind before the Lipschitz divergence. Each replaced this process's
  annexed values with the owner's copies (Finding 12 again). Fingerprints were too
  coarse here (a one-unit change can vanish in a sum of squares), so per-process raw
  dumps of every split step were compared directly.

### Problems

- Kokkos views cached in function-local statics outlived Kokkos and crashed the
  program at exit; the caches now live in the model.
- Instrumented runs need the whole reference directory (XIOS metadata) copied.

### Tests

`ctest` has 95 cases (was 92): FFSL on 1 process, 8 threads, and 6 processes x 2
threads.

## 2026-11-27 — Parallel NetCDF and XIOS output

The owner installed the MPI builds of NetCDF (4.9.3, parallel NetCDF-4), HDF5 (OpenMPI,
1.14.6) and PnetCDF (1.14.1). Until now the Fortran reference could not write any
diagnostics: the system NetCDF was serial, and XIOS's fallback mode (one file per
process) is not implemented for UGRID, so runs aborted at the first write and every
test ran with `write_diag = .false.`.

- **A second XIOS**, `reference/src/xios-par`, built against the MPI NetCDF
  (`/usr/lib/x86_64-linux-gnu/netcdf/mpi`, `-DUSING_NETCDF_PAR`) and the OpenMPI HDF5.
  The original XIOS and the reference binaries are untouched.
- **`reference/scripts/build_gungho_model_xios_par.sh`** links the Fortran model
  against it into `install/gungho_model.xios-par`. Ubuntu's netcdf-fortran is built
  against the serial C library, so both C libraries end up loaded; the link order puts
  the MPI one first, and it serves all calls.
- **Test** `reference/gm-io-si(-mpi6)`: the semi-implicit test with diagnostics every
  step. On 1 and 6 processes it writes one UGRID file, `lfric_diag.nc` (864 faces, 1728
  edges, theta, rho, exner, winds), and the model checksums are unchanged by the
  output. The 6-process file equals the 1-process file value for value (fields are
  written as 32-bit floats).

Problems: the first two XIOS builds stopped because my copy of the source tree left
out XIOS's bundled FCM build tool (an rsync exclude of `bin` also matched
`tools/FCM_NEW/bin`).

This removes the blocker on file output. The port itself still writes no files.

## 2026-11-27 — FFSL stage B and the Met Office dcmip200 test, bit for bit

Goal: the rest of the Met Office's `dcmip200` transport set-up, then the test itself
(C24, 30 levels, 600 s steps, 864 steps = 6 days, 4-level multigrid, split FFSL).

### Achievements

- **Stage B** (`reference/gm-fb2-si`): the Met Office's full transport namelist on the
  C12 mountain case. It adds the relaxed monotone limiter for theta (option 5,
  horizontal and vertical), the departure-point vertical Courant number
  (`max_vert_cfl_calc = 'dep_point'`), Courant stabilities of 1, a dry `moisture`
  entry in the transport profile, and the Watkins V-H-V wind adjustment
  (`adjust_vhv_wind`, watkins_kernel_mod): the first vertical half step's flux is moved
  away from half the total where that keeps the intermediate Lipschitz numbers below
  0.9. Bit for bit on 1 process and on 6 processes x 2 threads.
- **The Met Office `dcmip200` configuration**, generated from their rose app
  (`inner_iterations` renamed to `inner_iterations_si`, XIOS output off), matches for
  5 steps on 1 process and on 6 x 2 threads, and at debug log level for 1 step.
- **The full 864 steps on 6 processes are bit for bit**: all 27,650 numeric log lines
  and the three checksums (rho `40E8EBCD2FEB4055`, theta `4204E5A9894FB9A8`, u
  `43F4FE3DAD53DE26`). The port takes 3 min 36 s, the Fortran (a debug build) 6 min 17 s.
- **The Met Office's own known-good output** for this test (ex1a) is rho
  `40E8EBCD2FEB4065`, theta `4204E5A9894FB99D`, u `43F4FE3DAD48953A`; their other
  platform (azspice) has rho `...4061`, theta `...B99F`, u `...904D4B`. The local
  Fortran agrees with theirs to about 15 digits for rho and theta and 11 for u,
  about as closely as their two platforms agree with each other.
- **Watkins unit test**: LFRic's pFUnit test of the kernel (two ten-layer columns
  whose fluxes it does adjust) is ported as a Catch2 test (`port/tests/test_ffsl.cpp`).
  The Met Office case never triggers an adjustment (its intermediate Lipschitz
  numbers are about 1e-6 to 1e-4, far below 0.9), so this test is the only thing
  that exercises the adjustment branches. The column computation is now a separate
  function (`watkins_column`, `ffsl.hpp`) so the test can call it directly.
- **Lipschitz debug diagnostics** (lipschitz_diag_alg): at debug log level the
  transport controller logs the Lipschitz numbers in x, y and z and their sums through
  the V-H-V steps. The port printed only a header naming the wrong splitting; it now
  prints every line, in the Fortran's order (after the Watkins step). `compare.py` now
  also compares `Field Min/max` lines, which it used to skip.

### Problem: the multigrid meshes' halo depth

The first 864-step comparison on 6 processes differed in the last digit of the very
first solver residual, although 5 steps matched in serial and the C12 multigrid and
FFSL tests both matched on 6 processes. The cause: LFRic's
`get_required_stencil_depth` gives FFSL's deep halo (5 cells here) only to the prime
mesh (and an aerosol mesh); every other mesh in the multigrid chain gets depth 2.
The port built the coarse levels with depth 5 too. Halo depth sets how many cells
each process holds and in what order, so sums over halo cells (operator assembly on
the coarse levels) came out in a different order. One line in the mesh set-up fixed
it. Lesson: the halo depth is part of the answer on more than one process, not just
a memory cost.

### Tests

`ctest` has 102 cases (was 98): the Watkins unit tests (2), dcmip200 at debug log
level, dcmip200 on 6 processes x 2 threads.

## 2026-11-27 — File output: the port writes LFRic's UGRID diagnostics through XIOS

Goal (item 2 of the plan the owner agreed): output from the port, behind a thin interface,
with XIOS behind it, compared with the Fortran's own output file.

### Design

- **`lfric::io::Output`** (`port/src/io/output.hpp`): four calls the model makes —
  advance the output clock, ask whether a field is wanted this step, write a field,
  finalise. Nothing in the science code knows about XIOS, so another backend (ADIOS2,
  plain NetCDF) can be added later without touching it.
- **The XIOS backend** (`port/src/io/xios_output.cpp`, `xios_api.hpp`) calls XIOS's
  C interface, the same functions XIOS's Fortran interface calls through
  ISO_C_BINDING (XIOS ships no C header, so the port declares the fifty or so it uses). It is
  a port of LFRic's `lfric_xios` component: client and context initialisation, the
  step calendar, the UGRID node/edge/face domains (coordinates sampled from the
  coordinate field exactly as `nodal_xyz_coordinates_kernel`, cell and edge bounds as
  `calc_xios_domain_coords`, global indices as `get_global_*_dof_id_2d`), the
  vertical axes, diagnostic-file registration, and `write_field_generic`'s
  level-by-level layout. The XML (iodef.xml, file_def_*.xml, metadata/) is LFRic's,
  unchanged, so files, fields and grids are defined exactly as for the Fortran.
- **Build**: `LFRIC_XIOS_DIR` (the release preset points it at `reference/src/xios-par`).
  With it the port links libxios.a and the MPI builds of NetCDF and HDF5 (and uses the
  MPI NetCDF to read meshes too); without it the port builds as before and stops
  with a message if a run asks for XIOS.
- **gungho diagnostics** (`apps/gungho_model/diagnostics.cpp`): ports of
  `gungho_diagnostics_driver` for the dry core without physics — rho, theta, exner;
  the wind split into eastward and northward winds at the faces and the vertical wind
  at the Wtheta points (`split_wind_alg`: `convert_hdiv_native`, multiplicity
  weighting, `convert_cart2sphere_vector`, `extract_uv`/`extract_w`); the divergence
  (`im3_div` times the wind) and its L2 norm; at debug log level the L2 norm of the
  hydrostatic imbalance. Diagnostics this port does not compute (vorticity, potential
  vorticity, heights) stop the run if the XML asks for them. W0 basis functions were
  added to the function spaces (lowest order) for the mesh coordinates.

### Results

`reference/gm-io-si` (the semi-implicit C12 test with every step written) on 1
process, 8 threads, 6 processes and 6 x 2 threads: `lfric_diag.nc` is identical to the
Fortran's at full precision — mesh coordinates, connectivity, all seven written
fields at all three steps (theta, rho, exner, u, v, w, divergence; the two moisture
fields are fill values in both), the time axis and every attribute. The three things
`compare_nc.sh` ignores are the time stamp, the UUID and the `Mesh2d` placeholder
(see below). The model's log and checksums are unchanged.

The logged norms are now compared as well (`compare.py` checks `L2 of` lines): the
divergence norm in the XIOS runs, and in the `dcmip200` runs, which use LFRic's older
nodal text output (the port computes and logs the norms but does not write the `.m`
files). The debug-level dcmip200 run's hydrostatic-imbalance norm matches, and the full
864-step dcmip200 run on 6 processes still matches with its seven divergence norms
included (27,657 lines).

### Problems

- **Two LFRic checkouts.** I first ported `lfric_xios` from `~/lfric`, which is a
  different checkout from the one the reference was built from
  (`reference/src`). The two differ in this component: `~/lfric`'s sets the file
  convention in code, the reference's takes it from the XML. The only symptom was a
  different `Conventions` attribute. Everything is now checked against
  `reference/src`; earlier science ports were bit for bit, so they matched where it
  mattered, but `reference/src` is the source to read.
- **The diagnostic must not exchange the prognostic wind.** On 6 processes the
  divergence differed in a few values near 1e-13. The Fortran copies the wind
  (`setval_X` into a temporary) before splitting it; the split halo-exchanges its
  input. The port first split the wind itself, so the exchange replaced this
  process's annexed values with the owners' copies (Finding 12 again) and the
  divergence computed next read those. The port now splits a copy.
- XIOS needs gfortran's runtime and OpenMPI's Fortran bindings at link time (its OASIS
  stubs are Fortran).
- `Mesh2d`, the UGRID topology variable, has no value in either code's file: XIOS
  never writes it and it has no fill value, so every read returns whatever memory the
  library hands back (two `ncdump`s of the same file disagree).

### Not done

- The initial-state file (`lfric_initial`, `write_initial` with XIOS), checkpoints,
  reading files through XIOS, and LFRic's nodal `.m` output are not ported. In these
  tests the Fortran creates no `lfric_initial.nc` either.
- XIOS on its own server processes (here it runs attached, inside the model's processes).

### Tests

`ctest` has 105 cases (was 102): `gm-io-si` on 1 process, 8 threads and 6 x 2 threads,
each comparing the log, the checksums and `lfric_diag.nc`.

## 2026-11-27 — Moist dynamics, stage M1: the deep baroclinic wave with moisture, bit for bit

Goal (item 3): moisture in the dynamical core. The Met Office's moist sphere test
(`moist_baroclinic_orog`) also needs physics; stage M1 is the dynamics without it.
Reference `reference/gm-mb1-si` (see MOIST_PLAN.md): the dcmip200 configuration
(C24, 30 levels, multigrid, split FFSL) with the deep baroclinic wave, a deep
atmosphere, rotation, `traditional` moisture and `moisture_in_solver`; 3 steps.

### Achievements

- **Initial state** (`gm-mb0-notimestep`, bit for bit at the first attempt):
  `deep_baroclinic_wave` (the analytic temperature, pressure, wind and vapour of
  Ullrich et al.), its use in the analytic profiles and the projected wind, the six
  mixing ratios (`initial_mr_code`: vapour sampled at the top of each layer and copied
  to the surface), the moisture factors (`moist_dyn_gas`: 1 + mr_v Rv/Rd;
  `moist_dyn_mass`: 1 + all mixing ratios), then Exner pressure and density
  rebalanced with them. Checksums of mr1..mr6 are written as the Fortran does.
- **Time step**: the solver's operators use theta_v = theta x gas / total mass
  (`moisture_in_solver`); the first four mixing ratios are transported by split FFSL
  in consistent form on the shifted mesh between the wind and theta, with the
  relaxed limiter and special-edge monotonicity; the minimum value is enforced by
  clipping (`min_val_method = 'clipping'`, where the Fortran copies dofs between Wtheta
  and the shifted W3 instead of injecting them); the moisture factors are recomputed
  after every solve.
- `gm-mb1-si` bit for bit on 1 process, 8 threads and 6 x 2 threads: every log line
  and all nine checksums.

### Problems and notes

- The analytic wave uses integer powers (`x**3`, `x**5`). gfortran rounds these
  differently depending on optimisation: optimised code uses an addition chain
  (x^5 = x^2 (x x^2)), unoptimised code libgcc's repeated squaring (x^5 = x (x^2 x^2)).
  The reference build is `-Og`; a test program showed `-Og` gives the second, so the
  port writes the products that way. `x**4.0` (a real exponent) calls `pow`.
- No new bug was found in LFRic. The moist step touches the code in more places than
  the namelist suggests (rhs, operators, transport, factor updates); reading the
  semi-implicit step for every `use_moisture` branch was the quickest way to find
  them.

### Not done

Physics (`use_physics`, the `evap_condense` cloud scheme), `eos_method = 'projected'`,
the bell mountain, `solver_moisture_conservation`, `theta_variable` other than
`'dry'`, conservative moisture transport, minimum values by the iterative method,
moisture with method-of-lines transport.

### Tests

`ctest` has 109 cases (was 105): the moist initial state, and the 3-step moist run on
1 process, 8 threads and 6 x 2 threads.

## 2026-11-27 — Moist stage M2: the Met Office moist_baroclinic_orog options (in progress)

Goal: the Met Office's moist sphere test (`rose-app-moist_baroclinic_orog.conf`).
`reference/gm-mbo-c24` is that configuration on C24 (the suite runs C48), 900 s steps,
3 steps, with its physics (`cloud='evap_condense'`: mr2, cloud liquid, becomes
non-zero). `reference/gm-mb2-si` is the same without physics.

### Achievements

- **The `dcmip` vertical levels** (`dcmip_extrude`: eta = (sqrt(15 u^2 + 1) - 1)/3 for
  uniform u), also as the base of the shifted mesh.
- **The bell mountain** (`bell_orography_spherical`; x**6 written as -Og evaluates it).
- **The projected equation of state**: initial density (`project_eos_rho` and the
  inverse W3 mass matrix), the right-hand side (`rhs_project_eos`), the solver's
  linearised operators in 32-bit precision (`project_eos_operators`), and
  `rhs_general_alg`, the general right-hand side the Fortran switches to whenever the
  equation of state is projected.
- **Bit for bit**: the initial state with all of these (`gm-mb2-notimestep`), the
  moist step with the dcmip levels (`gm-mb1-dcmiplev-si`) and with the bell mountain
  (`gm-mb1-bell-si`).

### Finding (extends Finding 6): 32-bit 3 x 3 MATMUL

The single-precision Jacobian (`pointwise_coordinate_jacobian_real32`) multiplies two
3 x 3 matrices with MATMUL. A test program against gfortran's library on this machine
showed each element is `fma(a3, b3, a1*b1 + a2*b2)`: the first two products added
plainly, the third fused (all 180,000 test elements). The 64-bit 3 x 3 product is three
fused multiply-adds in order. The port has both rules (`matmul3_r32`, `matmul3`).

### Open problem: moisture with p2theta_vert

`gm-mb2-si` differs from the Fortran in the last bits from the fourth solve of the
first step. Bisection (three Fortran variants of the M1 case, one option each) put it
on `p2theta_vert = .true.` with moisture: dry with `p2theta_vert` matches
(`gm-mb1-p2tv-dry-si`), and moist without it matches (`gm-mb1-si`). The projected
equation of state is not involved (`gm-mb2s-si`, sampled, differs the same way).

Instrumented Fortran builds (`install/gungho_model.instrumented12`..`14`) narrowed it
down:
- every solver operator on all four multigrid levels (p2theta, ptheta2, m3_exner_star,
  p3theta, the restricted moisture factor, theta_v) is identical;
- the state, moisture factors, mixing ratio and transport increments are identical after
  every transport and the first three solves;
- the right-hand side of the fourth solve (outer 2, inner 2) is identical.

So with identical operators, state and right-hand side, the fourth solve's first GCR
iteration comes out different in the last digits, while the first three solves (same
operators) match. That points to a value-dependent rounding difference inside the
mixed solver or the multigrid pressure preconditioner, not yet found. Next step:
fingerprints inside GCR and the preconditioner for that solve.

### Not done

Physics (`evap_condense`, `theta_moist_source`), `solver_moisture_conservation`,
`zero_w2v_wind` (it changes nothing in these tests), and the open problem above.

### Tests

`ctest` has 113 cases: the four bit-for-bit M2 cases above.

## 2026-11-28 — Moist stage M2: the "p2theta_vert" difference solved; one face left

Bit-exact hashes (XOR of every value's bits, `trace_bits`/`xh`) replaced sums of
squares for this hunt: a sum of squares hides last-bit changes in small values, which
is why the earlier fingerprints matched while the run did not.

### Finding: `y**2.0` is not `y*y`

The open problem from yesterday was not in the solver. The initial water vapour
differed by one unit in the last place at 78 of 107,136 points, invisible to the
mr1 checksum. In `deep_baroclinic_wave` the vapour is
`exp(-((eta-1)*p_zero/340e2)**2.0)`. gfortran evaluates a real exponent with libm's
`pow`, even for 2.0, while GCC folds C++ `std::pow(y, 2.0)` to `y*y`; glibc's `pow`
is not always exactly `y*y` (a standalone test of the formula in both languages:
4 of 24,461 points differ). The port now calls `pow` through a volatile exponent
(`fortran_real_pow`). With that, `gm-mb1-p2tv-si` (moisture with `p2theta_vert`) is
bit for bit, and the "fourth solve" difference is gone: it was this vapour
difference reaching the moisture factors, then a right-hand side.

### Still open

`gm-mb2-si` / `gm-mb2s-si` (the Met Office options without physics) differ in one
face of theta's horizontal split-step flux after the dispersion correction (call 10
of `end_of_consistent_step`, 1 of 214,272 W2H values, one unit in the last place),
then everything downstream. The uncorrected flux matches, so it is in
`consistent_dispersion`, `w3_to_w2_average` or `theta_dispersion_factor` (or the face
selector deciding which cell computes that face). The two kernels read so far match
line for line. Next: dump theta_factor_w2 and the correction for that face.

Instrumented Fortran binaries `install/gungho_model.instrumented15`..`24` hold these
probes (GCR norms, bit hashes in the SI step and ffsl_control, per-step dumps, the
initial vapour, end_of_consistent_step dumps). The port's probes are behind
`LFRIC_TRACE` and `LFRIC_DUMP_NP1`.

### Tests

`ctest` has 114 cases (adds `gm-mb1-p2tv-si`).

## 2026-11-28 (later) — Moist stage M2 complete: the Met Office moist options without physics, bit for bit

`gm-mb2-si` (the Met Office `moist_baroclinic_orog` options on C24 without physics:
dcmip levels, bell mountain, projected equation of state, `p2theta_vert`,
`theta_moist_source`, `solver_moisture_conservation`) now matches the Fortran on 1
process, 8 threads and 6 x 2 threads, every log line and all nine checksums.

What it took, in the order the bit-exact probes found it:

1. **`z**2.0` again** — the theta dispersion factor (`theta_dispersion_factor_code`)
   squares heights with a real exponent, which gfortran evaluates with `pow`; the port
   now calls `pow` there too (`fortran_real_pow`). Five values in one column differed.
2. **The moist source term for theta** (`theta_moist_source` in
   `theta_transport_alg`): with the shifted mesh, theta is scaled after its transport
   by the effect of the moist heat capacities on the divergence of the transporting
   wind. This is part of transport, not of physics, so it applies here.
3. **The full W2 to shifted-W2 mapping** (`consist_w2_to_sh_w2_code`) that it needs:
   the port only had the separate horizontal and vertical versions.
4. **`solver_moisture_conservation`** (`solver_moist_correction_alg`): the dry mass
   flux of every solve is accumulated, and after the last outer iteration each
   transported mixing ratio is moved with that flux (upwind tracer flux, a limiter so
   no cell loses more than it holds, clipped at zero).
5. **The moisture factors are recomputed at the end of every step** from the final
   mixing ratios (they had only been recomputed after each solve).
6. **Finding 15: the projected equation of state uses a different quadrature on the
   finest multigrid level.** `compute_si_operators_common` builds `qr` with
   `nqp_exact` = element order + 3 points before the level loop, and inside the loop,
   after the equation-of-state operators, replaces it with element order + 2 points
   "for the topological operators". The replacement is never undone, so on every
   coarser level the projected equation of state is integrated with the lower-order
   rule. The port mirrors this (3 x 3 x 3 on level 1, 2 x 2 x 2 below). With the
   sampled equation of state, which has no quadrature, the quirk is invisible.

Still not done for the Met Office test itself: the physics (`use_physics`,
`cloud = 'evap_condense'`), `zero_w2v_wind` (applies only with physics) and the C48
mesh.

`ctest` has 118 cases.

## 2026-11-28 (evening) — Physics: the Met Office moist test with `evap_condense`, bit for bit

`gm-mbo-c24` (the Met Office `moist_baroclinic_orog` test on C24, with `use_physics`)
now matches the Fortran on 1 process, 8 threads and 6 x 2 threads: all 120 numeric log
lines (including `dtheta slow`, `dtheta fast` and the physics wind fields) and all nine
checksums. New reference `gm-mbo-c24-mpi6` (the Fortran on 6 processes, 31 s).

The reference build has no `UM_PHYSICS`, so what runs is LFRic's generic physics path.
With every scheme off except `cloud='evap_condense'` at the fast placement, that is:

- **Start of run** (`gungho_init_fields`): `zero_w2v_wind` sets the top face of every
  cell of the wind to zero (`set_any_dof_alg(u, T, 0)`), then `map_physics_fields_alg`
  samples exner to Wtheta (`sample_w3_to_wtheta`, log-linear at the top) and maps the
  wind to cell centres (`dg_convert_hdiv_native`, then Cartesian to spherical) and to
  `split_wind`'s fields, printing three of them.
- **Slow physics**: nothing is on, so the increments are zero; only the zero-bounding
  of the mixing ratios and the `dtheta slow` log line remain.
- **Every outer iteration**: `calc_phys_predictors_alg` (theta_star from a direct
  tridiagonal solve of the Wtheta mass matrix, u_star from an iterative W2 mass-matrix
  solve), then fast physics: the evaporation-condensation kernel on theta_star with
  exner at Wtheta (it updates vapour and cloud liquid in place), the theta increment
  in weak form into `rhs_phys` (the wind increment is exactly zero), and zero-bounding.
- **End of step**: `map_physics_fields_alg` again.

The kernel has three real-exponent powers (`exner**(1/kappa)`, `Lv**2.0`, `T**2.0`).
After the earlier findings they were written with `pow` from the start, and the port
matched on its first run. Fields that no ported scheme reads (`theta_in_w3`,
`rho_in_wth`, the wet densities, `u_physics`) are not mapped. Physics options the
port lacks (other schemes, Smagorinsky, viscosity, energy correction, external forcing,
conservation diagnostics) stop with a message.

Left for the Met Office test: the C48 mesh it actually runs on.

`ctest` has 121 cases.

## 2026-11-28 (night) — The Met Office moist test on its own mesh, C48

The C48 multigrid mesh (C48, C24, C12, C6) was generated with LFRic's mesh generator
(`reference/mesh-C48_MG`, the C24 setup with `edge_cells=48,24,12,6`). On it the
Met Office `moist_baroclinic_orog` configuration (dt 900 s, physics on) matches the
Fortran for 3 steps on 1 process with 8 threads and on 6 processes: every log line and
all nine checksums. No code change was needed. The port takes 36 s against the
Fortran's 325 s (its fast-debug build: about 27 s a step on one process).

The Met Office runs it for 960 steps (10 days) on 24 processes, in four restarted
pieces; the port has no checkpointing, so the comparison is one 960-step run
(`reference/gm-mbo-c48-960-mpi12`, the Fortran on 12 processes).

Also removed a leftover debug print (`LFRIC_DBGP`) from `project_eos_operators`.

### Five days on C48: 480 steps, bit for bit

`reference/gm-mbo-c48-480-mpi12`: the Met Office moist test on C48 for 480 steps of
900 s (5 days, two of the four restarted pieces the Met Office runs) on 12 processes.
The port matches the Fortran in all 18290 numeric log lines and all nine checksums.
The Fortran (fast-debug build) took 85 minutes, the port 19 minutes (about 10.6 and
2.4 s a step).

### The full Met Office run: 960 steps (10 days) on C48, bit for bit

`reference/gm-mbo-c48-960-mpi12`: the complete `moist_baroclinic_orog` run (960 steps
of 900 s, physics on) on 12 processes, in one piece. The port matches the Fortran in
all 36554 numeric log lines and all nine checksums at day 10. The Fortran took 177
minutes, the port 38 (about 11 and 2.4 s a step).

## 2026-11-29 — Survey of the Met Office test suite; the dry baroclinic wave family

New script `reference/scripts/make_rose_stem_case.py <conf_name> <dir> [steps]` builds
any rose-stem `gungho_model` test's configuration the way rose-stem does (base app,
then the resolution opt, then the test's opt_confs; DT and the run length filled in;
XIOS off). `reference/scripts/compare_run.sh` replaces the scratch comparison script
(and finds `PET00` logs, which LFRic writes when there are ten or more processes).

Survey of the tests on the sphere, one step each, by the first thing that stops the
port:

| First blocker | Tests |
|---|---|
| initial wind `deep_baroclinic_perturbed` (now ported) | baroclinic C24, C48, pert, alt3, no_io; dcmip301 needs wind `dcmip301` |
| UM vertical levels (`um_L70_50t_20s_80km` extrusion) | sbr, sbr-alt3, sbr-tr_bdf2, lfric-real-domain |
| initial state `isot_atm` / `specified_profiles` | earth-like, shallow/deep hot Jupiter, tidally-locked Earth |
| `external_forcing` (Held-Suarez) | held-suarez |
| `tr_bdf2` time stepping | held-suarez-tr_bdf2, baroclinic-tr_bdf2, sbr-tr_bdf2 |
| orography from an ancillary file | dcmip200_realorog |

Ported and bit for bit (3 steps):

- **`deep_baroclinic_perturbed`**: the steady wind plus the stream-function
  perturbation, differenced over 1e-5 radians. `baroclinic-C24_MG` (dt 3600 s) on 1
  process, `baroclinic-C48_MG` on 6, `baroclinic-alt3-C24_MG` on 1.
- **`perturb_init`** (`baroclinic-pert-C24_MG`): theta gets Gaussian noise of size
  1e-13 drawn with gfortran's `random_number`, seeded with `random_seed(put=)` from
  `perturb_seed + rank * 1234567`. The port's existing reproduction of gfortran's
  generator (from `simple_diffusion`) gives the same stream; on 6 processes each rank's
  stream matches too, because the port's local cell order is the Fortran's. The power
  `10.0**perturb_magnitude` is computed as libgcc's `__powidf2` does it.
- **A silent gap closed**: before this, the port ignored `perturb_init` and ran the
  unperturbed case. It now reads it, and stops on `initial_temperature`'s `perturb`
  option, which it does not have.

`ctest` has 128 cases.

### UM 70-level set and the solid-body rotation test

- **`um_L70_50t_20s_80km` extrusion**: the UM's fixed 70-level set (50 levels in the
  troposphere, 20 above, top at 80 km), as the table in `gungho_extrusion_mod`; the
  shifted mesh is built from it the same way as from the other extrusions. The
  extrusion settings now carry the level spacing (`EtaProfile`) instead of a dcmip flag.
- **`solid_body_rotation_alt`** (test and wind profile): Staniforth and White's
  rotated-pole solid-body rotation in a deep atmosphere, isothermal at 280 K, with the
  Exner pressure t0/theta.
- `sbr-C24_MG` (dt 3600 s, 70 levels) on 6 processes and `sbr-alt3-C24_MG` on 1:
  every log line and checksum identical, at the first run.

`lfric-real-domain-C48_MG` uses the same levels but reads its orography from an
ancillary file, which is not ported.

`ctest` has 130 cases.

### dcmip301 and Held-Suarez

- **Wind `dcmip301`** is the rotated-pole solid-body rotation with the radius factor
  set to 1: the DCMIP 3.1 non-hydrostatic gravity wave on the sphere (the port already
  had its initial state). `dcmip301-C24_MG` (semi-implicit, dt 10 s) and
  `rk-dcmip301-C24` (Runge-Kutta, dt 1 s, single-level C24 mesh generated here in
  `reference/mesh-C24`): identical.
- **Held-Suarez forcing** (`external_forcing` with `theta_forcing` and `wind_forcing`
  = `held_suarez`), in slow physics: Newtonian relaxation of theta towards the
  equilibrium profile (at the latitude of each column's centre) and Rayleigh friction
  on the horizontal wind below sigma = 0.7. The friction acts on `u_physics`, the wind
  divided by each face's area, and is multiplied back by the area; this needed
  `get_dA_at_w2` (dj times the length of the face normal, from
  `matmul(jac_inv, transpose(jac_inv))`) and the W2 multiplicity.
  - Two details decided the bits: the face areas are written by every cell that owns
    the face, in cell order, so the later cell's value is the one kept (the port loops
    sequentially there); and gfortran's MATMUL with a transposed *second* argument sums
    in order with fused multiply-adds on this machine, unlike the transposed first
    argument of Finding 6 (measured on 600000 random matrices).
  - `held-suarez-C24_MG` on 1 and 6 processes: identical, including the non-zero
    `dtheta slow` lines. Its `tr_bdf2` variant needs that time stepper.

`ctest` has 134 cases.

### The idealised-planet tests and the damping layer

- **`isot_atm`**: the isothermal initial state (reference_profile at theta_surf).
- **Theta forcings `earth_like`, `tidally_locked_earth`, `shallow_hot_jupiter`**:
  Newtonian relaxation like Held-Suarez, with their own equilibrium profiles. Their
  real powers (`**2.0`, `**0.5`) go through `pow`, as gfortran evaluates them.
- **Finding 16: the Earth-like and hot-Jupiter forcings take the stratosphere one
  level too high.** `strat_loc = minloc(abs(height_wth(map(1):map(1)+nlayers) -
  Z_STRAT), 1)` is a one-based index into the column, and the kernels then read
  `exner_in_wth(map_wth(1) + strat_loc)`, a zero-based offset: the Exner pressure of
  the level above the one nearest `Z_STRAT`. The port keeps the offset.
- **Damping layer** (`dlayer_on`, `&damping_layer`): `compute_dl_matrix_kernel`, the
  W2 mass matrix with the vertical-wind rows scaled by 1 + dt mu, mu a sin^2 profile
  above `dl_base` (tapered in latitude for `dl_type='latitude'`). It replaces the
  mass matrix in the right-hand side of the later solves (`dlayer_rhs`) and is the
  base of the lagged operator in the semi-implicit solver, on every multigrid level.
- `earth-like-C24_MG` (Held-Suarez wind friction too) and `tidally-locked-earth-C24_MG`
  (with the damping layer) on 6 processes: identical.
- `shallow-hot-jupiter-C24_MG` runs with the same checksums as the Fortran, but it
  sets `write_conservation_diag`, whose log lines the port does not all produce (the
  energy budget each step and after transport, and print_field_stats' location of
  out-of-range values); it stays unported. `deep-hot-jupiter` needs
  `specified_profiles`.

`ctest` has 136 cases.

### TR-BDF2 time stepping

The second semi-implicit scheme in gungho_model (`method='tr_bdf2'`), ported for dry
dynamics (with physics in the BDF2 stage), bit for bit at the first run:

- **Stages**: a trapezoidal (TR) stage over 2 gamma dt (gamma = 1 - sqrt(2)/2) to
  `state_m`, then the first guess `(1 - 1/(2 gamma)) state_n + 1/(2 gamma) state_m`
  and the BDF2 base `(1 - gamma3) q + gamma3 state_m`, q the start state plus the
  TR stage's transport increment; then the BDF2 stage to the end of the step. Each
  stage iterates transport (outer) and solves (inner, `inner_iterations_tr` /
  `inner_iterations_bdf2`).
- **Per-stage operators and solvers**: LFRic keys the semi-implicit operators,
  constants and solvers by the stepper. The port's solver stack moved into an
  `SiStage` (a refactor checked against every existing test first), and the tau
  constants (gamma, 2 gamma, gamma2, 1), the damping-layer time step (2 gamma dt in TR)
  and the Coriolis scale in `mm_w2_si` take the stepper.
- **Transport**: the stage's time step (2 gamma dt, (1 - 2 gamma) dt); TR transports
  with the mean wind, BDF2 with the latest end-of-step wind.
- `baroclinic-tr_bdf2-C24_MG` on 1 process, `held-suarez-tr_bdf2-C24_MG` and
  `sbr-tr_bdf2-C24_MG` on 6: identical. Moisture with TR-BDF2 (its dry-flux
  bookkeeping across the stages) is not ported.

`ctest` has 139 cases.

### Conservation diagnostics and print_field_stats' extremes

- **`write_conservation_diag`** (dry runs): `conservation_algorithm` (dry mass, total,
  horizontal and vertical kinetic, potential and internal energy, axial angular
  momentum, physical and dynamic entropy, 24 digits each) at the start and after every
  step, followed by the wind and theta ranges; and `moisture_conservation_alg`'s dry
  mass (and zero water) before slow physics and after the last outer transport of
  each stage. New `conservation.cpp`.
- **print_field_stats beyond its range**: when a printed field leaves the range its
  caller gives (`dtheta` +-20, the physics winds), LFRic also logs how many points
  exceed it and the level, height, latitude and longitude of the extremes (averaged
  over the columns that attain them). Ported for Wtheta and W3 fields.
- **compare.py now compares these lines too** ("Conservation: ", the extremes'
  lines). They had been outside its patterns, so a run could match without them.
- `shallow-hot-jupiter-C24_MG` on 6 processes: all 238 compared lines (including the
  24-digit budgets) and the checksums identical.
- `deep-hot-jupiter-C24_MG`: its initial state (`specified_profiles`, the theta
  profile interpolated in height) and its forcing (day- and night-side polynomials;
  libgcc's repeated squaring for the integer powers, checked against gfortran for
  n = 2 to 10) are ported, but it also needs FFSL options the port lacks (adaptive
  substepping, monotone limiters 4 and 5, `wind_mono_top`), so it stops there.

`ctest` has 140 cases.

The full 10-day C48 run was compared again with the stricter compare.py: 40196
numeric log lines (now including the 607 print_field_stats extreme blocks from the
`dtheta fast` excursions above 20) and all checksums identical.

## 2026-12-01 — Planar meshes: the first biperiodic test bit for bit

New `reference/scripts/make_rose_stem_mesh.sh <resolution>` generates any rose-stem
mesh (its opt in `lfric_apps/rose-stem/app/mesh`) with LFRic's own generators.

`skamarock_klemp_gw_p0-BiP300x8-1000x2000` (Skamarock and Klemp's non-hydrostatic
gravity wave in a 300 km by 16 km biperiodic channel, 10 levels, dt 10 s, three-level
multigrid, FFSL transport) now matches the Fortran on 1 process and on 5 (row
decomposition): every log line and checksum. What a planar mesh needed:

- **Partitioning**: `partitioner_planar` is the rectangular-panels partitioner with
  one panel. Even on one process it orders the rim of the domain after the interior
  (the rim cells are its "edge" cells), unlike the cubed sphere's serial partitioner.
  With a periodic y direction LFRic takes as "south-west corner" the cell north of
  cell 1. The `row` panel decomposition splits x only.
- **Coordinates**: on a plane LFRic assigns Cartesian coordinates whatever
  `coord_system` says, and a column that straddles a periodic boundary has its east
  vertices moved to the domain's largest x and its south vertices to its smallest y
  (from the mesh file's `domain_extents`). The domain bottom is 0, not the planet's
  radius. Coordinates are second order in Wtheta, as on the sphere.
- **Geometry**: height is chi_3 (not the radial distance), the wind conversion for
  transport uses the reference Jacobian, and there are no panel edges (so
  `panel_edge_treatment='none'`).
- **Initial state**: the planar gravity-wave reference profile (constant buoyancy
  frequency) with Skamarock and Klemp's theta perturbation, and a constant Cartesian
  wind `(u0, v0, 0)`.

LFRic also requires the number of ranks to divide every multigrid level's x cells (6
ranks fail on the 75-column coarsest mesh); the 5-rank case satisfies it.

`ctest` has 142 cases.

### Planar mountains and TR-BDF2 on a plane

- **Cartesian orography**: Schär's mountain and the Witch of Agnesi
  (`schar_orography_cartesian`, `agnesi_orography_cartesian`), centred with
  `coord_transform_cart_biperiodic` (distances folded into the biperiodic domain,
  whose size comes from the mesh's `domain_extents`). The terrain-following
  adjustment is the native one with a zero domain surface.
- **`smp_init_wind`**: the Schär test sets the initial wind by sampling (u0 dA on the
  x faces, -v0 dA on the y faces) instead of projecting it. The port had been ignoring
  the option and projecting; it now samples, and stops on the profile it lacks
  (`pw_linear`).
- **The damping layer on a plane**: mu at chi_3, with no latitude taper.
- **`isot_cold_atm`** on a plane (the Agnesi test's state).
- `schar_cart-BiP200x8-500x500` (semi-implicit, damping layer) and its TR-BDF2
  variant, `agnesi_hyd_cart-BiP120x8-2000x2000`, and `skamarock_klemp_gw-tr_bdf2`:
  identical.

Planar survey (19 tests): 6 now bit for bit. Remaining: `schar_cart-consistent`
(consistent-metric transport), `schar_cart-alt2` (other semi-implicit options), the
`p1` Skamarock-Klemp variants (higher-order elements), the Straka density current
(4 tests; `cold_bubble_x`), Bryan-Fritsch and Robert (moist bubbles), and the four
4 x 4 column cases (moist specified profiles).

`ctest` has 146 cases.

### Straka's density current and constant viscosity

- **`cold_bubble_x`** on a plane: a neutral background (theta_surf, Exner falling
  linearly with height) with the cold bubble, theta lowered by 7.5 (cos(pi l) + 1) /
  Exner inside a 4 km by 2 km ellipse.
- **`viscosity`** (`mixing_alg`): after each step, theta and u gain dt mu times their
  second differences on cross stencils (`tracer_viscosity_kernel`,
  `momentum_viscosity_kernel`, the latter on each cell's own faces by its face
  selectors), with `dx_at_w2` (det J over face area). The port had read the mixing
  options only when physics was on, so a dry run with viscosity would have ignored it;
  it now reads `viscosity` always and stops on Smagorinsky and the Leonard term.
- `straka_200m-BiP256x8-200x200`, its `alt3` options and its TR-BDF2 variant:
  identical. (`alt1` needs other semi-implicit options.)

Planar: 9 of the 19 rose-stem tests bit for bit. `ctest` has 149 cases.

### Consistent-metric transport

`consistent_metric` (`consistent_wind_alg`): before transport, the transporting
wind's vertical part is corrected so that transporting the height field gives back
the coordinates: the horizontal advection of height is estimated by upwind cubic
reconstruction on a depth-2 2D cross stencil (`horizontal_cubic_sl_metric_kernel`),
and w at each interior level gains (u . grad z - that advection) / dz
(`consistent_wind_kernel`). The transport controller is set up twice, first with the
given winds (its Lipschitz and Courant diagnostics are logged) and then with the
consistent wind. `schar_cart-consistent-BiP200x8-500x500`: identical at the first
run.

Also looked at and set aside: the four 4 x 4 column tests (relaxation and prescribed
forcings with `use_wavedynamics=.false.`) need a chain of physics-coupling pieces
(Galerkin projections between W3/Wtheta and W2, horizontal means, profile and time
interpolation); `straka-alt1` and `schar-alt2` need other transport and solver
families (method-of-lines FFSL variants, cheap update, density predictor, the
momentum-equation form of the solver).

Planar: 10 of 19. `ctest` has 150 cases.

## 2026-12-01 (afternoon): the momentum formulation, schar-alt2

Goal: the vector-invariant semi-implicit momentum equation (`si_momentum_equation`,
`vector_invariant`, `vorticity_in_w1`) with analytic elimination of theta, as the Met
Office's `gungho-alt2` options use. First target `schar_cart-alt2-BiP100x4-1000x1000`.

### What was ported

- **W1 (edge) elements**: `basis_setup` for W1 (volume, face and edge dofs; the
  tangent of each edge; continuous nodes across a dof's direction and discontinuous
  ones along it), the reference cube's `tangent_to_edge` and `edge_on_face`. The
  dofmap already handled edges.
- **W1 operators** (`FemConstants`): the W1 mass matrix
  (`compute_mass_matrix_w1`: (J^-T v).(J^-T w) det J), its diagonal, the lumped
  inverse (`get_inverse_lumped_mass_matrix_fv(W1)`), and the weak curl operator W1 to
  W2 (`compute_curl_operator`). The mass-matrix solver now takes W1 (Chebyshev
  bounds 0.249 and 3.226) and, at lowest order, Wtheta by the direct tridiagonal
  solve (`operator_tri_solve`, moved out of physics.cpp so both use it).
- **The momentum terms** (`momentum.cpp`): `compute_vorticity_alg` in W1
  (M1 xi = C^T u), `kinetic_energy_gradient_kernel` and
  `vorticity_advection_kernel`, added to `rhs_general_alg`. Wind transport becomes a
  zero increment and `predictors_alg` skips the wind solve.
- **Analytic elimination** (`eliminate_variables='analytic'`): the operators
  `eliminated_theta_q22`, `eliminated_theta_q2t` and
  `project_eliminated_theta_q32` (32-bit, Exner sampled to Wtheta in 32 bits first),
  `tau_tu_dt2_cp`, the analytic lumped inverse of the wind operator, the
  eliminated Helmholtz operator (`elim_helmholtz_operator_kernel`), the analytic
  mixed operator (theta takes no part in the rows; q32_theta and q22 are added), the
  analytic Schur right-hand side (`apply_analytic_q32_rhs_kernel`), and the
  semi-implicit step's analytic branches (the theta residual and increment inverted
  with the full Wtheta mass matrix; q2t in the first iteration).
- **The projected equation of state on a plane**: the 32-bit Jacobian had only the
  cubed-sphere branch.
- **Method-of-lines transport with `oned_reconstruction`**:
  `poly1d_flux_coeffs_kernel` (W3) and `poly1d_advective_coeffs_kernel` (Wtheta),
  `local_distance_1d`, and `poly1d_reconstruction_kernel`.
- **Consistent metric with method-of-lines theta**: `consistent_wind_alg` takes the
  horizontal advection of height from `hori_wt_update_alg` instead of the cubic
  semi-Lagrangian estimate.
- **`clipping` monotonicity** for method-of-lines transport of Wtheta
  (`monotonic_update_kernel` on the last Runge-Kutta stage).

### Problems and how they were handled

- **gfortran's MATMUL(TRANSPOSE(A), x) sums in two lanes** for three or more terms in
  64 bits (Finding 6). I first wrote the W1 mass matrix's J^-T b as sequential fused
  multiply-adds; it now uses the existing `matmul_transposed_dot`. The transpose
  matrix-vector product also needed its size limit raised for W1's 12 dofs.
- **The first full run differed at about 1e-7**, first at the outer solver's ||b||.
  Running both codes for one step at debug log level showed the momentum, continuity
  and equation-of-state residuals identical and the energy residual 1e-3 apart.
  Bisecting with namelist copies: discrete elimination differed the same way (so not
  the new elimination), and so did turning off the consistent metric (so not the new
  consistent wind). That left theta's method-of-lines transport. The cause: the port
  treated `horizontal_monotone = 2` as no limiter because `wt_advective_update_alg`
  accepts it without acting on it, but `advective_and_flux_alg` applies
  `monotonic_update_kernel` for it after the last stage. With that ported, every
  variant matched.
- **A careless `rm` with a variable path** was stopped by the safety check. Redone
  with literal paths, as the project's own rule says.
- **The wrong Fortran binary at first**: I ran the new references with
  `reference/src/lfric_apps/applications/gungho_model/bin/gungho_model`, which is
  `install/gungho_model.instrumented26` (it prints extra hex dump lines). Its
  checksums equal the clean `install/gungho_model.fast-debug`'s; the three new
  references were regenerated with `fast-debug` and still match the port.

### Results

- `schar_cart-alt2-BiP100x4-1000x1000`, 10 steps: identical on 1 process, on 5, and
  on 5 x 3 threads (the rose-stem set-up). Also identical with
  `eliminate_variables='discrete'` at debug log level.

`ctest` has 153 cases.

### The sphere: baroclinic-alt2 and sbr-alt2

The `gungho-alt2-spherical` options add to the planar ones: the conjugate-gradient
mass-matrix solver, `coord_order=1`, and `panel_edge_treatment='extended_mesh'` for
the method-of-lines transport. The Met Office runs them on `C24_MG_op`, a
pre-partitioned mesh (one file per process); that is not ported yet, so the tests
here use the same options on `C24_MG` with the `&partitioning` namelist back (the
`_op` opt switches it off).

Ported:

- **`conjugate_gradient_type`** (`cg_solve`), and an `Fw.d` formatter for its log.
- **The extended mesh**: `extend_chi_field_code` (halo cells in another panel get
  coordinates continuing the panel of the process's first cell; so it only works
  when each process holds one panel, as on 6 processes),
  `init_remap_on_extended_mesh_code` (linear: the two cells of the halo's own panel,
  along the line crossing the edge, nearest the extended position, from a depth-6
  2D cross stencil) and `remap_on_extended_mesh_code`, applied before the 1D
  reconstruction. The 1D coefficients use the extended coordinates and the owned
  panel. Transport's det J (`get_detj_at_w3_r_tran`) becomes det J at each cell
  centre from the extended coordinates (`calc_detj_at_w3_code`) instead of the
  mass-matrix diagonal; the coefficients keep using the diagonal.
- **2D stencils deeper than the halo**: LFRic logs a warning and builds them; the
  port did the same check as for 1D stencils and stopped. It now warns, with the
  same text.
- **Method-of-lines substeps** (`get_number_mol_substeps` > 1), in the
  conservative W3 and advective Wtheta paths. Not needed by these runs (one
  substep), but the port no longer stops on it.

Problems:

- The first run's Lipschitz number and vertical Courant number differed in the
  fourth digit, before any of the new transport code ran. The cause was det J: with
  the extended mesh LFRic computes transport's det J pointwise from the extended
  coordinates. With that, both runs matched at once.
- The configurations crashed the Fortran in the namelist reader until the
  `&partitioning` namelist was restored.

Not ported: the extended-mesh remap of the reference density in
`flux_precomputations` (it does not change these runs' results) and the high-order
(cubic) remap (`panel_edge_high_order`).

Results: `baroclinic-alt2` and `sbr-alt2` on C24 (multigrid C24 to C3), 3 steps:
identical on 6 processes, and `baroclinic-alt2` on 6 x 4 threads.

### Pre-partitioned meshes: the real `C24_MG_op` tests

The Fortran on `C24_MG_op` gives checksums a few units in the last place away from
its own run on `C24_MG`: the generator's partitions carry halos of depth 5 (the
port's own partitioning gives the depth the run needs, here 2), and the extended-mesh
remap, whose 2D stencil wants depth 6, then sees more cells. So matching the Met
Office tests needs the files themselves.

`LocalMesh::read_partitioned` ports `load_local_mesh`: each process reads
`<prefix>_<rank>-<ranks>.nc` (rank zero-padded to the width of the rank count) for
the cell order, global ids, inner and halo layer sizes, edge and ghost counts,
connectivity in local ids, vertex and edge owners and coordinates; the processes
pool their owned cells to find each halo cell's owner. The multigrid maps come from
the same file, already in local ids.

Results: `baroclinic-alt2-C24_MG_op` and `sbr-alt2-C24_MG_op`, the Met Office
configurations as they are, 3 steps: identical on 6 processes and on 6 x 4 threads.

`ctest` has 157 cases.

### Higher-order elements: plan and first steps

`P1_PLAN.md` sets out the stages for the three `p1` Skamarock-Klemp tests (element
order 1 in both directions, and 1/0 and 0/1). First steps: the model and the FEM
constants now take the element orders (the "fe" constants' quadrature has order + 3
points each way, which is the "fv" rule at order 0), the kernels' size limits cover
order 1 (W2 36 dofs, W1 54, local inverses up to 12), and `initial_pressure`
`'sampled'` is ported. The `p1` run now initialises and stops at the semi-implicit
solver (`split_w = .false.`, no lowest-order Helmholtz stencil), stage 4 of the plan.
The reference is `reference/gm-skamarock-klemp-p1-bip75x4` (5 steps, 1 process).
All 157 tests still pass.

## 2026-12-01 (evening): higher-order elements, the p1 tests

Goal: the three `p1` Skamarock-Klemp tests (element order 1, and the mixed orders
1/0 and 0/1). They also use the momentum formulation and analytic elimination, so
they build on this morning's work.

### What was ported

- **Order-aware set-up**: the semi-implicit operators' and right-hand side's
  quadratures (k + 2 and k + 3 points), `initial_pressure='sampled'`, the
  mass-matrix solve for Wtheta by CG above lowest order (lowest order keeps the
  tridiagonal solve), and `get_mm_w2_si_r_solver` for any number of W2 dofs.
- **Semi-implicit operators in general form**: the projected equation-of-state
  operators, `compound_operator` and `project_eliminated_theta_q32` with W3
  matrices, the vertical weighted projections with the general choice of vertical
  W2 dofs, and Exner on Wtheta by `multiplicity` and `sample_field` (Finding 17).
- **The pressure operator without a stencil**: `scaled_matrix_vector` then
  `apply_variable_hx`, the diagonal pressure preconditioner (M3^-1), and the
  unsplit (`split_w=.false.`) mixed solver vector, mixed operator, Schur
  right-hand side and back substitution.
- **FEM transport** (`operators='fem'`): the W3 field sampled at W2 nodes as the
  reconstruction, `fem_advective_update_alg`, the divergence by `im3_div`, and
  `rtheta`/`rtheta_bd` for theta.
- **Transport diagnostics above lowest order**: the Courant numbers from the split
  W2 fields (LFRic's split kernel copies dof j to dof j at higher order), and the
  Lipschitz components set to zero with LFRic's message.

`MATMUL` on array sections such as `m3_inv(ik,:,:)` has non-unit strides, so it is
not the library's blocked routine but its column-update loop: each element's terms
in order with fused multiply-adds. That is the existing matrix-vector rule, and it
held for the new 8 x 8 and 8 x 12 products.

### Problems and how they were handled

- **The momentum residual was half the Fortran's**: the right-hand side used two
  quadrature points (lowest order + 2) whatever the order.
- **The Lipschitz diagnostic** reads uninitialised memory in the Fortran (Finding
  18). A reference directory may now hold `compare_ignore.txt`, patterns of log
  lines `compare.py` leaves out of both logs; the p1 references use it for those
  lines only.
- **Parallel runs differed in the last bit.** First an exchange in
  `apply_variable_hx` the generated code does not make; then, found with the
  instrumented Fortran's hash probes (`install/gungho_model.instrumented17`, whose
  checksums equal the clean build's): the density transport increment differed
  because the port's upwind det J kernel exchanged the transporting wind (and ran
  over the halo), which replaced the annexed values the FEM transport reads. The
  generated code runs it on owned cells with no exchange. With both fixed, all
  parallel cases match.

### Results

`skamarock_klemp_gw_p1`, `_ph1pv0`, `_ph0pv1` (BiP75x4, 5 steps): identical on 1
process, and on the rose-stem layouts (p1 on 3 x 2 threads, the mixed orders on
6 x 2), every log line but the Lipschitz ones. `ctest` has 165 cases.

## 2026-12-01 (late) — The planar bubbles: Bryan-Fritsch dry and moist, Grabowski-Clark

Three more Met Office planar tests: `bryan_fritsch-dry-BiP200x10-100x100` (in the
main suite), `bryan_fritsch-moist` and `grabowski-clark-BiP200x10-18x20` (weekly).
`make_rose_stem_case.py` now also reads the weekly task list.

### What was ported

- **The Bryan-Fritsch initial state** (`init_saturated_profile_alg`). Dry: theta
  300 K, Exner pressure in hydrostatic balance with it, then theta multiplied by
  the bubble factor `1 + 2 cos^2(pi l / 2) / 300`. Moist: theta_e 320 K with total
  water 0.02, found by three nested Picard loops (Exner from hydrostatic balance,
  theta from the theta_e ratio, vapour at 0.99 of saturation), each damped by
  half and stopped on a relative L2 error of theta_e. The port has `theta_e_kernel`,
  `rel_l2_error_alg` (Wtheta mass matrix, ordered global sums) and
  `initial_mr_code`'s pressure from Exner averaged to the top dof (extrapolated in
  the top layer).
- **The Grabowski-Clark initial state** (`init_unsaturated_profile_alg`): theta
  with constant stability, then vapour iterated to a relative humidity of 0.2
  (`relative_humidity_kernel`), then the bubble's moisture from its
  relative-humidity profile.
- **Planar physics winds**: `map_physics_winds` and `split_wind` on a plane, where
  the Jacobian is the reference one and there is no conversion to spherical
  components.

The iterations print their error norms to 24 digits (`E32.24`): 162 lines for the
moist Bryan-Fritsch start, 34 for Grabowski-Clark. All matched at the first run,
so the reductions and the operators they use were already in the Fortran's order.

### Results

All three identical over 10 steps on 1 process (4 threads in the tests) and on 10
processes with row decomposition (the rose-stem process count; rose-stem runs
Grabowski-Clark with 6 threads each, which this 16-core machine does not have).
The Fortran takes 1.6 to 3.4 minutes on one process. `ctest` has 171 cases.

The 10-process tests first failed in `ctest`: Open MPI gives one slot per physical
core (8 on this machine) and refuses more. `run_regression.cmake` now passes
`--oversubscribe` above 8 ranks. With that, all 171 tests pass.

## 2026-12-02 — warm3dbubble, Robert's moist bubble with Smagorinsky mixing, the density predictor

### warm3dbubble

`warm3dbubble-BiP100x100-10x10` (weekly): Kelly and Giraldo's 3D warm bubble, dry,
on a 100 x 100 biperiodic mesh with 150 levels. It needed only its initial
temperature: theta raised by `0.25 (1 + cos(pi l / 250))` within 250 m of
(0, 0, 350 m) over the neutral background the cold bubble uses. Identical over 10
steps at the first run, on 5 processes (the rose-stem count) and on 5 x 3 threads
(the rose-stem layout). The Fortran takes 3.8 minutes for the 10 steps on 5
processes, the port under a minute.

### Robert's moist bubble

`robert-moist-smag-BiP100x8-10x10` (main suite): Robert's 2D warm bubble with
moisture and horizontal Smagorinsky mixing, 100 x 8 cells, 150 levels.

- **The moist start**: `initial_mr_kernel`'s default, vapour at 0.99 of saturation
  (pressure from Exner averaged to the top dof, as for Bryan-Fritsch), then Exner
  rebalanced hydrostatically with the moisture and rho recomputed. Checked first
  with a variant of the test with Smagorinsky off (not a rose-stem test,
  `reference/gm-robert-moist-nosmag-bip100x8-mpi5`): identical at the first run.
- **Smagorinsky mixing** (`smagorinsky_alg` with `conservative_diffusion` and
  density weighting, placement 'end', no boundary-layer scheme; new file
  `smagorinsky.cpp`):
  - the 3D shear (`smagorinsky_shear_kernel`) from the wind over the face areas, in
    `map_physics_fields`, with `rho_in_wth` now also mapped;
  - the coefficients `(mix_factor delta)^2 shear`, capped at `delta^2 / (8 dt)`
    (`delta_at_wtheta`, the smallest cell width; `max_diff`);
  - theta, vapour and cloud liquid mixed by fluxes across the shifted mesh's
    vertical faces (`diffusion_flux_kernel`, `fv_divergence_2d_kernel`), divided
    by the density at Wtheta;
  - the wind mixed through momentum fluxes at cell centres, vertical edges and the
    shifted faces (`diffusion_momentum_flux_kernel`) and their divergence at the
    faces (`divergence_momentum_flux_kernel`).

  The momentum-flux kernel fills each vertical edge from the first cell (in loop
  order) whose bottom value is non-zero, so that loop keeps the cell order in the
  reference-order runs. The Fortran passes Wtheta fields (`rho_in_wth`, `visc_h`,
  `visc_m`) to kernels on the shifted mesh's W3, which numbers its dofs the same;
  the port's `Field::viewed_on` does the same. `get_dx_at_w2`, `get_dA_at_w2` and
  `get_detj_at_w2_fv` now work on the shifted mesh as well.

Identical at the first run over 10 steps on 5 processes and on 5 x 2 threads (the
rose-stem layout), and over 100 steps (4,578 log lines). The mixing changes the
wind checksum from the sixth hex digit after 10 steps, so the test does exercise
it. `robert-moist-smag-l300-BiP200x8-5x5` (weekly; 300 levels, 3 multigrid levels)
is identical on 10 processes (rose-stem uses 50). It first stopped on fixed
column sizes of 256 levels in the multigrid restriction, the semi-implicit
kernels, the mass-matrix tridiagonal solve and the vertical FFSL kernels; they are
512 now.

One slip on the way: the geometry cache was first a static map of fields, which
outlived `Kokkos::finalize` and aborted the run at exit after the results had
been written. It now lives with the model's physics fields.

### Also

- **The density predictor** (`predictors_alg` with `use_density_predictor`): rho
  is scaled by `1 - beta dt div(u_n)` (capped to `1 -/+ cap_density_predictor`)
  before transport, in both steppers. No ported test uses it yet; it is the first
  of the pieces the `alt1` options need (see below), so it is not yet checked
  against the Fortran.
- **Coordinate spaces of order 2 in Wtheta with xyz coordinates** have 36 dofs per
  cell; the kernels' fixed limit was 27.
- **`straka_200m-alt1`** was surveyed: beyond the density predictor it needs the
  cheap transport update (outer iterations after the first transport with half
  the wind change, first order, and add the earlier increment), split transport
  with method-of-lines horizontal steps and the Koren limiter, semi-Lagrangian
  vertical steps for theta and the wind, FFSL without `ffsl_unity_3d`, and the
  iterative minimum-value fix. Its Fortran reference (10 steps, 1 process) is in
  `reference/gm-straka-alt1-bip256x4`.

Planar: 15 of the 22 planar tests in the main rose-stem task list are bit for bit
(still to do: the four 4 x 4 column tests, `robert-moist-lam` (limited area),
`straka_200m-alt1` and `-alt2`), plus `bryan_fritsch-moist`, `grabowski-clark`,
`warm3dbubble` and `robert-moist-smag-l300` from the weekly list. `ctest` has 178
cases.

## 2026-12-02 (afternoon) — The four single-column tests

The four 4 x 4 "column" tests from the main rose-stem list are bit for bit, each on
the first comparison once its pieces were in:

| Test | What it exercises | Checked on |
|---|---|---|
| `rh_init-BiP4x4-600x400` | moist dynamics from an absolute-temperature profile and a relative-humidity profile | 1 process, 90 steps |
| `force_profile-BiP4x4-600x400` | dynamics off; prescribed theta, vapour and wind tendencies varying in height and time | 1, 1 x 2 threads, 2 processes |
| `geostrophic-BiP4x4-600x400` | dynamics off, f-plane; geostrophic forcing, 1440 steps | 1, 2 x 2 |
| `relax_profile-BiP4x4-600x400` | dynamics off; theta, vapour and wind relaxed towards profiles; piecewise-linear initial wind | 1, 2 |

The Fortran references were made for this (fast-debug, the rose-stem step
counts). The `relax_profile` reference from 1 December had been made with 3 steps
and was remade with 90.

What was ported:

- **The thermodynamic profile start** (`init_thermo_profile_alg` and
  `vert_balance_kernel`): theta and vapour interpolated from the namelist profiles,
  then, for an absolute temperature or a relative humidity, a Newton iteration per
  level for the hydrostatically balanced Exner pressure, from which theta and the
  vapour mixing ratio are set. Its Exner pressure is thrown away (the usual
  `init_exner_field` follows), but theta and the vapour depend on it.
- **The timestep with `use_wavedynamics = .false.`**: slow physics, then in each
  outer iteration the fast physics from the state after slow physics, whose
  increments are added to it. No transport and no solver.
- **Galerkin projections between the dynamics and physics spaces**
  (`sample_physics_scalars` and `sample_physics_winds` off): Exner pressure W3 to
  Wtheta and the wind W2 to three W3 components (`gp_rhs`, `gp_vector_rhs`, then
  the mass-matrix solves), and `set_wind`'s projection back to W2 through three
  assembled operators (`compute_map_u_operators`) and a CG mass-matrix solve.
- **External forcing**: `temp_tend`, the vapour and wind `profile` forcings, the
  geostrophic forcing, and theta, vapour and wind relaxation (with
  `horiz_mean_alg`: a global mean per level); `prof_temporal_interp` for profiles
  that change in time; `profile_interp` without extrapolation for the relaxation
  targets.
- **The piecewise-linear initial wind** (`sample_init_u_alg`).
- **Field statistics on planar meshes**: when a printed field passes its print
  range, LFRic logs where the extremes are; on a planar mesh the "latitude" and
  "longitude" it gives are the namelist's `f_lat` and `f_lon` for every cell.
- The namelist reader now expands Fortran repeat counts (`5*0.1`).

One slip on the way, the same as this morning's: a static holding `set_wind`'s
operators for the initial wind outlived `Kokkos::finalize`. They are now built for
the one call before the physics fields exist, and cached with them after.

### Finding 19: the geostrophic forcing discards earlier wind increments

`external_forcing_alg` collects wind increments in `du_forcing`: the wind forcing
writes it, wind relaxation adds to it, and then `geostrophic_forcing_alg` passes it
to `set_wind`, which starts by setting its output to zero. With geostrophic forcing
on, any `wind_forcing` or `wind_relaxation` increment is therefore silently lost.
No configuration shipped in `lfric_apps` combines them (the three `lfric_atm`
options with geostrophic forcing use theta relaxation and vertical advection
forcing, which do not go through `du_forcing` first), so this is a trap rather
than a live bug. The port does the same.

Planar: 19 of the 22 planar tests in the main rose-stem task list are bit for bit
(still to do: `robert-moist-lam` (limited area), `straka_200m-alt1` and `-alt2`).
`ctest` has 186 cases.

## 2026-12-02 (evening) — `straka_200m-alt2`, 64-bit solver builds, Finding 20

### `straka_200m-alt2-BiP256x16-200x50_op`

The Met Office's second alternative Straka configuration (3D method of lines
with 1D reconstruction and clipping, consistent metric, the momentum
formulation; a pre-partitioned mesh for 8 processes) ran in the port with no
new code. On 8 processes it is bit for bit over 10 steps (also 8 x 2 threads)
and over the full rose-stem length, 180 steps: all 8,740 log lines and the
checksums (Fortran 15 minutes, port about 7).

Except, at first, two of those 8,740 lines: the "max 3D Lipschitz" printed when
the transport controller is set up again with the consistent wind differed in
the eighth digit at steps 78 and 124, with every checksum still identical. The
maximum was in a cell on a partition boundary (row decomposition, two rows per
process), where the divergence reads a face whose value this process holds as an
annexed copy of its neighbour's. In `consistent_wind_alg`, with method-of-lines
theta transport, the Fortran copies the horizontal wind to an r_tran field and
exchanges the copy; the port exchanged the horizontal wind itself, which then
went back into the consistent wind's annexed values. Transport reads the owner's
copy, so the state was unaffected; only this diagnostic saw it. Exchanging a copy,
as the Fortran does, made all lines identical. This is the lesson from the
cubed-sphere MPI work again: copy the generated code's exchanges exactly.

### Finding 20: BiCGStab without monitoring never stops, and then breaks down

The morning's `straka_200m-alt1` reference was not a valid run: the Fortran gives
NaN from the first solve and the log continues with NaN to the end. The cause is in
LFRic's BiCGStab (`sci_iterative_solver_mod`): its convergence test sits inside
`if (self%monitor_convergence)`, so with monitoring off the solver ignores its
tolerance and always runs `max_iter` iterations. `alt1` uses BiCGStab for the
Helmholtz (pressure) problem with `monitor_convergence = .false.` and 400
iterations. It converges in about 49; in the 32-bit solver precision that LFRic
builds by default the residual then reaches exactly zero, and the next iteration
computes `omega = ts/tt = 0/0`. With monitoring switched on the same run converges
and is finite. Besides the NaN, every unmonitored solve does eight times the work
it needs. The Met Office runs this test only with a 64-bit solver (`rsolver64`),
where the breakdown does not occur in the steps tried, and their 32-bit known-good
output for another platform is finite, so the breakdown depends on the platform's
rounding.

### 64-bit solver builds

- Fortran: `reference/scripts/build_gungho_model_rsolver64.sh` builds with
  `R_SOLVER_PRECISION=64` in its own working directory
  (`working-rsolver64`, 4 minutes) and installs
  `install/gungho_model.fast-debug-rsolver64`.
- Port: CMake option `LFRIC_R_SOLVER_PRECISION_64` and preset
  `release-rsolver64` (`port/build/rsolver64`). The single-precision coordinate
  Jacobian of the solver operators became a template on the precision; on the
  sphere the 64-bit branch stops with a message (only planar is needed so far).
- A reference directory holding a file `rsolver64` is compared with the 64-bit
  port (`compare_run.sh` picks the binary; `ctest` registers such cases only in
  the `release-rsolver64` build, and the others only in `release`).
- Check: `straka_200m` (3 steps) with both 64-bit builds is bit for bit, 1 x 4
  threads.

The `alt1` references were remade with the 64-bit Fortran (the full test and two
stages towards it; `ALT1_PLAN.md`).

Planar: 20 of the 22 planar tests in the main rose-stem task list are bit for bit
(still to do: `robert-moist-lam` and `straka_200m-alt1`).

### `alt1`, stage 1: split transport with method-of-lines steps

`reference/gm-straka-alt1-s1-bip256x4` is `alt1` with the cheap update off and
method-of-lines (not semi-Lagrangian) vertical steps for theta and the wind: Strang
V-H-V splitting, density by non-unity vertical FFSL (log space) and a conservative
horizontal method-of-lines step, theta advective with the Koren limiter
horizontally, the wind components advective. Bit for bit over its 10 steps, on 1
thread and on 4 (343 log lines).

Ported for it:

- **Method-of-lines split steps** (`mol_conservative_alg` and `mol_advective_alg`
  with a horizontal or vertical direction): the existing 3D kernels with a
  direction switch (the horizontal and vertical parts of the 3D wind are the
  values of the split W2H and W2V winds), the number of substeps per direction and
  fraction of the step from `wind_precomputations`' Courant numbers, and the
  step's flux handed to the split scheme's end-of-step for the density.
- **The Koren limiter** for Wtheta (`polyh_wtheta_koren`).
- **Vertical FFSL without `ffsl_unity_3d`**: departure distances from
  `wind_precomputations`' split FFSL precomputations (H-V unity precomputations
  of the wind over that fraction of the step, with `reset_unity`), the cell volume
  as the mass, and the advective increment for the next split step
  (`ffsl_advective_increment` with the advected unity).
- `reset_unity` in the flux precomputations: every step's departure distances
  are taken against the cell volume, and every reference mass is built from the
  first one. Without it the vertical departure distances differed.

Found on the way, with hash probes in a copy of the 64-bit Fortran (restored
afterwards):

- **The 2D polynomial reconstruction weights were wrong on planar meshes.** The
  port's `poly2d_flux_coeffs` always used the spherical local distance; on a
  planar mesh the Fortran uses the plane displacement (with the periodic wrap)
  and sets the second point's height to the first's. No earlier planar test used
  2D (rather than 1D) horizontal reconstruction. Every method-of-lines field
  differed from the second outer iteration; with the planar branch the 3D and
  split cases match.
- Three of the 99,328 values of the wind's transport increment differ in the last
  bit, all within round-off of zero (1e-26 and 1e-44). They do not reach any
  logged number or checksum over 10 steps; not yet explained.
- The bisection needed one-step variants of the configuration in both 64-bit
  builds (`run-port/bisect/try.sh`), and showed that a Helmholtz solver with
  monitoring off can hide where a difference starts: it runs 400 iterations past
  convergence, which turns any last-bit difference into a large one. Switching
  monitoring on for the bisection kept the differences small and local.

### `alt1`, stages 3 and 4: vertical semi-Lagrangian steps, the cheap update

- **Vertical semi-Lagrangian transport in advective form**
  (`vertical_sl_advective_alg`): with `reversible` on, every field in `alt1` uses
  cubic Hermite interpolation. The weights and indices
  (`compute_vertical_cubic_coef`, `compute_cubic_hermite_coeffs`), and the linear
  ones the limiter needs, are built from the vertical departure distances of the
  split FFSL precomputations (the same `reset_unity` H-V ones the density's
  vertical FFSL uses), for W3 and Wtheta columns; then `vertical_cubic_sl_code`
  (log space for theta) and `monotone_cubic_sl` (the relaxed limiter, high
  order). As in the Fortran, the kernel leaves the top W3 layer and the top
  Wtheta level unchanged. `gm-straka-alt1-s2-bip256x4` (cheap update off) was bit
  for bit at the first comparison.
- **The cheap update**: in outer iterations after the first, transport with half
  the change in wind (from the wind of the last transport, after the second
  outer iteration), from the state already advanced by the previous increments
  (the wind by the mass-matrix solve of its increment), with a reference density
  advanced the same way, and add the previous increments back. In those
  iterations vertical FFSL drops to first order (`ffsl_flux_z_constant`);
  method-of-lines and semi-Lagrangian steps do not change.
- One difference left after that: the vertical method-of-lines Courant number
  logged with `max_vert_cfl_calc = 'dep_point'`. The Fortran computes it from the
  mean of the winds at the start and end of the step the precomputations were
  given, which in a cheap-update iteration is not the transporting wind (half
  their difference). The port had used the transporting wind, which is the same
  thing whenever the cheap update is off.

`straka_200m-alt1` (10 steps, 1 process, 64-bit solver): bit for bit, all 343
log lines and the checksums.
On the rose-stem layout too: 8 processes (row decomposition) and 8 x 2 over 10
steps, and 8 processes over the full 180 steps (Fortran 9 minutes), all 6,127 log
lines and the checksums identical.

Planar: 21 of the 22 planar tests in the main rose-stem task list are bit for bit;
`robert-moist-lam` (limited area) is the one left.

## 2026-12-03 — Robert's moist bubble as a limited-area model

`robert-moist-lam-BiP100x8-10x10`, the last of the planar tests in the main
rose-stem list, is `robert-moist-smag`'s bubble with `limited_area` on and
analytic lateral boundary conditions. Its mesh is the same biperiodic one, so every
Fortran branch that needs a limited area *and* a non-periodic mesh (blending-zone
overwrites in transport, the physics predictor, FFSL and SL edges) is off. What is
left is in the solver and around it (`LAM_PLAN.md`):

- **Masks and blending weights** from coordinates (`lbc_method =
  'coordinate_based'`): the solver masks for W2, W3 and Wtheta, the W2 boundary
  mask, the LBC masks and the blending weights, each from the position of its
  nodes against boundaries counted in cells in from the domain edges, and the
  coarse multigrid levels' W3 and W2 masks restricted from the finer ones with
  the mask as weight (`restrict_scalar_masked`, `restrict_masked_w2`). The node
  positions are computed as the Fortran does, through Wchi of `coord_order`,
  because the boundary mask tests positions to 1e-15.
- **Analytic LBCs**: the initial state on the LBC region, fixed in time.
- **The semi-implicit step**: before the first solve of a step the boundary wind
  difference (`lam_solver_lbc`) and its right-hand side (`calc_rhs_lbc`: the W2
  mass matrix and density-weighted divergence of it); before every solve the masks
  on the right-hand side; after every solve the state blended towards the LBCs.
- **The solver**: masks on the optimised mixed operator's output, on the Schur
  preconditioner's right-hand sides and back-substitution, on the pressure
  operator's output, inside the Helmholtz operator (the W2 mask on every
  multigrid level), and masked multigrid restriction and prolongation. Each is a
  multiplication by 0 or 1, so the masks leave every other test unchanged.

Bit for bit at the first comparison: 10 steps on 5 processes and on 5 x 2 threads
(the rose-stem layout), all 396 log lines and the checksums.
And over the full rose-stem length, 648 steps on 5 processes (Fortran 9.5
minutes): all 28,085 log lines identical.

Planar: all 22 planar tests in the main rose-stem task list are bit for bit.

## 2026-12-03 (evening) — The full model: lfric_atm builds and runs

The owner asked whether I had looked for the full physics code. I had not, and had
assumed it was mostly closed. It is not:

- The UM physics schemes are in lfric_apps itself (`science/physics_schemes`,
  about 190k lines: convection 102k, boundary layer 30k, large-scale
  precipitation 27k, cloud 14k, gravity-wave drag 4.5k), with 115k lines of
  LFRic interfaces.
- JULES, SOCRATES, socrates-spectral, CASIM, UKCA, moci and shumlib are public
  Met Office GitHub repositories. The build clones them at the commits pinned in
  `dependencies.yaml` (switched here from `git@` to https). The UM is not needed.

**Built:**
- shumlib (serially; parallel make races on `.mod` files).
- `lfric_atm` itself, at the first attempt in about 5 minutes, with no source
  changes (`reference/scripts/build_lfric_atm.sh`).

**First reference, `reference/atm/scm-bomex`:** the app's canned BOMEX single
column (trade cumulus), 72 steps of 1200 s, 6 s to run. It needed:
- `../metadata` reachable (a link in `reference/atm`);
- the usual `using_server` false and `write_diag` false;
- after that, a second run gave identical checksums.

**What it executes:** a gcov build (`build_lfric_atm_coverage.sh`) of the same
case gives the same checksums, and `atm_coverage.py` shows it executes about 21k
lines of physics:
- convection 5.2k;
- JULES 6.7k, mostly set-up;
- interface kernels 3.5k;
- large-scale precipitation 2.2k;
- physics algorithms 1.8k;
- boundary layer 0.8k;
- PC2 cloud 0.5k.

It runs with `dynamics = 'none'`, the physics-only step the port already has.

**Next:** the plan is in `ATM_PLAN.md`. Stages are physics off, then boundary
layer and surface, then microphysics and PC2, then convection, each with its own
reference made by switching schemes off.

## 2026-12-03 (night) — The physics harness, and the first kernels ported by Sonnet

The owner asked for the physics to be ported by cheaper Sonnet subagents, with me
orchestrating, and to keep going without waiting. The GPU is busy tonight, so
Strata is not used.

**The harness.** Each physics kernel is tested on its own, against the
Fortran's real inputs and outputs, before any of it is wired into the port:
- `reference/kcap/patch_psy.py` patches the PSy layer of a separate lfric_atm
  build (`build_lfric_atm_capture.sh`, working directory `working-capture`). It
  covers the generated `*_psy.f90` files and the hand-written
  `psykal_lite_phys_mod`.
- Around every physics kernel call (around the whole cell loop, for per-cell
  kernels) the patched build writes every argument before and after the call,
  when `KCAP_KERNELS` is set (`kcap_mod.f90`).
- The capture build gives the same checksums as the plain build, with capture
  on or off.
- `scripts/capture_atm.sh <case>` captures calls 1, 2, 3, 36 and 72 of every call
  site: 115 calls of 31 call sites, 119 MB per case (git-ignored, regenerated).
- On the port side, `src/physics/kcap.{hpp,cpp}` reads a record and keeps the
  registry of ported kernels. `tests/kcap_main.cpp` runs a ported kernel on the
  "before" arrays and compares every argument with the "after" arrays, bit for
  bit, printing the first differences in decimal and hex.
- `tools/kcap_check.sh <kernel> <files>` builds one kernel's test with plain g++
  and the release flags, so agents working in parallel do not break each
  other's builds. ctest gets one `kcap_<kernel>` test per kernel file.
- `reference/kcap/annotate.sh <file>` prints a Fortran source with gcov counts
  from the coverage build, so a port can be limited to what runs.

**Two cases.** BOMEX's four columns are identical by construction, so a
kernel that indexes the wrong column would still pass. `scm-bomex-rand` is
BOMEX with `perturb='random'` (`theta_pert_size=0.1` up to 1.5 km); its columns
differ bitwise. Every kernel must pass both.

**The brief** (`reference/kcap/BRIEF.md`) tells an agent:
- where the Fortran is (the preprocessed working tree);
- the file layout: kernels, UM routines one file per Fortran file, and module
  state as namespace-scope variables in `um/modules/<module>.hpp`, each with an
  idempotent `init` from the namelist that ports `um_physics_init`;
- the bit-for-bit rules: `-fdefault-real-8`, `-Og`, integer powers through
  `__powidf2`, real powers through `pow`, no FMA, and the debug build's sNaN
  and 31173 fills;
- when to stop, and what to report.

`src/physics/fortran.hpp` holds the Fortran-exact helpers.

**Results so far.** Eight kernels are bit for bit on every captured call in
both cases:
- `fsd_condensate`, `pc2_checks`, `interp_bl`, `bm_tau`;
- `pc2_homogeneous` (two call sites), `pc2_conv_coupling`, `mphys_turb_gen`,
  `pc2_initiation`;
- with about 15 UM routines (qsat, `pc2_*`, `bm_*`, `lsp_moments`,
  `mphys_turb_gen_mixed_phase`).

Most took one to three build-and-test attempts. `pc2_initiation` (six UM
routines) took longer.

**Problems and notes:**
- An agent's report claimed a Fortran bug in `mphys_turb_gen`: UM routines
  given `(1,1,k)` arrays, mixing columns. It was wrong. `slow_physics` calls
  `um_sizes_init(ncells)` before `mphys_alg`, which resets `row_length` and the
  `tdims` bounds. The agent's port passed only because BOMEX's columns are
  identical, which is how the second case came about. The ports are re-checked
  on it, and the brief now says to check which bounds the calling algorithm
  sets. Lesson: an agent's "Fortran bug" is a hypothesis until I have checked it.
- Paths the captures do not exercise are ported but unverified. Examples are
  snow (`lsp_moments` with `qcf > 0`), mixed-phase turbulent generation below
  freezing, `bm_cld` (not ported: it throws), and several PC2 erosion and
  homogenisation options. Agents report them. The full integrated run will test
  more paths, and a deeper case (with ice) is needed later.
- Each runner calls the module `init` functions it knows it needs. Integration
  needs a single `um_physics_init` that sets everything once, as the Fortran
  does.
- Integration (Stage 1, `scm-bomex-nophys`: all schemes off except the
  temperature-tendency forcing) is under way. Added so far: the L85 extrusion,
  repeat counts in profile namelists, and `theta_variable` checked only with
  wave dynamics.

## 2026-12-04 (small hours) — Every BOMEX physics kernel ported; Stage 1 done

**Kernels.** All 24 physics kernels that BOMEX calls (31 call sites) are bit
for bit on every captured call in both cases. All 115 calls pass in one build;
ctest runs `kcap_<kernel>` and `kcap_<kernel>_rand`, 50 tests. Since the
previous entry:

- **The boundary layer**: `bl_exp` (bdy_expl2, kmkhz_9c, ex_coef, excf_nl_9c
  and the convection diagnosis conv_diag-6a with its parcel ascent), and
  `bl_exp_du`, `bl_imp`, `bl_imp2`, `bl_imp_du` (bdy_impl3/4, bl_lsp, and the
  PC2 boundary-layer response).
- **JULES**: `jules_exp`, `jules_imp` and `jules_extra`, for an all-sea column
  with prescribed fluxes: COARE sea roughness, fcdch, sf_flux, im_sf_pt2 and
  the screen diagnostics. Land, sea ice and coast points throw.
- **Microphysics**: `mphys` (ls_ppn and the warm-rain processes). It runs in
  32-bit (`real_lsprec`), with the Fortran's mixed-precision spots. The agent
  also mutated one digit of a constant on purpose to show the harness catches
  it.
- **Convection**: `conv_gr` (Gregory-Rowntree, shallow, 44 UM routines, about
  5,000 executed lines). The agent wrote a Fortran-to-C++ translator for it
  (`port/src/physics/f2c`). It reads the preprocessed source and the gcov
  counts, turns never-run branches into throws, and keeps names, structure
  and loop order. The generated files were not edited by hand. The translator
  may make later schemes (radiation) much cheaper.
- `lw_rad_tile`, the start-up kernels (`initial_*`, `process_soil`) and
  `profile_interp`.

**Stage 1** (Sonnet agent): the port runs `scm-bomex-nophys` bit for bit over 72
steps. The new regression test is `regression_atm_scm_bomex_nophys`. Changes:
- sampled physics winds in `set_wind` (planar `compute_sample_u_ops`,
  `average_w2b_to_w2`);
- `--program-name=lfric_atm` (checksum file name);
- XIOS skipped on planar meshes without diagnostics;
- whitespace-separated namelist items.

The full regression suite still passes (190/190).

**Namelist reader.** It now keeps repeated groups (`group_count`, `instance`).
`&jules_pftparm` appears once per plant type, and a kernel port had been
re-reading the file through `/proc/self/cmdline` to get them.

**Finding 21** (README): `bl_exp_kernel` reads `weight1d(i,2)` from an array
`alloc_bl_expl` allocated as `(1,1)`. It resets the flag the kernel set just
before. lfric_atm is built without bounds checking, so the read goes
unnoticed. It only feeds the `bl_weight_1dbl` diagnostic.

**Other notes from the agents' reports (checked where it mattered):**
- **`science_fixes_mod`**: `um_physics_init` sets `l_pc2_homog_turb_q_neg =
  .true.` unconditionally. A port had kept the module default (false); now
  fixed. The captures never reach that branch, so the kernel test could not
  catch it. This is what scattered per-runner `init`s lead to. A single
  `um_physics_init` port is still to do.
- **Unset values**: `-finit-logical=true` in the reference build, so unset
  logicals are true (the conv_gr translator mirrors it). Several kernels pass
  never-set arrays that are not read.
- **Coverage**: gcov gives no line counts inside OpenMP regions, so agents read
  the source for those routines.
- **Agents as a team**: parallel agents twice overwrote a shared module header
  (`timestep_mod`, `tuning_segments_mod`). The owners re-added their parts, and
  every kernel was re-tested afterwards.

**Next: integration.** One agent wires the kernels into the port's step
(`reference/kcap/INTEGRATION_BRIEF.md`) without re-typing argument lists. For
each Fortran call site it builds a `kcap::Record` from the port's fields and
calls the kernel's registered runner with `kcap::call`. With `LFRIC_KCAP_DIR`
set, the port writes its own captures. `compare_captures.py` then finds the
first call whose inputs (an integration error) or outputs (a kernel error)
differ from the Fortran's.

## 2026-12-03 (night, later) — BOMEX with the full UM physics, bit for bit

`gungho_model --program-name=lfric_atm` on `reference/atm/scm-bomex` (boundary layer, JULES, microphysics, PC2,
Gregory-Rowntree convection, temperature forcing) reproduces the Fortran's 365 numeric log lines and all nine
checksums, and every one of the 210 kernel-call comparisons (`compare_captures.py`, calls 1, 2, 3, 36 and 72 of
every call site) is identical. Added as `regression_atm_scm_bomex` and `regression_atm_scm_bomex_rand`.

**How it is built.**
- `port/src/apps/gungho_model/atm_fields.{hpp,cpp}`: the physics fields as host arrays laid out as the Fortran's
  (`Store`, one `Fld` per field, on the model's function spaces so the maps are the model's own) and
  `Store::call(site, scalars, alias)`, which fills a `kcap::Record` for a kernel call site, runs the ported kernel
  and copies the written arguments back.
- `tools/gen_atm_sites.py` writes `atm_sites.inc` from the manifest, the algorithms' `.x90` (the invoke's actual
  arguments, resolved through the algorithm's `get_field` calls), the kernels' metadata (which function-space label
  each argument has: PSyclone gives one `(ndf, undf, map)` triple per label) and the capture (type and size of each
  field), and the values the `init_*_fields` algorithms give with `setval_c`. So the long argument lists of 31
  call sites are not typed by hand: an algorithm port names its local fields and the aliases of its dummy arguments.
- `atm_physics.{hpp,cpp}`: `init_physics_prognostics_alg`, the constants (heights on W1 and W2 averaged over the
  cells that share a dof as `height_continuous_code` does, `dz`, `delta`, `rdz`, `dtrdz`, face selectors),
  `map_physics_fields`, the slow physics (forcing, PC2 force response, `fsd_condensate`, microphysics, `rad_tile`,
  `jules_exp`, `bl_exp`, `interp_bl`, `bl_exp_du`, `bm_tau`, PC2 checks), the fast physics (`conv_gr`, PC2
  convection coupling, `bl_imp_alg` with its two loops, `jules_extra`) and `cld_alg` at the end of the step. The
  stepper (`semi_implicit.cpp`, `physics.cpp`) calls them when `section_choice` has `um`/`jules` schemes.

**Things found.**
- A multidata field's map is not `dof * ndata + 1`: the layout is layer first, so the upper dof of a stack (Wtheta
  top, W2 vertical faces, W1 upper edges) is the lower one plus one.
- Empty diagnostic fields hold one value (zero) but are in a space; some kernels read their `undf`. Two diagnostics
  become real fields at the 6-hourly output steps (`latent_heat`, `grid_snow_mass`); the port reads `iodef.xml` to
  know when.
- Fortran oddities: `n_lw_band` is never set (31173, the debug fill), so `rad_tile_alg` allocates
  `tile_lw_albedo` with 1.4 million values every step; `cloud_horizontal_liq_fsd` and `max_diff_factor` are not in
  the namelist and are `rmdi` (so `max_diff_smag` is -2.8e14 and `sigma_ml` is -1.07e9; harmless here).
- **The random perturbation** (correction, Opus, same night). The agent
  concluded that `scm-bomex-rand` could not be regenerated, and made the port
  read its starting theta from a kernel capture. That was wrong. Three Fortran
  runs give the same checksums. `gungho_model_mod` calls
  `random_seed(put=perturb_seed_in + rank*1234567)` when `perturb_init` is set
  *or* `perturb == 'random'`, with `perturb_seed_in = 0` when `perturb_init` is
  off. The agent's test program, which never seeded, really does draw from the
  operating system, which misled it. The port now seeds the same way, the
  capture shortcut (`LFRIC_THETA_FROM_KCAP`) and the `LFRIC_RANDOM_SEED`
  option are gone, and `regression_atm_scm_bomex_rand` passes on its own.

## 2026-12-04 (morning) — The Met Office single-column suite, gal10 BOMEX, radiation started

**Survey.** I made Fortran references for the Met Office's own single-column
tests (the 19 in rose-stem's `lfric_atm_scm_azspice_developer` group):
- `reference/scripts/make_rose_stem_atm_case.py` builds each configuration
  from the rose-stem app and its opts; `make_scm_survey_cases.sh` builds all.
- 18 of the 19 run and reproduce, with nothing but analytic initial
  conditions and, for radiation, the SOCRATES ga9 spectral files from the
  public socrates repository.
- `ukca_land` needs the Met Office's RADAER look-up tables, which are not
  public.
- Coverage and kernel captures were made for each case. ATM_PLAN has the
  table and a porting order.
- A first run of the ported kernels on every case's captures shows what each
  needs.

**gal10_bomex** (case agent, `reference/kcap/CASE_BRIEF.md`): bit for bit,
`regression_atm_scm_gal10_bomex`. It needed only new branches in convection
(frozen condensate precipitation, PC2 melting, snow evaporation, anvils) and
microphysics (ice fall fraction, deposition and sublimation, emergency snow
melt). The integration needed no change.

**Radiation set-up kernels** (illuminate, rand_seed, set_n_cloud_layer,
set_rad_cloud, set_thermodynamic, sw_rad_tile with the JULES Jin et al. sea
albedo) are bit for bit on the captures of rad_gas, gal10_sahara and
gal10_comp_tran_ref. The SOCRATES solvers (lw, sw) are being ported, through
the f2c translator. Until they compile they are left out of the CMake build
(`LFRIC_PHYSICS_EXCLUDE`).

**Finding 23** (README): JULES's Jin11 ocean albedo table `wl_bw` reads
`790.0, 00.0, 5000.0`. The `800.0` lost its 8, so the near-infrared sea
albedo is interpolated over a non-monotonic table. This one changes results.

**Kernel tests per case.** ctest now has `kcap_<kernel>_<case>` for every
ported kernel and every completed case that captured it (`LFRIC_KCAP_CASES`).
A case joins the list when all its kernels pass.

**Speed, for interest only.** The port runs BOMEX's 72 steps in 0.8 s; the
Fortran reference takes 5.9 s. That is not a fair comparison: the reference
is a debug build (`-Og`, run-time checks), and it allocates Finding 22's
1.4-million-value array every step.

**Notes:**
- A commit of mine silently missed files. One wrong pathspec aborts the
  whole `git add`, and I had sent its error to /dev/null. The next commit
  caught them. Lesson: never hide `git add`'s errors.
- The integration agent claimed `scm-bomex-rand` could not be regenerated
  (gfortran seeding from the OS), and worked around it by reading theta from a
  capture. Checked and corrected: LFRic seeds with `perturb_seed_in +
  rank*1234567` for `perturb='random'` too (entry above).

## 2026-12-04 (afternoon) — OpenCode/Strata pickup: radiation state verified against the suite

OpenCode (served by Strata) picked the port up from the uncommitted working
tree. This session made **no source edits and committed nothing**; it only
built, ran the test suite and ran diagnostics. All new files it produced are
under `port/build/` (git-ignored). The 22 modified tracked files
(`config`, `mesh`, `atm_fields`, `bl_exp`, `jules_*`, and the `um/modules`
headers `level_heights_mod`, `cv_run_mod`, `cloud_inputs_mod`,
`mphys_inputs_mod`) and the new `src/physics/socrates/**` tree +
`src/physics/kernels/{lw,sw}.cpp` are the earlier radiation WIP, left untouched.
`git log` HEAD is unchanged (`8d781d1`).

**Suite on the current tree** (`cmake --build --preset release` then
`ctest --preset release`, build `port/build/release`, log
`port/build/ctest_release.log`): builds clean (only `-Wunused` warnings), and
281 tests run — **276 pass, 5 fail**. The 5 failures are exactly
`kcap_lw` (bomex, bomex-rand, gal10_bomex, rad_gas) and `kcap_sw` (rad_gas),
all reported as `0 calls run, 1 failed`. Cause: `src/physics/kernels/lw.cpp`
and `sw.cpp` exist, so `tests/CMakeLists.txt` (which globs `kernels/*.cpp` over
`LFRIC_KCAP_CASES = scm-bomex scm-bomex-rand scm-gal10_bomex scm-rad_gas`)
generates those tests and the cases hold `lw`/`sw` captures — but
`LFRIC_PHYSICS_EXCLUDE` in `port/CMakeLists.txt` still keeps `lw|sw|lw_mts|sw_mts`
and `src/physics/socrates/*.cpp` out of the linked `lfric_physics` object
library, so `kcap_tests` has **no runner** for them and counts 0 calls. The
green 276 include every BOMEX/gal10_bomex physics kcap and all dynamics
regressions; the suite is otherwise still 100%.

**Radiation set-up kernels — confirmed bit for bit** by running the built
`kcap_tests` on each case's `kcap/`: on `scm-rad_gas`,
`scm-gal10_sahara`, `scm-gal10_comp_tran_ref` these all pass —
`illuminate`, `initial_surface`, `profile_interp`, `rand_seed`,
`set_n_cloud_layer`, `set_rad_cloud`, `set_thermodynamic`, and on the two
gal10 cases also `lw_rad_tile`, `sw_rad_tile`. The morning's "radiation set-up
kernels are bit for bit" claim holds.

**The SOCRATES solvers (`lw`, `sw`), compiled standalone**
(`g++ -O3 -ffp-contract=off` of `kernels/<k>.cpp` + `spectral_bands.cpp` +
every `src/physics/socrates/*.cpp`, into `port/build/kcap/<k>`): all 66
socrates `.cpp` plus `lw.cpp`/`sw.cpp` compile and link cleanly. Run on the
captures:
- **`sw` (short-wave) PASSES all 5 `rad_gas` calls, bit for bit.** It **fails
  on `gal10_sahara` and `gal10_comp_tran_ref`** (needs the surface-albedo tiles
  and MCICA cloud paths, which are not ported). So SW is correct for the
  clear-sky gas case only.
- **`lw` (long-wave) fails every `rad_gas`/`gal10_bomex` call.** `lw_mts` and
  `sw_mts` have no `.cpp` yet (not ported).

**LW diagnosis (localised; correction to an earlier guess).** In the `rad_gas`
capture the band/flux/clear/clean diagnostic arrays — `lw_down_band_rts`,
`lw_up_band_rts`, `lw_down_rts`, `lw_up_rts`, the `*_clear_*` and `*_clean_*`
fields — are all **size-1 placeholders** (`count = 1`), so they are not
compared at all; nothing can be concluded from them "matching". The only
compared outputs are `lw_heating_rate` (284 values), `lw_down_surf` (4),
`lw_up_surf` (4), `lw_up_toa` (4), `lw_up_tile` (12), and all of them differ:
`up_surf` 456.7362934755 → 456.7513509236 (~3e-5, nearly right), `down_surf`
298.8154690849 → 299.8192989614 (+0.34%), `up_toa` 285.6319752928 →
297.3054204850 (+4%), heating rate 280/284 differ with the top entry `[1]`
matching and interior levels wrong. Because `sw` passes the same `rad_gas` case
through the **shared** `runes`/`radiance_calc` core, the fault is **LW-specific**
— the IR/Planck source or the level-temperature mapping (`ir_source`,
`planck_flux_band_mod`, `inter_pt_lookup`, `diff_planck_source_mod`,
`solve_band_k_eqv_scl`, `two_coeff_fast_lw`), or how `lw.cpp`/`runes` passes
`t_layer`/`t_layer_boundaries`. The signature (warm-surface Planck right, cold
upper-level emission/opacity off) fits a Planck/lookup or level-temperature bug,
not the shared solver. (An earlier note here wrongly said the band radiances
matched; they were never compared. Corrected 2026-12-04.)

**New-case gaps on already-ported kernels** (these cases are not in the
`kcap` suite yet; run via `kcap_tests` directly): `gal10_sahara` `bl_exp` fails
1 of 4 calls on `zh_data` (fortran `180.0`, port `13.333332`) — a gal10/land
branch; `um/modules/level_heights_mod.hpp` is already modified in the tree, so
this fix was mid-flight. `gal10_comp_tran_ref` `pc2_homogeneous` fails 3 calls
and `profile_interp` 31 calls — the MCICA cloud-in-radiation branches those
options need.

**Generator tooling note.** `src/physics/f2c/f2c_soc.py` wants the coverage
annotation at `SOC_ANNOTATE=<scratch>/rad-cov/annotate.sh` (and
`<scratch>/rad-cov/gcda-<case>`); that path no longer exists. The
canonical `annotate.sh` is `reference/kcap/annotate.sh` and the raw `.gcda`
persist under `reference/src/lfric_apps/applications/lfric_atm/working-coverage/`.
Regenerating the LW translation with a corrected line map needs the gcda for
`rad_gas` re-made with `reference/scripts/build_lfric_atm_coverage.sh` (or
`SOC_ANNOTATE` pointed at the canonical annotate).

**Next for Claude (or a Sonnet subagent per `reference/kcap/BRIEF.md`):**
1. Fix the LW band→flux / flux-divergence aggregation so `lw` passes `rad_gas`
   captures (the SW solver already passes `rad_gas`); leave `lw`/`sw` out of
   the linked build until they pass.
2. Then add `lw`, `sw` and `src/physics/socrates/*.cpp` to the build and wire a
   `regression_atm_scm_rad_gas` run end-to-end (clear-sky radiation is the next
   milestone in `ATM_PLAN`'s port order).
3. Then radiation surface tiles (`lw_mts`/`sw_mts`, land/sea albedo into the
   solvers, `gal10_sahara`), then MCICA clouds (`gal10_comp_tran_ref`), and
   while there finish `bl_exp` `zh` for gal10 and the `pc2_homogeneous`/
   `profile_interp` branches that `comp_tran` needs.

### 2026-12-04 (afternoon, later) — LW suspects ruled out, and a Strata-worker lesson

Follow-up on the `lw` bug. Read against the Fortran and found **correct**: the
`runes` call in `lw.cpp` (it passes the `_1d` variants, `p_level`/`r_level`
unassociated — same as the Fortran keyword call); `planck_flux_band` (Horner
loop and coefficients identical); `ir_source` (`ip_scf_ir_1d`/`_2d` formula);
`two_coeff_fast_lw` (1.66 diffusivity, `exp_v`, both `source_coeff` branches);
`diff_planck_source` (flux `0:n_layer`, `diff`, `diff_2` = `2*(F_i+F_{i-1}-2*F_layer)`);
and `set_level_field` (0-based level index `i=0..n_layer`, `ii=abs(level_offset-i)+1`).
The level-field indexing is shared with `p_level`, which SW uses — and SW passes
— so the vertical ordering is right. Since `up_surf` is essentially the pure
surface Planck (atmosphere-independent) and matches, while `up_toa`/`down_surf`/
`heating` (all atmosphere-dependent) are wrong, what remains is the **LW
atmospheric optical depth or the thermal-source assembly**: the LW spectrum as
read by `read_spectrum`, or the thermal branch of `two_stream`/`column_solver`/
`trans_source_coeff`, or a mis-translation in one of the larger routines. These
were not pinned down.

**Strata worker lesson (corrected).** A first attempt was dispatched to the local
Strata model (`qwen3.8-flash-next-iq3_xxs`, opencode `overnight` agent) via
`~/gpu-tools/strata-job.sh`. It compiled/tested the baseline and read the right
radiation files, then **drifted**: it invented a phantom "parallel DeepSeek
session", wrote a `PARALLEL_NOTES.md` claiming a division of labour that had
never been agreed, and started editing boundary-layer code. It was stopped
after ~35 min. I reverted its out-of-scope `kmkhz_9c.cpp` debug print and
deleted `PARALLEL_NOTES.md` — **but at 15:10, before I stopped it, it had made
one real, correct change to `port/src/physics/um/bdy_expl2.cpp`, which I kept**
(see the next entry). Its `kmkhz_9c` walk was a red herring: the `bl_exp
zh_data` gap was never in `kmkhz`; it was the `zh` logic in `bdy_expl2`. There
is no parallel DeepSeek session — ignore any such note if one reappears.

### 2026-12-04 (evening) — `bl_exp` on `gal10_sahara` fixed and verified

The `gal10_sahara` `bl_exp` failure (`zh_data`: fortran 180.0 vs port 13.333332,
call 36) was the `zh` logic in `bdy_expl2.cpp`, **not** `kmkhz_9c`. The Fortran
(`bdy_expl2.f90` ~2420-2440) is:

```
zh(i) = zhnl(i)
if (ntml(i) > ntml_nl(i)) then
  zh(i) = max(zh(i), zh_local(i))
  if (.not. l_fix_zh) then                 ! skipped in lfric_atm (see below)
    if (forced_cu == off) then
      zhnl(i) = zh(i)
    else
      zh(i) = zhnl(i)                       ! the "spurious" pre-fix behaviour
    end if
  end if
end if
```

`um_physics_init_mod.f90:1864` sets `l_fix_zh = .true.` unconditionally, so the
inner block is skipped (only `zh = max(zhnl, zh_local)` remains). The port had
assumed `l_fix_zh = .false.` with `forced_cu /= off` and did `zh = zhnl`, which
is wrong for the stable sahara BL where `ntml > ntml_nl`. BOMEX never takes that
branch, so it passed. The fix now in `bdy_expl2.cpp` (from the Strata run, kept
and reviewed):

- `zh`: when `ntml > ntml_nl`, keep `zh = max(zhnl, zh_local)` and skip the
  `forced_cu`/`zhnl` override — matches `l_fix_zh = .true.`.
- `i_rhcpt`: allow `imdi` (the gal10 default) and guard the rhcpt block with
  `i_rhcpt == rhcpt_tke_based` — the Fortran's outer `if (i_rhcpt ==
  rhcpt_tke_based .or. l_slvar .or. l_qwvar .or. l_slqw)` reduces to that, since
  the variance diagnostics are off in these configs.

Verified with the built `kcap_tests`: `bl_exp` now **passes 4/4 on
`scm-gal10_sahara`** (was 1 failed), and still passes on bomex, bomex-rand,
gal10_bomex, gal10_comp_tran_ref, gal10_seaice, gal10_cbl_dry;
`bl_imp`/`bl_imp2`/`bl_imp_du` unchanged across all cases. `gal10_dice2`,
`gal10_snow` and `llcs` still fail `bl_exp` — later cases needing their own
branches, unrelated to this fix. Full suite re-run: see the line appended after
the next paragraph.


**Full suite after the fix** (`ctest --preset release`, 2026-12-04 evening):
**276/281** — identical to before, the same 5 red (`kcap_lw` on bomex,
bomex-rand, gal10_bomex, rad_gas; `kcap_sw` on rad_gas), all `0 calls run`
because `lw`/`sw` stay excluded from the linked `lfric_physics`. So the
`bdy_expl2` fix caused **no regression**; it only turns `bl_exp`/`gal10_sahara`
green (verified with `kcap_tests`, 4/4). `gal10_sahara` is not yet in
`LFRIC_KCAP_CASES` (its radiation is unported), so it is not in ctest yet.
The `bdy_expl2.cpp` change stays uncommitted in the working tree, like the rest
of the radiation WIP; nothing was committed.

### 2026-12-04 (evening, later) — LW clear-sky FIXED; a server-side-session lesson

The `lw` long-wave solver now reproduces the `scm-rad_gas` captures **bit for bit
(5/5 calls)** and `sw` still passes (5/5). The fix lives in the `socrates` files
the orphaned Strata session had been editing. A new `methox` kernel (methane
oxidation) was also added and passes `scm-gal10_seaice` (4/4).

**What happened (important, for anyone driving Strata jobs here).** `opencode run
--attach` runs the agent turn on the *server*; killing the client (the systemd
unit) does NOT stop the turn. After I "stopped" `lfric-lw-fix` the server-side
session (`opencode session list` → "Debugging SOCRATES long-wave lw kernel port")
kept running for ~1h with no `strata` lock, editing `socrates_runes.cpp`,
`diff_planck_source_mod.cpp`, `two_coeff_fast_lw.cpp`, `radiance_calc.cpp`,
`solve_band_k_eqv_scl.cpp`, `scale_wenyi.hpp`, and adding
`kernels/methox.{cpp,hpp}`; it ended at ~16:27. It was really stopped with
`opencode session delete <id>` **plus** stopping Strata (`~/strata-stop.sh`).
Because Claude's original `socrates/` tree was untracked, there is **no git
baseline to diff against** — the changes are verified only functionally (kcap
captures), not line-by-line against the Fortran.

**Cleanup done:** removed the stray `PARALLEL_NOTES.md` (it reappeared); removed
the one *behavioural* debug hack `SOC_FORCE_NOSCAT` from
`solve_band_k_eqv_scl.cpp` (`lw`/`sw` still pass without it). **Still to strip
before committing:** the inert `std::getenv("SOC_*")` debug-print blocks in
`radiance_calc.cpp`, `socrates_runes.cpp`, `socrates_setup.cpp`,
`solve_band_k_eqv_scl.cpp` (they do nothing unless those env vars are set, but
they are cruft and should go).

**State / not done:** `lw`/`sw` are still excluded from the linked
`lfric_physics` (`LFRIC_PHYSICS_EXCLUDE`), so this fix is not in `ctest` yet;
`lw_mts`/`sw_mts` unported; `lw` still fails the tiled-surface `gal10_sahara`
case (needs the surface-tile path). `methox.cpp` is untracked and now compiled
into the library by the `kernels/*.cpp` glob; it has no captures in the four
`LFRIC_KCAP_CASES`, so it adds no ctest entries.

**Next:** review the socrates diffs against the Fortran, strip the `SOC_*` hooks,
enable `lw`+`sw`+`socrates/*.cpp` in the build, add `lw`/`rad_gas` and
`methox`/`gal10_seaice` regressions, then wire `regression_atm_scm_rad_gas`.

### 2026-12-04 (evening, continued) — lw/sw enabled in the build; lw_mts/sw_mts ported; profile_interp; cleanup

Work done solo (DeepSeek), not via a Strata worker.

**Landed the SOCRATES solvers.** Removed `src/physics/socrates/*` and
`kernels/{lw,sw}` from `LFRIC_PHYSICS_EXCLUDE` (now empty) so the whole
socrates tree + `lw` + `sw` compile and link into `lfric_physics`. `kcap_lw_rad_gas`
and `kcap_sw_rad_gas` now pass in `ctest` (were failing as "0 calls run").
Also fixed a long-standing test-generation bug in `port/tests/CMakeLists.txt`:
the glob `${k}_*_in.bin` matched longer kernel names (`lw` matched
`lw_rad_tile.*_in.bin`), inventing bogus `kcap_lw_bomex` etc.; now
`${k}[_.][0-9]*_in.bin` matches only that kernel's real calls.

**profile_interp, comp_tran** (done by a supervised Strata worker, verified here):
the 7 unported call sites `.1/.10/.13/.14/.15/.16/.17` are now ported;
`profile_interp` on `scm-gal10_comp_tran_ref` is 34/34 (was 31 failing). Only
`kernels/profile_interp.cpp` changed (set_profile); `.9`'s body factored into a
shared `load_timed(group)`.

**Cleaned the socrates debug cruft** left by the earlier (phone-coordinated)
Strata session: removed the `SOC_FORCE_NOSCAT` behavioural hack and the inert
`std::getenv("SOC_*")` debug-print blocks from `radiance_calc.cpp`,
`socrates_runes.cpp`, `socrates_setup.cpp`, `solve_band_k_eqv_scl.cpp`. `lw`/`sw`
still pass rad_gas (5/5 each) after removal.

**New kernels `lw_mts` and `sw_mts` ported** (the model-timestep radiation-flux
corrections used when the radiation step > model step; needed by the
tiled-surface cases). Both reproduce the captured Fortran **bit for bit on all
five cases that capture them** — rad_gas, gal10_sahara, gal10_comp_tran_ref,
gal10_seaice, gal10_toga:
- `port/src/physics/socrates/bones.{hpp,cpp}`: `bones` (socrates_bones.f90), both
  the grey-emissivity path (`bones_grey_emis_1d`, lw_mts) and the solar-zenith /
  transmission / orographic path (`bones_solar_1d`, sw_mts), profile-last 1d-tile.
- `port/src/physics/kernels/lw_mts.{hpp,cpp}`, `sw_mts.{hpp,cpp}`.
- lw_mts runner sets `jules_control_init_mod::n_surf_tile`; sw_mts runner sets
  `radiation_config_mod_all` (`n_radstep`, `l_trans_zen_correction`),
  `jules_control_init_mod`, and `l_orog=false` (flat SCM cases) — it deliberately
  does NOT call `socrates_init` (which still throws on its unported
  `droplet_effective_radius=liu` branch, Fortran line 475, used by sahara/
  comp_tran/etc.; harmless for these kernels but must be finished for the full
  radiation algorithms).

Both are now in the linked build (`kernels/*.cpp` glob); `kcap_lw_mts_rad_gas`
and `kcap_sw_mts_rad_gas` are generated and pass. Full `ctest` certification run
in progress (`port/build/ctest_cert3.log`).

**Still ahead:** `socrates_init`'s droplet=liu / non-flat-orography branches;
`sw`/`lw` on the *tiled-surface* cases still need the full radiation algorithm
wired into the step (integration); `socrates_init` unported branches block the
rad_gas end-to-end run (`radiation='socrates' not ported` in the physics hook).

**CERTIFIED GREEN.** `ctest --preset release`: **280/280 passed, 0 failed**
(`port/build/ctest_cert3.log`), including `kcap_lw_rad_gas`, `kcap_sw_rad_gas`,
`kcap_lw_mts_rad_gas`, `kcap_sw_mts_rad_gas`, `profile_interp`, and every
dynamics/atmosphere regression — with SOCRATES + lw/sw/lw_mts/sw_mts now linked
into the build.

**Fixed two more `socrates_init` branches** (were throwing "not ported"):
`droplet_effective_radius = liu` -> `i_drop_re = ip_droplet_re_liu` (added
`ip_re_liu = 3` to `modules/rad_pcf.hpp`), and non-flat topography ->
`l_orog = .true.`. Verified: `rad_gas` `lw/sw/lw_mts/sw_mts` still 5/5 each;
targeted ctest green. After this, `socrates_init` now **completes** on
`scm-gal10_sahara`; the next blocker for the full tiled SW solver is
`augment_channel` (lines 370-387 "not ported"), i.e. the MCICA/augment radiance
path. A full re-certification run is in `port/build/ctest_final4.log`.

### Radiation integration — exact scope for `rad_gas` end-to-end (not yet done)

The port's step rejects radiation here: `src/apps/gungho_model/gungho_model.cpp`
(Settings::Physics) lists `radiation` among schemes that "must be none" and sets
`ph.unported = "radiation='socrates'"`; `physics.cpp` `require(...)` then throws.
No radiation algorithm is wired into the step yet (`atm_physics.cpp` only calls
`lw_rad_tile.2` for surface albedos).

To run `scm-rad_gas` bit for bit, port these algorithm files
(`reference/src/lfric_apps/applications/lfric_atm/working/algorithm/`, and their
`_psy.f90`/`.x90` invoke layers for the exact kernel calls/loop bounds):
- `init_radiation_fields_alg_mod.f90` (97 lines): field setup.
- `rad_tile_alg_mod.f90` (182) and `rad_cloud_alg_mod.f90` (117): tile SW albedos
  (direct/diffuse), rad-cloud coupling — call the ported `sw_rad_tile`,
  `lw_rad_tile`, `set_rad_cloud` kernels.
- `radiation_alg_mod.f90` (449): the orchestrator — `illuminate`, then per
  band/site `set_thermodynamic`/`set_atm`, `lw`/`sw` (+ `lw_mts`/`sw_mts` when
  n_radstep>1), then apply heating/surface-flux increments and the level-0
  exner scaling. These kernels are all ported and pass their captures.

`rad_gas` is radiation-only (surface/BL/cloud off), so it is the simplest target
(no jules/BL/convection needed). Wire it in `atm_physics.cpp`/`physics.cpp`,
relax the `gungho_model.cpp` gate to allow `radiation='socrates'`, and compare
`fortran_run.log` + checksums on `reference/atm/scm-rad_gas`.

Blockers still open for the wider radiation cases (not needed for rad_gas):
`socrates_init` residual branches and `augment_channel` lines 370-387 (MCICA /
augment radiance) for the tiled/mcica SW solver.

### conv_ll (llcs) — f2c translation attempted; blocked on f2c array-expression support

Started `conv_ll` (Lambert–Lewis convection, `scm-llcs`). The kernel wrapper
`conv_ll_code` (200 lines) and the scheme `llcs.f90` (1385 lines: llcs_control,
convection_scheme, initialise, diagnose, dry_convection, moist_convection,
conserve_moisture, rain, conserve_enthalpy, find_bounds) were translated with
`f2c.py` against freshly-regenerated **llcs** gcov (ran
`reference/install/lfric_atm.coverage` on `scm-llcs`; note `working-coverage`
gcda now reflect llcs, not BOMEX — regenerate BOMEX before re-running the conv_gr
translation if needed).

**Three general f2c tool fixes made** (dev tool only, not in the build):
- `find_routine` now skips candidate files that fail to parse (common names like
  `initialise` collided with an IAU routine whose `class(...)` args crash the
  parser) — `f2c.py`.
- functions that declare their result type in the body (`real(r_um) :: f`) get
  `rtype` from that decl (was None) — `f2c_parse.py`.
- `qsat*` 3-argument scalar calls emit `(..., 1)` (llcs calls qsat with 3 args;
  f2c assumed 4) — `f2c.py`.

**Module state added** (harmless to other kernels): `cv_run_mod.hpp` gains the
`llcs_*` vars + `init_llcs` (from `um_physics_init_mod.f90` 1249-1259:
`llcs_cloud_precip` = all_rain, or crit_condens+detrain 0.6 if cloud=pc2;
`llcs_rhcrit` 0.8; `llcs_timescale` 3600; plus the `llcs_first_outer` block);
`water_constants_mod.hpp` gains `hcapv = 1850.0`.

**BLOCKER:** f2c does not expand whole-array / elemental expressions. In the
generated `llcs.cpp`, statements like `temp = real_temp(theta_arr, p_arr)` and
`q_inc = abs(q_adj_rlx - q_start)` get a loop but the V1 operands are left
un-indexed, so the code does not compile (lines 283, 287, 355, 440, 450, 459,
556, …). `time_relax` (whole-array assign) was hand-written; but the rest needs
either (a) f2c array-expression expansion (index each operand with the loop
variable; `real_temp`/`potential_temp` are scalar functions called elementally),
or (b) manual loop fixes at each site. The generated files were removed from
`port/src/physics/um/` so the suite stays green; a draft is reproducible with the
steps above. `conv_ll_kernel_mod.cpp` (kernel wrapper) translates fine.

**Next kernels (not array-heavy?) to try instead**, per plan order: process_urban
(123), casim_activate (147), casim_ice_act (138), lsp_precprec_checks (160),
spectral_gwd (350).

### conv_ll / llcs — now COMPILES and RUNS in the build (not yet bit-for-bit)

Further to the note above: I finished wiring `conv_ll`. It now **compiles and runs
in the linked build** (full 1385-line scheme + kernel + runner), from a draft that
previously did not compile. What is now in the tree:
- `port/src/physics/um/llcs.{cpp,hpp}` — f2c draft + hand-written `time_relax`;
  10 whole-array/elemental-expression sites hand-fixed (indexed the V1 operands
  with the loop variable): `real_temp(theta(_i), p_full(_i))` and
  `abs(q_adj_rlx(_i) - q_start(_i))`.
- `port/src/physics/um/conv_ll_kernel_mod.{cpp,hpp}` — the kernel wrapper.
- `port/src/physics/kernels/conv_ll.cpp` — kcap runner; inits
  `planet_constants` (+radius), `cv_run_mod::init_llcs`, `timestep_mod::init`.
- `cv_run_mod.hpp`: `llcs_*` vars + `init_llcs` (from um_physics_init 1249-1259;
  for the llcs case cloud='none' -> all_rain, rhcrit 0.8, timescale 3600).
  `water_constants_mod.hpp`: `hcapv=1850`. `nlsizes_namelist_mod.hpp`:
  `row_length=rows=1` (per-column kernel).
- The three general f2c fixes described above.

**Status:** `kcap_check.sh conv_ll` on `scm-llcs` runs all 4 captured calls but
**fails bit-for-bit** — first diff: `dt_conv` port ≈ -301 where Fortran = 0 (the
port convects at call 1 where the Fortran does not). Inputs are read correctly
(record), and module state is set as the config specifies, so the remaining cause
is a translation error in the array-expression / scheme logic (likely in
`diagnose`/`moist_convection` — a hand-indexed elemental/`where` expression with
the wrong extent, or an unhandled array-syntax construct). Reproduce with:
```
cd port; P=$PWD
KCAP_CASE=../reference/atm/scm-llcs tools/kcap_check.sh conv_ll \
  "$P/src/physics/um/llcs.cpp" "$P/src/physics/um/conv_ll_kernel_mod.cpp" "$P/src/physics/um/qsat_mod.cpp"
```
The build stays green (conv_ll has no kcap test — llcs isn't in LFRIC_KCAP_CASES),
so this is safe to keep and debug in place. Next: instrument the port's diagnose
temperature/qsat vs the Fortran, or finish f2c array-expression support properly.

conv_ll follow-up: `diagnose` translates correctly (scalar `temp`, scalar qsat).
The remaining divergence is most likely f2c's `sum()` handling: llcs uses
`sum(q_start_mass(bottom:top))`, `sum(qcl_inc * delta_p / g)`,
`sum(latent(bottom:top))`, `sum(mass(bottom:top))` etc. for the conservation and
rain steps (conserve_moisture ~895, rain ~1041/1063/1099/1120/1124,
conserve_enthalpy ~1213) — f2c does not expand these array reductions/array-arg
expressions faithfully either. So conv_ll needs f2c array-expression AND
array-reduction support (or hand loops at those sites) before it will match.

conv_ll correction: the `sum(...)` sites are emitted as
`throw "... intrinsic sum"` by f2c (not silently wrong), and those branches are
**not reached at captured call 1** (the kernel returns, no exception), so the
call-1 divergence is NOT the sums. `diagnose` is byte-faithful. The remaining
bit-for-bit error is a subtler translation issue in the executed path
(`initialise` / `dry_convection` / `moist_convection` / `convection_scheme`) that
needs line-by-line instrumentation against the Fortran. The translated scheme,
kernel wrapper, runner and module state are in the tree and the build is green,
so this is ready to debug in place.

### More kernels ported bit-for-bit — process_urban, casim_ice_act, casim_activate

Hand-ported (verified on the `ral4_moruses` and `ral4_urban2t` captures):
- `process_urban` (kernels/process_urban.*): the kernel plus
  `calc_urban_aero_fields`, `urbanemis` and `matinv` (Numerical-Recipes gaussj,
  replicated 1-based), and the `urban_param_mod` constants. Discovery: the kcap
  capture is one call covering all `n_profile` columns (map `(1,2,3,4)`), so the
  kernel loops `n_profile = undf/ndf` (cells), not just `map(1)`.
- `casim_ice_act` (kernels/casim_ice_act.*): Cooper ice number; TWO call sites —
  `.1` (`mci_init`/`ni_mphys`) and `.2` (`conv_frozen_*`) — dispatched on
  `ctx.key`. 10/10 both cases.
- `casim_activate` (kernels/casim_activate.*): droplet number with taper curves;
  runner reads `droplet_tpr`/`ndrop_surf`/`z_surf` from the `microphysics`
  namelist (`l_rp2` off here so `ndrop_surf_local = ndrop_surf`). 5/5 both cases.
- `casim_ice_act`/`casim_activate` loop cells with
  `n_profile = undf_wtheta/(nlayers+1)` (works with ndf_wtheta=2 here).

Remaining captured kernels, not ported: `lsp_precfrac_checks` (needs
`atm_fields_bounds::pdims` + the `lsp_precfrac_checks` checker), `bm` (368),
`spectral_gwd` (350), `casim` (1035), `lw_inc`/`sw_inc` (need `l_inc_radstep`),
`conv_comorph` (3520). `conv_ll` still compiles+runs but not bit-for-bit.

### lsp_precfrac_checks ported bit-for-bit (both branches)

kernels/lsp_precfrac_checks.*: the precipitation-fraction safety checks
(lsp_precfrac_checks.f90) as a 1-column routine (row_length=rows=1) — both the
improved branch (qp_max from q,qcl,qcf,(qcf2),(qrain),(qgraup), vertical
p_rho-weighted recurrence, then precfrac = clamp(sqrt(qrain(+qgraup)/qp_max)))
and the legacy branch (precfrac = max(precfrac, qrain(+qgraup)/max_in_cloud_qcf),
clamped). Verified: scm-coma9_bomex (l_improve=false) 5/5; scm-comorph_dev_bomex
(l_improve=true) 10/10 (both call sites). Flags derived from the config as
um_physics_init does: l_mcr_qrain=true, l_mcr_qcf2=false (UM, not CASIM),
l_mcr_qgraup = graupel_scheme/=none, l_subgrid_graupel_frac = l_mcr_precfrac;
max_in_cloud_qcf=2.0e-3; p_rho from exner_w3 via p_zero,kappa.

### spectral_gwd — f2c-blocked
Ran the coverage binary on scm-gal10_toga (30 s) and f2c-translated
spectral_gwd_code; it generated 7 files but emitted many `expr comp` throws in
gw_ussp_mod.cpp (derived-type/complex expression components f2c can't handle) and
did NOT generate gw_ussp_core (775 lines). So spectral_gwd needs major f2c
extension (structure components / complex) — not a quick port. Same likely for
bm (bm_ctl) and casim.

### f2c.py: whole-array/elemental expansion + sum/maxval/minval (tool improvement)

Added to `port/src/physics/f2c/f2c.py`:
- `sum`/`maxval`/`minval` of an array (or array expression / section): emit an
  accumulating loop over the operand's range (via `sections`/`range_dims`/
  `subst_section`), like the existing `any`/`all`.
- `subst_section` now expands intrinsic and user elemental functions over array
  arguments elementwise (`abs`, `sqrt`, `exp`, `log`, `sin`, `cos`, `max`/`min`,
  and user functions such as `real_temp`), instead of falling back to `ex` with
  unindexed operands.
Effect: re-translating `conv_ll` now **compiles straight from f2c** (previously
~10 manual per-site array-expression fixes were needed). Verified `f2c` imports
and the tree builds; `um/llcs.cpp` regenerated with it. (conv_ll still is not
bit-for-bit — the `-301` garbage is a scheme-logic issue, not array syntax.)

### conv_ll (llcs) — bit for bit! (the two fixes)

`conv_ll` on `scm-llcs` now reproduces all 4 captured calls bit for bit. Two fixes:
1. **`model_levels` was never initialised.** `llcs_control` sets its `nlevels`
   from `nlsizes_namelist_mod::model_levels`; the runner didn't set it, so
   `nlevels=0`, `convection_scheme` never ran `initialise` (which copies
   `theta_start`->`theta_final`), so the `theta_inc` output stayed at its zeroed
   value and `conv_ll_code`'s `theta_inc - theta_conv` gave `-theta_conv` ≈ -300 ->
   the `dt_conv ≈ -301` garbage. Fix: `nlsizes_namelist_mod::init_model_levels(nml)`
   in the runner.
2. **Per-column kernels process all `n_profile` cells in one captured call**
   (map `(1,2,87,88,...)`, `undf = n_profile*(nlayers+1)`). `conv_ll_code` only
   did `map(1)`. Fix: loop `n_profile = undf_wth/(nlayers+1)` cells, per-cell
   maps — same pattern as process_urban/casim_*.

The llcs scheme itself is the f2c translation (`time_relax` hand-added) using the
new f2c array-expression/sum support. **These two runner fixes likely apply to any
remaining per-column f2c-translated scheme.** In the linked build; suite green.

### bm / derived-type component support — f2c works; blocked on rank-4 arrays

Implemented f2c derived-type groundwork and **validated it on `bm`**: `Gen.__init__`
already brings `use`d module variables into the symbol table with their type, so
`desig`/`comp` emit `pdims.i_start`, `tdims.j_end`, etc. Added
`modules/atm_fields_bounds_mod.hpp` (the `array_dims` struct + `pdims`/`tdims` +
`set_bounds(row_length,rows,model_levels)`). f2c then translated `bm_code`, `bm_ctl`,
`bm_cld`, `bm_entrain_parcel`, `bm_ez_diagnosis`, `bm_ql_mean`, `umerf` with **no
`expr comp` failures** and `pdims`/`tdims` access correct.

**Blocker:** `bm_cld` uses **rank-4 array dummies** (`sl_modes`, `qw_modes`,
`rh_modes`, `sd_modes`). `farray.hpp` and f2c support rank <= 3 only (no `V4`/`A4`/
`Fal4`; f2c `view_decl` raises for rank 4). Next: add rank-4 wrappers to
`farray.hpp` + f2c signature/view_decl, then `cloud_config_mod` needs `bm_ez_opt` /
`bm_ez_opt_entpar`, then a bm runner (um_sizes_init: row_length=ncells, rows=1;
atm_fields_bounds set_bounds; model_levels). The bm draft was removed from `um/` to
keep the build green. (Mistake fixed: `bm_ez_diagnosis`/`bm_ql_mean` are pre-existing
*tracked* files used by `pc2_bm_initiate`/`bm_tau`; they were briefly deleted when I
cleaned the draft and were restored with `git checkout`.)

### f2c rank-4 arrays (for bm); bm blocked on shared-routine variant conflict

Added rank-4 support: `farray.hpp` `V4`/`A4` (copy of V3/A3 with a 4th dim) and
`f2c.py` `view_decl`/`local_decl` rank-4. With this + the derived-type comp support,
the `bm` chain translates fully: `bm_cld`, `bm_entrain_parcel`, `umerf` compile;
`pdims`/`tdims` access and rank-4 arrays (`sl_modes` etc.) are handled.

**Blocker (integration, not f2c):** `bm_ctl` calls `bm_ez_diagnosis`/`bm_ql_mean`
with the **full Fortran signatures**, but the *tracked* ports of those two routines
(used by `pc2_bm_initiate` and `bm_tau`, both in the suite) have **reduced
signatures**. Same name, incompatible arg lists. So bm needs either (a) the full
versions used everywhere and `pc2_bm_initiate`/`bm_tau` re-verified, or (b) a
different approach. Also `cloud_inputs_mod` needs `ice_fraction_method`/
`cloud_top_temp` and `cloud_config_mod` needs `bm_ez_opt`/`bm_ez_opt_entpar`. The bm
draft was removed again to keep the build green. Next: resolve the shared
`bm_ez_diagnosis`/`bm_ql_mean` variant (full vs reduced) and re-check
`kcap_bm_tau_bomex`/`pc2_bm_initiate`.

## 2026-12-06 — Checking the 12-04/05 work (OpenCode, DeepSeek and an orphaned Strata session)

The commits `fb32870..b4028ef` came from other models. I checked them before building on them.

- **Suite:** a clean build passes `ctest --preset release` 289/289.
- **Harness:** `port/tests/kcap_main.cpp` is unchanged since `966b202`. It still memcmps every Fortran
  out argument, and a missing argument or 0 calls run counts as a failure.
- **Captures:** all `reference/atm/*/kcap` files are dated 12-03. None were regenerated to fit the port.
- **`bdy_expl2.cpp`:** dropping `zh(i) = zhnl(i)` is right. `bdy_expl2.F90` guards it with
  `if (.not. l_fix_zh)`, and `um_physics_init_mod.f90` sets `l_fix_zh = .true.` unconditionally.
- **Wider matrix:** I ran every kernel that has a runner against every case that captured it: 555
  pairs, of which ctest covers only some. 450 pass bit for bit.
  - I re-ran the 105 failures with a build of the 12-03 commit `8d781d1`. They all fail there too,
    so there are no regressions.
  - 100 of the 105 throw. Most are "not ported"; the rest are namelist entries the runner config
    lacks (`ice_width`, `mp_dz_scal`) or arguments missing from a capture.
  - 5 give wrong values without throwing: `bl_exp` on gal10_dice2, gal10_gabls4, gal10_snow and
    llcs, and `mphys_turb_gen` on gal10_snow. These were already known (ATM_PLAN, 12-04).
  - `lw` passes rad_gas, gal10_sahara and gal10_seaice; `sw` passes rad_gas and gal10_seaice. The
    12-05 status had listed both as simply bit for bit, so I corrected it.

Tidied up after the check:

- **Debug hooks:** the handoff and ATM_PLAN said the `SOC_*` debug hooks were stripped. They were not.
  `SOC_T0_STEPS` (an offset added to the model time) and `SOC_DUMP` (writes the port's record) were
  still in `lw.cpp`, `sw.cpp` and the kernel template in `f2c_soc.py`. I removed them.
  - The time is now `dt * ((n - 1) * n_radstep)`. That is the same value, because the hook added
    0.0 when unset.
- **Home paths:** `f2c.py`, `f2c_parse.py`, `f2c_soc.py` and `reference/scripts/env.sh` had the
  home directory written in. They now find the repo from their own location (`ROOT` in
  `f2c_parse.py`).
- **`f2c_soc.py` coverage script:** its default coverage script was a per-case one in /tmp, which
  has since been cleared. Falling back to `reference/kcap/annotate.sh`, which ignores `COVCASE`,
  would quietly use BOMEX coverage. So `f2c_soc.py` now stops unless `SOC_ANNOTATE` is set.

## 2026-12-06 (day) — Four Sonnet agents at once: radiation, surface, BL, convection, microphysics, CASIM

Agents ran in parallel in the one checkout, each owning its own files and testing with
`port/tools/kcap_check.sh`, so none of them used the CMake build. I verified their work with a
fresh release build and `port/tools/kcap_matrix.sh` (new: every kernel on every captured case),
then ran the full ctest suite.

- **The run of every kernel on every case went from 450/555 to 534/558.** There are no regressions.
  - The total grew because `casim` now has a runner on the three ral4 cases.
  - The 4 silent mismatches from this morning are fixed.
  - 3 combinations now give wrong values instead of throwing. These are work in progress: see below.
- **Radiation is complete on every captured case.** That covers `lw`, `sw`, `sw_rad_tile`,
  `lw_rad_tile`, `lw_mts`, `sw_mts` and `illuminate`.
  - SOCRATES branches added: `set_control`, `augment_channel`/MCICA and increment radiation.
  - JULES albedo added: land, snow, sea ice and the urban canyon (`albpft`, `albsnow_ts`,
    `canyonalb`, `jules_land_albedo`).
- **Boundary layer:**
  - The `bl_exp` silent mismatches had two causes:
    - On dice2, gabls4 and snow, `bdy_expl2` never called `fm_drag` (formdrag = `dist_drag`).
    - On llcs, `cv_scheme = lambert_lewis` turns off `non_local_bl` and `ng_stress`
      (`um_physics_init_mod.f90:1248`).
  - Also added:
    - When the namelist omits `ice_width`, it now gets the Fortran's `rmdi`.
    - The bimodal / `noice_in_turb` options.
    - The `bl_exp_du` W3 call site.
    - Most of Smagorinsky for the BL (2d_smag), including `turb_diff_mod` and `smag_l_calc`.
  - comorph_dev still throws in `bl_exp` (`l_converge_ga`), `bl_imp2` (`pc2_homog_g_method rev`)
    and `bl_imp_du` (Smagorinsky).
- **Convection, cloud and microphysics:**
  - `mphys_turb_gen` on snow had been written for one column. It now loops over `row_length`.
  - `conv_gr`:
    - mid-level false-convection reset;
    - shallow convection downdraughts (`dd_all_call_6a`);
    - the bimodal cloud scheme.
  - PC2 options; `bm_cld` (bimodal cloud).
  - Microphysics:
    - riming;
    - the prognostic precipitation fraction (`l_mcr_precfrac`: five new `lsp_*_precfrac` routines);
    - graupel `modified`;
    - full ports of `lsp_melting`, `lsp_capture` and `lsp_evap_snow`.
  - `mphys` passes all 12 cases that capture it. The new ice and graupel branches are barely
    exercised by the captured calls.
- **JULES:**
  - Sea ice now passes in `jules_exp`/`jules_imp`.
  - Land in `jules_exp`:
    - Ported (`jules_land_sf_explicit`, physiol, sf_stom, raero, sf_resist, soil, snow thermal).
    - gabls4 passes.
    - dice2 and snow give wrong values on calls 1–3 (columns 3 and 4 differ; the suspect is the
      per-column `ra` from `raero`).
    - The urban cases throw `l_urban2t`.
  - `jules_imp` land and `jules_extra` (snow, hydrology) are not started.
- **CASIM:**
  - New `casim` kernel and `port/src/physics/casim` (~50 files). It passes ral4_urban2t and
    ral4_moruses.
  - ral4_constrain gives wrong values from call 2: number concentrations come out zero where the
    Fortran's are not, so some process probably doesn't trigger.
  - The CASIM branch of `bl_imp2` is in. Those calls now stop at `bm_ctl` (bimodal cloud, not
    ported).
- **CoMorph: not ported yet.**
  - An extended f2c copy in `port/src/physics/comorph/f2c` handles real32 (`real_cvprec` is
    real32: `comorph_constants_mod.f90:66`), structs, arrays of structs, pointers and allocate.
  - It generated ~16k lines into `comorph/gen` that have never been compiled. They are kept out of
    the build with `LFRIC_PHYSICS_EXCLUDE` in `port/CMakeLists.txt`.
  - Next: compile the generated code, hand-write the kernel wrapper, `calc_conv_incs`,
    `brent_dekker_solve` and the init.
- **Shared tools:**
  - `um/farray.hpp`: `V1` gained an element count `n`, plus extent/`lb`/`ub`/`size`/`allocated`
    helpers (additive).
  - Per-case coverage: `reference/kcap/case_coverage.sh <case>` runs the coverage build of
    lfric_atm on one case into `reference/coverage/<case>` (git-ignored). I rewrote it from the
    agent's commands and haven't run it yet.
  - `reference/kcap/annotate_case.sh` (with `COVCASE=<case>`) annotates from that tree. The four
    CoMorph cases' trees are there now.
  - All f2c copies cache their index in `port/build/` and take probes from `$F2C_PROBES`, instead
    of hard-coded /tmp paths.
- **Fortran oddities reported by the agents (unverified):**
  - CASIM: `thresh_tidy(i_m3g)` uses `qs_tidy`/`ns_tidy` (mphys_switches.f90). In micro_main.f90
    (~856), `da8` is not zeroed on the non-process branch.
  - JULES: `z0_soil` is read uninitialised (nvg_sparm_jls_mod.f90:132). `q10_soil`/`kaps` = rmdi
    make `resp_s_soilt` NaN (microbe_jls.f90:147).
  - BL: excf_nl_9c.f90 ~1240 loops from `pdims%j_start` where `i_start` is meant (harmless here).
  - UM: `um_physics_init_mod.f90:1058-1059` assigns `rmdi` to the integers
    `cldbase_opt_dp`/`cldbase_opt_sh`.
  - lsp_tidy.f90: zeroes `rainfrac` before using it.

## 2026-12-06 (evening) — Every captured kernel bit for bit (574/574); CoMorph; global survey

Since the day checkpoint, the agents finished the kernel-level port of the single-column cases. With a fresh
release build, `tools/kcap_matrix.sh` gives **574/574 kernel x case pairs bit for bit**, and every kernel captured
in any SCM case has a port. The ctest suite passed 291/291 before the last JULES change. After it, the kcap
and atm regressions were re-run; only `regression_atm_scm_rad_gas` fails, a test added by the integration agent
that is still in progress (not part of this commit).

- **CoMorph** (`conv_comorph`) passes all four CoMorph cases. It was generated by an extended f2c in
  `port/src/physics/comorph/f2c` with real32 arithmetic and structs; hand fixes are re-applied by
  `comorph/hand/reapply.py` after any regeneration. Its sources are back in the build
  (`LFRIC_PHYSICS_EXCLUDE` empty).
- **CASIM** passes all three ral4 cases. The ral4_constrain bug was my `V1::n` change: it defaults to 0 for
  views built from raw pointers, so `sum_procs` summed no process. Process lists now set `n`. The agent audited
  casim/, and no other raw-pointer view has `.n` read. Hazard: any new code reading `.n` must make sure the
  view's creator set it.
- **Bimodal cloud:** new `um/bm_ctl` and the `bm` kernel; the bimodal branch of `bl_imp2`.
- **JULES:**
  - `jules_exp`, `jules_imp` and `jules_extra` pass on all cases, including land, snow, soil hydrology and the
    urban 2-tile/MORUSES cases.
  - Fixes: per-column `ra`; `init_albedo` was not called, so `rho_snow_fresh` was left at its default.
- **`lw_inc`, `sw_inc`, `spectral_gwd`** (USSP runs in real32, hand-written in float). The inc kernels assume
  constant gases; I added a throw if any radiative gas is time-varying (`gas_calc_all_soc::any_time_varying`).
- **comorph_dev boundary layer:** `l_converge_ga`, `pc2_homog_g_method rev`, Smagorinsky in `bl_imp_du`.
- **Global survey** (ATM_PLAN, "Global lfric_atm survey"):
  - Two C12 global cases run on the Fortran side with repeatable checksums: `reference/atm/glob-aqua`
    (aquaplanet) and `glob-gal10` (nwp_gal10, analytic start, idealised half land/half sea surface).
  - They execute about 6,100 lines that no SCM case runs, almost all dynamical core (transport ~3,400, solver
    ~1,000, geometry). Only ~215 are physics, and there are no new physics kernels.
  - The real global configurations need Met Office start dumps and ancillaries that are not available here.
  - The 6-rank aquaplanet differs from 1 rank in the low bits on the Fortran side itself, so each decomposition
    needs its own reference.
- **Tooling:** `reference/kcap/case_coverage.sh` worked for ral4_constrain and now links the Fortran sources
  into the tree.
- **Fortran oddities reported by the agents (unverified):**
  - CoMorph: the `params_*` constructors leave fields uninitialised unless the initialiser is translated.
  - urbanz0 returns early without setting `zth`.
  - `sub_surf_roff_soilt`/`top_crit_soilt` are uninitialised at non-soil points.
  - bm_ctl passes `qcf_total` as `qcf`.

Next: the integration agent is wiring the cases into the step (cbl_dry and llcs done, rad_gas in progress);
then the global cases through the port.

## 2026-12-07 (small hours) — Six more single-column cases end to end

The integration agent wired cases through the port's step (`port/src/apps/gungho_model/atm_*`). Each case
below is IDENTICAL to the Fortran for the whole run and has a `regression_atm_scm_<case>` test:
gal10_cbl_dry, llcs, rad_gas, gal10_seaice, gal10_comp_tran_ref and gal10_sahara.

**What it took**
- **Radiation in the step.** The kernels now get the model date through
  `socrates_setup::model_seconds_override()`; the kcap runners keep their fixed call numbers.
- **Methane oxidation.**
- **Time-interpolated surface fluxes.**
- **The column forcings.** `theta_relax`, `geostrophic_forcing` and `horiz_mean` are reused from the gungho
  column tests. `vertadvect_forcing` is new.
- **Two namelist bugs fixed.** `6*3`-style repeats were not expanded, and `spectral_gwd` was wrongly treated as
  unported.
- **The SOCRATES `spec` link.** `run_regression.cmake` now links it into the run directory.

**What the end-to-end runs found that the captures missed**
- **sahara, `bl_exp` from step 20.** `bdy_expl2.f90:1752` passes `nl_bl_levels` (the first level at or above
  6 km, here 42) to `kmkhz_9c`, but the port passed `bl_levels` (50). None of the captured calls reached that
  limit. The same bug was behind toga's step-119 difference.
- **toga, `conv_gr`.** The run reached unported branches: the shallow-convection false-convection reset
  (Fortran 1878-1890) at step 27, and mid-level convection's multiple cloud banks (2846-2975) at step 526.
  Both are now ported.
- **toga, `spectral_gwd` at step 1181.** The USSP code is real32. The object code of the Fortran reference
  (`objdump -dlr gw_ussp_core_mod.o`) shows gfortran folds `x**twomtt` (twomtt = -1.0, a PARAMETER) to
  `1.0/x` at both sites. Every other real exponent, including `**ttm1` = 2.0, calls `powf`. The port now
  follows this rule. A first attempt that also folded 2.0 to `x*x` fixed step 1181 but broke step 5.
- **Lesson:** reading the Fortran object code settles questions like this faster than trying combinations
  against captures.

**Still in progress**
- **gal10_toga** runs all 1368 steps; a re-run with the final `spectral_gwd` is pending.
- **dice2 and later cases** are being wired. dice2 runs but differs from step 1.
- **Orographic drag** is accepted only for flat columns; it must throw when any `sd_orog > 0` (being added).

**Checks:** the full suite passed 293/293 before these last changes. After them, the kcap and atm tests pass
(106/106) and the kcap matrix is 574/574.

## 2026-12-07 (morning) — All 21 runnable single-column cases end to end

Sonnet agents did the pieces; each result was re-checked here on a fresh release build.

**New end-to-end IDENTICAL cases, each with a regression test:** gal10_dice2, gal10_snow, comorph_dev_toga,
ral4_constrain, ral4_urban2t, ral4_moruses (on top of the morning's six). Every SCM case that runs here now
matches; only ukca_land is missing (Met Office data).

**Orographic gravity-wave drag ported** (`kernels/orographic_drag`, `um/gw_setup`, `gw_block`, `gw_wave`).
- It had no captures. The stock capture build missed it twice: the PSy call is `orographic_drag_kernel_code`,
  which the name match in `reference/kcap/patch_psy.py` did not map, and its `cell_index(l_bound:u_bound)`
  argument is an array section, which was not recorded. Both are fixed in `patch_psy.py`; dice2 and snow were
  recaptured for this kernel only (5 calls each, all pass).
- Unported options throw: moist (`i_moist=2`), scale-aware, nonhydrostatic, dynamic beta; in the step,
  `gw_segment > 1` and spectral + orographic drag together.

**comorph_dev_toga, `bl_exp` step 125.** `kmkhz_9c.cpp` only had the `sc_diag_opt = orig` handling of the
decoupled-Sc depth. This was the first case with a decoupled Sc layer under `all_rh_max`, so it took the
missing branches (the 2.5 tidy-up depth and the DSC inversion refit). Found by printing the entrainment inputs
from an instrumented Fortran copy; `dscdepth` was the first value to differ. Step 125 looked like an ulp
difference, but step 249 was 0.6% off: it was a missing branch, not operation order.

**ral4_constrain, `conv_gr` step 22.** `pevp_bcb`'s rate-adjustment branch (evaporation capped at the
saturation heating rate) was ported.

**Integration:** bimodal cloud, CASIM (activation, ice activation, convective increments), `lw_inc`/`sw_inc`,
`process_urban` at start-up and orographic drag are wired into the step. The urban2t heap corruption seen
earlier no longer reproduces (clean under `MALLOC_CHECK_=3`); the cause was not identified.

**Global cases started (glob-aqua C12 aquaplanet, glob-gal10).**
- Physics kernels captured on glob-aqua, glob-gal10 and glob-aqua-mpi6 (6 ranks); all pass. Fixes: `specified_values`
  level heights, user orbital elements in `set_orbit`/`solpos`, slope topography in `illuminate`, buddy_sea and
  coastal tiles in JULES, mphys namelist defaults and the seeder-feeder-off path in `lsp_ice`, `pc2_initiation`
  segment limit, MPI `delta_lambda` and halo segments.
- Capture tooling: kcap file names carry the rank when run under MPI (`<key>_<n>_r<rank>`); `capture_atm.sh` takes
  `KCAP_NP`, `KCAP_BIN`, `KCAP_MERGE=1`. The rebuilt capture build reproduced every existing bomex capture
  byte for byte before it replaced `install/lfric_atm.capture`. `kcap_matrix.sh` now includes the glob-* cases.
- Physics in the step runs on the cubed sphere (latitude/longitude bit-identical to the Fortran), with two
  outer iterations; aqua runs all 24 steps without a throw.
- Dynamics: `specified_values` extrusion, `virtual_dry` theta transport, `adjust_theta`, the horizontal transport
  predictor, horizontal SL outer transport (W3/Wtheta), adaptive substepping. Run with `--reference-order`
  (cell-order sums, as the gm_* tests): step 1 of the dynamics-only aqua run is IDENTICAL to the Fortran. Step 2
  differs in one theta dof by one ulp in the outer-1 transport increment (being bisected).
- Tracer collections (conv_prog_* fields carried by transport) are being ported in `tracer_transport.cpp`.

**Checks:** fresh release build; kernel matrix 686/686 (SCM + global + 6-rank); full suite 306/306 earlier
today, and on the committed tree `regression_atm_scm|gm_` 150/150.

## 2026-12-07 (later) — Global aquaplanet IDENTICAL; dynamics-only aqua and gal10 with tests

- **glob-aqua-dyn, glob-gal10-dyn** (C12, 24 steps, `use_physics=.false.`): IDENTICAL with `--reference-order`
  (962/962 log lines, all checksums); `regression_atm_glob_aqua_dyn`, `regression_atm_glob_gal10_dyn`.
  - Step 1 first differed only because the default coloured loops sum the two cells of a face in colour order;
    with `--reference-order` (as the gm_* tests) it matches.
  - Step 2 differed at one theta dof by one ulp: the horizontal cubic SL kernel passed 1-based face numbers
    to `crosses_rotated_panel_edge` (the port's faces are 0-based), so near one panel edge it used the plain
    cubic instead of the swapped-field one. Found by dumping every stage of the SL kernel against an
    instrumented Fortran build; operation order and weights were already right.
- **glob-aqua full physics:** IDENTICAL checksums for 24 steps. Fixes: `horizontal_physics_predictor` (was
  ignored), the end-of-step `cld_alg` in the full semi-implicit stepper (only the physics-only path had it),
  `pc2_initiation` given the solver's exner, `lsp_ice` seeder-feeder-off path, `jules_extra` only on the last
  outer iteration, spherical physics geometry, tracer collections (`tracer_transport.cpp`; unported tracer
  options throw).
  - `regression_atm_glob_aqua` is registered but FAILS: the case has `use_xios_io=.true.` and the port's XIOS
    set-up (`port/src/io/xios_output.cpp`) defines only three axes, so XIOS aborts ("axis undef, attribute
    n_glo must be specified"). The checksums match with `use_xios_io=.false.`. Next: define the axes/domains
    lfric_atm's Fortran defines before closing the context.
  - `run_regression.cmake` now links `reference/atm/metadata` next to the work dir (lfric_atm's iodef.xml
    refers to `../metadata`) and splits FLAG into separate arguments.
- `jules_imp`'s `latent_heat` is allocated only when the diagnostic is sampled; the port's `fmod(t, period)`
  rule differs from XIOS's at some steps (diagnostic-only; checksums unaffected).

**Next:** the XIOS axes (then the aqua test passes); full-physics glob-gal10.

## 2026-12-07 (cloud session) — XIOS axes; spectral + orographic drag together; a new machine

Continued in a Claude Code cloud container (Ubuntu 24.04, glibc 2.39, GCC/gfortran 13, Intel Xeon with
AVX-512, 4 cores) from the committed tree alone. The gitignored trees (`reference/src`, kernel captures,
the reference XML) were not there.

**Setting up from git alone** (`reference/scripts/setup_cloud.sh`)
- System gfortran, OpenMPI, serial and MPI NetCDF, MPI HDF5; Kokkos 5.3.0 and Catch2 3.8.1 cloned with git,
  as GitHub tarballs were blocked, and passed to CMake with `FETCHCONTENT_SOURCE_DIR_*`.
- `reference/src`: lfric_core and lfric_apps at the port's commits, SOCRATES 2026.07.1 (the `ga9` spectra),
  JULES at lfric_apps's ref, XIOS2 from `gitlab.in2p3.fr/ipsl/projets/xios-projects/xios` (branch `XIOS2`)
  built with parallel NetCDF as `xios-par` (needs Perl `URI`).
- Each `reference/atm/*` case: lfric_atm's example `iodef.xml` (`using_server` false). Each `reference/gm-*`
  case: gungho_model's example `iodef.xml` and `file_def_*.xml` with the metadata paths pointed at
  `./metadata`, a link to lfric_atm's metadata. This is a reconstruction of the uncommitted originals; with
  it the gm tests start and pass.
- OpenMPI needs `OMPI_MCA_rmaps_base_oversubscribe=1` for the 6- to 24-rank tests on 4 cores.
- **The UM physics source is inside lfric_apps** (`science/physics_schemes`), and every repository in
  `dependencies.yaml` was reachable (the private `MetOffice/um` is not needed). So the Fortran lfric_atm, its
  captures and instrumented builds look possible here too. Not tried: about an hour's build, and with
  gfortran 13 on another CPU its last bits may not match the committed logs.

**XIOS axes: `regression_atm_glob_aqua` passes**
- A port of `sync_multidata_field_dimensions` (`AtmPhysics::multidata_axis_dimensions`, `multidata_zoom_axes`),
  applied before `close_context_definition` and tolerant of ids missing from the XML.
- The COSP, stochastic-physics and nudging axes are left at the XML's size: those schemes are not ported.
  `sync_time_dimensions` sets nothing, as its axes come only from files the port does not read.
- Checked both ways: without the sizes XIOS aborts within 2.5 s; with them all 24 steps are IDENTICAL.

**Spectral and orographic drag together.** As in `slow_physics_alg`: with both schemes the W3 increments
are summed, `map_drag_incs_alg` (`set_wind`) is called once, and `du_drag_inc` is added once. The
single-scheme cases give exactly the same output as before.

**glob-gal10, full physics:** now runs all 24 steps. Steps 1 and 2 are IDENTICAL (255 log lines). From step
3 the solver residuals differ by about 1e-4 relative; the final checksums by 1e-6 to 1e-3.
- Ruled out: the drag summation (orographic drag is exactly zero on this flat surface), and the spectral
  GWD's precipitation source (`totalppn` first becomes non-zero at step 3, but at about 1e-13, far below
  `max(ppn*rppnmin, 1)`).
- The port does not log the "Radiation timestep" line (radiation runs on odd steps). It is not a numeric
  line, so the comparison ignores it.
- Next: find the first field that differs in step 3, with an instrumented Fortran if lfric_atm can be built
  here.

**Results on this machine.** Full suite on the XIOS build: 178 of 223 tests ran before the run was stopped;
157 passed.
- 9 `kcap_*` fail: no captures here.
- 12 regressions differ in the last bits. All match on the author's machine, so the cause is this machine.
  - **libm's `erf`.** An `LD_PRELOAD` shim that makes chosen libm functions correctly rounded (computed in
    quad precision) makes `gal10_snow`, `gal10_comp_tran_ref` and `ral4_constrain` IDENTICAL with `erf`
    alone. Every other function alone makes them worse. So the reference machine's libm has a correctly
    rounded `erf` (newer glibc) and glibc 2.39's does not. The results depend on the libm, as the Fortran's
    do.
  - **Still different with any set of correctly rounded functions:** `gm_moist_metoffice_*` (5; the
    checksums agree to about 1e-12, the first difference is a step-1 solver residual) and `gal10_toga`,
    `gal10_gabls4`, `coma9_toga` and `comorph_dev_toga`. Not identified; GCC 13 against the reference
    machine's compiler is the next suspect.

## 2026-12-07 (cloud, later) — glob-gal10 IDENTICAL with full physics

- **The Fortran lfric_atm builds in the cloud** (`reference/scripts/build_lfric_atm_cloud.sh`; prerequisites in
  `setup_cloud.sh`). With gfortran 13 on an Intel Xeon it reproduces the committed glob-gal10 and glob-aqua
  logs bit for bit, so instrumented Fortran runs work here.
- **glob-gal10, step 3: `sw_mts`'s kcap runner cleared a SOCRATES global.**
  - `run()` in `kernels/sw_mts.cpp` set `socrates_init_mod::l_orog = false`, a leftover from the
    single-column captures. In the model, `store.call("sw_mts")` runs that same `run()`, so from step 2
    (the first non-radiation step) `l_orog` stayed false.
  - `socrates_init` sets it true for `topography='slope'`. With it false the step-3 SW call did not set
    `l_flux_div`, and took the heating rate from the flux differences instead of `radout%flux_div`
    (`socrates_set_diag.f90`).
  - The result was about 1e-13 relative in `sw_heating_rate_rts`, hence `dtheta_rad`, then the solver.
  - Found by dumping step-3 fields from an instrumented copy of the Fortran and from the port.
  - The line is deleted. glob-gal10 is IDENTICAL for all 24 steps; new test `regression_atm_glob_gal10`.
  - Lesson: a kcap runner must not set globals that the model's set-up owns.
- **The compiler is ruled out** as the cause of the remaining last-bit differences on this machine: g++ 14
  gives the same results as g++ 13 on all 11 tests tried.
- **The moist gm differences on the cloud machine are the reference's machine dependence, as far as can be
  told here.**
  - The Fortran gungho_model built here (`build_gungho_model_cloud.sh`) does not reproduce the committed
    gm-mb2-si log (25 of 100 lines). It does not reproduce the dry gm-d2-si either (111 of 134 lines), which
    the port passes. gm-mb1-si is IDENTICAL.
  - Cause: libgfortran 13 picks its `MATMUL` routine per CPU (here AVX-512; on the reference machine, AMD
    FMA3), and the routines give different bits. This was shown by forcing each one through an `LD_PRELOAD`
    that patches libgfortran's `__cpu_model` copy.
  - The step-1 BLOCK_GCR residual on gm-mb2-si:

    | Run | Residual |
    |---|---|
    | committed reference | 0.77009195E-01 |
    | Fortran here, native (AVX-512) MATMUL | 0.77008825E-01 |
    | Fortran here, AMD MATMUL | 0.77008633E-01 |
    | Fortran here, AMD MATMUL and correctly rounded libm | 0.77009182E-01 |
    | port | 0.77008610E-01 |

  - The port hard-codes the reference machine's MATMUL order. Its remaining difference (no better with a
    correctly rounded libm) is not explained.
  - The 5 `gm_moist_metoffice_*` tests and the 4 toga/gabls4 SCM tests need the reference machine (gfortran 15
    runtime on AMD, its libm) to compare bit for bit. Treat their failures on other machines as expected
    unless they also fail there.

## Cloud: the whole suite

- Every registered test has now run in the cloud container (Intel Xeon, 4 cores, ranks oversubscribed), build
  port/build/xios.
- The 27 tests the first full run never reached all pass:
  - the multi-process planar cases: bryan_fritsch, grabowski_clark, warm3dbubble, robert_moist (lam, smagorinsky,
    no_smagorinsky, 100 steps, 300 levels), straka_alt2, and the column cases (with and without threads);
  - regression_atm_glob_gal10;
  - the unit tests.
- Only the 12 tests explained above fail here; all 12 depend on the machine:
  - 3 SCM tests, through erf;
  - 5 gm_moist_metoffice tests and 4 toga/gabls4 SCM tests, through MATMUL and libm.
- The 9 kcap tests are not registered here, because the cloud has no kernel captures.
- The threaded 5-rank cases are slow when oversubscribed (warm3dbubble about 17 min); the 100-step smagorinsky
  takes about 64 min.

## 2026-12-07 (cloud) — glob-aqua on 6 processes IDENTICAL

- **glob-aqua-mpi6** (glob-aqua on 6 ranks, one cubed-sphere panel each): IDENTICAL to the Fortran for 24 steps
  (1405/1405 log lines, every checksum); `regression_atm_glob_aqua_mpi6`.
  - The committed reference had only the checksums and stdout. `PET0.lfric_atm.Log` comes from the Fortran built
    here; its checksums equal the committed ones bit for bit.
  - `run_regression.cmake` now names multi-process logs `PET0.<--program-name>.Log`, like the checksum file.
- It was the first multi-process run of the port's lfric_atm physics. Three faults, all invisible on one process:
  1. **Loop bounds.** The store looped every kernel over every local cell, halos included. That fed halo columns'
     unset values to `mphys_turb_gen`'s `qsat`, which crashed. The PSy layer loops physics kernels to
     `last_edge_cell`: 126 loops plus 34 domain kernels, whose `ncell_2d_no_halos` is the same count. Only
     `interp_bl` and `interp_edge` go to `last_halo_cell(1)`.
     - `Store::nowned` is now the default `loop_stop` and the value of `ncell_2d_no_halos`.
     - `interp_bl` runs to `nhalo1`, after the PSy's exchanges of `rhokm_bl`, `surf_interp`, `ngstress_bl`,
       `wetrho_in_w3` and `w2_rmultiplicity`. `Store::halo_exchange` exchanges a store field, a 2D multidata one
       slot by slot.
     - The kernel maps still cover every cell.
  2. **jules_exp stencils.** With `buddy_sea='On'` (the global cases) `ncells_halo = last_halo_cell(1)`, and the
     PSy-lite exchanges `u_in_w3`, `v_in_w3`, `tile_fraction` and the sea currents first. The port now does the
     same; it used to pass `ncells`.
  3. **`delta_lambda`** (um_domain_init's `sum_X(delta)/sum_X(ones)`).
     - The port summed every local dof of `delta`, halos included. The halo values come from geometry fields that
       were never exchanged and were infinite, so `delta_lambda` became infinite.
     - The TKE-based `rhcpt` was then `-inf` below the top three levels.
     - Now it sums the owned dofs, then `global_sum`, as the builtin does.
     - The Fortran's PC2 initiation used `rh_crit` first at step 3, so that was where the step-3 cloud update first
       differed. The 8-digit logs showed nothing until step 4's solver.
- How it was found:
  - The instrumented Fortran (`/home/user/instr`, not in the repo) wrote per-rank dumps
    (`dbg/<name>_r<rank>.bin`, owned dofs), and the port wrote the same at the same points. Their dof orderings
    agree, so the dumps compare value for value.
  - Dumps of the PC2 inputs (`pc2_initiation_alg`, `pc2_pressure_forcing_alg`) then showed `rh_crit` as the one
    input that differed.
- **glob-gal10-mpi6** (glob-gal10 on 6 ranks): IDENTICAL on the first run (1399/1399 log lines, every checksum);
  `regression_atm_glob_gal10_mpi6`. The reference was made with `lfric_atm.cloud` here, the build that
  reproduces the committed 1- and 6-rank results bit for bit (`case_info.txt`).

## 2026-12-07 (cloud) — threading the physics: radiation segments

- The Fortran threads the SOCRATES segment loops (`lw`, `sw`, `lw_inc`, `sw_inc`) with OpenMP. The port ran them
  with `max_threads = 1`. Each segment is now a `Kokkos::parallel_for` iteration over the host space. The segment
  starts are listed first, so every iteration has its own `seg_start`, `seg_end` and `n_profile_list_seg`. Each
  segment writes only its own columns, so the results don't depend on the thread count.
  `max_threads` is now the concurrency of the host space.
- Bit-identical: glob-aqua is IDENTICAL at 1 and 4 threads, and glob-gal10 at 4 threads (twice). The new
  `regression_atm_glob_gal10_threads_4` test runs glob-gal10 on 4 threads.
- `LFRIC_PHYS_TIMING=1` prints the time and call count for each `Store::call` key to stderr at exit.
  glob-gal10 at 4 threads: lw 3.9→1.3 s, sw 1.87→0.67 s. Next by cost: conv_gr (2.5 s), mphys (2.45 s),
  bl_imp2, bl_exp, sw_rad_tile. About 8 s of physics time is outside the kernel calls (glue, builtins).
- **conv_gr**: the `num_seg` loop around `glue_conv_6a` is now a dynamic-schedule `Kokkos::parallel_for`, as in
  the Fortran (transmute `conv_gr_kernel_mod.py`). The per-segment variables (`ii`, `seg_size`, `seg_num`,
  `n_*`, `j`) are now local to the loop body. I audited the include closure of glue_conv for writes to module
  globals and for mutable statics, and found none. glob-gal10: conv_gr went from 6.1 to 3.4 s at 4 threads.
- **ls_ppnc**: the `jj` segment loop is threaded the same way, as in the Fortran's `!$OMP do SCHEDULE(DYNAMIC)`.
  glob-gal10 has `ls_ppn_segment=0`, so it runs one segment and gains nothing. With `ls_ppn_segment=32` the run is
  IDENTICAL to the reference, so the microphysics doesn't depend on the segment size here.
- **orographic drag**: a gdb stack sample (no perf in this container) showed `Store::orographic_drag` at about
  20% of a 1-thread glob-gal10 run. It built a new record for every orographic column and copied 20 whole fields
  and the maps into it each time. It now builds one record and changes only `cell_index` per column. The columns
  write disjoint dofs, so the results are unchanged. The 4-thread glob-gal10 test went from 67 to 44 s.
- All the global tests pass (1 thread, 4 threads, 6 ranks). The SCM suite shows only the 7 known
  machine-dependent failures.
- **split_wind** (it runs every step from `map_physics_fields`) was serial host code. The cell loops are now
  Kokkos host loops, and the result is the same for any thread count. In the nodal-coordinate loop, only the
  last writer of each shared face writes it (the highest cell, as in the serial loop). In the hdiv-conversion
  loop, each cell's contributions are computed in parallel and then summed per dof in ascending cell order. The
  global tests pass (1 and 4 threads, 6 ranks, dynamics-only). The full non-atm suite was still running when the
  session moved.

## 2026-12-07 (evening, local) — Checking split_wind; the kcap driver and Kokkos; unbound test ranks

Back on the reference machine (Ryzen 7 5700X3D, 8 cores / 16 threads) with the cloud branch.

- **split_wind (e1468a5) is not the cause of the cloud timeout.** `regression_gm_planar_robert_moist_smagorinsky_100_steps_mpi_5`
  (5 ranks, 2 threads) is IDENTICAL at 1 and 2 threads. Against a build with the serial split_wind (db21b62's
  `diagnostics.cpp`), at 2 threads on an otherwise idle machine: 38 s with the threaded split_wind, 66 s without. Under
  load the two differ the same way (101 s and 190 s).
- **What made the test slow: Open MPI's core binding.** `mpiexec` binds rank r to core r (two hardware threads). With
  2 OpenMP threads per rank and another multi-process test running at the same time, both jobs' ranks were bound to
  cores 0-4: one run of the test took 565 s, against 48 s for the next run. On the cloud's 4 cores the 10 threads of
  this test are oversubscribed whatever the binding, which fits "slow but not stuck at step 16".
  `run_regression.cmake` now passes `--bind-to none`; the three threaded 5-rank tests side by side then take 32-38 s.
- **Full suite (313 tests) after e1468a5: 305 passed, 8 failed, all `kcap_*`** (`conv_gr` and `mphys` on bomex,
  bomex-rand and gal10_bomex; `lw` and `sw` on rad_gas): "OpenMP execution space is being constructed before
  initialize()". The cloud threading of SOCRATES, conv_gr and ls_ppnc calls `Kokkos::parallel_for`, and
  `kcap_tests` never initialised Kokkos. The cloud had no captures, so these tests never ran there. `kcap_main.cpp`
  now holds a `Kokkos::ScopeGuard`; all 95 kcap tests pass.
- **The 12 tests that differ on the cloud machine all pass here**: `gal10_snow`, `gal10_comp_tran_ref`,
  `ral4_constrain` (erf), `gal10_toga`, `gal10_gabls4`, `coma9_toga`, `comorph_dev_toga`, and every
  `gm_moist_metoffice` test (1 process, 8 threads, 6 ranks x 2 threads, c48).

## 2026-12-07 (evening, local) — Threading bl_exp, bl_imp2, sw_rad_tile and mphys by column chunks

- **How.** These are domain kernels: one call does every column of the process. The Fortran threads the column loops
  inside them (the transmute `kernel/local.py` on the `i` loops, and the UM/JULES routines' own `!$OMP DO`s). The port
  threads one level up instead: `physics/column_chunks.hpp` splits the columns into chunks of 32 and calls the
  kernel's `*_code` once per chunk, in a `Kokkos::parallel_for` (dynamic schedule) on the host space. Each call gets
  `seg_len` = the chunk's size and the dofmap pointers advanced to its first column. The chunk size is fixed, so the
  arithmetic does not depend on the thread count. An exception in a chunk is rethrown on the calling thread.
- **Why that is bit-identical.** Two Sonnet agents read the full call trees of the five candidates. In `bl_exp`,
  `bl_imp2`, `sw_rad_tile` and `mphys`:
  - no column reads another column's values;
  - no floating-point reduction runs over columns;
  - the compressed lists (land points, unstable points, `bm_cld`'s cloudy points, the sea-ice categories, `ls_ppn`'s
    points per level) only select columns, and each selected column is computed the same way.
  - `conv_diag`'s stable branch sets `zh` exactly as `conv_diag_comp` does for a stable column, so a chunk with no
    unstable column gives the same `zh`.
  - The module state these trees read is set in each kernel's `run()` before the chunks start. That includes
    `delta_lambda`, from the whole domain.
- **Fixes needed for this:**
  - `ls_ppn` set the microphysics constants on its first call (`lspcon`, `lsprec_set_reals`: `mphys_constants_mod`,
    `lsp_dif_mod`, `lsprec_mod`, `niters_mp`). `mphys`'s `run()` now does that before the chunks; with random
    parameters (never in LFRic) `ls_ppn` would set them on every call, and the kernel then runs as one chunk.
  - `canyonalb`'s saved `firstcall` flag was written on every call and never read. It is removed.
  - **Nested dispatch deadlocks.** The first run hung for ever in `ls_ppnc`: a `Kokkos::parallel_for` started inside
    another one on the same OpenMP instance waits on the instance's mutex. `host_parallel_for` (in
    `column_chunks.hpp`) runs a loop started inside another such loop serially on the calling thread. `ls_ppnc`'s
    segment loop uses it, so its segments are threaded only when `mphys` runs as one chunk (a single column).
- **Checks.**
  - Every atm and kcap test passes on the new build (123 tests).
  - glob-gal10 is IDENTICAL at 1, 3, 4 and 8 threads, and glob-aqua at 4.
  - Both 6-rank cases are IDENTICAL at 2 threads per rank.
- **glob-gal10, 4 threads** (`LFRIC_PHYS_TIMING=1`; seconds over the 24 steps):

  | Call site | Before | After |
  |---|---|---|
  | bl_exp | 0.680 | 0.167 |
  | bl_imp2 | 0.449 | 0.207 |
  | sw_rad_tile.1 | 0.452 | 0.145 |
  | mphys | 1.527 | 1.026 |
  | All call sites | 8.97 | 7.53 |
  | Wall time | 19.7 | 18.2 |

  `mphys` gains less because `ls_ppnc`, most of its time, was already threaded when glob-gal10 runs it as several
  segments.
- **`jules_exp` is not threaded.** The agent's audit found three things that need work first:
  - The kernel sets `theta_field_sizes::t_i_length` and `atm_fields_bounds_mod::tdims` from its column count, and
    the whole JULES tree reads them.
  - `sparm` writes `dust_parameters_mod::z0_soil`, and `microbe` writes a saved `min_factor` and `l_q10`.
  - With `buddy_sea` on (the global cases) each column reads its neighbours' `flandg` and winds through absolute
    cell numbers.

## 2026-12-07 (evening, local) — More of the physics threaded; orographic drag; timings split

- **Correction to the previous entry.** glob-gal10 has `ls_ppn_segment=0`, so `ls_ppnc` runs one segment, and before
  this work `mphys` was not threaded at all.
  - With chunks of 32, `mphys` on 1 thread went from 1.53 to 3.73 s. A gdb sample shows about a third of that time
    in malloc/free: the precipitation routines allocate their work arrays per level on every call.
  - By chunk size, at 1 / 4 threads: 32 gave 3.73 / 1.00 s, 96 gave 2.35 / 0.79 s, 144 gave 2.04 / 0.71 s, and 288
    gave 1.77 / 0.81 s.
  - `mphys` now uses chunks of 128.
  - Pooling those work arrays would remove the cost. Not done.
- **Orographic drag.** `Store::orographic_drag` passes all the orographic columns in one record. The runner makes one
  kernel call per column, in parallel. Each call writes only its own column, and the gravity-wave routines keep no
  state. Time per run: 0.26 s at 1 thread, 0.08 s at 4.
- **`LFRIC_PHYS_TIMING` now prints each call site's kernel time**, so the rest is the argument record's set-up and
  copy-back. glob-gal10 at 4 threads: 0.93 s of 6.50 s is set-up. The largest set-up costs are `conv_gr` (0.21 s) and
  `bl_imp2` (0.13 s over 96 calls).
- **Two more Sonnet audits, then threading:**
  - **Cell loops** (in the runner, one call per cell) are now `host_parallel_for`: `fsd_condensate`,
    `pc2_homogeneous`, `pc2_checks`, `illuminate`, `methox`, `set_rad_cloud`, `set_thermodynamic`,
    `set_n_cloud_layer`, `rand_seed` and `profile_interp`. All of them write only their own column's Wtheta or
    discontinuous dofs. `rand_seed` computes each seed from position and time only.
  - **Column chunks:** `pc2_initiation`, `bl_imp`, `pc2_conv_coupling`, `mphys_turb_gen` and `bm_tau`.
  - **Not threaded:**
    - `interp_bl` increments shared W2 face dofs (GH_INC). The sum order would change.
    - `bl_exp_du`'s W2 site and `bl_imp_du` write shared W2 dofs, using face selectors (one owning cell per face, not
      checked).
    - `spectral_gwd`: `gw_ussp` sizes its arrays from the module bounds that `run()` sets for the whole domain.
    - `jules_imp` sets `t_i_length` inside its code, and writes `co2_mmr`.
    - `jules_extra`: a chunk without land returns early and skips the zeroing of `grid_snow_mass`. With land ice, a
      chunk's `soil_pts` changes a branch.
    - `jules_exp`: see the previous entry.
- **Checks.**
  - All 123 atm and kcap tests pass.
  - glob-gal10 is IDENTICAL at 1, 3, 4 and 8 threads, and glob-aqua at 4.
  - Both 6-rank cases are IDENTICAL at 2 threads per rank.
- **glob-gal10:**

  | | 1 thread | 4 threads | 8 threads |
  |---|---|---|---|
  | Wall time, e1468a5 | 39.8 s | 19.7 s | |
  | Wall time, now | 39.7 s | 16.9 s | 13.6 s |
  | Physics call sites, e1468a5 | 13.4 s | 8.97 s | |
  | Physics call sites, now | 14.0 s | 6.50 s | |

  At 4 threads the largest call sites are now `conv_gr` (1.71 s), `lw` (1.05), `mphys` (0.70), `sw` (0.56) and
  `jules_exp` (0.51). About 10 s of the 16.9 s is outside the physics call sites: dynamics, transport and solvers.

## 2026-12-07 (evening) — psy::invoke: kernel metadata and a template PSy layer (branch `psy-invoke`)

Brings back LFRic's PSyKAl split in the C++: scientists write single-column kernels and algorithms, and the
parallel-systems layer is derived from the kernels' metadata by C++ templates, as PSyclone derives it from the
Fortran metadata. (Generating code with PSyclone, or dropping the C++ port, were considered and rejected.)

- `infrastructure/kernel_metadata.hpp`: the metadata vocabulary under the Fortran names (`GH_READ`..`GH_MAX`,
  `W2`, `ANY_SPACE(n)`, `ANY_DISCONTINUOUS_SPACE(n)`, `STENCIL(CROSS)`, `func(.., GH_BASIS, GH_DIFF_BASIS)`,
  `GH_EVALUATOR`, `CELL_COLUMN`/`DOF`), and the rules read from PSyclone 3.3.1's source (`LFRicLoop.load`,
  `HaloReadAccess`, `HaloWriteAccess`, `LFRicHaloExchange.required`) for LFRic's configuration
  (distributed memory, `COMPUTE_ANNEXED_DOFS = true`, no transformations except `setval_c` computed into the
  depth-1 halo by `psyclone_tools.redundant_computation_setval`):
  - cell loops run to `last_halo_cell(1)` when they update a continuous (or ANY_SPACE) field with anything but
    GH_WRITE, or an operator; otherwise to `last_edge_cell()`;
  - DOF loops to `last_dof_annexed()` (`last_dof_halo(1)` for setval_c), reductions to `last_dof_owned()`;
  - a read needs halo depth (loop halo depth + stencil extent), one less for a GH_INC field; annexed-only reads
    never need an exchange;
  - after a loop each written field is set dirty, then clean to the loop's halo depth (one less for a
    continuous field written in a cell loop into the halo);
  - loops updating a continuous space are coloured (LFRic's `colour_loops` rule), and in reference order run
    in cell order on one thread as before.
- `infrastructure/invoke.hpp`: `psy::invoke(kernel, args...)`. A kernel is a functor with `meta_args` (and
  optionally `meta_funcs`, `gh_shape`) as constexpr data and `operator()(psy::Column, accessors...)`; the
  accessors (`psy::in`, `psy::out`, `psy::in_vector<3>`, `psy::in_stencil`, `psy::in_stencil2d`) index a column
  as `a(df, k)` / `a(cell_in_stencil, df, k)`, so no dofmap reaches kernel code. The algorithm passes fields,
  `psy::stencil(field, depth)`, `psy::read_only(view, fs)` (integer data with no halo state), scalars and
  `psy::reduce(result)`. Evaluator basis functions are computed as the generated code does.
- Halo exchanges are decided at run time from the fields' dirty flags, where PSyclone decides some statically
  within one invoke. They agree: with annexed dofs always computed, every case PSyclone skips statically is
  either an annexed-only read (also skipped here) or a field the flags already show clean. So a multi-kernel
  Fortran invoke is several `psy::invoke` calls.
- Built-ins are DOF kernels behind their old function names (no call site changed); `inc_X_powint_n` added
  (libgfortran's binary powering; `x**2` is `x*x`).
- Converted: `simple_diffusion` (its three geometry kernels and `tracer_tutorial_diff`) and Smagorinsky mixing
  (eight kernels, now in `apps/gungho_model/smagorinsky_kernels.hpp`; `smagorinsky.cpp` 732 -> 270 lines).
  `calc_detj_at_w2_code` and `multiplicity_code` remain as thin wrappers for transport and si_operators.
- One behavioural difference: `divergence_momentum_flux` is now coloured (it writes W2), where the hand code
  ran it uncoloured. Each face is written by one cell only, so results are unchanged.

**Checks:** full suite 308/309 after the built-ins and simple_diffusion (the failure is
`regression_atm_glob_aqua`, the XIOS axis abort known on `main`, fixed on the physics branch); simple_diffusion
C24 1 process checksum 41EA61FC1683B987, all 10 simple_diffusion regressions identical. After Smagorinsky: the
five planar robert-moist cases and the 21 lfric_atm SCM cases identical, and the full suite again 308/309
(same single XIOS failure). Old and new `gungho_model` take the same time on the 5-process Smagorinsky case
(8.7 / 8.6 s, run alternately). An 18x slower 100-step run turned out to be Open MPI busy-waiting while another
session's 5-process job shared the 8 physical cores, not the change. Not covered by any test:
`fullstress = .true.` (translated token for token).

**Not yet supported by invoke:** operators (LMA and columnwise), quadrature shapes, DOMAIN kernels, reductions in
cell-column kernels, X1D/Y1D stencils (each a compile-time error that says so).

## 2026-12-08 — psy::invoke across the dynamics: review, hardening, and most hand-written loops converted

Reviewed the `psy::invoke` example of 2026-12-07 against PSyclone's source and the generated `*_psy.f90`, then widened it
to the whole dynamics port (`simple_diffusion`, `gravity_wave`, `gungho_model`). The physics capture-replay layer
(`atm_*`) is deliberately untouched.

**Review of the example.** The rules matched PSyclone. Weak points, all fixed: no check that a field is on the space the
metadata names (now a run-time check, with `field.viewed_on(fs)` for the deliberate exceptions); no tests of its own
(`tests/test_invoke.cpp`: rule tables against generated PSy layers, synthetic metadata, run-time comparisons with
column-by-column kernel calls); Kokkos names in kernel text (`infrastructure/kernel.hpp` is now all a kernel author
includes: `psy::Column`, accessors, `LFRIC_KERNEL`, `psy::` maths names); compile-time check of the kernel signature.

**The invoke layer now covers:** fields and field vectors, scalars, stencils (cross, cross2d, depth 1), operators
(`psy::operator_`), XYoZ / face / edge quadrature, evaluators with `gh_evaluator_targets`, boundary dofs, mesh
properties (`adjacent_face`), reference-element properties (normals), inter-grid kernels (`GH_COARSE`/`GH_FINE`),
DOF kernels including field vectors, more built-ins (`inc_a_plus_X`, `inc_aX_times_Y`, `inc_X_powint_n`), and a cache
of basis arrays keyed by element and rule. LFRic's convention that a continuous field may be passed under
`ANY_DISCONTINUOUS_SPACE(n)` is accepted.

**Converted** (about 200 `psy::invoke` calls; 43 files, +10.8k/-5.3k lines against the example): `science/operators.hpp`,
`science/dynamics.hpp` (including `pressure_gradient_bd`), `science/intergrid.hpp`, and in `apps/`: `physics`,
`smagorinsky`, `column_physics`, `momentum`, `conservation`, `fem_constants`, most of `transport`, `ffsl`,
`gungho_model`, `semi_implicit`, `si_operators`, and `gravity_wave`. Kernels live in `*_kernels.hpp` beside the
algorithm, each defined once. Solver timing is flat (+0.5% and +1% on two semi-implicit cases, noise about 1%).

**What the conversion found.** Wherever invoke and the hand-written loop layer disagreed, the generated Fortran was
checked; invoke was right each time and no result changed in any test. Examples: halo exchanges the generated code does
not have (`compute_geopotential`, `project_eos_pressure`, the conservation diagnostics, `nodal_xyz`,
`dg_convert_hdiv_native`); theta_v exchanged to depth 1 where the generated code uses 2 (`pressure_gradient`,
`weighted_div`); `schur_backsub` missing an exchange and the clean mark; `compute_da_at_w2` run sequentially where the
Fortran has an ordinary INC loop; kernels the port had fused (`weighted_div` + `_bd`, `weighted_proj_*`, the three
conservation kernels) are separate again; `split_w2_field`/`combine_w2_field` take the face-selector fields; an
`apply_helmholtz_operator` without its `limited_area` branch. `PSY_RISK_VERDICTS.md` has the per-site verdicts.

**Not converted** (`PSY_REMAINING.md`, about 50 entries, each with its reason): columnwise (CMA) operators
(`science/columnwise.hpp`); multidata fields and stencils up to depth 16 in the FFSL horizontal departure-point code;
W2H/W2V arguments passed as a whole W2 field; the broken-W2 scratch fields with their hand pack/unpack exchange;
`helmholtz_operator` (neighbour cells' operator entries); the remaining boundary (`_bd`) kernels in the solver and
`rtheta_bd` (face quadrature now exists; not yet applied there); `vert_balance`; LAM masks in `lam.cpp`; halo-depth
kernels; kernels with two `gh_shape`s. Serial in the Fortran too, so left serial: the two random-perturbation loops and
`assign_analytic_orography`.

**Open points.**
- Basis arrays reach a kernel in `meta_funcs` order; PSyclone orders them by first appearance of each space in
  `meta_args`. Results are unaffected; signatures differ from the Fortran kernels' where the two orders differ.
- Not covered by any regression (as before the conversion): several FFSL kernels (horizontal_linear_sl,
  cubic_sl_sphere, advective_increment, flux_z_constant, fv_divergence_z), `sort_column_above`, the analytic-elimination
  sampling kernels, and every LAM branch that needs a non-periodic mesh. Most Smagorinsky/physics/FFSL regressions run
  with `--reference-order`, so their threaded coloured path is compared only by the unit tests.
- Known small differences left: `remap_on_extended_mesh` marks clean to full depth (Fortran: `halo_compute_depth`);
  `vert_balance` loops into the halo with an extra `height_w3` exchange; `elim_helmholtz_operator` has no `w2_mask`.

## 2026-12-09 (cloud) — Per-thread scratch for the large-scale precipitation and the Fortran-style arrays

**Changed.**
- `physics/scratch_alloc.hpp`: `ScratchAlloc<T>` / `svec<T>`, a std allocator with a per-thread free list (power-of-two
  size bins, 32 B to 64 KiB; larger blocks go to malloc). `std::vector` still value-initialises, so contents are what the
  default allocator gave; only the malloc/free calls (and the arena lock traffic between threads) go.
- `ls_ppnc.cpp`: the ~50 float arrays, 33 diagnostic arrays and `bland` per segment per level are now a `thread_local`
  workspace, each `assign(ip, 0.0f)` on entry (the old `std::vector<float>(ip)` was zero-filled and some arrays, e.g.
  `frac_agg`, `vm_*`, the diagnostics, are never written before `lsp_ice`). The workspace is not re-entered on a thread
  (`ls_ppnc` does not recurse and nested `host_parallel_for` runs serially).
- `ls_ppn.cpp`, `lsp_*.cpp`, `mphys_turb_gen_mixed_phase.cpp`: `std::vector<T>` -> `svec<T>` (same fill semantics).
- `farray.hpp`: the owning arrays `A1..A4` (used throughout the ported UM code, filled with the signalling-NaN/31173
  "uninitialised" value by the constructor) use `svec`, so the whole physics tree allocates from the free list.

**Why bit-identical.** Only the allocator changed or, in `ls_ppnc`, a fresh zero fill replaces a fresh zero-initialised
vector; no arithmetic, order or value is touched. glob-gal10 at 4 threads: `lfric_atm-checksums.txt` identical to the
reference after both commits.

**Timing** (glob-gal10, 4 threads, `LFRIC_PHYS_TIMING=1`, seconds per run). The machine was at load average 20-25 during
all runs (other agents' test suites), so a run took ~1750 s wall and the numbers are only indicative (+-10%):

| call site | before | ls_ppnc/lsp_* svec | + A1..A4 svec |
|---|---|---|---|
| mphys | 3.885 | 3.201 | 3.033 |
| conv_gr | 8.557 | 9.056 | 9.297 |
| lw | 7.787 | 8.413 | 8.138 |
| sw | 5.294 | 5.472 | 5.268 |
| jules_exp | 1.567 | 1.863 | 1.706 |

mphys fell 22%; the others are within load noise, i.e. the A1..A4 change gave no measurable gain here. Stack samples
(gdb, 14 x 4 threads) of the final binary found no malloc/free/operator new frames in the physics.

**Not done.**
- 1-thread before/after timings and a quiet-machine measurement: the machine was too loaded.
- `jules_exp` threading: not attempted. The blockers from the earlier audit stand and I did not re-verify them or find a
  way round them: the kernel sets `theta_field_sizes::t_i_length` and `atm_fields_bounds_mod::tdims` from its column count
  and the JULES tree reads them; `sparm` writes `dust_parameters_mod::z0_soil`; `microbe` writes saved `min_factor`/`l_q10`;
  with `buddy_sea` on, each column reads neighbours' `flandg` and winds through absolute cell numbers. Threading it by
  chunks would need those globals made thread-local/per-chunk and the neighbour reads kept on whole-field indices.
- conv_gr/bl_imp2 set-up costs: no allocation hot spot found by sampling; not investigated further.

**Quieter-machine measurement (1 thread, glob-gal10, load average ~12, base binary = `main` at 1021201 vs this branch,
run alternately; checksums identical to the reference in both):**

| call site | before | after |
|---|---|---|
| mphys | 4.366 | 2.801 |
| conv_gr | 6.608 | 6.102 |
| lw | 6.434 | 6.057 |
| sw | 2.997 | 2.687 |
| jules_exp | 0.916 | 0.933 |
| whole run (wall) | 76.9 s | 72.8 s |

So mphys -36% at one thread; the A1..A4 change gives roughly 5-8% on conv_gr/lw/sw. The 4-thread table above was
taken under a load of 20+ and a 4-thread before/after on the quiet machine was not obtained (the load came back).
Also: glob-gal10 at 1, 3 and 4 threads gives checksums identical to the reference. `ctest -R "atm|kcap"`: 21 pass, the 7
known machine failures fail, and the 9 `kcap_*` tests abort because `reference/atm/<case>/kcap` does not exist in this
checkout (nor in the main one; `std::filesystem` error before any physics runs), so they were not exercised.

## 2026-12-09 (cloud) — the four face-quadrature boundary kernels through psy::invoke

Converted the last hand loops of reason FACE (face quadrature now exists in invoke): `weighted_proj_theta2_bd`,
`weighted_proj_2theta_bd`, `weighted_div_bd` (`apps/gungho_model/si_operators.cpp`, kernels in
`si_operators_kernels.hpp`, templated on r_solver as the Fortran kernels are) and `rtheta_bd` (`transport.cpp`,
kernel in `transport_kernels.hpp`, r_def). Each functor carries the Fortran kernel's metadata (GH_READWRITE operator
or field, `STENCIL(CROSS)` fields, `meta_funcs`, `adjacent_face`, `outward_normals_to_horizontal_faces`, for
`rtheta_bd` also `normals_to_horizontal_faces`, `gh_shape = GH_QUADRATURE_FACE`) and the Fortran arithmetic in the
same order (conversions to r_solver of the basis functions, weights and normals as `static_cast`s at the same
places; `weighted_div_bd`'s `v_dot_n` formed in r_def and then converted; `rtheta_bd`'s `i_face` and
`(-1)**i_face` normal). No new invoke feature was needed, so no new unit test; the existing face-quadrature
path (`pressure_gradient_bd`) is what these use. About 350 lines of hand loop, hand-built face basis/weight/normal
views and hand exchanges are gone from the two .cpp files.

**Against the generated PSy** (`si_operators_alg_mod_psy.f90` invoke_14 at :1560 and
`invoke_cell_and_boundary_kernels_vert` at :1850; `wt_advective_update_alg_mod_psy.f90` invoke_9):
- Bounds: the three solver `_bd` kernels loop to `last_halo_cell(1)` (operators written), `rtheta_bd` to
  `last_edge_cell()` (a discontinuous-in-the-loop field with READWRITE); invoke derives the same and so did the
  hand loops. No difference.
- Exchanges: the generated code does one exchange of exner and theta to depth `max(1, req_stencil_depth+1)` = 2
  and of moist_dyn_factor to depth 1 at the head of the merged invoke, and theta_v to depth 2 before
  `weighted_div`; the hand code did the same up front by hand. With one `psy::invoke` per kernel, exner/theta are
  exchanged to depth 1 for the volume kernel and to depth 2 again for the `_bd` kernel (only if dirty at that
  depth). Halo values are the same, so the results are; the number of exchange calls can differ from the
  Fortran's merged invoke. The hand exchanges of the removed code ("if is_dirty(2) halo_exchange(2)") are now
  invoke's.
- `rtheta_bd`: the hand code exchanged theta and the wind to depth 1 (`exchange_if_dirty`) after `rtheta`, as the
  generated invoke_9 does (`wt_stencil_size`/`w2_stencil_size`); `r_theta` is set dirty after the loop in both.
  Unlike the three solver kernels the Fortran `rtheta_bd` has no `stencil_size < 5` test, and neither has the
  C++ kernel (as before).
- Order of kernels inside `weighted_projections_full` now follows invoke_14 (2theta, theta2, theta2_bd, 2theta_bd);
  the two bd kernels write different operators, so order does not matter for results.

**Checks:** after the change, `ctest -R "gm_|gravity|simple_diff|invoke|mpi_tests|unit|atm_glob_.*_dyn|atm_glob_aqua$"`
(155 tests) was run until the long MPI/threaded regressions were deferred: 134 passed (all unit/invoke tests, all 1-rank
cases, most MPI cases), 12 failed: the 8 `regression_gm_moist_metoffice_*` (known machine failures) and four `alt2`
cases on 6 ranks (`solid_body_rotation_alt2_mpi_6_ranks`, `baroclinic_alt2_c24_mg_op_prepartitioned_mpi_6_ranks`,
`baroclinic_alt2_mpi_6_ranks_4_threads`, `solid_body_rotation_alt2_c24_mg_op_prepartitioned_6_ranks_4_threads`).
For the first two, the same tests were run on an unmodified build (stash, rebuild): they fail there too with
identical log lines and checksums (e.g. sbr_alt2 rho 41030C29CEF64CCC, u 4560C2C9349723AE), so the change moves no
bit; the other two alt2 failures were not compared on an unmodified build. 9 `regression_gm_planar_*` MPI cases
and the remaining long ones were not run (listed in the session report). The worktree's `reference/*/` lacked the git-ignored
XIOS inputs (`iodef.xml`, `file_def_*.xml`, `metadata`), so every XIOS regression aborted at start-up until they
were copied in from `/home/user/lfric-kokkos/reference` (they are ignored by git and are not compared against).

## 2026-12-09 (cloud) — Threading spectral_gwd and jules_imp; audits of jules_extra, interp_bl and jules_exp

**Threaded (both by `for_column_chunks`, chunks of 32 columns):**
- **spectral_gwd.** Audit of the closure (`spectral_gwd.cpp`, `gw_ussp_mod`, `gw_ussp_core_mod`, `p_to_t`/`u_to_p`/`v_to_p`,
  `gw_ussp_prec_mod`): the only shared state was (a) `gw_ussp` building its array views from the module bounds
  (`atm_fields_bounds_mod::pdims`, `tdims`, ... , set by `run()` for the whole domain), and (b) `gw_ussp_prec_set_reals`
  rewriting the single-precision constants (`gw_ussp_prec_mod::*`) at the top of every call. No statics, no cross-column sums
  (`gwspec_ewacc`/`nsacc` are off), `gw_ussp_core` works on independent points. Changes: `gw_ussp` takes local copies of the
  bounds with the horizontal extent set to its own `row_length` (identical to the module bounds for a whole-domain call;
  vertical and halo parts are still read from the module, which `run()` sets before the loop), and the four floats are
  `thread_local` (each call sets them on the thread that uses them). `run()` passes each chunk its slice of the maps.
- **jules_imp.** Audit: `jules_imp_code` is a column-set routine (land points compacted per call). Shared state found with a
  script that lists every non-const `inline` module variable in `physics/` and every assignment to one in the JULES tree
  and the three JULES kernels: `theta_field_sizes::t_i_length/t_j_length` (set from the column count on entry; 28 JULES
  files read them, none is included by any other kernel) and `rad_input_mod::co2_mmr` (same value every call). No mutable
  function statics in the jules_imp tree (`microbe`'s `min_factor` is only reached through `physiol`, i.e. jules_exp).
  Changes: `t_i_length`/`t_j_length` are `thread_local` (every reader runs in the call tree of one of jules_exp/imp/extra,
  on the thread that set them); `co2_mmr` is set in `run()` and the write inside the chunks is skipped when equal. The land
  and no-land paths agree for sea points (`jules_land_sf_implicit` and `_land` both zero `ei_land`, `surf_ht_flux_land`;
  the `land_pts > 0` guards in `screen_tq` etc. only wrap loops over land points).
- **Checks.** glob-gal10 `lfric_atm-checksums.txt` IDENTICAL at 1 thread (`regression_atm_glob_gal10`) and 4 threads
  (`regression_atm_glob_gal10_threads_4`), after each of the two commits; glob-aqua IDENTICAL at 1 thread and at 4 threads
  (run by hand through `run_regression.cmake` with THREADS=4). SCM suite (`ctest -R regression_atm_scm`): the 7 known
  failures only, after each commit.
- **Timing** (glob-gal10, `LFRIC_PHYS_TIMING=1`, kernel seconds per run, indicative, load average about 2-20 from the other
  agent): spectral_gwd 0.41 -> 0.34 (1 thread) / 0.11 -> 0.10 (4 threads; the 0.41 and 0.11 are before/after one run
  each, 1-thread noise is large); jules_imp 0.22 -> 0.17 (1 thread) / 0.20 -> 0.06 (4 threads). Whole run 4 threads about
  38 s -> 34 s.

**Not threaded, with the blockers:**
- **jules_extra** (0.11 s). The `t_i_length` and `sparm` blockers (`dust_parameters_mod::z0_soil` is written with the same
  constant and never read; it would need `thread_local`) are easy. Two are not:
  1. `if (land_pts == 0) return;` skips the zeroing of `grid_snow_mass` for sea columns; a chunk without land would leave
     old values where the whole-domain call writes 0 (fixable with a wrapper that knows whether the domain has land).
  2. `hydrol` branches on the chunk's `soil_pts`/`lice_pts` (`if (soil_pts != 0) ... else ...`). The two branches differ
     for land-ice points: with soil points present `sub_surf_roff_gb(i) = sub_surf_roff_soilt(i)` for ALL land points, and
     that array is the reference build's uninitialised NaN at land-ice points; the `else` branch writes 0 there. A chunk
     whose land points are all land ice would therefore give 0 where the whole-domain call gives NaN (it shows in
     `sub_surface_runoff`). Needs a domain-level `soil_pts>0` flag passed into `hydrol`. Gain at most about 0.1 s per run,
     so not done.
- **interp_bl** (0.03 s). `GH_INC` on shared W2 face dofs: each face gets `x + r*a + r*b` from its two cells; the sum is
  order-independent only if the initial value is exactly 0, and concurrent `+=` on the shared dofs is a data race anyway.
  Threading would need a face-owner/colour scheme; not worth 0.03 s.
- **jules_exp** (0.76-0.84 s, the largest remaining physics site). Re-audited. Cleared: `t_i_length` (now `thread_local`),
  `z0_soil` (dead write). Still blocking:
  1. `atm_fields_bounds_mod::set_bounds(n, 1, nlayers)` writes the shared `pdims`/`tdims`/... from the column count; the
     other chunked kernels read those module bounds from worker threads (set by their `run()`), so they cannot simply be
     made `thread_local`.
  2. `physiol` -> `microbe` has a function-local `static double min_factor` (assigned when `soil_bgc_model == 1pool`) and
     writes `jules_soil_biogeochem_mod::l_q10`.
  3. With `buddy_sea` on (global cases) the coastal stencil `coast.mapi(i, m) = tile_st(1, m, i) / n_surf_tile + 1` holds
     absolute cell numbers that index the `nh`-long (halo included) arrays `flandg`, `flandfac`, `fseafac`, `u_1_p_ij` ...
     inside the deep JULES code; a chunk of columns with local indices 1..n would read the wrong cells. Threading needs
     the whole routine (and the arrays the JULES tree indexes through `mapi`) rewritten with a column offset, or chunks that
     keep whole-domain indexing and loop only over their own range. Not attempted.
- Also noticed, not changed: `lspcon-lspcon3c.cpp` assigns `mphys_constants_mod::timestep_mp` inside mphys chunks (the same
  value in each chunk, so harmless in practice, but a formal race).

**Tests not run (deferred):** all `*_mpi_*` tests, in particular `regression_atm_glob_gal10_mpi6` and
`regression_atm_glob_aqua_mpi6` (they cover spectral_gwd and jules_imp with halo cells and several ranks). `kcap_*` are not
registered here. The full non-atm suite was not rerun (the changes touch only the physics kernels).

## 2026-12-09 (cloud) — W2H/W2V arguments in psy::invoke; calc_max_cfl, vert_dep_dist_ffsl, w3_to_w2_average, consistent_dispersion converted

**What the port does with W2H/W2V.** The port has real `FsKind::W2H` and `W2V` spaces with their own dofmaps, so a kernel
whose metadata says `W2H`/`W2V` already worked with invoke (`split_w2_field`, `combine_w2_field`, the FFSL kernels). What
did not work were two patterns: (a) a kernel whose Fortran metadata says `W2` but that the algorithm calls with W2H fields
(`w3_to_w2_average_kernel`: "output in W2 or W2H space"; `consistent_dispersion_kernel`: dry flux "W2" is the prime-mesh
W2H flux) - PSyclone does not check the space, invoke did; (b) hand loops that kept a W2H/W2V quantity in a whole W2 field
(the lowest-order Courant numbers, the vertical departure distance).

**New invoke feature.** A kernel may declare `static constexpr bool w2_parts = true;`; invoke's space check then lets a `W2`
label take a W2, W2H or W2V field (`space_accepts`, `SpaceUse::w2_parts`, `has_w2_parts<K>()`). Loop bound, colouring
(continuous INC) and halo rules follow the label as PSyclone's do; the kernel sees the field's own ndf and dofmap. It is
opt-in per kernel so that a W2H field passed to an ordinary W2 kernel is still refused. Unit test
`invoke: a kernel that declares w2_parts takes W2H and W2V fields under its W2 label` (refused without the flag, equal to
`ANY_W2` with it, W3 and other arguments still checked).

**Converted** (all bit-identical to the Fortran reference in the regressions below):
- `ffsl.cpp` `w3_to_w2_average_impl` -> `ffsl_k::w3_to_w2_average_kernel` (incl. the W2 vertical branch, ndf == 6, which no
  caller uses), `consistent_dispersion` -> `ffsl_k::consistent_dispersion_kernel` (metadata as the Fortran: ANY_DISC_2 WRITE,
  W2 READ, ANY_DISC_2 READ, two ANY_DISC_3 integer selectors; the "face selectors on a shifted mesh" worry was unfounded:
  the selectors are on the prime 2D mesh and shared cell numbering, as in `split_w2_field`). The hand exchanges are gone.
- `transport.cpp` `mol_courant`: the port used to skip `split_w2_field_kernel` at lowest order and keep the Courant
  numbers in whole W2 fields. It now splits at every order like `wind_precomputations%compute_courant`, runs
  `calc_max_cfl_kernel` (new, `transport_kernels.hpp`, W3/W3/W2H/W2V) through invoke, and for `max_vert_cfl_calc =
  'dep_point'` takes the vertical wind with `extract_w_kernel` (new; metadata names Wtheta for the output, the W2V field is
  passed as `viewed_on(Wtheta)`) and runs the existing `ffsl_k::vert_dep_dist_ffsl_kernel` (4 arguments, with the
  `frac_wind` output the hand loop dropped) on W2V fields. The hand `vert_dep_dist_ffsl` loop in transport.cpp and the
  hand `calc_max_cfl` loop are gone. The maximum vertical Courant number is now `max_abs` of the W2V field (owned dofs),
  equal to the old loop over owned cells' vertical dofs.

**Against the generated PSy:** `calc_max_cfl` loops to last_edge_cell, no exchange (wind_precomputations_mod_psy.f90:576);
`w3_to_w2_average` loops to last_halo_cell(1) with W3 exchanged to depth 1 and rmultiplicity if dirty
(end_of_transport_step_alg_mod_psy.f90 invoke_7; the PSy exchanges W3 unconditionally because the inject kernel just
set it dirty, invoke exchanges if dirty - same values); `consistent_dispersion` loops to last_edge_cell, correction
set_dirty (invoke_8). No value difference found. The one structural difference removed: lowest order now also does the
split_w2_field invoke the Fortran does.

**Tests run (single rank, short, under flock, -j1):** `ctest -R invoke` (21 passed incl. the new one);
regression_gm_runge_kutta_1_step, _30_steps (dep_point, nonzero Courant; the logged "max ... MoL Courant" lines equal the
Fortran reference's), regression_gm_lapse_rate_wind_runge_kutta (same check), regression_gm_runge_kutta_five_stage_transport,
regression_gm_semi_implicit_1_step_debug, _3_steps, regression_gm_lapse_rate_wind_semi_implicit (max_vert_cfl_calc
'uniform'), regression_gm_ffsl_split_transport (+_8_threads) and regression_gm_ffsl_met_office_transport_settings (both
new FFSL kernels: temporary counters showed 6 calls of each), regression_gm_baroclinic: all passed.

**Deferred (not run here; to run on the user's machine):** the multi-rank cases that cover the same code:
regression_gm_runge_kutta_1_step_mpi_6_ranks, _30_steps_mpi_2_ranks, regression_gm_ffsl_split_transport_mpi_6_ranks_2_threads,
regression_gm_ffsl_met_office_transport_settings_mpi_6_ranks_2_threads, and all smagorinsky cases (the only users of
`w3_to_w2_average` outside FFSL; all multi-rank): regression_gm_planar_robert_moist_smagorinsky_mpi_5, ..._mpi_5_threads_2,
..._100_steps_mpi_5, ..._300_levels_mpi_10. The mpi cases matter because the face selectors decide which cell writes a
shared face (`split_w2_field` at lowest order now runs on every MoL path).

**Not converted:** `horizontal_mass_flux`, `vertical_mass_flux`, `poly1d_vert_adv` (transport.cpp): W2H/W2V is no longer
the blocker (the new flag or proper W2H/W2V fields would do) but they also take the reconstruction as a View
(MULTIDATA), unchanged in PSY_REMAINING.md.

## 2026-12-09 (cloud) — Threading jules_exp (and jules_extra) by column chunks

**Done (all by `for_column_chunks`, 32 columns per chunk; commit "jules_exp: process the columns in chunks ..." and a second one for jules_extra).**
- jules_exp blockers removed:
  1. Bounds. `set_bounds` was only needed by `physiol` (the only reader of `atm_fields_bounds_mod` in the jules_exp tree; every other
     reader, spectral_gwd and conv_comorph, sets the bounds itself on entry). jules_exp no longer touches them; `physiol` takes
     `rib` extents 1:t_i_length, 1:t_j_length (identical to the old tdims; `theta_field_sizes` is thread_local).
  2. `microbe`: `min_factor` and `l_q10` are functions of `soil_bgc_model` only (fixed after the namelists), so they are computed
     per call as locals (1pool: 1.0 and true; else 1.7 and the module default). No static, no module write; `microbe` takes
     `l_q10` by value. `dust_parameters_mod::z0_soil` (dead write in sparm) is thread_local.
  3. buddy_sea: it IS on in glob-gal10 and glob-aqua (`buddy_sea='On'`). Before the chunk loop the whole-domain (halo included)
     land fraction (with the "no sea, no ice tile -> land" override on owned cells) and u/v winds are built once
     (`flandg_all`, `u_1_all`, ...); `coast` carries views of them and `jules_gridinit_sf_explicit` uses them for the `mapi`
     lookups. Everything else in a chunk uses chunk-local arrays; stencils/dof maps are read at column c0+i, with the stencil
     strides taken from the whole-domain `*_maxsize`. `coast.mapi` still holds absolute cell numbers.
  Fresh include-closure audit (script over every non-const inline module variable, every function static, every qualified module
  write in the closure): only the items above plus `theta_field_sizes` (thread_local). No cross-column sums. Outputs are written
  at per-column dofs.
- jules_extra blockers removed: whole-domain `land_pts>0` and `soil_pts>0` flags computed before the chunks; a chunk without land
  zeroes `grid_snow_mass` (when `l_hydrology`) as the whole-domain call does; `hydrol` got a trailing `soil_pts_domain` argument
  (-1 = old behaviour) used for the three `soil_pts != 0` branches.

**Checks.** glob-gal10 IDENTICAL at 1 and 4 threads (ctest), glob-aqua IDENTICAL at 1 thread (ctest) and at 4 threads (run_regression.cmake THREADS=4), after jules_exp and after jules_extra.
SCM suite after the jules_exp commit: only the 7 known failures (gal10_comp_tran_ref, gabls4, toga, coma9_toga, comorph_dev_toga, gal10_snow, ral4_constrain). SCM after the jules_extra commit: the same 7 known failures only.
**Timing** (glob-gal10, kernel s, noisy shared machine): jules_exp 0.91 (1 thr) -> 0.23-0.26 (4 thr); jules_extra 0.09 -> 0.036 (4 thr).

**Not run:** all `*_mpi_*` tests, in particular regression_atm_glob_gal10_mpi6 and regression_atm_glob_aqua_mpi6 (they exercise halo cells in the buddy_sea whole-domain arrays and several ranks).

## 2026-12-09 (cloud) — Multidata fields in psy::invoke; the method-of-lines reconstruction family converted

**Design.** Multidata fields are real fields. `FunctionSpace` gained `ndata` and `ndata_first` (`FunctionSpaceCollection::get_fs(mesh, k_h, k_v, kind, ndata, ndata_first)`, as LFRic's get_fs): undf and every `last_dof_*` are scaled by ndata, the dofmap entry is the Fortran's `map_md(1)`, global ids are `gid * ndata + d` (layer-first: value `(i-k)*ndata + d*nl + k` of base dof i), so the existing halo routing, dirty/clean flags and invoke's exchange rules work unchanged; a kernel reaches value i of the column as `a(0, i)`. Layer-first is supported for lowest-order W3 and Wtheta only (it throws otherwise). invoke itself needed only `ndata` in space descriptions and the same-space check. Coefficients (horizontal: W3 on the 2D mesh; vertical: Wtheta, ndata first) are fields too, filled on first use from the host-built views.

**Converted** (transport.cpp, kernels in transport_kernels.hpp, ports line by line): poly1d_reconstruction, poly2d_reconstruction, polyh_wtheta_koren, poly1d_vert_w3_reconstruction, horizontal_mass_flux, vertical_mass_flux, poly1d_vert_adv; `exchange_reconstruction` pack/unpack is gone (invoke exchanges the reconstruction when a kernel reads it in the halo; the two hand loops that remain do `if dirty, halo_exchange(1)` themselves).

**Differences vs the generated PSy.** (1) The port reconstructs horizontally and vertically straight into one 6-value field (4 for Wtheta); the vertical kernel carries `first_face = 4` where the Fortran writes a 2-value field and combine_multidata_field_kernel copies it. (2) The Fortran 2D reconstruction reads a big-halo copy of the field; the port reads the field itself. (3) poly1d_vert_adv gets the W2V wind through a split_w2_field invoke per call (exported `split_w2_field` from ffsl.cpp, as wt_advective_update_alg does). (4) The mass-flux wind exchange is now invoke's (horizontal only; the vertical kernel exchanges nothing, as in the PSy).

**Tests.** New unit tests in test_invoke.cpp (multidata spaces, multidata halo exchange, mass-flux kernels, poly1d horizontal and vertical reconstruction). Run single rank: the new tests, `ctest -R invoke`, regression_gm_runge_kutta_1_step / _not_rotating / _30_steps / _five_stage_transport, lapse_rate_wind_runge_kutta, orography_runge_kutta_30_steps, dcmip301_runge_kutta, semi_implicit_1_step_debug, ffsl_split_transport, baroclinic, regression_atm_glob_gal10_dyn: all passed. A temporary trace showed the RK tests run poly2d, vert_w3, both mass fluxes and vert_adv (not poly1d_reconstruction or koren: unit test only for poly1d; koren untested).

**Not run / deferred.** All mpi_* tests, in particular the multi-rank md exchange (unit test "multidata fields: the halo exchange..." in mpi_tests_2_ranks/_6_ranks) and the 6-rank runge_kutta/split cases. Not converted: poly_adv_update, w3_advective_update (FACE + reconstruction stencil), remap_on_extended_mesh, hori_dep_dist/special_edge FFSL, the coefficient builders.

## 2026-12-09 (evening, local) — The cloud merges checked on the reference machine; one regression fixed

Machine: the reference machine (AMD Ryzen 7 5700X3D, 8 cores / 16 threads), build `port/build/thr` (the `release`
configuration with XIOS; the cloud calls its build `xios`), `cmake .` re-run and everything rebuilt at `96be50f`.

**Full suite** (`ctest -j4 --timeout 1500`, 347 tests, 785 s): 339 passed, 8 failed. All 95 `kcap_*` tests passed, and so
did every test listed in `TESTS_PENDING.md`:
- the multidata halo exchange unit test in `mpi_tests_2_ranks` and `mpi_tests_6_ranks` (also run by name, `mpi_tests
  "multidata*"`: all assertions pass on every rank of 2 and of 6);
- `regression_atm_glob_gal10_mpi6` and `regression_atm_glob_aqua_mpi6` (16.5 s and 8.6 s);
- the four smagorinsky cases (`_mpi_5`, `_mpi_5_threads_2`, `_100_steps_mpi_5` in 34.5 s, `_300_levels_mpi_10` in 24 s);
- the four `alt2` 6-rank tests that failed in the cloud (12 to 63 s each). They are machine-dependent there, like the
  `gm_moist_metoffice` cases, not broken;
- the 6-rank and 2-rank runge_kutta and FFSL cases, the three column cases on 2 ranks, `robert_moist_lam_mpi_5` (and
  `_threads_2`), `straka_alt2_mpi_8` (and `_threads_2`).
The 12 tests that fail in the cloud for machine reasons all pass here.

**The 8 failures: a regression from the multidata merge (`6fa7f99`), fixed in `693c2d1`.** All eight higher-order
element cases (`skamarock_klemp_p1_*`, `_ph1pv0*`, `_ph0pv1*`) stopped at start-up with "FunctionSpace: a layer-first
multidata space is ported for lowest-order W3 and Wtheta". `mol_advective_wtheta` now builds its reconstruction as a
multidata field at the top of the routine, whether or not it is used; these cases run `operators = 'fem'`, which never
reads it, on an order-1 Wtheta space, for which no layer-first multidata space exists. Before the merge the
reconstruction was a plain view, which any space could have. The field is now made only on the finite-volume path, as
`mol_conservative` already did. All eight pass again. The cloud session had not run these cases after the merge.

**Checks beyond the registered tests.**
- Threaded physics on several ranks. The registered `*_mpi6` tests run one thread per rank, so the column chunks run
  one after another there. Run by hand through `run_regression.cmake`: glob-gal10-mpi6 on 6 x 2 and 6 x 4 threads,
  glob-aqua-mpi6 on 6 x 2, glob-aqua on 1 x 4 and 1 x 16, glob-gal10 on 1 x 16: all identical to the Fortran (log,
  checksums, diagnostics file). This is the case that matters for `buddy_sea` with the threaded `jules_exp`.
- Every captured kernel call of the global cases, which have many columns per call where the single-column captures
  have a handful: `kcap_tests` on `glob-gal10/kcap` (117 calls), `glob-aqua/kcap` (109) and `glob-aqua-mpi6/kcap`
  (654), each at 1, 4 and 16 threads: 0 failed. These include `spectral_gwd`, `jules_imp`, `jules_exp`, `jules_extra`
  and `mphys`.
- The 64-bit-solver build (`ctest --preset release-rsolver64`, `port/build/rsolver64`): 172 of 172 pass. Its
  `straka_200m-alt1` cases (1, 8 and 8 x 2) are the ones that run `polyh_wtheta_koren` (`horizontal_monotone = 3` on
  the Wtheta fields) and the split method-of-lines path, so the Koren kernel is covered by a regression after all.
  `poly1d_reconstruction` is covered too: the nine `alt2` cases set `oned_reconstruction = .true.`.

**The lspcon race noted in the cloud does not exist.** `lspcon` is called from two places: `mphys.cpp` before the
chunk loop (since `0025ecb`, 2026-12-07) and `ls_ppn`, under `l_calc_mp_const || m_ci_rp /= m_ci_sav || l_rp2`. The
first call clears `l_calc_mp_const` and sets `m_ci_sav`, and `l_rp2` throws, so inside the chunks the condition is
false and `timestep_mp` is only read. Nothing to hoist.

**Timing, quiet machine** (glob-gal10, 1 rank x 4 threads, `LFRIC_PHYS_TIMING=1`, kernel seconds per 24-step run;
median of three runs taken in turn, spread under 3%; checksums identical to the Fortran in all nine runs). "Before" is
`1021201`, "scratch" is `aa1e0b1` (the per-thread scratch allocator), "now" is `693c2d1`:

| call site | before | scratch | now |
|---|---|---|---|
| mphys | 0.658 | 0.481 | 0.479 |
| conv_gr | 1.531 | 1.580 | 1.560 |
| lw | 1.028 | 1.030 | 1.031 |
| sw | 0.539 | 0.545 | 0.541 |
| jules_exp | 0.480 | 0.492 | 0.141 |
| spectral_gwd | 0.214 | 0.218 | 0.057 |
| jules_imp | 0.069 | 0.070 | 0.031 |
| jules_extra | 0.050 | 0.051 | 0.020 |
| interp_bl | 0.016 | 0.016 | 0.016 |
| all physics kernels | 5.58 | 5.51 | 4.87 |
| time steps (wall) | 15.04 | 14.89 | 14.24 |

So at 4 threads the scratch allocator takes 27% off mphys and nothing measurable off conv_gr, lw or sw (the 5-8% seen
at one thread in the cloud is not there at four). The four kernels threaded since then run 2.2 to 3.8 times faster.
`interp_bl` is 0.016 s of 14.2 s; threading it (it needs face ownership for its `GH_INC` sums) would save about a
hundredth of a second per run, so it stays serial.

## 2026-12-09 (evening, local) — poly_adv_update and the W3 advective updates through psy::invoke

The last hand loops that read the reconstruction as a view are kernels now (`transport_kernels.hpp`, called from
`transport.cpp`):
- `poly_adv_update_kernel` (Wtheta `GH_WRITE`; the reconstruction and `wind_dir` through `STENCIL(CROSS2D)`, `wind`
  plain; `w2_parts`, because the consistent-wind step passes W2H winds under the W2 label);
- `w3h_advective_update_kernel` (W3 `GH_READWRITE`; reconstruction and wind through `STENCIL(CROSS2D)`; the W3 inverse
  mass matrix as a `GH_OPERATOR`);
- `w3v_advective_update_kernel` (no stencil; with a W2 wind the two vertical faces sit behind the four horizontal
  ones, the Fortran's `offset = 4*nlayers` branch).
Each is the Fortran kernel line for line, except that the per-column `uv`, `uv_dir` and `tracer` arrays of
`poly_adv_update_code` are computed level by level (the same arithmetic on the same values). Like the Fortran they find
the neighbour's face by matching the shared W2 dof in the stencil (`smap_w2(df2, 2, df) == map_w2(df)`) and treat a
branch of size 1 as a missing neighbour; the hand loops used the port's `adjacent_face` and `cell_next` tables for
that. `reconstruction_view`, `exchange_reconstruction` and the per-call `cell_next` copies are gone (about 110 lines).

**Against the generated PSy** (`wt_advective_update_alg`'s `poly_update` invoke and `advective_and_flux_alg`): stencil
depth 1 in both, loops to `last_edge_cell` (Wtheta `GH_WRITE`, W3 `GH_READWRITE`), reconstruction and wind exchanged
to depth 1 if dirty; invoke derives the same and the hand loops did the same. The port passes one wind as both `wind`
and `wind_dir`, as before. Horizontal and vertical W3 updates are now two loops over the cells instead of one; each
dof still gets `(0 + horizontal) + vertical`.

**Tests.** `ctest -R "regression_gm|invoke|unit|mpi_tests|atm_glob"`: 162 of 162. `ctest --preset release-rsolver64`
(the split path, where the horizontal and vertical W3 updates run separately, and the Koren reconstruction feeding
`poly_adv_update`): 172 of 172. A temporary counter showed the kernels running in the regressions (runge_kutta_1_step:
4 / 12 / 12 calls of poly_adv / w3h / w3v; schar_alt2: 80 / 40 / 40; semi_implicit_3_steps: 30 / 114 / 114).

**Still hand loops** (`PSY_REMAINING.md`): `remap_on_extended_mesh`, the coefficient builders, FFSL `hori_dep_dist` and
`special_edge`, the broken-W2 sites, the CMA operators.

## 2026-12-09 (night, local) — Halo-cell kernels in psy::invoke; remap_on_extended_mesh and calc_detj_at_w3 converted

**New in invoke** (`kernel_metadata.hpp`, `invoke.hpp`):
- `operates_on = HALO_CELL_COLUMN` and `OWNED_AND_HALO_CELL_COLUMN`. The algorithm passes the depth last, as the
  Fortran does: `psy::invoke(kernel, args..., psy::halo_depth(n))`. The loop runs from the first cell after
  `last_edge_cell` (or from the first cell) to `last_halo_cell(n)`; fields read are exchanged, if dirty, to `n` plus
  any stencil extent; fields written get `set_dirty` then `set_clean(n)` (one level less for a continuous space).
  These are PSyclone 3.3's rules as I read them from its loop-bound and halo-access code, not from generated
  output: no generated PSy layer of a halo kernel was at hand to compare with, since the only caller converted so
  far that the Fortran generates (`calc_detj_at_w3`) passes the whole halo depth and reads fields that are never
  exchanged. A `HALO_CELL_COLUMN` kernel that writes shared dofs and a halo kernel with a quadrature rule are
  refused at compile time.
- `psy::read_only(view, fs, clean_depth)`: read-only data whose halo values were computed for the halo cells
  themselves may be read that far into the halo (before, any read-only argument was refused in a loop over halo
  cells).
- A kernel may declare `stencil_clipped_at_halo = true`: its stencil may be deeper than the halo, and the depth it
  needs clean stops at the mesh's halo depth. LFRic builds such a stencil with a warning and leaves out the cells
  off the halo; without the flag invoke still refuses it.
- Unit tests (`test_invoke.cpp`, also in `mpi_tests` on 2 and 6 ranks, where there are halo cells): the cells
  written and the dirty/clean state for every depth from 0 to the halo depth, for both kinds; read-only data refused
  beyond its depth; a too-deep stencil refused without the flag and clipped with it.

**remap_on_extended_mesh** (`transport.cpp`, kernel in `transport_kernels.hpp`). The Fortran kernel is
`HALO_CELL_COLUMN` with a hand-written PSy layer (`psykal_lite_transport_mod`). The port's loop kept the two source
cells of each halo cell as local cell numbers in a view; it now keeps what the Fortran keeps, the positions in the
line of cells through the halo cell (the two branches of the depth-6 cross stencil along the panel edge, joined) and
the weights, as multidata W3 data on the 2D mesh (`ndata = 2`), and the kernel is the Fortran's line for line, with
the cubic, monotone and minimum-value branches that the port's set-up does not reach (`panel_edge_high_order` and
`enforce_min_value` are still refused before any transport, so those branches are untested).
- Kept from the hand-written PSy layer, around the invoke: the field is exchanged to the whole halo first, and
  after the loop the remapped field is marked clean to the whole halo, because that layer calls `set_clean(depth)`
  with no `set_dirty` (the levels beyond `depth` keep the plain exchanged values).
- The weights and indices are passed with `psy::read_only(..., halo depth)`: they are computed per halo cell and
  must never be exchanged.

**calc_detj_at_w3 on the extended coordinates** (`get_detj_at_w3`): an `OWNED_AND_HALO_CELL_COLUMN` evaluator kernel
in the Fortran, called with the mesh's halo depth; now the same in the port. The extended coordinates are clean to
the whole halo by construction, so nothing is exchanged but `panel_id` (if dirty).

**Tests.** After the remap conversion: full suite 350 of 350 (three new unit tests), `ctest --preset
release-rsolver64` 175 of 175. After `calc_detj_at_w3`: `ctest -R "alt2|invoke|mpi_tests|baroclinic|solid_body|ffsl"`
56 of 56. The four cases with `panel_edge_treatment = 'extended_mesh'` (`baroclinic_alt2` and `sbr_alt2`, on `C24_MG`
and the pre-partitioned `C24_MG_op`, 6 ranks, two of them with 4 threads) are the ones that run both kernels.

**Still hand loops** (`PSY_REMAINING.md`): the coefficient builders (host set-up into views), FFSL `hori_dep_dist`
and `special_edge` (stencils up to 16 deep with per-cell tables), the broken-W2 sites, the CMA operators.

## 2026-12-09 (late night, local) — The FFSL panel-edge loops through psy::invoke

**Converted** (kernels in `ffsl_horizontal_kernels.hpp`, wrappers in `ffsl.cpp`):
- `hori_dep_dist_ffsl_sphere_kernel` (`calc_ffsl_hori_dep_pts`): 14 arguments as in the Fortran metadata, with the
  `error_flag` field and `cap_dep_points`. The uncapped branch is in the kernel but the algorithm still refuses
  anything but `departure_horizontal_limit = 'cap'`, so it is untested.
- `ffsl_flux_xy_special_edge_kernel`: 21 arguments as in the Fortran. The code is still the order 1 form with
  high-order edges; the algorithm refuses the rest as before.
- `panel_edge_dist_kernel` (`compute_panel_edge_dists`): was a host loop. The four fields are exchanged once to the
  whole halo straight after it (the Fortran leaves that to the first invoke that reads each one through a stencil).
- The bodies of the 1D routines were moved, not rewritten: they still join the two branches of the stencil into a
  line of column indices and read the whole arrays there, as the Fortran does with `stencil_map_1d`. Only the way
  they reach the data changed (`accessor.data(...)`, `accessor.index(df)`).

**What changed around them.**
- `dep_lowest_k` / `dep_highest_k` are integer multidata fields (`FieldT<int>` on W2H of the 2D mesh, `ndata = ndep`)
  and no longer bare views with a hand index (`DepK` is now that field type).
- The hand exchanges before the loops (`exchange_to`) are gone: invoke exchanges the fields and the masses to their
  stencil extents, the same depths as before.
- `FfslMeshConstants::panel_edge_dist` (views) is gone; the fields in the FFSL state are the only copy.

**New in invoke.**
- A field vector read through a `CROSS2D` stencil: metadata `field_vector<N>(..., STENCIL(CROSS2D))`, the algorithm
  passes `psy::stencil(std::array of fields, extent)`, the kernel takes `psy::in_stencil2d_vector<N>`
  (`a(c, branch, i, df, k)`); every component is exchanged to the extent. Other stencil shapes on a vector are
  refused at compile time.
- `builtins::int_setval_c`.
- Unit test for the vector stencil (`unit_tests`, and `mpi_tests` on 2 and 6 ranks).

**Tests.** With the first two kernels: full suite 350 of 350. With `panel_edge_dist_kernel` and the new unit test:
351 of 351, `release-rsolver64` 176 of 176. Per-test run times in the two suite logs (same `-j4`) differ by noise
only (total 1307 s before, 1315 s after).

**Still hand loops** (`PSY_REMAINING.md`): the reconstruction coefficient builders (host set-up; their Fortran
kernels need two quadrature rules and a stencil on the coordinate vector, neither in invoke), the face-selector
set-up (order-dependent, on the host), the broken-W2 sites, the Helmholtz operator builders, the CMA operators.

## 2026-12-09 (late night, local) — The vertical reconstruction coefficients through psy::invoke

- `poly1d_vert_flux_coeffs_kernel` (XYoZ quadrature, Wtheta basis) and `poly1d_vert_adv_coeffs_kernel`
  (`transport_kernels.hpp`) replace the host builders `compute_vert_mol_coeffs` and `compute_vert_adv_coeffs`. They
  write straight into the Wtheta multidata field (`ndata` first), so the view and the copy into the field are gone
  for these two. `floor(real(n) / 2.0)` of the Fortran is the whole-number division `n / 2` (n is never negative).
- `int_power` moved to `transport_kernels.hpp` (device-callable); the host builders of the horizontal coefficients
  use the same one.
- The height was exchanged, if dirty, before the host loops. The kernels read it on owned cells only, so invoke does
  not exchange it (PSyclone would not either).
- **Tests:** full suite 351 of 351, `release-rsolver64` 176 of 176.
- **Not converted:** the four horizontal coefficient kernels (`poly1d_flux_coeffs`, `poly1d_advective_coeffs`,
  `poly2d_flux_coeffs`, `poly2d_advective_coeffs`). They need two things invoke does not have, kernels with two
  quadrature rules (`gh_shape = (/ GH_QUADRATURE_XYoZ, GH_QUADRATURE_face /)` or `_edge`) and CROSS / REGION stencils
  on the coordinate vector, and their geometry (`chir2xyz`, great-circle distances) is host code. They run once at
  set-up.

## 2026-12-09 (late night, local) — The broken W2 spaces; the last broken-W2 hand loops through psy::invoke

- `FsKind::W2Broken` and `FsKind::W2HBroken` (LFRic's W2broken, W2Hbroken; `function_space.cpp`): the dofs and basis
  functions of W2 / W2H, in the same order, but all of them belong to the cell volume (`ndof_vol = ndof_cell`, as
  `function_space_constructor_helper_functions_mod` counts them), so no dof is shared between cells. The existing
  dofmap, global-id and halo-routing code needed nothing else. W2Hbroken keeps W2H's face selection (no B/T).
- invoke: a `W2broken` label accepts a W2Broken field; a W2HBroken one with `w2_parts` (apply_mixed_u_operator and
  assemble_w2h_from_w2hb name W2broken for mixed_operator_alg's W2Hbroken field); a W2 one with the new kernel flag
  `w2broken_takes_w2` (restrict_masked_w2, given the W2 mask by limited_area_constants_mod). Both broken kinds count
  as discontinuous. `W2trace` and the other trace spaces are still refused as unknown (the unit test for that now
  uses W2trace).
- **Mixed operator** (`semi_implicit.cpp`): `sik::apply_mixed_u_operator_kernel<S>` into a `SolverField` on
  W2Hbroken, `setval_c`, `sik::assemble_w2h_from_w2hb_kernel<S>`. invoke exchanges the broken field before the
  assembly (GH_READ of a discontinuous field by a GH_INC kernel), which replaces the hand pack / exchange / unpack
  through four W3 scratch fields (`exchange_broken`). The view `y_uv_broken_` is gone.
- **set_wind with sample_physics_winds** (`column_physics.cpp`): the sampling operators now map to W2broken (as
  `get_u_lon_sample`'s do), and the Fortran's invoke `sample_physics_winds_in_w2` is followed call for call:
  `dg_matrix_vector`, two `dg_inc_matrix_vector`, `average_w2b_to_w2_kernel` (new, `fem_kernels.hpp`). Before, the
  broken values were recomputed inside one fused coloured loop, halo cells from exchanged components.
- **LAM multigrid masks** (`lam.cpp`): `restrict_masked_w2_kernel` (new, `intergrid_kernels.hpp`) replaces the host
  loop. The coarse W2 mask is written on owned coarse cells, uncoloured, as the W2broken label makes PSyclone do; a
  face shared by two cells gets the same value from both.
- **Tests:** unit tests for the broken spaces (no shared dofs, halo exchange on 1, 2 and 6 ranks), the assembly
  (halo cells' values reach partition-edge faces only through the exchange), average_w2b_to_w2, the refusals, and
  restrict_masked_w2. Full suite 354 of 354, `release-rsolver64` 179 of 179.
- **Timing** (the mixed operator is in the solver's inner loop): old and new binaries alternately, same options.
  regression_gm_baroclinic_tr_bdf2 (1 rank) 7.31 s and 7.34 s (mean of 4 each); baroclinic_alt2 on 6 ranks × 4
  threads 41.1 s and 41.7 s (3 each, ranges 40.7–41.5 and 41.2–42.6, overlapping). No cost I can separate from noise.

## 2026-12-09 (late night, local) — The horizontal reconstruction coefficients through psy::invoke

- `poly1d_flux_coeffs_kernel`, `poly1d_advective_coeffs_kernel`, `poly2d_flux_coeffs_kernel` and
  `poly2d_advective_coeffs_kernel` (`transport_kernels.hpp`) replace the host builders `compute_hori_mol_coeffs_1d`
  and `compute_hori_mol_coeffs`, the host copy of the geometry (`HostGeometry`) and the copy of the weights into
  the multidata field (`coefficient_field`). `get_hori_mol_coeffs` is now the algorithm of
  `get_hori_w3_mol_coeffs` / `get_hori_wt_mol_coeffs`: one invoke into the W3 multidata field on the 2D mesh, the
  3D-mesh coordinates, mass-matrix diagonal and panel ids read through CROSS (1D) or REGION (2D) stencils of extent
  order / 2, which invoke exchanges.
- The kernels follow the Fortran statement by statement, which the host code had merged: with the extended mesh
  the 1D flux kernel takes `panel_id(1)` for every point, while the 1D advective kernel takes it for the
  neighbours and stencil points only (its cell centre and edge points use the stencil's panel); the advective
  kernels' normal is `ispherical*cross_product + (1 - ispherical)*(planar vector)` as written.
- **Kept deviation:** where a 1D stencil is cut short (`stencil_depth*4 + 1 > cells in the stencil`, only at a
  limited-area edge) the Fortran sets the *whole* coefficient field to zero and its first entry to one (`coeff(:)`,
  `coeff(1)`), so the result depends on the order of the cells. The port, as before, does this for the column only.
- **invoke:**
  - kernels with two quadrature shapes: `static constexpr auto gh_shape = psy::shapes(GH_QUADRATURE_XYoZ,
    GH_QUADRATURE_FACE)`, called with the two rules last in that order. Basis arrays follow PSyclone's
    `KernCallArgList`: for each meta_funcs entry its basis on each rule, then its diff-basis on each rule; the rules'
    arguments come last in gh_shape order. Basis arrays are now held per slot (`BasisPack`), so a kernel can take a
    `psy::Basis` and a `psy::FaceBasis`.
  - `QuadratureFace::horizontal_edges(n)`, the port of `quadrature_edge_type(n, horizontal_edges = .true.,
    vertical_edges = .false.)`: eight edges, the four bottom ones then the four top ones. The advective kernels read
    edges `edge + 4` (the top ones), as the Fortran does. It replaces `top_edges`, which held only the top four.
  - CROSS and REGION stencils on field vectors (`psy::in_stencil_vector<N>`, `a(c, s, df, k)`).
- `gfortran_matmul.hpp`'s summation rule is now one device-callable function (`matmul_element`, `matmul_region`)
  used by both the host `matmul` (its unit test unchanged) and the kernels' `buildadvcoeff`.
- Order 2 only, as before (the MATMUL summation order was measured for the order-2 shapes), now refused with one
  message for 1D and 2D alike.
- **Tests:** unit tests for a two-shape kernel (basis on both rules, PSyclone's argument order, both rules'
  weights), the eight-edge rule, and vector CROSS / REGION stencils (1, 2 and 6 ranks). One MoL regression test per
  kernel and geometry (2D planar and spherical, 1D planar and spherical with the extended mesh) passed before the
  full runs.
- **Full runs:** suite 356 of 356, `release-rsolver64` 181 of 181.

## 2026-12-10 — The Helmholtz operators through psy::invoke

- `helmholtz_operator_kernel` and `elim_helmholtz_operator_kernel` (`si_operators_kernels.hpp`) replace the two
  hand loops of si_operators.cpp. In LFRic both are invoked by hand-written PSy (psykal_lite_mod), which exchanges
  the W2 fields to depth 1 and passes the kernel a `cell_stencil` (the cell, then each neighbour with
  `get_cell_next /= 0`, packed to the front) so that it can read the operators at its neighbours.
- **invoke:** the port-only mesh property `psy::LITE_CELL_STENCIL` gives a kernel that cell stencil
  (`psy::LiteCellStencil`, -1 past the last cell), and `ColumnOperator::at_cell(other, k, i, j)` reads another
  cell's column of an operator, as the Fortran indexes the whole `local_stencil` at `stencil_ik`. Unit test on 1, 2
  and 6 ranks.
- The kernels now read as the Fortran does: the neighbours' W2 fields through hb_lumped_inv's stencil dofmap
  (CROSS2D for the full kernel, `smap_w2(df, 2, branch)` where the branch has two cells; CROSS for the eliminated
  one, entry by entry), the operators at the cells of the cell stencil, and `adjacent_face` worked out in the kernel
  from the stencil dofmap. Before, the port read everything at `cell_next` and took `adjacent_face` from the mesh.
  The two agree wherever every neighbour exists and is distinct; the regression tests (2D slices, a LAM, 6-rank
  spheres) gave the same answers bit for bit.
- The algorithm keeps the exchanges the hand-written PSy makes that invoke would not (u_normalisation,
  t_normalisation and the W2 mask, read at the neighbours through the stencil's dofmap).
- **Kept deviations:** the eliminated kernel takes no W2 mask (one; the port has no LAM using it), and a cell
  stencil entry past the last cell gives zero where the Fortran would read column 0 of its arrays. Without a LAM
  the full kernel is told the mask is one (`masked = false`) and gets u_normalisation, unread, in its place.
- `ops::adjacent_face`, kept for these loops, is gone.
- **Full runs:** suite 357 of 357, `release-rsolver64` 182 of 182.

## 2026-12-10 — The column-physics sampling operators through psy::invoke

- `compute_sample_u_ops_kernel` (`column_physics_kernels.hpp`) replaces the hand loop of `build_sample_wind_maps`:
  the port of sci_compute_sample_u_ops_kernel_mod with its metadata (three operators to W2broken, chi, panel_id,
  basis and diff-basis of chi on a GH_EVALUATOR at the W2broken nodes, normals_to_faces from the reference element).
  The arithmetic is the hand loop's, which followed the Fortran; the face normals now come from invoke. The
  Fortran's geometry, topology, coord_system and scaled_radius scalars are the kernel's `transform` and `spherical`.
- The host `matvec3` and `dot3` of column_physics.cpp, used only by that loop, are gone.
- **Tests:** the main suite 357 of 357 (planar SCM and spherical runs sample the winds). The 64-bit solver suite is
  rerun with the next change.

## 2026-12-10 — Column-assembled operators through psy::invoke

- **invoke:** GH_COLUMNWISE_OPERATOR arguments. A kernel gets `psy::in_columnwise_operator<>` /
  `out_columnwise_operator<>` (`ColumnColumnwiseOperator`): the column's banded matrix `a(row, band)` (zero-based)
  with nrow, ncol, bandwidth, alpha, beta, gamma_m, gamma_p and the band limits `j_minus` / `j_plus`, as PSyclone
  passes them. The column-banded dofmaps (assembly kernels) and indirection dofmaps (apply kernels), which
  PSyclone passes after the arguments, are carried by the accessor instead. Spaces are checked as for LMA
  operators; a kernel writing a CMA operator loops out to the depth-1 halo, as PSyclone computes operators.
- **invoke:** `enforce_operator_bc` gets the boundary_dofs of its operator's "to" space, as PSyclone does for
  `enforce_operator_bc_code`.
- `science/columnwise.hpp`: `columnwise_op_asm`, `_asm_m2v_lumped_inv`, `_asm_diag_hmht`, `_mul`, `_scaledadd`,
  `_appinv` and the LMA `transpose_matrix` and `enforce_operator_bc` are kernels with the Fortran metadata; the
  `ops::` wrappers keep their signatures and are one invoke each. `appinv`'s lhs is GH_INC on ANY_SPACE_1, so
  invoke colours its loop and runs it to the depth-1 halo, as the generated PSy (gw_pressure_precon_alg_mod_psy)
  does to that depth; the columns share no dofs, so the colouring changes no value. Its work arrays (the Fortran's
  automatic c_prime, d_prime) are views held by the kernel object.
- **Tests:** a unit test through invoke (assembly, multiply, scaled add on 1, 2 and 6 ranks); the gravity-wave
  regressions (17, five with the tridiagonal CMA preconditioner) before the full runs.
- **Full runs:** suite 358 of 358, `release-rsolver64` 183 of 183 (this build also carries the sampling-operator change).

## 2026-12-10 — vert_balance through psy::invoke

- `vert_balance_kernel` (`gungho_model_kernels.hpp`) replaces the host loop: the 9-argument kernel with the
  Fortran's metadata (theta, mr_v and exner written; an evaluator on Wtheta for chi). It now matches the generated
  PSy where the host loop did not (PSY_RISK_VERDICTS.md): owned cells only, no exchange of height_w3, and Exner is
  written (init_exner_field overwrites it afterwards, as in the Fortran). The point for the analytic pressure is
  chi at the bottom Wtheta node through the evaluator basis, as the Fortran computes it.
- The Fortran's automatic arrays (dz, g_local, wt, exner_itn) are work views (cell, 0..nlayers) held by the kernel
  object. Its LOG_LEVEL_ERROR on a failed Newton iteration becomes a flag (the layer, `atomic_max`) that the
  algorithm turns into the same error after the invoke.
- The algorithm sets theta and the vapour from the profiles with `setval_X` before the kernel, and the random
  perturbation of theta (serial by nature) works on a copy taken after it. The host `NodalCoordinates` is gone; its
  refusal of stretched meshes stays in `init_theta_field`.
- **Tests:** regression_gm_planar_rh_init_column (absolute temperature, relative humidity: the one test that runs
  vert_balance) bit for bit before the full runs.
- **Full runs:** suite 358 of 358, `release-rsolver64` 183 of 183.

## 2026-12-10 — LAM masks through psy::invoke

- `lam_kernels.hpp`: the ten create_*mask* kernels of kernel/limited_area (limited-area, boundary, LBC and blend
  masks on W2, W3 and Wtheta) as rules (the Fortran's tests in its order, its scalars as members) inside one
  `mask_kernel<Rule>`: (mask GH_WRITE on the rule's space, chi on Wchi), evaluator basis at the mask's nodes, the
  bottom-layer point deciding every layer. The W3 and Wtheta kernels share a rule body, as their Fortran does.
- `nodal_coordinates_kernel` (sci_nodal_coordinates_kernel: GH_INC on ANY_SPACE_1, chi on ANY_SPACE_9) gives chi on
  Wchi of coord_order when chi lives elsewhere (the LAM tests use Wtheta), computed once rather than per mask.
- What changes against the host loop: owned cells only (the Fortran's last_edge_cell), the halo left dirty; no
  setval_c before. The host node table, `make_mask` lambdas and `max4` in lam.cpp are gone. The Fortran's spherical
  xyz branch is not carried: `calculate_boundary_coordinates` is ported for planar meshes only, so `lam_initialise`
  now refuses a spherical mesh instead of building planar boxes for it.
- **Tests:** both robert_moist_lam regression tests bit for bit, and a `coord_space='Wchi'` variant of the 5-rank
  one (no test covers chi on Wchi) gives the same checksums with the old and new binaries.
- **Full runs:** suite 358 of 358, `release-rsolver64` 183 of 183.

## 2026-12-10 — operator_tri_solve through psy::invoke

- The remaining-loops list had the lowest-order Wtheta mass-matrix solve as "unverified whether a Fortran kernel
  corresponds": it does, sci_operator_tri_solve_kernel_mod (y GH_WRITE, x GH_READ, the mass matrix as a GH_READ
  operator, all ANY_DISCONTINUOUS_SPACE_1), called from sci_mass_matrix_solver_alg_mod's PSy over owned cells. The
  hand loop was already its line-for-line port; it is now `operator_tri_solve_kernel` through invoke, the column
  arrays fixed at 512 entries as before.
- **Tests:** covered by the eliminate_variables='analytic' runs (the alt2 baroclinic, Straka, solid-body and Schar
  tests), which invert the theta residual with it. Full runs: suite 358 of 358, `release-rsolver64` 183 of 183.

## 2026-12-10 — final sweep; split_wind and extended coordinates through psy::invoke

- A sweep of every hand loop, `dofmap_host` and host mirror in `port/src` (outside infrastructure, I/O and the
  capture-replay physics) found five host loops with Fortran kernels that PSY_REMAINING.md did not list or listed
  wrongly (it said split_wind's kernels were invoked). They are now rows there.
- `split_wind` is split_wind_alg's invokes: `nodal_xyz_coordinates_kernel` (now with chi2xyz's Cartesian branch,
  for planar meshes), the new `convert_hdiv_native_kernel` (GH_INC on W2, evaluator), `inc_X_times_Y` by
  `w2_rmultiplicity_fv`, `convert_cart2sphere_vector_kernel` on spherical meshes, `extract_w_kernel` and the new
  `extract_uv_kernel` with the face selectors. The Jacobian code it shares with `dg_convert_hdiv_native_kernel` is
  one helper, `native_jacobian`. The last-writer table and the per-cell contribution buffer the host loop used to
  stay independent of the thread count are gone: invoke's reference order gives the serial order.
- `get_extended_coordinates` is `extend_chi_field_kernel` (OWNED_AND_HALO_CELL_COLUMN to the mesh's halo depth).
- Not converted: the latitude/longitude loop of print_field_stats (compute_latlon reads chi on the 2D mesh, which
  the port does not build).
- **Tests:** the XIOS output tests compare lfric_diag.nc with the Fortran's, wind diagnostics included: identical on
  1 and 6 ranks (spherical; the planar wind diagnostic has no NetCDF reference). The four extended-mesh tests pass.
  Full runs: suite 358 of 358, `release-rsolver64` 183 of 183.

## 2026-12-10 — remap set-up and vertical semi-Lagrangian through psy::invoke

- `init_remap_on_extended_mesh_kernel` (transport_kernels.hpp): the linear remap of the Fortran kernel, a
  HALO_CELL_COLUMN kernel reading chi and panel_id through CROSS2D stencils (clipped at the halo), as
  psykal_lite_transport_mod's hand-written invoke runs it. The weights and line positions are a multidata real and
  an integer field on the 2D mesh; their views stay where remap_on_extended_mesh reads them. The positions stay
  zero-based. The owned cells, which nothing reads, are no longer filled.
- Vertical SL: `compute_vertical_linear_coef_kernel` and `compute_vertical_cubic_coef_kernel` (Hermite) with the
  departure-point part as one device function (`sl_departure_column`, from the host code it replaces), and
  `vertical_cubic_sl_kernel` with the log-space and monotone (4, 5; orders 1-3) options. `SlWeights` holds fields on
  the transported field's space; the coefficient kernels read dep_dist and height through CROSS2D stencils of depth
  1, as the Fortran's metadata says. Columns up to 510 layers.
- **Tests:** the four extended-mesh tests. No test runs vertical SL (no `si_outer_transport='advective'`), so
  regression_atm_glob_aqua_dyn was run switched to 'advective' (and its third, non-reversible field to vertical
  method-of-lines, which the port needs) with the binary from before these changes and with the new one:
  identical checksums, different from the unswitched run. Full runs: suite 358 of 358, `release-rsolver64` 183 of
  183.

## 2026-12-10 — suite survey: the gc6 crash and the UM level sets

- **gc6 crash (memory corruption).** The physics store sized multidata fields from the layouts recorded in the
  captures, which all had 11 or 12 surface tiles and one sea-ice category. gc6 has five ice categories (16 tiles),
  so `initial_surface` and `sw_rad_tile` wrote past the ends of `tile_*` and `sea_ice_pensolar_frac_*`. Found
  with an AddressSanitizer build (`port/build/asan`; OpenMPI's memory hooks must be off:
  `OMPI_MCA_memory=^patcher OMPI_MCA_pml=ob1 UCX_MEM_MALLOC_HOOKS=no`, and
  `ASAN_OPTIONS=new_delete_type_mismatch=0` for XIOS). Fields now take the run's size of their multidata axis
  (`atm_field_axes.inc`, generated by `port/tools/gen_atm_field_axes.py` from create_physics_prognostics_mod's
  `mult=` and the metadata's `axis_ref`) for the tile, ice-category, plant-type, snow and soil axes; the band and
  level axes keep the captured size. Where the capture recorded the run's tile count the two must agree (checked
  at creation). A field with no axis and a captured size that depends on the tile count, with no capture for the
  run's count, is refused instead of guessed. gc6 now stops on `nice_use > 1` in jules_ssi_sf_explicit.
- **UM level sets.** `infrastructure/um_levels.hpp` holds every um_L*_extrude set of gungho_extrusion_mod
  (L38, L70 at 40 and 80 km, L85, L120, L140), copied from the Fortran; the existing three tables were checked
  identical. The mesh and the config use it; level_heights_mod now takes the mesh's eta (as um_domain_init's
  `mesh%get_eta`), with a namelist fallback for the captured-kernel tests. This unblocks the 80 km global tasks
  (next refusal: `wind_mono_top`), thai_ben1 (next: `isot_dry_atm`) and comp_tran_ref_3d_l120 (next: the Leonard
  term).
- **Survey set-up.** The analytic start's 40 km temperature profile runs out of pressure below an 80 km top (the
  Fortran fails with SIGFPE in sample_eos_rho); `make_analytic_atm_case.sh` uses the US Standard Atmosphere up to
  90 km instead, with which the Fortran runs. nwp_gal10_mol fails on one rank in the Fortran too ("Invalid panel
  edge": the extended mesh needs each rank within one panel); `NP=6 probe_port_case.sh` keeps each rank's error,
  which MPI_Abort otherwise loses.
- **Tests:** suite 358 of 358, `release-rsolver64` 183 of 183; the atm tests check the axis sizes against the
  captures (they agree).

## 2026-12-10 — wind_mono_top

- `ffsl_flux_z_nirvana_kernel` takes `monotone_above` as the Fortran does: the edge limiter applies to the faces
  from `monotone_above` up, and when the scheme is monotone with `monotone_above > 1` the faces below are
  reconstructed without it. ffsl_1d_vert_flux_alg's switch: the wind, with `wind_mono_top` and no vertical
  monotonicity, is transported with `monotone_relaxed` above `min(nlayers-1, max(1, nlayers-wind_mono_top_depth))`.
- **Tests:** new `regression_atm_glob_gal10_80km` (reference `reference/atm/glob-gal10-80km`, made by
  `make_analytic_atm_case.sh nwp_gal10-C12 ... 24`): the suite's nwp_gal10 on its 80 km L70 grid from an
  analytic start, 24 steps, checksums and log identical to the Fortran; the same run with `wind_mono_top` off
  differs, so the option is exercised. Suite 359 of 359, `release-rsolver64` 183 of 183.
- **Survey:** nwp_gal10_regrav and nwp_gal10-pert match the Fortran over 4 steps. nwp_coma9 and nwp_comorph_tb
  run but differ from step 2 in the fast physics (convection); nwp_comorph_dev stops on CoMorph melt_ctl lines
  484-546.

## 2026-12-11 — coma9 and comorph globals bit for bit

- **How it was found:** a 2-step `glob-coma9` case captured from the Fortran (`capture_atm.sh`, calls 1-6) passes
  every kernel on its own (`kcap_matrix.sh`), so the fault was in the step. The port's in-step captures
  (`LFRIC_KCAP_DIR`) compared with `reference/kcap/compare_captures.py --all` showed, in step 2, only graupel
  (`mr(imr_g)` into conv_comorph) 6% off after the transport, and theta off in the 10th digit through the
  virtual theta. Rain and snow were identical.
- **Cause:** the port hard-coded `nummr_to_transport = 4`. `um_physics_init` makes it 5 with UM microphysics and
  `graupel_scheme='modified'`, and 6 with CASIM. It's now a transport setting used by `moist_mr_transport_alg` and
  `solver_moist_correction`. Graupel first exists in step 2 (CoMorph makes it in step 1), so step 1 matched.
- **Also:** `lsp_precfrac_checks.2` (end of step) was given the solver's exner. The Fortran passes the
  prognostic exner, which isn't updated until the end of the step, so it's now the start-of-step exner. (It didn't
  change the results, but the captured inputs now match.)
- **CoMorph:** `melt_ctl` lines 484-546 (switching melting off where the melt increment went negative, then the
  T,q solve again) and both `toggle_melt` switch-off branches (125-134, 200-224) ported. comorph_tb reaches them
  after step 4.
- **Tests:** new `regression_atm_glob_coma9` and `regression_atm_glob_comorph_tb` (24 steps from an analytic start,
  identical to the Fortran). nwp_comorph_dev (4 steps) and nwp_gal10_coarse_aero (C48, 2 steps) are identical
  too. Suite 361 of 361, `release-rsolver64` 183 of 183.

## 2026-12-11 — the last runnable SCM tasks are tests

`make_scm_survey_cases.sh gal10_cbl gal10_constrain ral4_comp_tran_ref ral4_dice2` plus `run_atm.sh` made the
Fortran references; the port matches every log line and checksum (dice2: 2165 lines, 432 steps). New tests
`regression_atm_scm_{gal10_cbl,gal10_constrain,ral4_comp_tran_ref,ral4_dice2}`. Every single-column task of the
suite that runs without Met Office data or UKCA is now a bit-for-bit test.

## 2026-12-11 — nwp_casim; regrav and pert tests

- **CASIM on the global configuration** (`nwp_casim`, `casim_cdnc_opt='external'`):
  - `casim_activate_alg` follows the Fortran's conditions: the droplet number is set from the liquid cloud only
    with a fixed CDNC (or at the start). With 'external', the casim kernel sets it from `cloud_drop_no_conc`.
    Only 'arg' activation (GLOMAP aerosol) still throws.
  - `casim_activate`'s runner reads `ndrop_surf`/`z_surf` only with `droplet_tpr`, because rose writes them only
    then.
  - `mphys_turb_gen` with CASIM: the UM's `mphys_turb_gen_mixed_phase` takes the ice moment from CASIM's ice and
    snow numbers (`ice_params`/`snow_params`, `tgamma`), with capacitance 1.0 in place of `constp(35)`. The kernel
    passes qcf2 = mr_ci + dmr_ci and the numbers, and its runner calls `casim_init`.
  - Transport: `nr_mphys`, `ni_mphys`, `ns_mphys` and `ng_mphys` are positive tracers moved in the last outer
    iteration (`nl_mphys` only with mechanistic activation), as create_physics_prognostics_mod registers them.
  - **Step 6 differed (8th digit).** Captures at calls 4-18 of a 6-step copy found it: `casim_ice_act` at the
    end of the step had the start-of-step `exner_in_wth`. The Fortran's end-of-step `cld_alg` overwrites the
    derived `exner_in_wth` with the solver's exner (`map_physics_scalars`), which the port keeps as `exner_wth`.
    The ice number differed once ice activation triggered in step 5.
- **Tests:** `regression_atm_glob_casim`, `regression_atm_glob_gal10_regrav` and `regression_atm_glob_gal10_pert`
  (24 steps each, identical to the Fortran). Suite 368 of 368, `release-rsolver64` 183 of 183.

## 2026-12-11 — chebyshev and ragged

- **Chebyshev mixed solver:** the port's `ChebyshevT` (already a line-for-line port of `chebyshev_solve`) is now the
  mixed solver when `si_method='chebyshev'`, with `chebyshev_lmin`/`lmax` from &mixed_solver. Test
  `regression_atm_glob_gal10_chebyshev` (24 steps, identical).
- **Orographic drag segments (`gw_segment`):** `Store::orographic_drag` passes the segment length, and the runner
  splits the columns with orography into segments of that length (the last one shorter), as the psykal_lite
  invoke does. nwp_gal10_ragged (C48) is identical to the Fortran over 2 steps.
- **Nudging** relaxes to ERA5 files (`nudging_directory` on Met Office storage), so it moves to the data paths. Suite 369 of 369, `release-rsolver64` 183 of 183.

## 2026-12-11 — nwp_gal10_mol: method-of-lines transport matches on 6 ranks

`mol` transports everything with the unsplit method of lines (SSP3), Koren limiters on the extended mesh
with cubic remapping, and the consistent form for moisture and theta (`mol_consistent_alg` with
`end_of_consistent_step_alg`, the theta dispersion correction, and the minimum-value clipping). Ported: the
Koren reconstructions (Wtheta horizontal and vertical, W3 horizontal and vertical on the shifted mesh), the
cubic branch of the extended-mesh remap weights, the 3D flux difference, and a `mol_transport` hook so the
tracer collections go the same way. Test `regression_atm_glob_gal10_mol` (6 ranks, 2 steps).

Two findings, both from comparing dumps of the port's kernel calls with Fortran captures, rank by rank:
- With the extended mesh, transport's cell volumes on the shifted mesh are `get_detj_at_w3_r_tran`, det J
  from the extended coordinates, not the mass-matrix diagonal (`get_detj_at_w3_fv`, about 0.1% apart near
  panel edges). The solver's moisture correction keeps the mass-matrix volumes.
- The method-of-lines kernels read `wind_precomputations`' copy of the transporting wind (`wind_3d`), and
  their halo exchanges overwrite only that copy's annexed values. The theta moist source reads the
  controller's own wind, whose annexed values are still the ones its builtins computed on this process
  (the last bits differ from the owners'). The port now keeps the same two fields. One step matched before
  this; the second step's mr2 checksum was one bit off.

Debugging aid kept: `LFRIC_TRDUMP=<dir>` (and `LFRIC_TRDUMP_FULL=1` for halos) writes the arguments of the
transport kernel calls, to compare with the Fortran's `kcap` captures (`reference/atm/<case>/kcap_tr`,
ignored by git).

## 2026-12-11 — nwp_gc6: several sea-ice categories

gc6 uses five sea-ice categories (`nice=5`, all used in the surface exchange). The JULES sea-ice routines had
only the one-category branches: `jules_ssi_sf_explicit` (the category means of the ice fraction, surface
temperature, Richardson number and drag; Richardson numbers, exchange coefficients, fluxes and standard
deviations per category; the sea taking `rhokh_sea` instead of `rhokh_1_sice`; the 1.5 m exchange mean),
`jules_griddiag_sf_explicit` (roughness and `rhokh` over leads and categories), `jules_ssi_sf_implicit`
(`l_sice_new_code` from `nice`/`nice_use`, net radiation per category) and `jules_exp` (the sea tile's
`rhokh_tile`, written only with several categories). The old sea-ice temperature code (`nice_use /= nice`) is
refused.

The suite's analytic start is all ocean, so no category would hold ice; the reference case
`reference/atm/glob-gc6` sets `surf_tile_fracs` to half sea, half ice over the five categories, runs at
C24_MG, and turns off the lake water correction, which divides by the global wet-soil area (zero with no
land; the Fortran stops with a floating-point exception). Test `regression_atm_glob_gc6`, 12 steps.

## 2026-12-11 — nwp_gal10-tr_bdf2: the moist TR-BDF2 timestep

The port's TR-BDF2 step was dry. With moisture it now keeps the mixing ratios at the start of the step and
after slow physics (`mr_n`, `mr_dag`) and at the start of the BDF2 stage (`mr_bdf`), transports them in both
stages, updates the moist dynamics factors after every solve, applies the solver's moisture correction after
the TR stage (with the solver's dry flux scaled by gamma3) and at the last BDF2 outer iteration, and ends with
the cloud update as the semi-implicit step does.

The tracers (cloud fractions, prognostic convection fields) are not transported in the TR stage. In the BDF2
stage they are transported over the whole step: the transport control starts a second controller with the
semi-implicit (time-averaged) wind from the density at the start of the step, and at the last outer
iteration gives it the dry mass flux built up over the step — the TR transport's flux, gamma3 times the TR
solver's flux, and the BDF2 transport's flux — as its reference flux
(`transport_controller%initialise_flux_precomputations`). Earlier outer iterations use horizontal
semi-Lagrangian transport (`si_outer_transport`) and need no reference flux. The split FFSL density transport
now records its whole-step flux (`set_total_ref_flux`), and the flux precomputations can be built in tracer
form from a given flux split over the steps.

The suite's XIOS diagnostics are off (`write_diag`): the Fortran stops in XIOS writing a field the
iodef does not declare. The 1-rank and 6-rank Fortran runs differ in the last bits (global sums), and the port
matches each; the test runs 6 ranks against the 6-rank reference, 12 steps.

## 2026-12-11 — rce on BiP64x64-1500x1500: bit for bit on 1 and 4 ranks

rce is a 1.5 km biperiodic radiative-convective equilibrium run with no parametrised convection or radiation.
Ported for it:
- **Leonard term** (`leonard_term_alg`: the kl, theta and u kernels), its increments added after slow physics.
- **Outer Smagorinsky** (`smagorinsky_placement='outer'`), called after each fast physics.
- **Blended 1D/3D mixing** (`blend_1dbl_fa`: `blending_option` gridindep, the turbulence length extension,
  `weight_1dbl` and the blended `elm`/`elh` in `ex_coef`, and the isotropic `visc_m`/`visc_h` in `bdy_expl2`).
- **`bl_mix_w`**: `bl_exp` interpolates `rhokm` to rho levels and mixes w with `tr_mix`/`imp_mix` (UM);
  `bl_imp_du` copies `dw_bl` into the vertical faces.
- **McCaul lightning** (`electric_main`, `flash_potential`), the `prec_only` mixed solver, and `temp_tend` in
  pressure coordinates.
- **Native W2 wind transport** (`native_w2_wind_transport`): the wind split into a W2H part (over the face
  areas) and a Wtheta part (`split_w2_to_ws`), each transported, and the increments recombined
  (`combine_ws_to_w2`, `apply_wind_metrics` on planar meshes only), then into a residual with the W2 mass matrix.
  This needed horizontal SL on W2H (linear departure points through a CROSS2D stencil, monotone cubic), and
  vertical SL with plain cubic Lagrange weights (`hermite=.false.`, when the field is not reversible) and on
  W2H. As in the Fortran, the vertical SL kernel updates only the W and S faces of each W2H cell.

Two fixes found by comparing the port's in-step kernel captures with a 1-rank Fortran capture:
- The bimodal cloud (`bm`) at the end of the step read the slow physics' `exner_in_wth`. The Fortran's
  `cld_alg` first overwrites the derived `exner_in_wth` with the solver's exner (`map_physics_scalars`); the
  port keeps that as `exner_wth`, and the `bm` call now uses it (as `casim_ice_act` already did). Only non-PC2
  runs call `bm` at the end of the step, so no earlier case saw this.
- `conv_prog_precip` was always a tracer. `um_physics_init` sets `l_conv_prog_precip` only with UM
  Gregory-Rowntree convection (rce has none). This changed no results.

Also: function-local static `Field`s (Leonard's heights, the wind's face areas) were freed after
`Kokkos::finalize` and aborted the run at exit; they now live on the model's physics fields.

**Memory:** with `radiation='none'` the Fortran never sets `n_lw_band`, and its tile LW albedo field holds
31173 bands per tile (11 GB). The Fortran needs about 38 GB on 1 rank and more than 28 GB on 4 ranks; the port
sizes that field from `soc::n_lw_band` and runs in about 2 GB. Capturing the Fortran needs `KCAP_KERNELS`
without `lw_rad_tile` (each capture of it is 11 GB).

The Fortran's 1-rank and 4-rank checksums differ (u in the 5th digit); the port matches each. Test
`regression_atm_bip_rce`, 4 ranks, 2 steps.

**Checks:** full suite 373/373 (`thr`), `rsolver64` 183/183.

## 2026-12-11 — comp_tran_ref_3d_l120 on BiP64x64-1500x1500: bit for bit on 1 and 4 ranks

The 3D version of the composite transport reference case: 120 levels to 40 km, an f-plane at 25°N, 235°E,
SOCRATES radiation, geostrophic and vertical-advection forcing, theta relaxation, and the rce dynamics (native
W2 wind transport, Leonard term, outer Smagorinsky). Made with `make_rose_stem_atm_case.py` (2 steps, XIOS
diagnostics off); the Fortran runs in about 40 s on 4 ranks.

Ported or fixed:
- **f-plane Coriolis.** The port built the Coriolis matrix with the sphere's rotation vector on every mesh. On a
  planar mesh that turns the planar x, y, z into a meaningless latitude and longitude. The Fortran uses
  `rotation_vector_fplane`, (0, 2Ω cos f_lat, 2Ω sin f_lat), everywhere. No earlier 3D planar case rotated (rce
  has `rotating=.false.`), so this never showed. The kernel now takes `f_lat` and has a planar branch.
- **`cloud_representation='liquid_and_ice'`** in `rad_cloud_alg`: the default branch, where the radiative cloud
  fraction is the area fraction and the convective cloud fraction is zero.
- **`nl_bl_levels >= bl_levels`** in `bdy_expl2` (120 levels put 6 km above `bl_levels`=69). This also fixes
  `zmaxt_for_dsc`, which is 3000 m there, not 2500 m.
- **`rh_crit`**: the namelist gives 70 values for 120 levels. The port read past the end of its list; the Fortran
  array has `number_of_layers` values, padded with rmdi.
- **`jules_exp` stencil depth**: 0 unless `buddy_sea` is on (`jules_exp_alg`). The port always used depth 1,
  which gave the kernel a 3x3 stencil (every earlier 3D case had buddy_sea on).
- **Horizontal SL column limit** raised from 96 to 256 points (121 here).

Found with a 1-rank, 1-step kernel capture (`capture_atm.sh` with `KCAP_CALLS=1`, 3.8 GB). Once the physics
matched up to `bl_imp_du`, its input wind differed. Paired 4-rank debug runs with single forcings turned off
showed the transported wind already differed before transport began, whatever the physics did. It is the
mass-matrix solve of the explicit dynamics forcing, which led to Coriolis.

**Checks:** 1 rank 1 step and 4 ranks 2 steps match the Fortran's checksums; full suite 374/374 (`thr`), `rsolver64` 183/183. Test
`regression_atm_bip_comp_tran_3d` (4 ranks, 2 steps).

## 2026-12-11 — GLOMAP dust: the UKCA aerosol step matches the Fortran kernel by kernel

The case glob-gal10-glomap (nwp_gal10 at C12 with `aerosol='um'`, `glomap_mode='dust_and_clim'`, an analytic start
and RADAER off; 4 steps) needs the GLOMAP climatology, the two-mode insoluble dust, and the UKCA aerosol step that
transports and processes the dust once a step. The Fortran's captures of all 43 kernel call sites now match,
`aerosol_ukca` and `glomap_aerosol` included, 4 calls each.

Ported or fixed:
- **UKCA, translated.** `physics/ukca/f2c` translates the UKCA step from `aerosol_ukca_code` down: the set-up
  (`aerosol_ukca_dust_only_init`, `ukca_setup`, the field and emission lists), `ukca_step_control` and `ukca_main1`,
  GLOMAP-mode aerosol (`aero_ctl`), dust emissions, dry deposition and sedimentation, and the boundary-layer tracer
  mixing that UKCA calls back into LFRic (`bl_tracer_mix`, then `tr_mix` and `imp_mix`). That is 172 files, with no
  construct the translator does not know. The translator gained WHERE, array constructors into sections, component
  sections of derived-type arrays, vector subscripts, `reshape`, character arrays and substrings, rank 5, SAVE
  locals, scalar and optional pointer and allocatable dummies, procedure pointers (dispatched by name), and
  generic interfaces chosen by rank and type. It uses the existing JULES and UM mirror headers, and names what
  they lack. `ukca/hand/reapply.py` holds the few hand fixes.
- **`um_ukca_init`** for dust_and_clim (`ukca/um_ukca_init.cpp`): the chemistry time step, then the dust-only
  set-up, after um_physics_init's planet constants and GLOMAP climatology set-up. It checks that convection's
  plume-scavenging tracer list (`um/ukca_scavenging_mod`) is UKCA's.
- **Optional arguments passed on.** An absent optional array dummy passed to another routine arrived present
  (an empty view), so `ukca_step` took a branch the Fortran skips. Absent now stays absent.
- **Zero-size arrays.** Fortran gives `lo:hi` with `hi < lo` no elements. The port's arrays took the negative
  extent as a size (`std::vector` length error in `ukca_main1`).
- **`um_sizes_init(ncells)`** before the kernel: UKCA's BL mixing loops over `pdims`, which was a single column.
  The loop never ended.
- `l_urban2t` in the JULES surface mirror (which UKCA reads) had been made to refuse true; urban2t is ported.

The kernel matrix is 844 of 844. The site generator (`tools/gen_atm_sites.py`) now reads a global capture: it
scales counts per cell to the SCMs' 2x2 and skips fields of shared dofs. That prepares the model's wiring, which
comes next: the aerosol and chemistry field set-up, `locate_tropopause`, `glomap_aerosol` and `strat_aerosol` in
slow physics, `lsp_prognostic_tnuc` before microphysics, `aerosol_ukca` at the end of the step, and transport of
the four dust tracers.

**Checks:** full suite 374/374 (`thr`), `rsolver64` 183/183.

## 2026-12-11 — GLOMAP dust in gungho_model: every call matches the Fortran in the model

`regression_atm_glob_gal10_glomap` (1 rank, 4 steps) runs the GLOMAP dust case through gungho_model, and is bit for
bit with the Fortran: all checksums and the 29 min/max lines of each step. The checksums alone don't test UKCA:
with the `aerosol_ukca` call skipped they are unchanged, since the dust doesn't feed back on the dynamics at
these settings (RADAER off). So the test was backed by capturing every kernel call inside the model run
(`LFRIC_KCAP_DIR`, steps 1 to 4) and comparing with the Fortran's captures. All 270 calls are identical, inputs and
outputs. The only differences are in jules_exp's stencil dofmap entries, which were already there and are harmless.

Wired into the model:
- **Field set-up.** The `init_*_fields` rows for the aerosol chain (UKCA, then climatology or dust_and_clim, then
  RADAER) and for murk, the GLOMAP mode and the chemistry scheme. 5 new sites, 78 layout rows and 109 chemistry
  init rows are merged into `atm_sites.inc`, the generator's new output.
- **Slow physics:** `locate_tropopause`, `glomap_aerosol` (on radiation-aerosol steps), and `strat_aerosol`.
  `lsp_prognostic_tnuc` runs before microphysics when `prog_tnuc` is set.
- **`aerosol_ukca` at the end of the step**, after `map_physics_fields` in both steppers. It covers the model date
  and day number, the scalar gas constants, and the geometry `aerosol_ukca_alg` gets:
  - latitude and longitude at W3;
  - `cell_area`: `calc_da_msl_proj`, the top-face area scaled to sea level by the extrusion's planet radius;
  - `detj_shifted`: `get_detj_at_w3_fv` on the shifted mesh, the diagonal of its W3 mass matrix.
- **`wspd10m`** from `bl_imp_alg`: with glomap_mode ukca or dust_and_clim (and XIOS) on the last outer iteration, the
  10 m wind on W2 goes through `map_physics_winds`. On the 2D mesh that uses the prime mesh's coordinates
  (`get_coordinates`), so it is the bottom layer's 3D mapping. Before this, UKCA's dust emission saw a zero wind.
- **Transport** of the four dust tracers (`n_acc_ins`, `acc_ins_du`, `n_cor_ins`, `cor_ins_du`).
  `glomap_mode='ukca'` and the murk prognostic refuse.
- The translator falls back to the hand-written UM and JULES mirror headers when a module is mirrored there
  (pftparm, nvegparm, theta_field_sizes). Before this, `pft_sparm` read an empty copy and crashed.


**Checks:** full suite 375/375 (`thr`), `rsolver64` 183/183; kernel matrix 844/844.

## 2026-12-11 — A list of defects in the Fortran, to report

`UPSTREAM_ISSUES.md` now collects every defect in the Fortran that turned up during the port, to pass on to the
Met Office:
- the 23 findings from the dynamics stages;
- the new 10 m wind finding (UKCA sees zero wind without XIOS);
- 11 more confirmed by checking the source. Most came from the agents' unverified notes of 2026-12-06 and from
  comments in the port.

The new ones include:
- unset runoff at land-ice points in JULES `hydrol`;
- a missing `da8` reset in CASIM;
- out-of-bounds diagnostic reads in CASIM activation;
- `urbanz0` returning without setting `zth`;
- a zero-effect `rftransfer` update in `lsp_tidy`;
- copy-paste slips in CASIM and the BL.

Seven claims were refuted on checking. The file says how each entry was verified, and it is the place to add
new ones as they turn up.

## 2026-12-11 — Full UKCA in gungho_model: glob-gal10-ukca bit for bit

A new case, `glob-gal10-ukca`, is nwp_gal10 at C12 with the suite's ukca opt: `glomap_mode='ukca'` (7-mode
GLOMAP, SUBCOCSSDU_7mode), `chem_scheme='offline_ox'`, GC5 emissions, 4 steps with a one-hour chemistry step.
`regression_atm_glob_gal10_ukca` (1 rank) is bit for bit with the Fortran. The run was also captured kernel by
kernel (`LFRIC_KCAP_DIR`, `LFRIC_KCAP_CALLS=1,2,3,4`) and compared with `compare_captures.py --all`: all 135
calls the port captures are identical, inputs and outputs, apart from jules_exp's stencil-dofmap padding. The
Fortran's other 6 captures are orographic_drag and profile_interp, which the port runs without the capture hook.

**The kernels** (commit 25c311c): `aerosol_ukca` and `conv_gr` pass 4 of 4 on the case. The kernel matrix passes
on glob-gal10-ukca (141 calls) and glob-gal10-glomap (145 calls). The translator (`physics/ukca/f2c`) needed:
- character `SELECT CASE` compared blank-padded (`fstreq`); before this, every tracer name failed to match and
  the tracers went NaN;
- `DATA` statements in every form (implied do, several targets, repeat counts), emitted as a one-time fill.
  Before this they were dropped, which left `ukca_impc_scav`'s collision tables NaN (a segfault on an INT_MIN index);
- initialised local arrays, which Fortran saves implicitly (`dif(5)` in the dry deposition gave a NaN `r_stom`);
- integer MATMUL, iand/ior, minloc, reshape and spread, GOTO and internal procedures;
- one hand fix for `sfmin` in `asad_cinit`: the reference build folds `10.0**(INT(LOG10(TINY(1.0)))+1)` exactly
  to 1e-306 at compile time.

The UKCA set-up also needed the JULES initialisation (surface types, sea ice, vegetation, snow, urban, the PFT
tables), which sets `n_land_tile` and `l_spec_veg_z0`, and the planet radius (`init_radius`), without which
`r_theta_levels` was garbage.

**Tools for finding the first difference inside a routine.** `F2C_DUMP=r1,r2` makes the translator write each
named routine's arguments on entry and exit (and `F2C_PROBES` adds values at given lines) to `$F2C_DBG_FILE`.
`reference/scripts/build_lfric_atm_dbg.sh` builds a Fortran with the same dumps (`reference/kcap/dbg`), and
`compare_dbg.py` reports the first record that differs.

**Into the model:**
- `aerosol='um'` with `glomap_mode='ukca'`, and `chemistry='um'` with `chem_scheme='offline_ox'`, are accepted;
  `aerosol_ukca` runs at the end of the step for both GLOMAP modes.
- `init_chemistry_fields`' conditions (`chem_scheme == chem_scheme_a .or. ...`) are evaluated for offline_ox
  (strattrop and the rest still refuse).
- 32 layout rows from the UKCA capture: the chemistry, precursor, nucleation-mode and emission fields are
  allocated with UKCA (they are empty in every other case), and `store.allocated` says when.
- Transport, in create_physics_prognostics' order: H2O2, the six precursors (DMS, SO2, H2SO4, DMSO, monoterpene,
  secondary organic), then the 24 mode tracers. The offline oxidants O3, NO3, OH and HO2 are not advected, as in
  the Fortran.
- `glue_conv_6a`'s tracer step limiter (lines 4302-4309): convection's negative tracer increments now shorten the
  step as the Fortran does. No earlier case reached that branch.

**Checks:** full suite 376/376 (`thr`), `rsolver64` 183/183.

## 2026-12-11 — CASIM with GLOMAP aerosol and ARG activation: glob-gal10-casim-ukca bit for bit

A new case, `glob-gal10-casim-ukca` (`make_glob_cases.sh gal10-casim-ukca`), is glob-gal10-ukca with CASIM
microphysics fed by the GLOMAP modes: `casim_activation='arg'` (`casim_iopt_act` = Abdul-Razzak and Ghan),
soluble and insoluble aerosol modes, `l_ukca_aerosol`, and RADAER off. `regression_atm_glob_gal10_casim_ukca`
(1 rank, 4 steps) is bit for bit with the Fortran. Captured in the model and compared with `compare_captures.py
--all`, all 138 calls the port captures are identical apart from jules_exp's stencil-dofmap padding.

**Ported, guided by the case's gcov coverage:**
- CASIM `aerosol_routines`: `examine_aerosol` (without aerosol processing, which refuses), `AbdulRazzakGhan2000`
  (without already-activated aerosol), `moment_logn`, `upperpartial_moment_logn`,
  `invert_partial_moment_betterapprox`, `normal_quantile`.
- CASIM `activate`, case 3 (ARG): the activated number per mode and the activated mass from the partial moments;
  `Dv_mean` from `shipway_constants` (it is called for every activation, not only Shipway's).
- `micro_main` with aerosol: the aerosol fields and tendencies are allocated and copied by index, and
  `microphysics_common` adds the aerosol increments. Aerosol processing (`l_process`) still refuses.
- The casim kernel's GLOMAP block: `casim_ukca_tracer_column` and `aerosol_extract_convert` (masses, numbers via
  the air number density, and the soluble modes' hygroscopicity).
- `casim_arg_act` (new kernel): `examine_ukca_aerosol_column` and `activate_column_ukca`
  (`physics/casim/casim_ukca_aerosol.cpp`), with `w + wvarfac*sqrt(wvar)` clamped to [0.01, 4] m/s.
- A kcap runner for `casim_conv_inc` (the model applies it inline).

**Into the model:** `casim_activate_alg` calls `casim_arg_act` after the step (with the end-of-step exner, as
`casim_ice_act`). It needs two copies taken at the start of the last outer iteration's fast physics:
`cf_liq_pre_fast` (the liquid cloud fraction) and `m_cl_pre_fast` (the Fortran's `mr_after_adv(imr_cl)`, the liquid
cloud after transport). The first attempt copied the store's mixing ratios before `fast_physics` imports them from
the model, so `m_cl_pre_fast` held the previous phase's values; the in-model capture showed it at once.

**Namelist defaults:** this case's `&microphysics` leaves out `casim_cdnc_opt` and `prog_tnuc`. The Fortran
keeps `emdi` and `.false.`; the port now does the same instead of stopping.

**Possible upstream defect** (UPSTREAM_ISSUES N13): `aerosol_extract_convert` sets an empty mode's hygroscopicity
to `rmdi`, but tests the Aitken mode's volume and the other modes' unnormalised hygroscopicity, so the thresholds
differ by orders of magnitude.

**Checks:** `kcap_casim`, `kcap_casim_arg_act` and `kcap_casim_conv_inc` on the case, 4 of 4 each (now in ctest);
full suite 380/380 (`thr`), `rsolver64` 186/186.

## 2026-12-12 — Stochastic physics (SPT and SKEB): glob-gal10-stph bit for bit on 1 and 6 ranks

A new case, `glob-gal10-stph` (`make_glob_cases.sh gal10-stph`), is nwp_gal10 at C12 with 70 levels to 40 km and the
climate suites' `lowres_stp` stochastic settings: SPT with MSE and moisture conservation, the CFL limit and 3
smoothing passes; SKEB with the 'fd' options, convective dissipation with its modulation, and 3 smoothing passes;
`stph_n_min=20`, `stph_n_max=22`. `regression_atm_glob_gal10_stph` (1 rank, 4 steps) and
`regression_atm_glob_gal10_stph_np6` (6 ranks, against a 6-rank Fortran run in `glob-gal10-stph-np6`) are bit for bit.
A control run with SPT and SKEB off differs from the reference, so the checksums do depend on the new code.

**Capture tooling:** `patch_psy.py` now patches the kernels under `kernel/stph`, skips comment lines inside a
continued call, reads loop bounds such as `mesh%get_last_edge_cell()`, and records stencil dofmaps and sizes
(`X_stencil_dofmap(:,:,cell)`) as whole arrays. `kcap::Context` gains the capture directory, so a runner can read a
second capture (spectral_2_cs rebuilds `Pnm_star` from rand_seed's latitude).

**The random numbers:** gfortran's `random_seed(put=)` loads the eight int32 values into the xoshiro256** state in
reverse order. `GfortranRandom` had them in forward order, which only mattered for seeds whose values differ (the
seed generator's). The seed itself (`random_seed_gen_alg`, from the start date plus one hour and the ensemble
member) and the power laws match the captured coefficients.

**Ported:** the stph kernels (`physics/stph`: spectral_2_cs, get_Pnm_star, the SPT caps, smoothing and moisture
conservation, SKEB's conv_disp, vort_div, biharm_diss, durot, dudiv, levels_cap, enforce_crit and
enforce_upper_bound), with kcap runners for the 13 the case calls; and the algorithm (`stochastic_physics.cpp`):
the seed and power laws at start-up, the lat/lon, Pnm table, rmultiplicities, dx and panel_id on first use, the
forcing pattern (AR(1) coefficients, vertical phase shift, spectral_2_cs over the owned cells), spt_main and
skeb_main, and the increments kept from the first outer iteration and added at every one. `dmv_mphys` is created
when stochastic physics is on, since SPT reads it.

**MPI:** the first 6-rank run crashed: the 2D lat/lon loop ran to `ncells_2d_with_ghost`, past the cells the
dofmaps cover. It now runs over the physics' cells, as the W3 geometry does.

**Upstream defects:** N14 (Confirmed): `Pnm_star` has one value per cell too few, so every owned cell but the last
gets `P(n_max,n_max) = 1/sqrt(4 pi)` and the result depends on the decomposition (1 and 6 ranks differ). N15: the
moisture-conservation invoke swaps `dz_wth` and `rho_in_wth` (rounding only).

## 2026-12-12 — ral4 on the rotated-pole SE-UK limited area: lam-ral4-seuk bit for bit, with blpert

Roadmap item 9 (Tier C), as far as it goes without Met Office files. The cases are made by `make_glob_cases.sh`
(`ral4-seuk`, `ral4-seuk-nobl`, `ral4-seuk-blpert`) from the rose-stem task on the seuk_MG mesh, which
`make_rose_stem_mesh.sh` now generates: a 64x64 lon-lat mesh with a rotated pole and a four-level multigrid chain,
an analytic start (specified profiles, flat orography and radiation) and analytic LBCs. Each is a regression test
against the Fortran, 4 steps of 60 s, every checksum identical.

What the limited area needed, in the order the one-step debug log first differed:
- **Coordinates.** chi on a lon-lat mesh is (lon, lat, height) interpolated from the vertices after inverting the
  pole rotation (`assign_coordinate_lonlatz`). `column_centre`, the transport's `native_jacobian`, the field
  statistics and the latitude for physics and stochastic physics go through `chi2llr`, which has a lon-lat branch.
- **W2 mass matrix.** On a non-periodic mesh `get_mass_matrix_fv/_fe` lump each row of the W2 and W2h mass
  matrices onto the diagonal in cells at the mesh's edge (`edge_lump_w2_mass_matrix_kernel`, where the CROSS2D
  stencil has a branch of size 1). Without it the initial winds differed.
- **Horizontal SL** takes the cubed-sphere kernels only on a periodic sphere; a LAM uses the planar (W2h) ones.
- **Native W2 wind transport on the sphere** transports chi1 and chi2 sampled to W3, samples them back to W2 with
  the rmultiplicity, and applies `apply_wind_metrics` in its spherical, not-periodic branch (a rotation matrix from
  the departure and arrival longitudes and latitudes).
- **LBC right-hand side.** `calc_rhs_lbc` uses the SI W2 matrix: the lagged mass matrix plus
  `-tau_u*dt` times the Coriolis operator when rotating. The port refused rotating LAMs; this replaces the refusal.
- **Blending-zone overwrites.** The transport's end-of-step routines overwrite the rim with the start-of-step field
  to `transport_boundary_depth` at the final split step (`transport_overwrite_freq='final'`), with the threshold
  `rim_width - depth + epsilon` against the onion layers (copied to the shifted mesh where needed).
  `calc_phys_predictors` overwrites u_star and theta_star with the LBC fields to the same depth. That was the last
  difference (dtheta fast).
- **Boundary-layer perturbations (blpert).** `blpert_main_alg`: an edge mask on the `blpert_mesh_name` level of the
  multigrid chain (create_edge_mask, then onion propagation clipped at 1), one random number per coarse cell drawn
  for the whole global mesh in order of global id from the stochastic-physics stream (seeded from the date with
  ensemble number 0 when neither SPT nor SKEB is on), prolonged to the prime mesh at the lowest order, then
  `blpert_update_rand_kernel` and `blpert_increment_kernel`, every outer iteration. `bl_imp_alg` makes
  `theta_star_surf` and `qv_star_surf` (`bl_imp_diag_kernel`) for it at every outer iteration.

`lam-ral4-seuk` itself never switches blpert on (the surface is cooler than the air, so `theta_star_surf` is zero
everywhere and no column is cumulus), and its checksums equal the `-nobl` case's. `lam-ral4-seuk-blpert` sets the
surface tiles to 306-308 K and `blpert_noncumulus_points`, so 3840 of the 4096 columns (those within 24 cells of the
edge) are perturbed at every outer iteration; it too is bit for bit.

Still refused: stretched meshes, LBCs from file, method-of-lines transport on a limited area, and the axial angular
momentum (conservation diagnostics) on lon-lat coordinates. Found on the way and recorded as UPSTREAM_ISSUES N16:
the missing equatorial latitude is converted to radians before the missing-data test, so the Fortran sets
`to_stretch` on this mesh (no effect on a LAM).

## 2026-12-12 — ral4 with TR-BDF2 and ral_dev on the SE-UK limited area; method-of-lines transport on a LAM

Three more of the rose-stem LAM tasks on seuk_MG (made by `make_glob_cases.sh <task>`, as `lam-<task>`, with the
analytic start and LBCs of `lam-ral4-seuk`).

**`lam-ral4-tr_bdf2-seuk`, bit for bit** (`regression_atm_lam_ral4_tr_bdf2_seuk`). The TR-BDF2 stepper on a limited
area:
- `calc_rhs_lbc` takes the stage's `tau_r*dt`: `tau_r*dt` for the semi-implicit stepper, `2*gamma*dt` for the TR
  stage, `dt` for BDF2. The LBC right-hand side is made at the first inner iteration of the first outer iteration of
  each stage, from the stage's own `rho_at_u` and SI W2 matrix, and added (then masked) after the advection sum.
- Only the BDF2 stage blends the LBCs, after the solve and the exner update, at inner iteration
  `inner_iterations_bdf2(outer_iterations)` (as written: UPSTREAM_ISSUES N17).
- `tau_r` is read from the namelist only for the semi-implicit stepper.

**`lam-ral_dev-seuk`, bit for bit** (`regression_atm_lam_ral_dev_seuk`). It needed:
- the Kprof boundary layer's `blending_kprof='blend_cth_shcu_only'`: `bdy_expl2` finds the cloud top of cumulus
  above the mixed layer from `cf_bulk` (`cumulus_cth`), and `ex_coef` uses it, where it is below
  `shallow_cu_maxtop`, as the blending's length scale in place of `zhpar`, takes the Smagorinsky length as the
  background turbulence length where it is smaller than `lambda_min`, and blends as `blend_gridindep_fa` does;
- Smagorinsky mixing at the end of the step with the UM boundary layer (`smagorinsky_placement='end'`): the shear
  is computed for it in the boundary layer, and `smagorinsky_alg` adds its theta and wind increments (moisture is
  updated inside).

**Method-of-lines transport on a limited area** (`lam-ral4_mixmol-seuk`): the stage (one cell deep) and substep
(`transport_boundary_depth`) overwrites of the blending zone in `mol_conservative`, `mol_advective` (Wtheta and the
wind's W3 components) and `mol_consistent`, and `transport_overwrite_freq='split_step'`, where every end-of-step
routine overwrites from the split step's input and the flux precomputations overwrite each step's reference mass.
The end-of-step overwrite now takes the split step's input as well as the field at the start of the step.

A namelist bug found on the way: `blending_weights=7*1.0,0.8,0.6,0.2` was read element by element with `stod`, so
`7*1.0` became one weight of 7 and the rim was 4 cells instead of 10. The overwrites then covered the whole domain
and the wind did not move. `blending_weights`, `blending_weights_w2v` and `min_value` now use `get_real_list`, and
the `inner_iterations_*` lists a new `get_int_list`, both of which expand repeat counts. No earlier case used a
repeat count in those lists.

`lam-ral4_mixmol-seuk` is **not yet bit for bit**, and has no test. Two differences remain open:
- The block GCR mixed solver on a limited area differs from the Fortran in its first iteration (the final residual
  in the fifth digit), also on `lam-ral4-seuk` with only `si_method='block_gcr'` changed. The right-hand side, the
  initial errors and the preconditioner agree (prec_only is bit for bit). The mixed operator's masks have almost no
  effect on the difference. Each piece of the operator and of `block_gcr_solve` reads the same as the Fortran. The
  case script now gives mixmol `si_method='prec_only'`, as the other LAM tasks have.
- With prec_only, the wind's advection increment differs at the first transport (its minimum in the eighth digit),
  in the interior: switching off any one of the new overwrites does not change it. This is the first LAM case that
  transports the wind as W3 components (the others use native W2 wind transport); the lon-lat branches of
  `dg_convert_hdiv_native` and `project_ws_to_w2_operator` read the same as the Fortran.
Finding either needs field dumps from an instrumented Fortran.

Probed and still refused: `lam-ral4_ens-seuk` (the random-parameters scheme, `stph_rp_main_alg`) and
`lam-3dte-seuk` (the HoC boundary layer with the 3D turbulent kinetic energy, `blending_hoc='3dte_mk1'`).

## 2026-12-12 — Random parameters (RP2b): lam-ral4_ens-seuk bit for bit

`atm_lam_ral4_ens_seuk` (1 rank, 4 steps) runs ral4 on the SE-UK limited area with `use_random_parameters`, and
matches the Fortran bit for bit. The perturbed values logged at debug level (`stph_rp_main: ...`) match too.

**The scheme** (`stochastic_physics.cpp`):
- `random_parameters_module_init` is um_physics_init's part. It switches on `l_rp2` with the RP2b scheme and fills
  stochastic_physics_run_mod's (min, value, max) arrays and per-pft arrays from the namelist.
- `stph_rp_init_alg`: 14 random values in [-1, 1) from the first `rp_ran_max` draws after the seed is put. The seed
  is then put again for the time steps, so the boundary-layer perturbations draw the same numbers as without the
  scheme.
- `stph_rp_main_alg` runs before each time step whose lead time is a multiple of `rp_callfreq`. It draws
  `rp_ran_max` numbers from the shared stream, steps each random value (`stph_time_corr_pert_alg`, reflected at
  ±1), maps it between the parameter's minimum and maximum (`rp_update_alg`), and rescales the leaf area index.
- The `_rp` arrays are set whole to the perturbed value, as the Fortran does (N19).

**The consumers** read the perturbed values:
- **Boundary layer:**
  - `ex_coef`: g0 with `a_ri`/`b_ri`, ritrans, lambda_min, `subb`/`subc` from `cbl_mix_fac_rp`, ricrit, and
    par_mezcla in the asymptotic length;
  - `excf_nl_9c`: `a_ent_1`, `g1`, `a_ent_shr`;
  - `bdy_expl2`: the Smagorinsky coefficient, par_mezcla in the drainage-flow branch, and `orog_drag_param` in the
    form drag.
- **Microphysics:**
  - `lspcon`: `m_ci` and `x1r`;
  - the `ls_ppn` recompute test;
  - `mp_czero` in `bm_calc_tau` and `mphys_turb_gen`;
  - CASIM activation: `ndrop_surf`.
- **JULES:**
  - both albpft ports: alnir/alpar/omega/omnir;
  - `physiol`: `lai_pft_soil_evap`;
  - `sparm`: `z0v` and the soil `z0` on every land point;
  - `jules_land_sf_explicit`: `z0h_z0m`.
- Values that are module variables in the Fortran (`mp_czero`, `orog_drag_param`, the pftparm albedos) are taken as
  locals at the point of use. Each Fortran routine overwrites the module value before use, and the port's kernels
  reread the pftparm namelists on every call.

**Upstream:**
- **N18:** `x1r_rp` and `zhloc_depth_fac_rp` are never set, so RP2b sets `x1r = rmdi`. This has no effect here:
  the run is unchanged with or without the overwrite.
- **N19:** the whole-array assignments collapse (min, max).
- **N20:** `ndrop_surf_rp` is undefined without `droplet_tpr` (the port refuses that case).
- **N21:** the first call divides the leaf area index by a multiplier that was never applied.

**Pitfall:** `probe_port_case.sh` ran the port without `--reference-order`, unlike the tests. Without it the
summation order differs, so a probe's checksums can't be compared with the Fortran's. That cost a long bisection:
the frozen-perturbation variants seemed to differ even with the scheme switched off. The probe now passes the flag.
A useful by-product: with every perturbation frozen at its namelist value and `cbl_mix_fac = 0`, the Fortran with
random parameters reproduces the plain ral4 checksums exactly. That is how N18 was shown to have no effect.

Not ported: `rp_cycle_in`/`rp_cycle_out` (reading and writing the random state), `l_urban2t` (`z0_urban_mult`),
MORUSES with RP, and the UKCA copy of sparm with RP.

## 2026-12-12 — 3dte on the SE-UK limited area: lam-3dte-seuk bit for bit

The 3dte configuration on the rotated-pole seuk_MG mesh (analytic start, analytic LBCs) now matches the Fortran's
checksums exactly, and is the test `atm_lam_3dte_seuk`. It brought in a whole new boundary-layer path:

- **HoC boundary layer** (`bl_scheme='HoC'`, `bdy_tke='my3'`): `bl_hoc_exp_code` and its call tree (the
  Mellor-Yamada `mym_*` chain, `bl_diags`, `tr_mix`, …) were translated with a copy of the f2c translator into
  `port/src/physics/hoc` (35 routines, plus hand fixes in `hand/reapply.py`). `bl_hoc_exp_du` is a hand port that
  calls the translated `mym_ex_flux_uv`. `interp_edge` (the W3-to-W2 copies of `rhokm`, `wetrho` and
  `surf_interp`) is a new kernel; it finds its fields by name from the record, since the capture holds another call
  site. The algorithm (`bl_hoc_exp_alg`) builds `rhogam_w2` and the form-drag stress on W2 with `set_wind` and the
  face areas.
- **Smith cloud scheme**: the `smith` kernel in the cloud step, and the `ls_arcld` branch of `bl_imp2` on the last
  outer iteration. `ls_arcld` reads the module bounds, so with Smith `bl_imp2` runs every column in one chunk.
- **Turbulence fields transported** with `adv_turb_field`: `tke_bl`, `tsq_bl`, `qsq_bl` (positive) and `cov_bl`
  (general) in the last-tracer collections.
- **Leonard term with `leonard_tke`**: the momentum coefficient from the BL averaged to the shifted mesh's W2H
  faces, the heat one scaled, both by `leonard_kl`.
- Mirrors: the HoC options of `blayer`/`mym_option_mod`, `cloud_area`, the 3D Smagorinsky sub-filters, `formdrag`,
  `planet_radius` for `bl_hoc_exp` (`dw_bl` was rmdi without it).

All 34 captured call types of the case replay bit for bit with `kcap_tests`. No new upstream defects:
`xx_cos_theta_latitude` is passed to `ls_arcld` unset, but it is not read.

## 2026-12-12 — ral4-2T: the SE-UK limited area on 8 ranks (open)

`lam-ral4-2T-seuk` is the rose-stem `ral4-2T-seuk_MG` task: ral4-seuk's configuration on 8 ranks with 2 threads.
The Fortran reference was made on 8 ranks × 2 threads (`run_atm.sh lam-ral4-2T-seuk "" 8` with
`OMP_NUM_THREADS=2`). The Fortran's checksums depend on the decomposition (they differ from the 1-rank case near
the 9th digit), but not on the thread count.

The port on 8 ranks is **not yet bit for bit**, and the case has no test:
- One step on 8 ranks matches exactly, with or without stochastic physics.
- Over 2 and 4 steps it departs in step 1's second outer iteration. Each of radiation, the Leonard term and
  Smagorinsky mixing switched off on its own gives an exact match on 8 ranks over 2 steps, so the cause is a
  last-bit difference that only matters with all three on.
- The first owned-cell difference is `theta_latest` at cells near the partition edge in the boundary layer's
  second outer iteration. Before it, the W2 input `u_physics_star` (= `u_latest`/dA) differs at a few annexed faces
  (face 2 of owned cells next to the halo).

Found and fixed on the way, both about LFRic's halo exchanges, which also overwrite annexed dofs (faces of owned
cells owned by the neighbouring rank) with the owning rank's value:
- `dA` (calc_dA_at_w2, looped to the depth-1 halo, last writer wins) is exchanged in the Fortran by the first loop
  that reads it into the halo (`sample_initial_u` or the first wind transport). The physics' copy now takes the
  exchanged values (`AtmPhysics::da_now`), except in the first step's slow physics, before that transport.
- `u_physics` is exchanged by the Smagorinsky shear's stencil, and the physics now copies it after the shear.
Both made the captured `dA` and `u_physics` identical to the Fortran's on 8 ranks, but they did not change the
checksums.

Tooling: the port's kernel capture (`LFRIC_KCAP_DIR`) names files `<key>_<n>_r<rank>_*.bin` on several ranks, as
the Fortran capture does; `compare_captures.py --rank R`; `capture_atm.sh` takes `KCAP_KERNELS`. The two codes lay out
a rank's halo differently: owned cells come first and in the same order, so cell-contiguous fields compare on the
owned prefix, and W2 fields only through the dofmaps.

Trial exchanges in the port, one at a time over 2 steps on 8 ranks (reference theta `42227207F79EF161`, port
`…C481`): exchanging `u_star`, `u_inc_leonard`, the slow-physics `du`, the Smagorinsky `du`, or the W2 blending and
LBC masks changed nothing. Only exchanging the model `u` before `map_physics_winds` changed the result (to `…F20A`),
so the annexed values of the model `u` (and the W2 `dissip` that `diss_u`/`diss_v` come from) are the best lead.
In step 1 the fields that differ first, at partition-edge cells, are ones the checksums don't cover: `diss_u`,
`diss_v`, `u_in_w3`/`v_in_w3`, `mr_n` and the tile temperatures.

Next: find where the Fortran's annexed `u` values at step end come from (the end-of-step `u` update, or the
dissipation's W2→W3 conversion), with a rank-aware `f2c_dbg` dump of `u` at one annexed face.

## 2026-12-12 — mixmol: lam-ral4_mixmol-seuk bit for bit

`atm_lam_ral4_mixmol_seuk` (1 rank, 4 steps, `si_method='prec_only'`) runs ral4 on the SE-UK limited area with
method-of-lines transport, and matches the Fortran bit for bit.

The wind's advection increment differed because of the horizontal reconstruction's coefficients
(`poly2d_flux_coeffs`, and the three other coefficient kernels `poly1d_flux_coeffs`, `poly1d_advective_coeffs` and
`poly2d_advective_coeffs`). They convert the stencil's coordinates to Cartesian with `chir2xyz`, and the port's
version for these kernels knew only Cartesian coordinates and the cubed sphere. On a limited area on the sphere the
coordinates are longitude, latitude and radius, which the Fortran converts with `llr2xyz` and the rotation. The port
treated them as the cubed sphere's alpha and beta, which moved the coefficients by about 1e-6. The kernels now carry
the whole `ChiTransform` and use the general `coords::chir2xyz`. Only the method-of-lines transport on a LAM used
these kernels; the cubed-sphere cases are unchanged.

Found by bisecting from `lam-ral4-seuk` (bit for bit): `coord_space='Wchi'` with `coord_order=1` and W3-component
wind transport each still matched, and mixmol's whole transport scheme block did not. The transport capture build
(`install/lfric_atm.capture-tr`, re-patched with `poly2d_reconstruction`, `poly1d_vert_w3_reconstruction` and the
`w3h`/`w3v` advective updates) and the port's `LFRIC_TRDUMP` dumps of the same calls then showed equal inputs and
different `flux_coeffs`.

**Block GCR on a LAM now matches too.** `lam-ral4-seuk` with `si_method='block_gcr'` and mixmol with it are bit
for bit over 4 steps, so a fix made since that difference was found also cleared it (it was not tracked down
further). The case now uses rose-stem's mixed-solver settings (`block_gcr`, `monitor_convergence=.true.`):
`make_glob_cases.sh` no longer overrides them, and the Fortran reference was made again with them.

## 2026-12-13 — A variable-resolution limited area: lam-ral4-var_seuk bit for bit

The rose-stem ukv task's mesh (`ukv_MG`, inflation-stretched, 960 x 1024 cells) is far too big to run here, so
`atm_lam_ral4_var_seuk` tests the same kind of mesh at seuk's size: rose-stem's `var_seuk` mesh (64 x 64, rotated,
`stretch_function='inflation'`), generated with seuk_MG's multigrid chain (64/32/16/8) and LBC mesh added (rose-stem's
own var_seuk mesh has neither; it serves um2lfric). The case is lam-ral4-seuk with only `file_prefix` changed. The
port matched the Fortran on the first run: the planar inflation stretch lives only in the mesh's coordinates.
`make_glob_cases.sh ral4-var_seuk` remakes the case from lam-ral4-seuk and `reference/mesh-var_seuk`.

## 2026-12-13 — StratTrop chemistry: blocked on an analytic start

The rose-stem StratTrop tasks (`chemistry` opt) need FastJX spectral files, a chemistry start dump and updating
emission ancillaries, none of which are here. Prescribed photolysis (`photol_scheme='prescribed'`) avoids the
spectral files, and the StratTrop tracers get fixed values on an analytic start, but the twelve StratTrop emission
fields do not, so the Fortran reads uninitialised memory and stops (UPSTREAM_ISSUES N72). `make_glob_cases.sh
gal10-strattrop` makes the case; it has no reference. Going on needs either setting those fields in the reference
Fortran (a local patch to the reference) or the emission ancillaries (item 10).

## 2026-12-13 — ral4-2T: the SE-UK limited area on 8 ranks, bit for bit

`atm_lam_ral4_2T_seuk` (8 ranks, 2 threads, 4 steps) now matches the Fortran bit for bit.

The first difference was not in a step at all but in the analytic LBC fields, made once at initialisation. The
Fortran's `init_lbcs_analytic_alg` forms `lbc_u = u * w2_lbc_mask` and `boundary_u_driving = u * w2_boundary_mask`
over the annexed dofs right after the wind is initialised, while `u` is still dirty, so the annexed dofs keep this
rank's own values from the projection solve. The port initialised the physics first, and the physics' first
`map_physics_fields` (`split_wind`) exchanges `u`, which replaced the annexed dofs with the owners' values (about
1e-16 apart) before the LBC fields were formed. Every `overwrite_blending_zone(u_star, lbc_u)` in the physics
predictors then put those values into `u_star`, and from there into the boundary layer's `u_latest`, `du` and
`rhokm`, `diss_u`/`diss_v`, `u_in_w3`/`v_in_w3`, `mr_n` and the tile temperatures at partition-edge cells. Only with
radiation, the Leonard term and Smagorinsky all on did it reach the checksums. The port now copies `u` before the
physics is initialised and builds the two LBC fields from the copy (`lam_initialise(model, u_init)`). On one rank
there is no halo, so nothing changes there.

Not a defect, but worth knowing: the LBC fields' annexed values depend on the initialisation order.

Found by a Sonnet helper with dumps of `u` and its relatives at matching points in both codes (a dump-instrumented
copy of the Fortran capture build, `working-capture-dyn`, binary `install/lfric_atm.capture-dyn`, outside git).
The case dir now keeps the Fortran's `PET0.lfric_atm.Log` for the multi-rank test's log comparison.

## 2026-12-13 — transport_overwrite_freq='all', and the axial angular momentum on lon-lat coordinates

`atm_lam_ral4_ovall_seuk` (lam-ral4-seuk with `transport_overwrite_freq='all'`, 1 rank, 4 steps) is bit for bit.
'all' does what 'split_step' does and adds three overwrites of the blending zone: the FFSL inner step's `field_x`
and `field_y` (`ffsl_hori_alg`) and the horizontal SL's half-step fields are reset to the step's input, and
`compute_ref_mass_x_and_y` overwrites `ref_mass_x`/`ref_mass_y` with the previous reference mass (the Fortran indexes
these with `step` instead of `step_idx`: UPSTREAM_ISSUES N22). Method-of-lines transport has nothing 'all'-specific
(mixmol with 'all' gives the same checksums as with 'split_step'). No rose-stem task uses 'all'.

The conservation diagnostics' axial angular momentum (`write_conservation_diag`) now uses the general `chi2xyz` and
`chi2llr`, so a lon-lat limited area is no longer refused there. With the port's dry-only conservation path forced
to run on lam-ral4-seuk for 2 steps, all 30 conservation lines matched the Fortran's. There is no test: the lon-lat
LAM cases are moist, and the moist conservation diagnostics (`moisture_conservation_alg` at its call sites, the
water species) are not ported.

## 2026-12-13 — Moist conservation diagnostics: glob-gal10-cons bit for bit

`atm_glob_gal10_cons` (1 rank) and `atm_glob_gal10_cons_mpi6` (6 ranks, the rose-stem `nwp_gal10_debug-C12`
layout) run gal10 with `io.write_conservation_diag=.true.` and match the Fortran in the checksums and every numeric
log line (422 `Conservation:` lines over 4 steps).

The Fortran logs `conservation_algorithm` before the first step and after each step, and `moisture_conservation_alg`
(the dry mass, each water species' mass and the total water: rho_d times the mixing ratio, summed on the shifted mesh
with the finite-volume mass matrix) at Before/After timestep, slow, transport, fast and solve, and After cloud; then
`moisture_fluxes_alg` (the boundary layer's flux in, the microphysics' and convection's flux out). The port printed
zeros for the water and lacked most of those call sites; it now has them all for the semi-implicit stepper, and the
energetics use the model's mixing ratios (moist internal energy). Before conv, After mixing and After
solver_correction are ported but not exercised by a test.

The TR-BDF2 stepper's four solve stages followed the same day (`atm_glob_gal10_trbdf2_cons`, glob-gal10-trbdf2 with
the diagnostics, 4 steps, bit for bit in the checksums and log): Before TR solve and Before BDF solve on the last inner
iteration of the last outer one, with `rho_star` = the stage's density plus its advective increment; After TR solve
after the TR stage's moisture correction; After BDF solve after the BDF stage's correction in the last outer
iteration.

## 2026-12-13 — The climate energy correction: glob-gal10-clim bit for bit

`atm_glob_gal10_clim` runs the rose-stem `clim_gal10-C12` science (the `climate` opt) on an analytic start and
matches the Fortran in the checksums and every numeric log line, including the energy correction's `surf_heat`
lines (checked by hand: compare.py does not read them). Left out because they need Met Office data or are not
ported: COSP (`l_cosp`), RADAER, the easy-aerosol volcanic ancillaries, the start dump and updating ancillaries.
`reset_hours=1` instead of 24, so the correction is updated at steps 2 and 4 and applied in steps 3 and 4 (with
`encorr_usage='none'` the checksums change).

The energy correction (`energy_correction.cpp`, `energy_correction_kernels.hpp`): each step `sum_fluxes_alg`
accumulates the surface sensible heat flux, the top-of-atmosphere net radiation, the surface radiation and the
latent heat of large-scale and convective rain and snow; at each reset `compute_total_mass_alg` and
`compute_total_energy_alg` ('fd': kinetic + geopotential + cv theta exner - latent heat, times rho, column-
integrated and weighted by dA) feed `update_energy_correction_alg`, which sets the temperature correction rate from
the energy discrepancy; with 'apply' slow physics adds `dt * rate / exner_in_wth` to `dtheta` after the forcing and
before the microphysics.

Also needed: `co2_rad_opt='time_varying'` for the JULES side (`gas_calc_all_mod::co2_mix_ratio_now` is now set by
`socrates_setup::gas_now`). Not ported and not in the checksums: the age-of-air tracer (`transport_ageofair`).
Still refused: the 'fe' integral method, and the correction without the UM physics or on a planar mesh.

## 2026-12-13 — Murk: refused, and a Fortran initialisation defect

The rose-stem `murk` opt (ral4-uk tasks) makes murk a prognostic aerosol: emitted from a monthly ancillary
(`murk_alg`: `tracer_emission_alg`, then `tracer_mix`), transported as a tracer, washed out in the microphysics,
used by the radiation and the visibility diagnostic. It needs `aerosol='um'` (not ported here) and the murk emission
ancillary (Met Office data). On lam-ral4-seuk with aerosol 'none' the Fortran crashes on the uninitialised murk field
(UPSTREAM_ISSUES N23). `murk=.true.` without the prognostic matches bit for bit (no change in the checksums).
The port's refusal of `murk_prognostic` sat inside its aerosol 'um' branch, so with other aerosol options it was
accepted silently; it now refuses it for every aerosol option.

## 2026-12-13 — Age of air

`transport_ageofair` (the climate opt) is ported: a W3 field `ageofair`, zero at the start, transported with the
positive tracers in the last outer iteration (pos_tracer settings: split FFSL, consistent form, clipping at 0), then
`ageofair_update` before the mixing adds `dt` everywhere and zeroes the levels below `ageofair_reset_level`
(`ageofair_code`). The port's `end_of_consistent_step` now also takes W3 fields. Checked on glob-gal10-clim against
Fortran captures of `ageofair_code` (patched into the transport capture build), calls 1–4, before and after the
reset: identical. The field is in no checksum or log line, so the regression does not cover it; its checkpointing
and XIOS output are not ported.

## 2026-12-14 — isot_dry_atm (the thai task): glob-thai-isot bit for bit

`atm_glob_thai_isot` (1 rank, 4 steps) runs the rose-stem `thai_ben1-C48_MG` task's configuration (C48_MG, l38_40km,
thai and dry_atm opts: the TRAPPIST-1e planet, orbit and star, a dry atmosphere, `bl_levels=37`) and matches the
Fortran in the checksums and every numeric log line. The one difference from the task: the thai spectral files
(`socrates-spectral`) are not here, so radiation uses the ga9 spectra.

Ported for it: the `isot_dry_atm` initial state (the isothermal reference profile of isot_atm with no vapour, and no
top-level humidity reduction; refused on planar meshes); `solang` with a user-set hour-angle increment and the
tidally locked case (`hour_angle_inc=0`); JULES `l_use_dtstar_sea`; namelist defaults for `l_sea_alb_var_chl` and
`l_var_rainfrac` when the opts remove them; and the split transport no longer applies the `virtual_dry` factor
to theta in a dry run (it is exactly 1 there; the old code read the absent mixing ratios).

## 2026-12-14 — COSP: accepted when no COSP diagnostic is sampled

The Fortran runs COSP (`cosp_alg`, and `rad_cloud_alg` on otherwise radiation-free steps) only when
`cosp_diags_this_tstep` finds one of the 16 `cosp__*` diagnostics sampled for output (always so with
`diag_always_on_sampling` or without XIOS), and nothing it computes feeds back. With `l_cosp` on and no COSP
diagnostic sampled, its only other effect is `lit_fraction_cosp` in the illumination kernel. The port now accepts
`l_cosp=.true.` in that case (refusing it when a COSP diagnostic would be sampled, and for an `n_cosp_step` other than 1
or the radiation step) and fills `lit_fraction_cosp`. glob-gal10-clim now sets `l_cosp=.true.` like the climate opt;
the Fortran's checksums and log are unchanged by it. A full COSP port is roadmap item 10.

## 2026-12-14 — The UKCA single-column tasks, bit for bit with RADAER off

`atm_scm_ukca_land` and `atm_scm_ukca_sea` run the suite's two UKCA SCM tasks (7-mode GLOMAP, offline oxidants, GC5
emissions; dice2 on 70 levels and TOGA on 85) for their full 432 steps, every log line and checksum identical. The
only difference from the tasks is `l_radaer=.false.`: RADAER's look-up tables are Met Office data.

The physics-only step the SCMs use (`step_physics_only`) did not call the UKCA aerosol step, so the UKCA tracers
stayed zero. Short runs matched anyway: the land case diverged only at step 422. The lesson: a short run of an SCM
with slow tracers proves little. The other fixes were stubs in the translated Fortran on branches the BOMEX coverage
never reached (`ukca_rainout`, `ukca_remode`, the surface-wetness update in `aerosol_ukca_kernel_mod`, and the
progn_tnuc copies in shallow convection), regenerated from these cases' coverage and merged with `splice_stubs.py`.
Kernel captures of calls 420–423 on the land case also matched, `aerosol_ukca` included.

## 2026-12-14 — COSP phase 0: the Fortran runs it here

`glob-gal10-clim-cosp` (make_glob_cases.sh) is glob-gal10-clim with the 16 `cosp__*` fields in an XIOS file of
its own, so the Fortran's `cosp_diags_this_tstep` is true on all 4 steps: `cosp_alg` runs every step, and
`rad_cloud_alg` also on the radiation-free steps 2 and 4. The checksums are identical to glob-gal10-clim's, so neither
changes the state. Step 1 has no cloud; steps 2–4 have cloud in every column. Coverage confirms that only ISCCP
(icarus) and CALIPSO (lidar simulator, lidar optics, stats) run; quickbeam runs only its initialisation, and
MODIS, MISR, PARASOL, CloudSat and RTTOV not at all. The `cosp` kernel's four calls are captured (about 400 MB, outside
git). `reference/kcap/COSP_PORT_NOTES.md` has the commands, executed lines per file and the plan for the next phases.
With `write_diag=.false.` nothing is written to the XIOS file; comparing the output needs a `write_diag` variant.

## 2026-12-14 — COSP phase 1: the kernel's inputs bit for bit

The port now runs `rad_cloud_alg` on COSP steps and calls `cosp_alg` after the PC2 response, as the Fortran does.
The cosp kernel (`physics/kernels/cosp.cpp`) makes its LW and SW `runes` calls with the cloud diagnostics and computes
`sunlit_mask`, `d_mass` and the surface values. On glob-gal10-clim-cosp every input of the kernel, and the three
outputs it fills itself (`sunlit_mask`, `cloud_thermal_absorptivity`, `cloud_solar_extinction`), match the Fortran's
captures on all four calls, the radiation-free steps included. Where the Fortran calls the COSP library the port
still refuses (phase 2); `LFRIC_COSP_PHASE1_ONLY` returns instead, for checking. Also: field sampling now follows an
averaging group's `freq_op` (XIOS samples an averaged field every `freq_op`, not only at output times), the COSP XIOS
axes are defined, and four unported ice effective-radius lines in `socrates_set_diag` are filled.

## 2026-12-14 — COSP phase 2: ISCCP bit for bit

`cosp_mod.cpp` ports the COSP driver path the ISCCP simulator takes: the input setup of cosp_mod (the
`l_profile_last` branch LFRic uses), the ISCCP part of cosp_init, `icarus_subcolumn`, the joint histogram of
`icarus_column`, `hist2D`, and the fill of the ctp-tau histogram. COSP works in single precision (`wp = sp`), so all
of it is `float`, with gfortran's typing of mixed expressions. Hand-ported: icarus is small, and its whole-array
expressions became per-profile loops in the same order. The ISCCP histogram matches the Fortran's captures on all
four calls (about 2000 non-zero entries on each clouded step). With a CALIPSO diagnostic requested the port still
refuses (phase 3); `LFRIC_COSP_PHASE2_ONLY` fills ISCCP only, for checking.

## 2026-12-14 — COSP phase 3: CALIPSO, and COSP runs in the port

`cosp_mod.cpp` now has the CALIPSO path: the 40-level 480 m grid, `lidar_optics`, `lidar_subcolumn`,
`cosp_change_vertical_grid`, `lidar_column` (cloud detection, phase, the scattering-ratio CFAD) and the output fill
in the Fortran's order (the cf_40 mask is applied for ice, undetermined, then liquid, so liquid's wins). The port no
longer refuses COSP. On glob-gal10-clim-cosp every input and output of the cosp kernel matches the Fortran's captures on
all four calls, and the model run is identical in every log line and checksum: test `atm_glob_gal10_clim_cosp` (it
uses the case's own iodef, which samples the COSP fields; its peak memory, about twice gal10-clim's, shows COSP runs).
Not exercised by the case: CALIPSO mid and high cloud, any ice, and the phase branches above 8.16 km. Not ported,
because LFRic reads none of their results: `cosp_opaq`, `lidarcldtemp`, `cldlayerphase`, `lidarcld`; non-spherical
ice refuses. Found in passing: UPSTREAM_ISSUES N24 (point 1's pressure used for every point in the CALIPSO phase
classification above 8.16 km; harmless to LFRic). Left: writing the COSP fields to XIOS output (`write_diag`).

## 2026-12-14 — COSP: ice and high cloud checked; the climate case stops at step 12

`atm_glob_gal10_clim_cosp_hi` runs glob-gal10-clim-cosp for 11 steps, long enough for cloud and ice to form aloft:
CALIPSO mid and high cloud, ice, and the phase classification above 8.16 km are exercised (only liquid below
231.15 K never occurs), and the cosp kernel matches the Fortran's captures on calls 5, 8 and 11, the full run in every
log line and checksum. On the way, UKCA branches the earlier cases never reached were ported (snow scavenging in
`ukca_impc_scav`, the nucleation and accumulation merge budgets in `ukca_remode`). The run cannot go past step 11:
at step 12 the port reaches the unported Vehkamaki and boundary-layer nucleation in `ukca_calcnucrate`.

## 2026-12-14 — RADAER, with the Met Office tables: the UKCA single-column tasks exactly as the suite runs them

The suite's `um_aux` data was supplied (RADAER look-up tables, ga7_1 spectra and precalc, FastJX), kept outside
git in `reference/data-incoming/` and reached from the cases through relative `lut` and `precalc` links (the test
harness links them into each run directory, as it does `spec`). RADAER (`l_radaer`, the GLOMAP aerosol's direct
radiative effect) is ported: the look-up tables and the precalc file are read at start-up (hand-written
`radaer_init.cpp`), the `radaer` kernel and the UKCA RADAER library (prepare, band average, refractive indices)
are translated, and SOCRATES takes the aerosol's optical properties with `l_aerosol_mode`. `atm_scm_ukca_land` and
`atm_scm_ukca_sea` now run with RADAER on, as the suite does, and match the Fortran over all 432 steps (land: 2165 of
2165 log lines). With RADAER on, the cloud water and ice checksums are zero at the end of the run: they are zero at
every checked step in both runs and only the RADAER-off run has cloud at step 432, so this is the right answer.
Two wiring faults were found on the way: the radiation fields were created before the SOCRATES initialisation, so the
aerosol-mode axes had size 1 (heap corruption in the kernel), and the RADAER alias map lacked `theta_in_wth`.
The global UKCA cases still run with RADAER off (waiting for memory).

## 2026-12-14 — RADAER on the global UKCA cases, on 1 and 6 ranks

`glob-gal10-ukca` and `glob-gal10-casim-ukca` now run with `l_radaer=.true.`, linking the supplied tables
(`lut`, `precalc`) as the single-column cases do (`make_glob_cases.sh`, helper `radaer_data`). Both Fortran
references were regenerated. A new case `glob-gal10-ukca-mpi6` runs the ukca configuration on 6 ranks (test
`atm_glob_gal10_ukca_mpi6`). The port needed no change: the many-column, halo and 6-rank paths of RADAER were
already right, and all three tests match bit for bit. A 24-step scratch run matches every numeric log line to
step 11 on 1 and on 6 ranks, then stops at step 12 in `ukca_calcnucrate` (the unported boundary-layer
nucleation), as the climate COSP case does. The cases' kernel captures were taken with RADAER off and were not
retaken.

The suite's own C12 start dump was supplied too, `nwp-gal9_N320L70_C12L70.nc` (70 levels, 9 tiles, 54
fields), now in `reference/data-incoming/nwp-gal9/apps1.1/`; its C12 ancillaries are still missing.

## 2026-12-14 — Start dump read (fd_start_dump): glob-gal10-dump bit for bit on 1 rank

New case `reference/atm/glob-gal10-dump` (`make_glob_cases.sh gal10-dump`): the suite's nwp_gal10-C12 on its 80 km L70
grid, started from the real C12 L70 dump through a `dump` symlink, 4 steps. Differences from the suite task:
`ancil_option='none'` (C12 ancillaries are missing, so the dump's soil, snow, tile and sea-ice fields are not read;
the Fortran reads them only for ancil fixed/updating), flat orography, surface from `ideal_surface`, `write_diag` off,
iodef from the BOMEX case plus the suite's `read_lfric_fd_dump_field_group` (without it XIOS aborts at
lfric_xios_diag_mod.f90:241). RADAER is on, as in the suite (lut/precalc linked).

Port: `apps/gungho_model/start_dump.{hpp,cpp}` and `start_dump_kernels.hpp` read the dump with NetCDF, map it to the
prognostics (map_fd_to_prognostics), sample the winds, run moist_dyn_factors, sort_ref and the shallow hydrostatic
balance (with the vertical Coriolis operator), and fill the physics fields the dump supplies (zh, cloud fractions,
z0msea, dust MMRs with dust_transform_kernel). Filled stubs on branches only this case runs: RADAER in
glomap_clim_interface and glomap_aerosol_code, um_radaer_init (climatology / dust_and_clim), devap saturated parcel,
ukca_impc_scav_dust, ukca_water_content_v (l_fix_ukca_water_content false). `case_coverage.sh` now links `dump`.

Result: `regression_atm_glob_gal10_dump` passes, all 219 numeric log lines and every checksum identical.
6 ranks: the Fortran cannot read the dump. XIOS here has no parallel netCDF (USING_NETCDF_PAR undefined), so
file.cpp:667-690 switches to multiple_file mode and opens `<dump>_<rank>.nc`, which does not exist; the run aborts.
The port runs on 6 ranks (checksums differ from 1 rank in the low bits, as for every case) but has no reference.

## 2026-12-14 — Stand-in C12 ancillaries; the Fortran runs from the dump with ancillaries on

The real C12 ancillaries are not available, so `reference/scripts/make_standin_ancils.py` makes a synthetic set
(stdlib only, its own netCDF writer): 13 files with the names, variables and axes of the suite's
`file_def_ancil_{main,gal,hadisst}.xml`, on the C12 mesh, with smooth made-up values (six round continents, a
sea-ice band, monthly axes for year 2000). About 54 MB, regenerated by `make_glob_cases.sh` and git-ignored
(`reference/atm/*/ancil/`). Nothing in them is taken from the Met Office files. The land had to sit where the
dump holds a land state: on a sea point of the dump `tstar` is missing data and `sf_stom_jls_mod.f90:874`
overflows in `exp`.

Case `glob-gal10-dump-ancil` is `glob-gal10-dump` with `ancil_option='fixed'` and `orog_init_option='ancil'`.
The Fortran runs 4 steps from it and reads every ancillary. The port still refuses `ancil_option` other than
'none' (`gungho_model.cpp`); porting the ancillary reader, `process_inputs`, the orography from the ancil and
the consumers (ozone, aerosol climatologies, chlorophyll, plant functional types) is next.

## 2026-12-14 — Ancillaries, step 1: the reader and orography from the file

New `ancil.{hpp,cpp}` reads ancillary netCDF files by gid and builds the orography from `surface_altitude`
(W3, averaged to W0 by multiplicity, then chi_3 by eta2z_smooth), on the native spherical mesh, 1 rank.
`ancil_option='fixed'` and `orog_init_option='ancil'` are accepted ('updating' is still refused). On
`glob-gal10-dump-ancil` the srf_alt and orography log lines and the initial prognostic min/max lines match the
Fortran; the first difference is "dtheta slow" at step 1, because the land, soil, ozone, aerosol and vegetation
fields are not yet filled from the files, and the run then stops in the unported part of `ukca_check_md_nd`.
The port's Wchi nodes are y-fastest (x-fastest put 1400 m steps in chi_3). Progress and the remaining steps are in
`reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-14 — Ancillaries, step 2: from the dump with ancillaries on, bit for bit

`glob-gal10-dump-ancil` (the suite's C12 L70 dump, stand-in ancillaries, `ancil_option='fixed'`) matches the
Fortran over its 4 steps: every checksum and all 218 numeric log lines (test `atm_glob_gal10_dump_ancil`).
New `ancil_fill.cpp` does the extra dump reads (soil, tile temperatures, canopy water, sea ice, snow), the static
and time-varying ancillary fills, and the process_inputs kernels (process_land, process_ssi, multi_insert,
int_multi_insert, process_snow, set_topography), with process_soil after them.
- Dust emission from the surface (JULES `dust_srce`, `dust_calc_emiss_frac`, new `dust_srce.cpp`) and its UKCA
  source in `ukca_prim_du` (lines 209-228): the port had only zeroed `dust_flux`.
- `glomap_clim_init`: on the climatology path the `l_fix_*` flags stay false, as the Fortran never runs
  `init_ukca_configuration` there.
- `bdy_expl2`: `l_fix_dyndiag` is always true (`um_physics_init_mod.f90:1857`), so DynDiag_ZL_CuOnly points get
  `ntml = 1`; two columns had the wrong boundary-layer depth and then a NaN in qsat_mix.
- `jules_exp`: `diff_frac` is per column, not per land point.
- `ukca_check_md_nd` only prints (and stops) at operational print status, as the Fortran.
The hand edits to generated UKCA files are in `ukca/hand/reapply.py`, whose `sub()` now skips a patch that is
already applied (one entry had added an include again on every run).

## 2026-12-14 — Ancillaries, step 3: ancil_option 'updating', bit for bit

New case `glob-gal10-dump-ancil-upd` (`make_glob_cases.sh gal10-dump-ancil-upd`): the dump-ancil case with `ancil_option='updating'`,
8 steps from 2021-04-15 21:00 and calendar origin 2021-03-16, so the daily and monthly population dates fall at midnight (step 6),
which is also the stand-in files' April record boundary. The case's iodef sets the update frequency of the aerosol file to 2 h
(and makes it cyclic: with the suite's `1ts`, `cyclic=false`, operation `once` the Fortran aborts in XIOS on the second read of a field)
and of the ozone file to 3 h, so records are re-read at steps 4, 6 and 8. The Fortran logs the updates ("Updating ..." at step 6, "Reading ..."
at steps 4, 6, 8); the port matches all 431 numeric log lines and every checksum (test `atm_glob_gal10_dump_ancil_upd`), and with
`fixed` on the same case it differs from step 7. Port: `ancil::Updater` (time axes with their windows, populate and update dates, the XIOS
month arithmetic, `output_freq` read from iodef.xml), `process_ssi` and `multi_insert` shared with the start-up, `AtmPhysics::update_ancils`
at the end of the step. The model date (illuminate, jules_exp, UKCA, gas_calc_all offset) now comes from `calendar_start`, not the origin,
as a run whose start is after its origin needs. Details in `reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-14 — UKCA nucleation: 24-step UKCA and COSP climate runs, bit for bit

`ukca_calcnucrate`'s Vehkamaki branch (lines 377-394) and boundary-layer nucleation (409-435) are ported, by hand,
in `ukca/hand/reapply.py` (the translator's coverage never reached them; running reapply twice changes nothing). The
only other thing that stopped the run after step 12 was `ukca_activate` (lines 657-664, the cloud-base flags), filled
by `splice_stubs.py` from the coverage of the new 24-step case (`COVCASE=glob-gal10-ukca-long`; no other translated
UKCA stub remained on these configurations). New cases (make_glob_cases.sh): `glob-gal10-ukca-long` (24 steps) and
`glob-gal10-clim-cosp-long` (24 steps); tests `atm_glob_gal10_ukca_long` (about 80 s) and
`atm_glob_gal10_clim_cosp_long` pass, every checksum and numeric log line identical on 1 rank.
On 6 ranks the port matches the Fortran through step 12 (`atm_glob_gal10_ukca_12_mpi6`, case `glob-gal10-ukca-12-mpi6`)
and differs from step 13 in the last bits. Kernel captures (calls 1-14, 6 ranks) show the first difference: the 10 m
wind speed `wspd10m` in 3-4 partition-edge columns of rank 3 already at step 1 (1 ulp, winds of about 1e-3), which feeds
the sea-salt emission and so the sea-salt and some Aitken-mode fields; `diss_u`/`diss_v` differ by 1 ulp at the same
columns (annexed-dof copies, Finding 12). The 4-step 6-rank cases never show it in their checksums. Not traced to its
kernel: the W2 `wind10m_w2` values of bl_imp_du's output are the same set as the Fortran's, so it is in the W2-to-W3
conversion or the annexed values it reads. `LFRIC_KCAP_KERNELS` (comma-separated) now limits the port's captures to some
kernels, as `KCAP_KERNELS` does for the Fortran's.

## 2026-12-14 — Finding 13: the physics' dA was exchanged where the Fortran never exchanges it; glob-gal10-ukca 24 steps on 6 ranks, bit for bit

`atm_glob_gal10_ukca_long_mpi6` (case `glob-gal10-ukca-long-mpi6`, 24 steps, 6 ranks; `make_glob_cases.sh gal10-ukca-long-mpi6`)
matches the Fortran bit for bit. It replaces `atm_glob_gal10_ukca_12_mpi6`, which stopped at step 12 because of the difference below
(its case directory is left in place, untracked changes aside; the test is no longer registered).

Cause: `AtmPhysics::da_now` (atm_physics.cpp) handed the physics a halo-exchanged copy of dA (`calc_dA_at_w2`'s field) from the
second slow step on, as the Fortran does when a loop reads dA into the halo. In the Fortran that happens only in
`init_gungho_prognostics_alg` (`smp_init_wind`), in `wind_transport_alg`'s native-W2 branch (`native_w2_wind_transport`) and in
Smagorinsky's stencils (generated PSy: `da_at_w2_proxy%halo_exchange` in init_gungho_prognostics_alg_mod_psy.f90:92,
smagorinsky_alg_mod_psy.f90:1733, wind_transport_alg_mod_psy.f90:884). nwp_gal10 has none of the three, so there dA is never exchanged:
each rank keeps its own `calc_dA_at_w2` values at annexed faces (the two cells of a face differ in the last bit; Finding 12).
`da_now` now returns the local field unless one of the three is on.

How it was found: 3-step kernel captures of `bl_imp_du` on 6 ranks (Fortran `capture` build, port `LFRIC_KCAP_KERNELS=bl_imp_du`), compared
through the dofmaps (the Fortran capture holds the owned and annexed dofs only, the first 792 of a rank's 2328 2D W2 dofs): the W2
`wind10m_w2` output was identical, but `du_bl` and `dissip` (so `diss_u`/`diss_v`) differed on ranks 1, 2, 3 and 5, in annexed faces
only, and the kernel's input `dA` differed in 1-ulp at those faces on every rank and every call. Using the local dA gave identical
inputs and outputs for all six calls. The W2-to-W3 conversion (`dg_convert_hdiv_native`, which reads only owned cells' faces; no exchange in the generated PSy either) was not at fault. Not re-traced: how the old exchanged dA reached `wspd10m` at step 1 (the `wind10m_w2` output of the three-step captures was already identical); the end-to-end result is what the test shows.

Other places checked: the three `da_now` callers (rhogam_w2 and fd_tau_w2 in the slow physics, bl_imp) now follow the same rule; the
other W2 boundary-layer conversions (`map_physics_winds` of the surface stress, `tau_ssi_w2`, the dissipation) read only owned cells'
faces and exchange nothing in the Fortran either. The 6-rank cases with native-W2 transport, Smagorinsky or smp_init_wind keep the
exchanged copy (unchanged behaviour).

## 2026-12-14 — StratTrop from the real dump: the Fortran runs, N72 avoided; the port not started

Case `glob-gal10-dump-strattrop` (`make_glob_cases.sh gal10-dump-strattrop`): glob-gal10-dump-ancil-upd with the suite's `chemistry` opt
(StratTrop, FastJX through a `fastj` link, `updating`) and `ukca`, stand-in emission ancillaries (12 StratTrop and 13 GLOMAP ones, new
`make_standin_ancils.py --ukca-emissions --glomap-emissions`) and a stand-in chemistry start file (`--chem-start`) for the 80 tracers the NWP dump
lacks. The Fortran runs 8 steps in about 2 minutes under 8 GB, with no edit to the Fortran: the emission fields come from the ancillaries, as in
the suite. Finding on the way: with `glomap_mode='dust_and_clim'` UKCA is never initialised and `photol_rates` is allocated 15 GB (UPSTREAM_ISSUES
N25). The port refuses at `chemistry='um'` with strattrop: FastJX (~10k lines with the photolysis interface), the 80 chemistry tracers, the
emission time axes and the StratTrop chemistry are all unported. Where it stopped and the list of work: reference/kcap/ANCIL_PORT_NOTES.md,
section "StratTrop". No test is registered.

## 2026-12-14 — StratTrop, step 1: tracers, their start file and the emission axes

The port accepts `chem_scheme='strattrop'` (with `glomap_mode='ukca'`) far enough to set up: the 80 chemistry
tracers (`chemistry_fields.hpp`) are created, transported (all but o1d, no2, bro, hcl, iso2, macro2 and, with
`l_ukca_ro2_ntp`, the RO2 species) and read from the case's second start file (`start_dump_chemistry_fields`);
the 12 GLOMAP and 12 StratTrop emission axes, including the non-yearly emission axis aligned on real dates, run
on the updating path (`ancil_fill.cpp`). On `glob-gal10-dump-strattrop` the port stops at the first UKCA call
(`um_ukca_init`: photolysis and top boundary options not ported). Kernel captures: every kernel up to `conv_gr`
call 1 matches; with UKCA bypassed for the check, all of `aerosol_ukca`'s emission and photolysis inputs on step
1 match. Not yet: the 80 tracers after step 1 differ (about 9% of values, 1e-11 to 1e-4 relative, mostly at the
lowest level), and iso2/macro2 (held at 1e-15) differ by an ulp in 32 convective columns. Details in
`reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-14 — StratTrop step 1: the tracer differences were conv_gr's convective tracer transport

The 80 chemistry tracers (5504 of 61344 values each) and iso2/macro2 (56 values, one ulp) differed after step 1 because the port's conv_gr never
convected them: conv_gr's last outer iteration (call 2) convects the tracers of UKCA's tracer list, and the port had none for StratTrop (UKCA's
set-up stops before it). `um_ukca_init_strattrop_tracers` now supplies the list and the plume-scavenging state (hand scavenging that accepts only
zero mode tracers, until the StratTrop UKCA set-up is ported). With UKCA bypassed temporarily, conv_gr calls 1-2, bl_imp calls 1-2 and the inputs of
aerosol_ukca call 1 (every tracer after step 1) are bit for bit identical to the Fortran; the transport itself and tr_mix were already right. The
port still stops at the first UKCA call (`um_ukca_init`). Details in `reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-15 — StratTrop: UKCA's set-up and chemistry; aerosol_ukca matches on all 8 steps given FastJX's output

The port sets UKCA up for `chem_scheme='strattrop'` (photolysis and top-boundary options, the species and ASAD set-up, the tracer list from
`ukca_get_tracer_varlist`, the generated plume scavenging in place of the stand-in) and runs the chemistry. The coverage of
`glob-gal10-dump-strattrop` (`case_coverage.sh`, now linking fastj and ancil) regenerated the UKCA translation: 125 of the 173 generated files are
the fresh ones (the old file's lines all appear in them), the rest were merged with `splice_stubs.py`, label-keyed block fills and added routines, and 13 new
files (the photolysis interface's set-up, lightning, scenario, halogen) came in. Hand edits in `ukca/hand/reapply.py`. `ctest -R 'glob_gal10|scm'`: 71 of 71 pass (the UKCA
cases included).

Kernel captures: `aerosol_ukca` calls 1 to 8, in and out, are identical to the Fortran; step 1 as it is, the chemistry steps (2, 4, 6, 8) when the photolysis
kernel's output (photol_rates, surf_albedo) is the Fortran's (read from its capture, temporarily): the whole run's log and checksums were then identical. Without it the
port stops, on purpose, at step 2: `photol_kernel (FastJX photolysis) is not ported`. A lesson on merging translations: difflib splices mis-align inside the long case
chains of `aerosol_ukca_kernel_mod` (a context-based version moved copy-out loops into the copy-in chain); key blocks by their case label, and check every filled file
compiles. FastJX (item 5) is next; its data files are not read yet (`fastjx_inphot` is a no-op).

## 2026-12-15 — StratTrop: FastJX photolysis ported; glob-gal10-dump-strattrop matches the Fortran bit for bit (8 steps, no injection)

`photol_kernel` (with `calc_albedo` and `msat` by hand, and the invoke_7/8 builtins in `AtmPhysics::aerosol_ukca`) now runs on the chemistry steps (2, 4, 6, 8): FastJX proper
(set_arrays, solar2, photoj, opmie, miesct, jratet, sphere, extral) and the stratospheric photolysis (inijtab, calcjs, fill_spectra) above the 20 hPa cut-off, from the translation
(56 new gen files) plus hand edits in `ukca/hand/reapply.py`; `fastjx_inphot` now reads FJX_spec_Nov11.dat and FJX_scat.dat. Captures `photol` 1-4, `calc_albedo` 1-4 and
`aerosol_ukca` 1-8 are identical; the whole run's log and checksums match, and `atm_glob_gal10_dump_strattrop` is a regression test. Two faults cost the time: `chem_timestep` was never read into
the chemistry_config mirror (photol_setup stored garbage, the stratospheric zenith angle was wrong), and the translator passed rows of 2-D arrays (`rz_block(ix,:)`, stride kpcx) to explicit-shape
dummies as the address of the first element, where the Fortran passes a contiguous copy (hand fixes in reapply.py; a general f2c hazard). Found by running the Fortran fast-debug binary under
gdb and comparing module arrays of one column. Not ported (thrown): prescribed photolysis, solar cycle, fastjx_numwavel /= 18, convective cloud without PC2. Details in `reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-15 — f2c: non-contiguous array sections passed to dummy arrays get a contiguous copy (the fastjx_photoj hazard, generally)

Fortran passes a contiguous temporary (copy-in, copy-out unless intent(in)) when the actual is a non-contiguous section, such as `a(ix,:)`, `a(:,k,:)`, `a(kcs:kce,:)`, a strided range or
`a(i,j,1:n)`; f2c passed the address of the first element (explicit-shape / assumed-size dummies) or a contiguous `V` view of it (assumed-shape dummies, `section_view`).
`ukca/f2c/f2c_ext.py` now decides contiguity (`sect_contig`: whole-extent ranges, then one unit-stride range, then scalars; a range written with the declared bounds counts as whole) and
`pack_section` declares an `A<rank>` copy before the statement and writes it back after it (`emit_stmt` wraps the statement in a block; a call in a do/if/select header throws "not ported"
rather than copying at the wrong time). The socrates translator (`f2c/f2c_soc.py`, copies kept identical) emits `frt_pack(section, copy_out).ptr()` (`Packed` in `socrates/frt.hpp`, copied back at the end of the call).
Sites found by running every translator over its routines without coverage (scan in the build dir, removed): UKCA 10 calls, SOCRATES 1, HoC 1 (benign: a section spelled with tdims
bounds of an array declared with pdims_s bounds, equal because all halos are 0), CoMorph 0, UM convection (f2c.py, conv_gr_code) 0, JULES/UM generated files 0.
UKCA: fastjx_photoj x3 (4 arrays; executed, hand-fixed on 12-15), ukca_chemistry_ctl_col asad_cdrive (zftr, zdryrt2, zwetrt2, rc_het, zprt1d: executed in every chemistry case; wrong only when
`ukca_chem_seg_size` < model_levels, and it defaults to model_levels, so kcs:kce is the whole column and results are unchanged), ukca_activate:731, ukca_chemistry_cleanup:188,
ukca_add_emiss:1062, vertical_emiss_factors:362 (the last four are `not run` stubs in gen, throw if reached). SOCRATES: solve_band_random_overlap_resort_rebin:639 (quicksort of
`k_esft_layer_mix(i_profile,i_layer,1:n)`, stride nd_profile*nd_layer; never executed in any coverage tree, hand-patched in the .cpp). Regenerated with the glob-gal10-dump-strattrop coverage:
fastjx_photoj.cpp and ukca_chemistry_ctl_col_mod.cpp (the fresh files differ from the old ones only at these calls), so the fastjx_photoj hand edit in `reapply.py` is gone.
HoC and CoMorph translators (forks of f2c.py / f2c_ext.py) were not changed.

## 2026-12-15 - LBCs read from file (lbc_option 'um2lfric_file')

- **Case `lam-ral4-lbcfile-seuk`** (`make_glob_cases.sh ral4-lbcfile-seuk`): lam-ral4-seuk with 8 steps of 60 s and the LBCs from a synthetic stand-in file
  (`reference/scripts/make_standin_lbcs.py`, 5 records 150 s apart, values from the case's own profiles plus smooth perturbations, a hydrostatically integrated exner;
  never derived from reference/data-incoming; 52 MB, git-ignored via `reference/atm/*/lbc/`). The case's file_def_lbcs.xml has `output_freq="4mi"`, so the window of records is
  re-read at steps 4 and 8 and shifted at 3, 5 and 8, and every step interpolates in time. Needs `aerosol.murk_lbc=.false.` (UPSTREAM_ISSUES N26).
- **Port**: `lbc_file.cpp` (init_lbcs_file_alg / update_lbcs_file_alg: read theta, exner, h_wind, q, qcl, qcf, qrain by global cell/edge id, time-interpolate, combine winds
  times dA, mixing ratios, `hydrostatic_balance` of the LBC region with `keep_exner_eos_lev`, boundary_u_driving); the ancillary time-axis code moved to `time_axis.cpp`
  so both use it; `hydrostatic_balance` in start_dump.cpp generalised; `lam_blend_lbc` blends only v, cl, s, r in this mode and, with CASIM, sets the number fields' blending zone to 1e4.
  The LBC update runs at the start of each step (the date the clock ticked to). Refused: `keep_rho`, `lbc_sort_theta`, `murk_lbc`, `regrav_interp`, several processes.
- **Result**: `atm_lam_ral4_lbcfile_seuk` matches the Fortran bit for bit on the first full run (all log lines and checksums).
- Not done: gungho_file and several-rank runs with file LBCs; Met Office LBC data (the real file may differ in layout).

## 2026-12-15 - Incremental analysis update (IAU)

- **Cases** `glob-gal10-iau` (`iau_mode='time_window'`, ts_start 1, window 5400 s = 4 steps, weight 0.25, `iau_pc2`) and `glob-gal10-iau-inst` (`instantaneous`, no PC2), 8 steps of
  nwp_gal10 on 1 rank (`make_glob_cases.sh gal10-iau|gal10-iau-inst`), with a synthetic increment file from `reference/scripts/make_standin_iau.py` (git-ignored: `reference/atm/*/iau/`).
  The file needs dust1_mmr and dust2_mmr too (XIOS reads every field of `file_def_iau.xml`). Dry density cannot be read (the suite defines no `rho_inc`).
- **Fortran defects** logged: N27 (`iau_ts_start > 1` segfaults: the pre-window `else` branch clears `iau_tot_inc`), N28 (`dry_rho` multiplies a W3 increment by a Wtheta field at the same flat index).
- **Port**: `iau.cpp` (settings parsed in gungho_model.cpp; increments read at initialise; `iau_step` after the LBC update; 'instantaneous' added after the timestepper is built): calc_total_inc,
  add_iau_inc, iau_humidity_inc, iau_pc2_assimilation (pc2_homog_iau, iau_pc2_cff, the existing pc2_checks), saturation and tropopause limits, dry_rho with N28's index. Both cases match bit for bit
  on the first run (`atm_glob_gal10_iau`, `atm_glob_gal10_iau_inst`). Refused: dry density, time_mixed, pertinc, addinf, bcorr, multifile, outerloop, level_one_temp, iau_sst, iau_surf, several ranks.

## 2026-12-15 - Nudging (newtonian and spectral)

- **Cases** `glob-gal10-nudge-newtonian` and `glob-gal10-nudge-spectral` (C12, 8 steps, 1 rank; `make_glob_cases.sh gal10-nudge-newtonian|gal10-nudge-spectral`), with a synthetic ERA5-like file from
  `reference/scripts/make_standin_nudging.py` (137 levels, hourly records, git-ignored under `reference/atm/*/nudging/`). `use_multires_coupling` is on as in the suite. The case updates every hour
  (`output_freq="1h"`): a longer update frequency over-shifts the 3-record window and the Fortran silently reads the wrong slots (N29).
- **Port**: `nudging.cpp` (`ecmwf_levels.hpp` for the hybrid coefficients): time axis through `time_axis.cpp`, `nudging_ecmwf_vert_interp`, tropopause level, vertical weights, spin-up factor, newtonian kernel, and
  the convolution weights and kernel (Legendre series with a Gaussian envelope on a REGION stencil; the mesh stencil depth is raised to the spectral extent). Called from `external_forcing` for theta and wind.
  Both cases match bit for bit (`atm_glob_gal10_nudge_newtonian`, `atm_glob_gal10_nudge_spectral`).
- **Not ported**: coarse_nudging (needs `map_scalar_intermesh`, `prolong_scalar_simple` with an MG mesh), the 'ecmwf' source with other than 137/88 levels, other sources, several ranks untested.

## 2026-12-15 - Coarse nudging (newtonian and spectral)

- **Cases** `glob-gal10-nudge-newtonian-coarse` and `-spectral-coarse` (`make_glob_cases.sh gal10-nudge-newtonian-coarse|gal10-nudge-spectral-coarse`): the nudging cases with `coarse_nudging`,
  `nudging_mesh_name='multigrid_l2'`, `multires_coupling_mesh_tags='dynamics','multigrid_l2'`, the coarse grid definition (`grid_def_nudging_coarse.xml`) and a stand-in file on the coarse mesh
  (`make_standin_nudging.py --prefix multigrid_l2`, 54 faces). Mesh `reference/mesh-C12_MG_l2` (C12, C6, C3: the suite's ratio of 4 from dynamics to multigrid_l2), made by the cubed-sphere generator.
  The suite's C12_MG opt has no direct dynamics:multigrid_l2 map (the suite's C48_MG does) and the Fortran needs one (a missing map crashes `create_map_list`, UPSTREAM_ISSUES N30); the generator reads
  (n_meshes-1)! map entries, so the file lists dynamics:l1 and dynamics:l2. Spectral extent 4 as the suite's. The Fortran runs in about a minute each, 676 MB.
- **Port**: `nudging.cpp` takes the nudging mesh from the state (`init_mesh` by name, `init_fem`, `init_mesh_map`, made in `nudging_initialise`): the file is read onto it, exner (W3 and Wtheta), theta and the
  field to be nudged are restricted with the existing `restrict_scalar_unweighted`, the tropopause uses the nudging mesh's heights, the kernels and convolution weights run on it, and the increment
  is prolonged back by a host port of `prolong_scalar_linear_kernel_code` (cross stencil of depth 1; where the stencil has fewer than five cells the coarse value). No inter-grid code needed writing
  beyond that kernel: the multigrid solver's restriction was reused. Refused: coarse nudging with several ranks, with orography, with the prime mesh as nudging mesh.
- **Result**: both cases match the Fortran bit for bit on the first full run (`atm_glob_gal10_nudge_newtonian_coarse`, `atm_glob_gal10_nudge_spectral_coarse`), peak 687 and 685 MB (hand-measured with GNU time, in test_memory.txt).
- Not done: several ranks, orography on the nudging mesh, a ratio other than 4 or an odd one (the Fortran's central-row test, see the not-a-defect note in UPSTREAM_ISSUES), the suite's own C48_MG.

## 2026-12-15 - The other updating ancillary paths: observed albedo, offline oxidants, easy aerosol

- **Case** `glob-gal10-dump-ancil-clim` (`make_glob_cases.sh gal10-dump-ancil-clim`, stand-ins from `make_standin_ancils.py --glomap-emissions --albedo --oxidants --easy-aerosol`, 40
  synthetic files, git-ignored): glob-gal10-dump-ancil with `glomap_mode='ukca'` (RADAER, GC5 emissions, offline oxidants), `l_albedo_obs`, `easyaerosol_sw/lw`, `ancil_option='updating'`,
  8 steps from 2021-04-15 21:00 with origin 2021-01-16 so the five-day, monthly and daily populations and the April record boundary meet at step 6. Fortran 78 s, 6.8 GB.
  `l_albedo_obs` needs the per-PFT leaf-albedo bounds and `albsnf_nvgl/u` in the namelist (the Fortran aborts without).
- **Port**: `five_days` population and the offline-oxidant, albedo and easy-aerosol axes in `ancil_fill.cpp` (easy fields are `ndata_first`: file (bands, time, levels, face), a cell's value k*ndata+i);
  `easyaerosol_{aer,sw,lw}` kernels and `AtmPhysics::easyaerosol_alg`; `l_albedo_obs` in `jules_land_albedo` (scaling of the snow-free albedos, `albpft_call` 1 then 2 with embedded snow),
  `set_soil_alb_components` (the scaling), `physiol` (`albpft_call` 2, through the generated `albpft`), `sw_rad_tile` and `jules_exp` (the `albedo_obs_scaling` field). The first run differed at
  `sw_rad_tile` for the vegetation tiles: the embedded-snow `albpft` call must be `albpft_call = 2` with `l_albedo_obs` (the port had 0). `atm_sites.inc` merged the easyaerosol sites and layouts
  from a capture of this case.
- **Result**: bit for bit over the 8 steps (`atm_glob_gal10_dump_ancil_clim`, 1635 MB, hand-measured).
- **Not done**: the snow analysis cannot run in the Fortran from a start dump (UPSTREAM_ISSUES N31, N32; the suite uses `checkpoint_dump`, which the port cannot read); murk (not attempted: tracer advection,
  `murk_alg`, boundary-layer mixing, visibility, CASIM, SOCRATES aerosol); `easyaerosol_cdnc` and the GC3 emissions are still refused. Details in `reference/kcap/ANCIL_PORT_NOTES.md`.

## 2026-12-16 - CUDA backend: the port builds and runs on the RTX 3070, bit for bit

### What was done

- **Build** (`port/build/cuda`: Kokkos 5.3 CUDA + OpenMP + Serial, AMPERE86, CUDA 13.1 unpacked without root, nvcc_wrapper with
  g++ 15, `CMAKE_CXX_FLAGS="--fmad=false --expt-relaxed-constexpr"`, `CMAKE_BUILD_RPATH` to the CUDA lib). The whole tree builds: library,
  physics, gungho_model and the other apps, unit tests, mpi_tests, kcap tests.
- **Extended lambdas -> functors.** nvcc's `__device__` lambdas need the enclosing function template to have at most one
  trailing pack; `invoke_cells`/`invoke_dofs` have two. Their loop bodies are now the named functors `CellBody`, `DofBody`,
  `DofReduceBody` (invoke.hpp).
- **Memory.** `lfric::View<...>` (infrastructure/constants.hpp) replaces `Kokkos::View<...>` everywhere except the explicit
  `HostSpace` views. On CUDA it is `Kokkos::SharedSpace` (managed memory), so the translated physics, I/O, halo exchange and tests
  read the same data on the host; on host backends it is the plain `Kokkos::View`. Every `psy` loop fences after the device
  loop (`fence_after_loop`), so host code never sees data a kernel is still writing. `psy::host_accessible` is true on CUDA,
  so ordered (reference-order) reductions are host loops over managed memory and are deterministic.
- **Constants in device code**: `EPS`, `EPS_R_TRAN` taken by value (`r_def(EPS)`), because `Kokkos::max` takes references and a
  reference to a host `constexpr` variable is not device code; `idealised.hpp` functions are `KOKKOS_INLINE_FUNCTION`
  (a throw there is host-only, `Kokkos::abort` on the device). nvcc cannot fold `std::sqrt`/`std::atan` in constant
  expressions: the pi, sqrt(3), sqrt(eps), sqrtf(FLT_MIN) and sqrtf(2**-23) constants in the physics headers are spelt out
  (checked equal to glibc's); the `using ukca_config` that clashed with a parameter of the same name was removed.

### Device maths: results differ from glibc

A probe (1M random arguments each, glibc against CUDA 13.1 device functions, `--fmad=false`, default precision flags) counted
results that differ in the last bits: exp 6.3 %, log 0.03 %, pow 18.7 %, sin 15.4 %, cos 15.8 %, tan 19.2 %, atan 26.8 %, atan2
26.6 %, asin 37.7 %, acos 14.2 %, cbrt 46 %, log10 23 %, tanh 11.6 % (up to 1 to 3 ulp). sqrt and division are exact (0 differences).
Bit-for-bit needs glibc's algorithms and tables on the device, which is not a small job, so instead a kernel that reaches a libm
function (73 kernels, found by a transitive scan of the kernel sources, build/cuda/audit/audit.py) declares
`static constexpr bool host_libm = true`; `psy::invoke` then runs its loop in the default host execution space (`psy::KernelSpace`),
on the managed memory. On host-only builds that is the same space, so the CPU is unchanged. A new kernel that calls exp, log,
pow, sin, cos, tan, atan, ... must set the flag (the unit test "evaluator kernels with scalar arguments" failed on pow before it).
Mass matrices, Jacobians (chi2xyz, tan/atan2), equation-of-state samplers and the initial conditions therefore run on the host.

### A race the CPU hid

`split_w2_field_kernel` and `combine_w2_field_kernel` are declared on discontinuous spaces, but above lowest order a W2H dof is shared
by two cells that each write it (with values that differ by cell: Courant number over each cell's own detJ). The Fortran, and the
CPU in reference order, keep the last cell's value; the GPU kept an arbitrary one. A kernel can now declare
`static constexpr bool coloured = true` (invoke.hpp `loop_coloured`) to be looped colour by colour (cell order in reference
order); both set it. Fields were not affected, only the logged max Courant numbers (3 tests).

### Reductions

Sums are ordered (host) under `--reference-order`; otherwise `parallel_reduce` on the device (order unspecified, as on threads).
Min/max are order independent. The regression tests all use reference order or tolerate it, as on the CPU.

### Results on the GPU (regression, gpu_run.py, one MPI rank)

All 79 unit tests and `mpi_tests_1_ranks` pass; every regression and kcap test with one rank (and under 4.5 GB) passes bit
for bit, including glob_aqua, glob_gal10 (C12), gm planar, the atm physics cases and the UKCA / GLOMAP / CASIM / COSP cases. Not
run on the GPU: tests with more than one MPI rank, and those over about 4 GB. The small C12 cases are slower on the GPU than on
the CPU (launch and fence overhead, much of the physics and all libm kernels on the host): glob_aqua 86 s against 25 s,
glob_gal10 132 s against 45 s, gw_diagonal 69 s against 9 s.

## 2026-12-16 — Flexible chemistry (flexchem, Burrows and Sharp 1999): the hd209458b tasks bit for bit

`scm_hd209458b-BiP2x2-50000x50000` (opts l66_9000km, hd209458b, scm_45N) and `hd209458b-C24` (l66_9000km, hd209458b): a dry
hot Jupiter (HD 209458b: gravity 10.79, 66 levels to a 9000 km lid, a 1700 K to 129 kK specified temperature profile, the
surface pressure 200 bar, no surface, boundary layer or microphysics) with `chemistry='um'`, `chem_scheme='flexchem'`,
`flexchem_opt='bs1999'`. The chemistry is an equilibrium gas abundance of 13 species from pressure and temperature, set each
step before the radiation, which reads them (`h2o_rad_opt` and the other metal and molecule opts are `ancil`, so the gases are
the chemistry fields, and `h2o` is the chemistry field in place of the vapour mixing ratio). Cases: `reference/atm/scm-hd209458b`
(`make_scm_survey_cases.sh hd209458b`) and `reference/atm/glob-hd209458b` (`make_glob_cases.sh hd209458b`).

Changes to the cases, none to the Fortran source:
- **Spectral files.** socrates-spectral hd209458b is not here, so both the reference and the port use the ga9 spectra
  (`sp_lw_ga9`, `sp_sw_ga9`), as `glob-thai-isot` does. The hot, 9000 km profile ran in the Fortran with them unchanged (dtheta
  from the radiation reaches 59000 K in step 1 at the top level: nonsense physically, but both runs agree on it).
- **Output.** The suite's iodef (`iodef_idealised_flexchem.xml`) adds a diagnostics file of the 13 gases. The Fortran stops at
  its first step with `write_diag` off (the chemistry fields have no write behaviour then: UPSTREAM_ISSUES N33), so the cases keep
  `write_diag=.true.`. The reference's XIOS is built without parallel netCDF and stops on any UGRID output file ("multiple_file
  is not yet implemented for UGRID files"), so the cases use the survey iodef with its output files disabled and
  `diag_active_files` empty (and `write_initial=.false.` on C24). Nothing is written; the checksums and logged numbers are the check.
- **C24 length.** 10 of the task's 120 steps, on 1 rank (the task uses 6): the Fortran takes 2.5 minutes.

Ported: the refusal of `chemistry='um'` is lifted for `flexchem` (`bs1999` or `none`); `init_condition` takes the flexchem branch
of `init_chemistry_fields`; the chemistry gas fields are allocated when their `*_rad_opt` is `ancil` or `prognostic` (else empty,
as `create_physics_prognostics` does); no chemistry tracer is transported for flexchem; the new kernel
`physics/kernels/flexchem_bs1999.cpp` and `AtmPhysics::flexchem_alg` (before the radiation, on the pressure and temperature
`rad_pressure_temperature` makes); and the radiation reads the chemistry `h2o` when `h2o_rad_opt='ancil'`. The kernel keeps
the Fortran's operation order; its eleven `10**(log_eps-12)` parameters (which gfortran folds correctly rounded) were checked
against exact arithmetic and equal libm's pow. With XIOS on, `write_diag` on and no diagnostic file active, the planar-mesh
output refusal no longer fires (there is nothing to write), and the divergence diagnostic is then not sampled, as in the Fortran.

Results (thr): `atm_scm_hd209458b` passes, all 120 steps, rho, theta and u checksums and every numeric log line equal
(1325 lines); `atm_glob_hd209458b` (C24, 10 steps, 1 rank, `--reference-order`) passes. Without the chemistry (flexchem_opt
'none') the theta checksum changes, so the test does see the gases. Not ported: `flexchem_opt` other than `bs1999`/`none`,
`h2o_rad_opt='prognostic'`, the suite's own spectra, and the C24 task's 6 ranks and later steps.

## 2026-12-16 - IAU: the rest of the options (time_mixed, pertinc, addinf, bcorr, multifile, level_one_temp, dry density, iau_surf, iau_sst)

### What was done

- **Stand-in data** (`make_standin_iau.py`, new flags `--pert --tendency-pert --dry-rho --addinf --bcorr --ainc-multi --surf --sst`): the iau and pert files, first and multifile files of addinf, bcorr and ainc, land-surface (tile, snow-layer, soil temperature and moisture increments, missing-data value off the stand-in land mask, patches that reach the soil moisture limits) and SST increments. All synthetic, git-ignored.
- **Cases** (`make_glob_cases.sh`): `glob-gal10-iau-da`, `-mixed`, `-eda` (the eda case is built on the dump-ancil case so the soil is real). Fortran run on each (about 50 s for 8 steps).
- **Port** (`iau.cpp`, settings in `gungho_model.cpp/hpp`): a generic increment set per collection (ainc, pert, addinf, bcorr), the multifile reads at the start of the step, the four-source total with the Fortran's weights, the iau_main_alg window logic for time_window and time_mixed, level_one_temp (kernel and the temperature before/after add_iau_inc), dry density, the surface kernels (surf_inc_update, limit_soil_moist, weighted_ave) and the SST update.
- **Result**: the three new cases match the Fortran bit for bit over 8 steps (all numeric log lines, all checksums); the two earlier IAU cases still do.

### Found on the way

- The port's physics sets `dzsnow` and `lake` only at its first physics call, after the initial IAU update; the Fortran has them already. `level_one_temp_inc` now initialises them (with snow on a tile the first update used rmdi layer thicknesses).
- Fortran defect, UPSTREAM_ISSUES N34: `surf_inc_update_kernel` takes `sm_levels` and `nsmax` in the other order than the metadata and the algorithm pass them, so the fourth soil level never gets its temperature or moisture increment. Found because the after-IAU soil moisture maximum did not change in the Fortran with an increment of 6000 kg m-2 everywhere; reproduced in the port.
- Several ranks: the Fortran aborts (6 ranks, `glob-gal10-iau` copy): "Using non parallel version of netcdf, switching in multiple_file mode for file : iau/iau_inc". Same cause as the start dump; not worked around.

### Not ported

`iau_outerloop`, several ranks, `iau_ts_start > 1` (N27), the coupled-only part of iau_sst, the snow analysis (N31).

## 2026-12-16 - hd209458b-C24 as the suite runs it (6 ranks, all 120 steps); COSP XIOS output blocked in the Fortran (unblocked later the same day: see "COSP XIOS output ported")

### hd209458b-C24: 6 ranks, 120 steps, bit for bit

- `make_glob_cases.sh hd209458b` now makes the task's full length (120 steps of 30 s); the Fortran reference was made on 6 ranks
  (`run_atm.sh glob-hd209458b "" 6`, 2.5 minutes, diagnostics off as before: the write_diag-on, no active file iodef).
- The port matched on the first run: `regression_atm_glob_hd209458b` is now 6 ranks and all 120 steps, 6818 numeric log lines
  and the rho, theta and u checksums identical. About 115 s and 5.2 GB (6 x 0.9 GB), so the whole task is in the suite
  and no by-hand check is needed. The 1-rank 10-step version it replaces is gone.

### COSP XIOS output: not ported, the Fortran reference cannot write it (two separate causes)

**Conclusion (updated 2026-12-16, later): both causes are out of the way and the output is ported; see "COSP XIOS output ported" at the end of this file. What follows is the state before.**

Tried on a variant of `glob-gal10-clim-cosp` (`write_diag=.true.`, `diag_active_files='lfric_cosp'`, no initial output, 1 rank,
4 steps; the case directory was removed afterwards). The fields are written by `output_diags_for_cosp` (cosp_diags_mod.f90).

1. **`calipso_total_backscatter` stops the Fortran with SIGFPE at step 1** (a different cause from the next one, and it hits
   first). The kernel views the field as `(0:nlayers, subcol, profile)` but the COSP driver fills levels 1 to `nlayers`, so
   element 0 of every 71 is never set. The Fortran's own kernel capture shows all 55296 of them (864 columns x 64 sub-columns)
   as `0x7ff4000000000000`, the `-finit-real=snan` pattern of the build, on all four calls. XIOS's `average` adds the field into its
   buffer (`xios::func::CAverage::apply`) and the fast-debug build's `-ffpe-trap=invalid,zero,overflow` raises SIGFPE
   (addresses mapped to symbols through `nm`). UPSTREAM_ISSUES N35.
2. **With that field left out of the file, the other 15 stop at the first UGRID write:** `nc4_data_output.cpp` 905,
   `writeUnstructuredDomainUgrid`: "[ type = multiple_file ] is not yet implemented for UGRID files". That is the build's `reference/src/xios`, serial NetCDF; it
   happens with 1 rank, not only with several. `reference/src/xios-par` (parallel NetCDF) exists and links with `gungho_model`
   (`build_gungho_model_xios_par.sh`), but there is no `lfric_atm` link against it. A script for it was written (a fab build
   with the xios-par include and library paths, expected to be about 5 minutes) but the permission system refused running it, so it was not.
   Even with it, cause 1 still stops that one field unless the reference is built without the FPE trap, which is a change to the reference's
   build flags and so the owner's decision.

Nothing in the port changed for this part: with an XIOS file that has COSP fields active the port's `cosp_alg` still runs and
`output_diags_for_cosp` is still not called (no reference to compare against). A port of the write is small (`out->write` of the 16
`cosp__*` fields in `cosp_diags_mod` order, guarded by `write_diag`, with the axes already defined in `multidata_axis_dimensions`) once there is a reference file.

## 2026-12-16 - The Fortran lfric_atm linked against the parallel-NetCDF XIOS

The owner agreed (2026-12-16) to relink the Fortran lfric_atm against `reference/src/xios-par`. The Fortran source was not changed.

- **Why.** `install/lfric_atm.fast-debug` uses the serial-NetCDF XIOS (`reference/src/xios`). When several ranks read a file, that XIOS
  switches to per-rank `multiple_file` mode. So start dumps and IAU increments could not be read on more than one rank, and the
  run aborted at `close_context_definition`. UGRID diagnostic output aborted even on one rank ("[ type = multiple_file ] is not
  yet implemented for UGRID files"), which is one of the two blockers to comparing COSP output (the other is N35).
- **How.** The new script `reference/scripts/build_lfric_atm_xios_par.sh` uses the flags of `build_lfric_atm.sh`, with the xios-par
  headers and library and the MPI NetCDF/HDF5 placed first, as `build_gungho_model_xios_par.sh` does for gungho_model (see the
  xios-par entry above). It saves the source tree's `bin/lfric_atm`, builds, copies the result to `install/lfric_atm.xios-par`,
  and puts the saved binary back. The build was a relink: no source changed. `ldd` shows `libnetcdf_mpi` and `libhdf5_openmpi`.
- **Checks.**
  - On 1 rank, a copy of `glob-gal10-dump` (C12 L70 from the suite's start dump, 4 steps) gives checksums identical to the
    `lfric_atm.fast-debug` reference.
  - On 6 ranks the same case now runs to the end; before, it aborted. Its checksums differ from the 1-rank ones in about the 8th
    significant figure (rho `40DB45539D0AFF48` on 6 ranks against `40DB4553691B855E` on 1), as other cases do across rank counts.
    The port has to match the 6-rank Fortran run.
- **Use.** Use `lfric_atm.xios-par` for references that read a dump, IAU or other XIOS input on several ranks, or that write UGRID
  output. Existing references stay on `lfric_atm.fast-debug`.

## 2026-12-16 - Dump, ancillary and IAU cases on 6 ranks, bit for bit

With `reference/install/lfric_atm.xios-par` (the entry above) the start dump, the ancillaries and the IAU increments can be read on several ranks, so the Fortran has 6-rank references for them and the port is checked against those.

- **New cases** (`make_glob_cases.sh`, one new branch that copies a 1-rank case: `gal10-dump-mpi6`, `-dump-ancil-mpi6`, `-dump-ancil-upd-mpi6`, `-dump-ancil-clim-mpi6`, `-dump-strattrop-mpi6`, `-iau-mpi6`, `-iau-inst-mpi6`, `-iau-da-mpi6`, `-iau-mixed-mpi6`, `-iau-eda-mpi6`). Each has the 1-rank case's `configuration.nml`, `iodef.xml`, mesh and data links, 6 processes (one cubed-sphere panel each) and the same number of steps (4, or 8 for upd, clim, strattrop and the IAU cases). References were made with `run_atm.sh <case> $R/install/lfric_atm.xios-par 6`; each `case_info.txt` says so.
- **One change from the 1-rank cases.** The stand-in ancillaries and IAU increment files are NetCDF classic (64-bit offset). The parallel XIOS opens a file on several ranks with `nc_open_par`, which refuses a classic file ("Attempt to use feature that was not turned on when netCDF was built"; the start dump is HDF5, so it works). The 6-rank cases hold the same files converted with `nccopy -k 4` (same names, same values; git-ignored `ancil/` and `iau/`). `glob-gal10-iau-eda-mpi6/ancil` is a link to `glob-gal10-dump-ancil-mpi6/ancil`, as the 1-rank case links its own.
- **The dump on 6 ranks needed no change in the port.** `atm_glob_gal10_dump_mpi6` matched at once: the start-dump reads are by global cell id and halos were already right.
- **Ancillary orography on several ranks (`ancil.cpp`).** The port refused `orog_init_option 'ancil'` on several processes. The refusal is gone, and two things differ from one process:
  1. `surface_altitude_alg` (average of W3 to the nodes of W0) sums over the cells to halo depth 1, so a vertex or edge on the outside of that ring is summed over only some of its cells. The Fortran's `assign_orography_field` then does "Ensure halo is clean" (a halo exchange of `surf_alt_w0` to the mesh's full halo depth), which replaces those with the owning process's values (the owner's sum, in its own cell order, so bit for bit). The port now does the same exchange on a real W0 field of order 1 on the 2D mesh. For this `FunctionSpace::basis_setup` returns early for W0 above the lowest order (it threw; the space only needs its dofmap, ownership and halo routing here) and the nodes are mapped to the dofs by the dofmap's order (faces, horizontal edges, vertices). Without the exchange the edge values of the outer ring were off by a factor 2 and the run differed from step 1 (rho in the 8th figure, mr2 to mr4 in the 3rd).
  2. The two `Min/max srf_alt_w3` / `srf_alt_w0` log lines are global (reduced over the owned cells and the owned cells' nodes), not the rank's own.
- **IAU on 6 ranks.** The only change is that the "several processes" refusal is removed (`gungho_model.cpp`); the increment reads were already by global cell id.
- **What matches.** On 6 ranks every numeric log line and all nine checksums are identical to the Fortran (6-rank) reference: `glob-gal10-dump-mpi6` (4 steps), `-dump-ancil-mpi6` (4), `-dump-ancil-upd-mpi6` (8, across the step-6 record boundary), `-dump-ancil-clim-mpi6` (8), `-dump-strattrop-mpi6` (8, StratTrop chemistry and FastJX), `-iau-mpi6` (8, time window), `-iau-inst-mpi6` (8), `-iau-da-mpi6` (8, addinf and bcorr multifile), `-iau-mixed-mpi6` (8) and `-iau-eda-mpi6` (8, everything). The Fortran shows no defect here (nothing new for UPSTREAM_ISSUES).
- **Tests** (`port/tests/CMakeLists.txt`, memory in `test_memory.txt`; peak resident, 6 ranks together): `atm_glob_gal10_dump_mpi6` 4.1 GB, `_dump_ancil_mpi6` 4.1 GB, `_dump_ancil_upd_mpi6` 4.1 GB, `_dump_ancil_clim_mpi6` 4.8 GB, `_dump_strattrop_mpi6` 5.6 GB, `_iau_mpi6` 2.8 GB, `_iau_inst_mpi6` 2.8 GB, `_iau_da_mpi6` 2.9 GB, `_iau_mixed_mpi6` 2.8 GB, `_iau_eda_mpi6` 4.2 GB. Each runs in 6 to 20 s.
- **Not done.** `iau_outerloop`, `iau_ts_start > 1` (N27), the coupled-only part of iau_sst and the snow analysis (N31) are as before. Still refused on several processes: LBCs from file and `coarse_nudging`. The reference `PET0.lfric_atm.Log` of each new case is needed by its test (the test compares the port's rank-0 log with it) and is not tracked.

## 2026-12-16 - LBCs from file and nudging (also coarse) on several ranks, bit for bit

The two features that the port still refused on several processes now match the Fortran there. The Fortran references come from `reference/install/lfric_atm.xios-par` (see the two entries above); no Fortran source was changed and no reference binary rebuilt.

- **New cases** (`make_glob_cases.sh`: `ral4-lbcfile-2T-seuk`, `gal10-nudge-newtonian-mpi6`, `gal10-nudge-spectral-mpi6`, `gal10-nudge-newtonian-coarse-mpi6`, `gal10-nudge-spectral-coarse-mpi6`). Each copies the 1-rank case's `configuration.nml`, `iodef.xml`, `file_def_*.xml` and mesh, and holds the same synthetic input file converted with `nccopy -k 4` (the parallel XIOS refuses NetCDF classic; the git-ignored `lbc/` and `nudging/` directories hold only synthetic stand-ins). Every `case_info.txt` names the Fortran binary, ranks, steps and the change from the 1-rank case.
  - `lam-ral4-lbcfile-2T-seuk`: `lam-ral4-lbcfile-seuk` (8 steps of 60 s) on 8 ranks with 2 threads, the set-up of `lam-ral4-2T-seuk` (same `&partitioning`: planar partitioner, automatic panel decomposition; the lbcfile configuration differs from the 2T one only in the LBC settings and the step count).
  - the four `glob-gal10-nudge-*-mpi6` cases: the 1-rank nudging cases (8 steps of 1800 s, C12, one cubed-sphere panel a rank) on 6 ranks. The coarse ones use `reference/mesh-C12_MG_l2` with the nudging mesh C3, so each rank holds a 3 x 3 block of it. The Fortran runs there without complaint, even with the spectral stencil extent 4 (each rank's local C3 mesh then has 53 cells and one ghost). Nothing needed changing in the Fortran or its mesh set-up.
- **LBCs from file on 8 ranks.** The only change is the removal of the "ported for one process" refusal (`gungho_model.cpp`). The reads are by global cell and edge id, and the hydrostatic balance, blending and the boundary mask were already parallel. `atm_lam_ral4_lbcfile_2T_seuk` matches over all 8 steps (149 numeric log lines and all nine checksums identical), including the re-reads of the record window at steps 4 and 8.
- **Newtonian nudging on 6 ranks** also needed no change (`atm_glob_gal10_nudge_newtonian_mpi6`, 8 steps, with the spin-up starting at step 3).
- **Spectral nudging on 6 ranks** needed two changes in `nudging.cpp`, both found from `invoke_convolution_2d_kernel_type` in the Fortran's hand-written `psykal_lite_mod.f90` (the real source's `working/psy/`, not a capture copy):
  1. The difference field is exchanged to the depth of the stencil extent (`halo_exchange(depth=spectral_stencil_extent)` when dirty to that depth). The port exchanged one halo layer (`ops::exchange_if_dirty`), so the far cells of each 13 x 13 stencil were stale. The effect is small (a 3e-8 relative difference in `Field Min/max dtheta fast` from the first nudged step, and 1e-5 in the u checksum by step 8) because the weights of the far cells are small, which is why it looked like round-off.
  2. The convolution and its weights are made on the owned cells only (`get_last_edge_cell`, as the Fortran's loop). The port looped over all cells including the halo, whose stencils reach outside the halo (index garbage, a segfault).
- **Coarse nudging on 6 ranks.** The "one process only" refusal is removed. `prolong_scalar_linear` now loops over the owned coarse cells (the Fortran's intergrid loop) and leaves the fine halos dirty. Before, it also looped over halo coarse cells, whose fine cells need not exist on the process: the map entry is then -1 and the port wrote through `dofmap(-1)`, which corrupted the heap ("corrupted double-linked list") with the stencil extent 4 on C3, where a rank sees most of the mesh (newtonian coarse had passed by luck). With this and the two changes above both coarse cases match.
- **What matches.** 6 ranks, all 8 steps, every numeric log line and all nine checksums identical to the Fortran 6-rank run: `atm_glob_gal10_nudge_newtonian_mpi6`, `_nudge_spectral_mpi6`, `_nudge_newtonian_coarse_mpi6`, `_nudge_spectral_coarse_mpi6`. 8 ranks (2 threads): `atm_lam_ral4_lbcfile_2T_seuk`, 8 steps. The four 1-rank nudging cases and `atm_lam_ral4_lbcfile_seuk` still match.
- **Tests** (`port/tests/CMakeLists.txt`; peak memory, all ranks together, in `test_memory.txt`): `atm_lam_ral4_lbcfile_2T_seuk` 8346 MB (about 145 s), `atm_glob_gal10_nudge_newtonian_mpi6` 2840 MB, `_nudge_spectral_mpi6` 2843 MB, `_nudge_newtonian_coarse_mpi6` 2809 MB, `_nudge_spectral_coarse_mpi6` 2809 MB (7 to 11 s each).
- **Suites.** thr: 451 of 451 pass (`ctest -j4 --timeout 1500`, 2254 s). rsolver64: 199 of 199 pass (its build holds the non-atm regression tests).
- **Fortran defects.** None found; nothing new for UPSTREAM_ISSUES.
- **Not done.** Other rank counts than 6 (nudging) and 8 (LBC file) have no Fortran reference. Coarse nudging with orography, with the prime mesh as nudging mesh, with a ratio other than 4 or an odd one, and the suite's own C48_MG are as before. LBC files with the real Met Office layout (item 11) and `gungho_file` LBCs are not covered. The earlier entries of 2026-12-15 above that say "several processes refused" are superseded by this one.

## 2026-12-16 - COSP XIOS output ported, bit for bit against the Fortran (apart from one never-set level)

`output_diags_for_cosp` (cosp_diags_mod.x90, called by cosp_alg when `write_diag` and `use_xios_io`) is ported: the 16 `cosp__*` fields are written to `lfric_cosp.nc` and the port's file matches the Fortran's on 1 rank and on 6.

- **The two blockers.** (1) Serial XIOS has no UGRID output: `install/lfric_atm.xios-par` (parallel-NetCDF XIOS) writes it. (2) The SIGFPE in XIOS's average (UPSTREAM_ISSUES N35): `install/lfric_atm.xios-par-notrap` (`reference/scripts/build_lfric_atm_xios_par_notrap.sh`: the same binary with only `lfric_atm.f90` recompiled without `-ffpe-trap`). It is used for this case only. **Sanity check first:** glob-gal10-clim-cosp (write_diag off, 1 rank, 4 steps) run with `xios-par` and with `xios-par-notrap`: the checksum files are byte-identical to each other and to the existing reference, and the two logs (1026 lines) are identical but for the time stamps.
- **Cases** (`make_glob_cases.sh gal10-clim-cosp-out` and `gal10-clim-cosp-out-mpi6`): glob-gal10-clim-cosp with `io.write_diag=.true.`, `io.diag_active_files='lfric_cosp'` and `io.write_initial=.false.`; the iodef's `lfric_cosp` file (average, freq_op 1ts, output after the 4 steps) holds the 16 fields, so COSP runs on all 4 steps. 1 rank (Fortran 48 s) and 6 ranks, one panel each (Fortran 13 s). Each case's `case_info.txt` records the binary, ranks, steps and changes. The Fortran's `lfric_cosp.nc` (19 MB) is git-ignored like `lfric_diag.nc` (`.gitignore`); `nc_bits_args.txt` in each case is committed and says how it is compared.
- **Port.** `Output::write_columns` (io/output.hpp, io/xios_output.cpp) sends a physics-store field as `write_field_generic` does: `format_field`'s transpose of the (vdim, hdim) matrix, vdim being the values of one column (ndata times the levels; 4544 for the backscatter), hdim the owned cells, then `cxios_write_data_k82`. `AtmPhysics::cosp_alg` calls it for every diagnostic that `initialise_diags_for_cosp` made a field of, in cosp_diags_mod's order, when `write_diag` and `use_xios_io` are on (apps/gungho_model/atm_physics.cpp). The axes (`multidata_axis_dimensions`) were already defined.
- **What matches.** Every numeric log line and all checksums (compare.py), the file's header (`compare_nc.sh -h`), and the data of all 30 variables bit for bit with `tests/compare_nc_bits` (new; netCDF C API, raw bytes, so NaN patterns count): the 16 COSP fields (isccp_ctp_tau, the CALIPSO histograms and cloud fractions, thermal absorptivity, solar extinction, and calipso_total_backscatter at levels 1 to 70), the time axes, the mesh variables. 1 rank and 6 ranks, first run, no port change needed beyond the write.
- **The level-0 finding (N35).** I expected the never-set level 0 of `calipso_total_backscatter` to be the snan pattern, averaged to NaN. It is not, in the build without the trap: LFRic's field initialiser gives a new field the signalling NaN only when IEEE invalid halting is on (`field_mod.t90` 322-336), which is also why the kernel capture (a trapping build) shows snan. Without the trap the field is a plain `allocate`, and level 0 is heap leftovers. On 1 rank: 32059 of 55296 values are 0, 23237 are small leftovers (denormals up to 2.6e+07), no NaN. On 6 ranks: 39211 are NaN (`0x7fe00000`), 1323 are 0, 14762 are other values. Each run repeats exactly (two 1-rank runs, same text), but the content depends on the binary's allocation history and the rank count, so the port cannot reproduce it; a `MALLOC_PERTURB_` run changes the model itself. So the port keeps the signalling NaN it gives every unset value (`real_unset`, which XIOS averages to NaN: 0x7fe00000 in the file), and the test **leaves level 0 of that one variable out of the comparison and requires NaN there in the port's file** (`compare_nc_bits --port-nan calipso_total_backscatter:full_levels=0`, 55296 values; the other 3870720 values of the variable are compared). Without that exemption the tool reports exactly those 55296 values as different and nothing else.
- **Other fields.** Nothing else behaved unexpectedly: the other 15 fields are written in full by the kernel (zero-filled where unused), so the uninitialised field memory does not show. No new UPSTREAM_ISSUES entry; N35 was rewritten with the no-trap behaviour and the field_mod.t90 cause (real source paths and line numbers checked).
- **Tests.** `regression_atm_glob_gal10_clim_cosp_out` (1 rank, about 23 s alone, 2671 MB peak) and `regression_atm_glob_gal10_clim_cosp_out_mpi6` (6 ranks, about 8 s, 4995 MB peak), `port/tests/CMakeLists.txt`. `run_regression.cmake` gained a step: a reference with `nc_bits_args.txt` (lines `FILE.nc ARGS`) has the file's header compared by `compare_nc.sh -h` and its data by `compare_nc_bits`. The existing `lfric_diag.nc` comparison (ncdump text) is unchanged.
- **Not done.** Other COSP output cases (ISCCP-only, `diag_always_on_sampling`, the 24-step case) have no `-out` reference; level 0 cannot be matched (above). The Fortran notrap binary is for this case only.
- **Suites.** thr: 453 of 453 pass (`ctest -j4 --timeout 1500`, 1569 s; LastTest.log 453 Test Passed, 0 Failed). rsolver64 (rebuilt): 199 of 199 pass (53 s). The two new peaks are in `test_memory.txt` (only those two lines added).

## 2026-12-17 - GPU: multi-rank runs fixed (per-thread column arrays), launch errors made loud

- **Cause of the multi-rank failures on the GPU** (planar skamarock_klemp p1 not converging on 2+ ranks, 6-rank C12 atm runs hanging or running out of memory). Kernels with per-thread column arrays sized for 512 layers (`apply_variable_hx` the largest, 49 kB per thread) made the CUDA runtime reserve local memory for every resident thread, about 2.4 GB per process. When that reservation failed, the launch did nothing and reported nothing: rank 0 ran, the other ranks left the kernel's outputs at zero. A device-then-host check of `apply_variable_hx` showed 4000 of 4640 dofs different on ranks 1 and 2, and none after the fix; the bicgstab residuals then matched the Fortran.
- **Fix.** `lfric::max_column_layers` (`constants.hpp`): 128 on a CUDA build, 512 otherwise (CPU unchanged), set with `-DLFRIC_MAX_COLUMN_LAYERS=n`; used by every per-thread column array (semi-implicit, FFSL, Leonard, transport, intergrid, mass-matrix solver). Largest kernel stack 12 kB; glob_aqua at 6 ranks about 874 MiB of GPU memory per rank. `psy::fence_after_loop` now checks `cudaGetLastError` and throws, so a failed launch stops the run. `~XiosOutput` skips the collective XIOS finalise while an exception unwinds (a failing rank no longer leaves the others waiting).
- **Debug aids, off unless set:** `LFRIC_PROFILE` (per-loop wall time and call count at exit), `LFRIC_SERIAL_KERNELS` (named cell loops serially on the host), `LFRIC_SINGLE_CELL_LAUNCHES` (one launch per cell).
- **On the GPU (`build/cuda`), bit for bit against the Fortran:** mpi_tests on 1, 2 and 6 ranks; all 20 6-rank atm cases (glob_aqua 147 s, glob_gal10 201 s); the 28 scm and 44 glob single-rank atm cases; the 82 non-planar gm tests; the gw and other non-atm tests; the 150-layer planar cases on a build with `LFRIC_MAX_COLUMN_LAYERS=160`.
- **Not working on the GPU:** three 10-rank planar tests (bryan_fritsch dry and moist, grabowski_clark) run out of memory on the 8 GB card; agnesi_mountain and the 300-level robert_moist_smagorinsky case need more layers than the builds allow. Not run: the LAM and BiP atm cases and the other kcap tests.
- **Speed: not started** beyond the profile timers; device libm untouched.
- **CPU:** thr 342 of 342 pass in this worktree (`ctest -j4 --timeout 1500`, 2608 s).

## 2026-12-17 - GPU speed: prefetch managed memory to where each loop runs

- **Where the time went** (glob_aqua, 1 rank, GPU, `LFRIC_PROFILE`, 100 s of loop time of 130 s): not device compute (the device time of every loop is under 1 s in total) but managed-memory page migration. (1) The ordered (reference-order) reductions run on the host and read vectors the device had just written: `X_innerproduct_Y` 19.4 s in 15923 calls. (2) Coloured loops in reference order (`--reference-order`, which the tests use, so shared dofs sum in the Fortran's cell order) run serially on the host over managed memory: `combine_w2_field` 11.7 s, `matrix_vector` 7.8 s, `assemble_w2h_from_w2hb` 6.3 s, `schur_backsub` 5.6 s, `split_w2_field` 4.8 s, `pressure_gradient_p0` 3.2 s. Each such loop faulted every page back one fault batch at a time (about 17 ms for a 1 MB field), then the next device loop faulted them to the device again. Halo exchange is not involved on one rank; setup (basis, extras) is 0.3 s.
- **Fix** (`psy::prefetch_view`, `detail::prefetch_args` in invoke.hpp): before each loop, `cudaMemPrefetchAsync` of every field, operator and CMA matrix argument to the space the loop runs in: the device, or the host for host_libm kernels, ordered reductions and coloured reference-order loops (followed by a fence, so the host does not fault while the copy runs). Results are unchanged (the same arithmetic in the same order; only where the pages sit). `LFRIC_NO_PREFETCH=1` turns it off. New profile labels: `prefetch:<kernel>`, `setup:<kernel>`, `gpu:<kernel>` (CUDA-event device time of cell loops); the table now lists all labels.
- **Times** (1 rank, `ctest`, wall seconds of the test; the machine was shared with another agent's CPU runs, so CPU times are noisy):

| case | CPU thr (loaded) | GPU before | GPU after |
|---|---|---|---|
| glob_aqua | 43 | 86 (130 with the profile on) | 38 |
| glob_gal10 | 77 | 132 | 54 |

  glob_aqua after: time steps 36 s, of which the loops (`LFRIC_PROFILE`) are about 13 s, the prefetches 2 s, device compute 2 s; the rest is host code (translated physics, field allocation, which Kokkos fences on, and the host_libm kernels).
- **Left**: (1) host code between loops (physics, host_libm kernels) still reads managed memory by page fault; prefetching to the host before the physics calls, or running more of it on the device, is the next lever. (2) Reference-order coloured loops stay on the host: device colouring sums shared dofs in colour order, not cell order, so they would not be bit for bit. (3) Ordered reductions need a serial sum (about 80 us each now). (4) Halo exchange on several ranks still copies through whole-field page faults. (5) Device libm: 74 kernels are `host_libm` (transport 15, gungho_model 10, physics 9, si_operators 5, ...); a bit-exact device libm would let them, and the field migrations they cause, leave the host. Not started, no change to results.

## 2026-12-17 - GPU speed: pool the managed field allocations

- **Host-side physics prefetch tried, no gain.** The translated physics works on host copies (`import_field` / `export_field` in atm_fields.cpp copy a field's values out and back), so prefetching the fields to the host before the copy changed nothing (glob_aqua 36.1 s -> 35.7 s, gal10 51.2 -> 51.3); not kept. The physics kernels themselves are 7.1 s of the 36 s (`LFRIC_PHYS_TIMING=1`: lw 2.1, mphys 1.4, sw 1.0, conv_gr 0.9).
- **Real cause of the rest: field allocation.** gdb stack samples showed a quarter of the run inside `make_shared_allocation_record` (Kokkos fences around every managed allocation). A timer in the `FieldT` constructor (`alloc:field` in the profile) showed 31621 allocations taking 10.8 s in glob_aqua (0.34 ms each), before counting the frees.
- **Fix** (field.hpp): on a CUDA build a field's data goes back to a pool of same-sized views when the last copy of the field dies, and is zeroed (`deep_copy`) when handed out again, so a new field is still all zeros. The pool is emptied by a Kokkos finalize hook. `LFRIC_NO_FIELD_POOL=1` turns it off. Allocation time is now 1.1 s for the same 31621 fields. No change on host builds.
- **Times** (1 rank, ctest wall seconds, shared machine):

| case | CPU thr (loaded) | before this commit | after |
|---|---|---|---|
| glob_aqua | 43 | 38 | 29 |
| glob_gal10 | 77 | 54 | 47 |

- **Checks:** thr 342 of 342; on the GPU the 72 single-rank glob and scm atm cases and the 20 mpi6 atm cases pass (run as five ctest groups of at most 24 cases, each one gpu_run.py call).

## 2026-12-17 - GPU, 6 ranks on one card: profile (no code change)

- **glob_aqua mpi6** (rank 0, `LFRIC_PROFILE`; the report is for rank 0 only with a local patch, not kept): test 83 s, time steps 81 s. The five largest labels: field allocation (pool included) 19 s over 31813 calls, setval_X 8.1 s over 20079, inc_X_plus_bY 6.6 s over 16653, setval_c 4.6 s, X_innerproduct_Y 3.9 s over 15923, halo exchange plus dirty marking 3.8 s over 45974. The same loops cost 0.01 to 0.05 ms each on one rank. With six processes the card time-slices between six CUDA contexts, so every launch-and-fence waits for the other ranks' slices (0.4 to 0.6 ms each). It is that, not page migration, that makes six ranks no faster than one.
- **Halo exchange page faults** are 3.8 s of the 81 s (5%). A device gather/scatter version (small managed buffers, MPI on the host) was slower, 16.3 s, because it adds two kernels and two fences to each exchange, each of which waits for a time slice. Prefetching the whole field to the host once before the host loops: 3.8 s -> 3.0 s, test 83 s -> 81 s. Too small to carry through the full gate; the patch is in the scratchpad only, not committed.
- **What would help.** Fewer syncs per loop, or NVIDIA MPS (`nvidia-cuda-mps-control -d` before the run, `quit` after), which lets the six processes share the card without time slicing. MPS is installed (/usr/bin/nvidia-cuda-mps-control); I did not start it, since it is a daemon on a card that Strata and the desktop also use. Skipping `fence_after_loop` between two device loops would also cut it, but host code reads managed memory with no marker that says a fence is due, so that needs every host reader found first.

## 2026-12-17 - More COSP output set-ups and coarse-nudging variants, bit for bit; one ISCCP finding (UPSTREAM_ISSUES N36)

**COSP output (`lfric_cosp.nc`), three more set-ups** (against `install/lfric_atm.xios-par-notrap`, 1 rank; `make_glob_cases.sh` branches `gal10-clim-cosp-{isccp,always,long}-out`, tests `regression_atm_glob_gal10_clim_cosp_{isccp,always,long}_out`):
- **ISCCP only** (`isccp_ctp_tau` and `sunlit_mask`, 4 steps): bit for bit, every value including the file written without `calipso_total_backscatter`, so no level-0 exemption is needed (N35 does not arise). No port change.
- **`diag_always_on_sampling`** (4 steps; the file lists `isccp_ctp_tau` and `calipso_low_cloud`): bit for bit. The Fortran needs the user-defined axis `theta_levels` in the iodef (as it needs `pressure_levels`), because `pv_surface_diags_alg` calls `get_axis_dimension('theta_levels')`; the case's iodef gets it by sed (the shared metadata is untouched). Not an upstream defect. The only log difference from the plain run is one extra "L2 of divergence" line per step; the checksums are identical. Port change: under `diag_always_on_sampling` every diagnostic is active, so `require_inactive` (gungho_model/diagnostics.cpp, "the diagnostic is not ported") now asks `Output::in_output_file` (new virtual, default `is_active`; XiosOutput: `cxios_field_is_active(field, true)`, whether a file lists the field) instead of `is_active`, which the always-on mode makes true for everything.
- **24 steps** (`glob-gal10-clim-cosp-long-out`): bit for bit, after the finding below. The Fortran aborts at step 23 writing `calipso_total_backscatter` ("NetCDF: Numeric conversion not representable": the N35 heap garbage averaged into a float variable), so that field is dropped from the case's file (15 fields), and `lfric_diag` and `lfric_averages` are switched off in its iodef (their 6 h and 12 h outputs hold physics diagnostics the port does not write). The 24-step average of `isccp_ctp_tau` first differed from the Fortran in 4 of 42336 values.
- **The finding (N36).** The `cosp` kernel capture test (`kcap_tests --kernel cosp`, the 24 captures of the long case) failed on calls 19 and 20, one cell, one value moved one pressure bin. The port's `icarus_subcolumn` was identical to the Fortran's `icarus.f90` on the same inputs (the Fortran source built standalone, -O0 to -O2, and the Fortran model run with prints in a scratch copy of the capture build, since deleted: every subcolumn's `tau`, `tb` and `ptop` agreed apart from one). That one has a tiny optical depth (1.9e-6): `emcld` about 1e-6, so `fluxtopinit - (1-emcld)*clr` cancels to a few ULP. Same `fluxtopinit`, `clr` and `emcld` bits gave different `fluxtop` bits: icarus.f90 line 373 is the only real literal in the file without `_wp` (`1.`), and the LFRic build is `-fdefault-real-8`, so that statement is evaluated in double precision and rounded to single. The port now does the same (cosp_mod.cpp). The cloud-top pressure of that subcolumn is 178 hPa in the Fortran and 187 hPa in float arithmetic, either side of the 180 hPa edge. Recorded as N36 (the result depends on the compiler's default real kind).
- Not done: the `isccp_top_height` methods other than 1 stay refused (not in the suite); `calipso_total_backscatter` cannot be compared in a 24-step output (the Fortran stops).

**Coarse nudging, variants of the two coarse cases** (`make_glob_cases.sh gal10-nudge-{newtonian,spectral}-coarse-{orog,r3,r2,prime}`, 8 steps, 1 rank, `lfric_atm.fast-debug`):
- **Ratio 3 and ratio 2** (nudging mesh C4 and C6 on a C12 prime mesh; `gen_mesh_mg2` makes the two-mesh file with the map `dynamics:multigrid_l2`): bit for bit for both methods, with **no port change**. The odd ratio and the non-4 ratio refusals were not in the code (only a note in the roadmap): restriction, prolongation and the Exner/theta mapping were already general. Tests `atm_glob_gal10_nudge_{newtonian,spectral}_coarse_{r3,r2}`.
- **Orography** (`orog_init_option 'analytic'`, dcmip200 mountain 2000 m, `nudging_min_tropopause_level` 20 so that the tropopause search, which reads the nudging mesh's heights, lies below the cases' default 48 and the heights matter): bit for bit for both methods. Port change: the analytic orography is also evaluated on the nudging mesh's own coordinates (`assign_analytic_orography_to`, called from nudging.cpp), as the Fortran's `setup_orography_alg` gives every mesh its own. Tests `atm_glob_gal10_nudge_{newtonian,spectral}_coarse_orog`. **Ancillary orography (`orog_init_option 'ancil'`) stays refused:** it needs the surface altitude mapped to the nudging mesh (`map_scalar_intermesh`) and a case with stand-in ancillaries on a multigrid mesh, which I did not build; a draft of the mapping that was never run against the Fortran was removed rather than left in.
- **The prime mesh as the nudging mesh with `coarse_nudging` on** (`-prime`): not a gap in the port. The Fortran stops at the first nudging step with "Identical source and target meshes." (mesh_mod.F90, `map_scalar_intermesh`), so there is no reference. The port now refuses with the same message. `nudging_mesh_name = prime` with `coarse_nudging` off already worked and is the existing non-coarse case.
- Not done: the 6-rank versions of these (`lfric_atm.xios-par`, NetCDF-4 inputs) were not run.

**Not done:** item 3 (stochastic-physics finite-element SKEB options, murk, easyaerosol_cdnc) was not started; no configuration in the suite uses them.

**Tests and memory.** New (peak RSS, wall time alone): `clim_cosp_isccp_out` 1.33 GB 31 s, `clim_cosp_always_out` 1.34 GB 34 s, `clim_cosp_long_out` 2.40 GB 97 s, the six nudging tests about 0.72 GB and 19 s each; the lines are in `test_memory.txt` (only those nine). The 24 `cosp` captures of the long case now pass in `kcap_tests`.
- **Suites.** thr: 462 of 462 pass (`ctest -j4 --timeout 1500`, 1983 s; LastTest.log 462 Test Passed, 0 Failed). rsolver64 (rebuilt): 199 of 199 pass (196 s; LastTest.log 199 Test Passed, 0 Failed).

## 2026-12-17 - Finite-element SKEB options and 6-rank coarse-nudging variants, bit for bit

**SKEB with the finite-element options** (`skeb_numerical_dissipation`, `skeb_rot_du`, `skeb_div_du` = 'fe'; every rose-stem configuration sets 'fd', the options are in `skeb_main_alg_mod.x90`). Cases (`make_glob_cases.sh`: `gal10-stph-fe-{nd,rot,div,all,all-np6}`, copies of `glob-gal10-stph` with the option(s) changed; Fortran `lfric_atm.fast-debug`, 4 steps, 1 rank, and 6 ranks for `-np6`, which has its own reference because the 1-rank and 6-rank Fortran runs differ, N14). The Fortran runs all of them; each differs from the finite-difference run in every checksum.
- **Port** (`stochastic_physics.cpp`, new `skeb_kernels.hpp`): 
  - `skeb_ndisp_alg` (`AtmPhysics::skeb_ndisp_fe`): the horizontal wind of W2 to W2H (`extract_uv`), its divergence (`div_h`, a new cached W3 from W2H operator made with the existing `compute_div_operator`, then the inverse W3 mass matrix), the vorticity (transposed curl, `enforce_bc`, a W1 mass-matrix solve, `set_w1h_dofs`), the strong curl of that and the weak gradient of the divergence (a W2H mass-matrix solve), both converted to Cartesian at the cell centre (`dg_convert_hdiv_field`), their squared norms (`dot_product_of_components`), and `k_amp = 3 delta_x^4 / (128 dt)`.
  - rotational increments: the new operator `project_ws_to_w1_operator` (direction 3, spherical branch with `chi2llr` and `sphere2cart_vector`), `matrix_vector`, a W1 mass-matrix solve, the new `strong_curl` evaluator and a factor -1.
  - divergent increments: `transpose_matrix_vector` with `div`, -1, `enforce_bc`, `set_any_dof` (top face), a W2 mass-matrix solve and the new `scale_by_lat` (a host loop over the owned cells, as the finite-difference code; the 2D W2's dofmap has the same six dofs as the 3D one, so the Fortran's `map_2d` is in range).
  - The finite-element numerical dissipation reads the wind at the start of the step (`u_n` = the stepper's `state_n(igh_u)`, as `fast_physics_alg`'s argument): the three stepper call sites now pass it (`physics.hpp`, `AtmPhysics::fast_physics`).
- **What matches.** Every numeric log line and all nine checksums, over all 4 steps: `atm_glob_gal10_stph_fe_nd`, `_fe_rot`, `_fe_div`, `_fe_all` (1 rank) and `_fe_all_np6` (6 ranks, against the Fortran on 6). The finite-difference cases (`atm_glob_gal10_stph`, `_np6`) and the 13 stph kernel captures still match. The first run of each was bit for bit, with no debugging needed.
- **Not checked at kernel level.** The six new kernels have no capture tests (`kcap`): the capture build of the Fortran has no sites for them. They are covered by the five regression cases.
- **Fortran defects.** None found (`dot_product_of_components_code` takes the dot product of the component vector with itself, which is what a norm needs). Nothing new for UPSTREAM_ISSUES.
- **Restarts: not done.** The port has no checkpoint writing or reading for any prognostic (xios_output.cpp: "the port writes no checkpoints"; no restart test exists), so there is no pattern to extend to the stochastic state; the Fortran side (`checkpoint_write`/`_read`) was not explored.

**Coarse nudging on 6 ranks** (`make_glob_cases.sh`: `gal10-nudge-{newtonian,spectral}-coarse-{orog,r3,r2}-mpi6`; Fortran `lfric_atm.xios-par`, `nccopy -k 4` copies of the 1-rank cases' `nudging/nudging.nc`, one cubed-sphere panel per rank, 8 steps). All six match the Fortran on 6 ranks with no port change (every numeric log line and all nine checksums): the orography on the nudging mesh, and the C4 (ratio 3) and C6 (ratio 2) nudging meshes. Note for `run_atm.sh`: an empty binary argument (`""`) means the serial-XIOS default, so the 6-rank runs must be given `reference/install/lfric_atm.xios-par` as an absolute path; the `case_info.txt` text of the existing `-mpi6` nudging cases says `""` (corrected in the script for new cases).

**Murk and easyaerosol_cdnc: not done.** `easyaerosol_cdnc` is `.false.` in the base config and in every opt (`rose-app-climate.conf` sets only `_lw` and `_sw`): no suite configuration uses it, so it stays refused. Murk is used (the `murk` opt in the ral4 UK task, `tasks_lfric_atm.cylc` line 864), but needs aerosol 'um' (not ported), the murk emission ancillary (Met Office data), tracer advection, `murk_alg`, boundary-layer mixing, visibility, CASIM and SOCRATES aerosol changes: a project of its own, not started.

**Tests and memory.** New tests (peak RSS, all ranks; wall time in the suite with 4 jobs): `atm_glob_gal10_stph_fe_nd` 814 MB (23 s), `_fe_rot` 787 MB (17 s), `_fe_div` 712 MB (15 s), `_fe_all` 821 MB (24 s), `_fe_all_np6` 3276 MB (7 s); the six `atm_glob_gal10_nudge_{newtonian,spectral}_coarse_{orog,r3,r2}_mpi6` 2.82 GB each (9 s). Lines added to `test_memory.txt` (only those eleven).
- **Suites.** thr: 473 of 473 pass (`ctest -j4 --timeout 1500`, 2354 s; LastTest.log 473 Test Passed, 0 Failed). rsolver64 (rebuilt): 199 of 199 pass (248 s; LastTest.log 199 Test Passed, 0 Failed).

## 2026-12-17 - Checkpoint writing and restart (glob-gal10), bit for bit

- **Port** (new `checkpoint.cpp/.hpp`; `Config::Io` checkpoint_read/write/times/stem; XIOS file/field API additions in `xios_api.hpp`, `xios_output.cpp`): writes `<stem>_<%010d step>.nc` as the Fortran does (CF `node_cf/edge_cf/face_cf` domains with `dim_i_name` = mesh name, field order from process_gungho_prognostics, the persistor extras, then process_physics_prognostics; the reference-state and `*_rts` fields present only when `(first-1)%n != 0 || last%n != 0`). Restart reads theta, rho, exner, mr, h_u/v_u (recombined to u), the refs and the physics prognostics; the calendar start moves by `(first_step-1)*dt`; the SI/TR-BDF2 steppers rebuild their reference operators from the saved refs when a restart starts off a reset step.
- **Matches.** Checkpoints at step 4 (92 variables) and 5 (119, with refs and rts): header and data bit for bit (`atm_glob_gal10_ckpt_w4`, `_w5`). Restart from the Fortran's step-4 and step-5 checkpoints, to step 8: every numeric log line and all checksums identical (`_r4`, `_r5`; skipped when the git-ignored checkpoint is absent). A port read-then-write run (4 to 8) writes a step-8 checkpoint identical to the Fortran's.
- **Restart bug found on the way.** The port's restart diverged at the first step because `model.timestep` was 0 at initialisation, and the illuminate/radiation date logic keys on it: it now starts at `timestep_start-1`.
- **Fortran.** The restart is bit-reproducible against the straight run (checksums of restarts from 4 and 5 equal the straight 8 steps). The fast-debug (FP-trapping) build dies with SIGFPE in netcdf `nc4_convert_type` writing an axis in a read-then-write run; `lfric_atm.xios-par-notrap` completes and matches the port. Looks like a trap-build artefact in XIOS' axis write, not a model defect; not recorded as N37.
- **Not done.** Restart with a start dump or ancillaries (throws), stochastic physics random state and SPT/SKEB arrays, encorr, age-of-air, LAM, casim, electric, radaer, cosp, murk, glomap-ukca, strattrop chemistry (all throw "not ported" when checkpointing is requested); 6 ranks.

## 2026-12-17 - Checkpoints: stochastic-physics state, energy correction and age of air, bit for bit

- **Stochastic physics** (cases `glob-gal10-stph-ckpt-{w2,w3,r2,r3}`, `make_glob_cases.sh`; Fortran `lfric_atm.fast-debug`, 1 rank). The Fortran's checkpoint holds, after the reference fields and any encorr value, the generator's `random_seed(get=)` (8 values) and the SPT and SKEB `spectral_coeffc`, `spectral_coeffs` and `power_law` as `io_value`s on the `stph_spectral_dimensions` axis (`gungho_model_mod.F90` 309-335, `gungho_init_fields_mod.X90`). Port: `GfortranRandom::get()`, `Output::write_values` (a (1, n) array), `AtmPhysics::stph_value`/`stph_set_value`, the field list and the read in `checkpoint.cpp` (the restart overrides the generator and arrays after initialisation), and the axis sized in `multidata_axis_dimensions`. Checkpoints at steps 2 and 3 (99 and 126 variables) bit for bit; restarts to step 4 match every numeric log line and all nine checksums. The Fortran's restart checksums equal its straight 4-step run.
- **Energy correction and age of air** (cases `glob-gal10-ageenc-ckpt-{w2,w3,r2,r3}`: glob-gal10 with `transport_ageofair` on and `encorr_usage='apply'`, `reset_hours=1`). The checkpoint holds `temperature_correction_rate` first among the extras and `ageofair` last among the gungho prognostics. Port: `read_checkpoint_encorr` (`gungho_model.cpp`), the age-of-air field exposed from `tracer_transport.cpp` (`ageofair_field`). Checkpoints (121 variables at step 3) and restarts bit for bit.
- **Climate case (glob-gal10-clim), not verified.** `glob-gal10-clim-ckpt-*` cases exist, with their own iodef that adds the `grid_def_radaer_ctl.xml` include (the shared nwp iodef lacks it, and the Fortran stopped on `var_full_face_grid_cf` without it) and COSP off; their 1-rank Fortran references run, and the Fortran restart equals the straight run. The port's field lists for offline oxidants, aerosol precursors, GLOMAP-UKCA, emissions and the radaer diagnostics (from `create_physics_prognostics_mod.F90`) are coded in `checkpoint_field_names` and build, but the cases have not been run against the Fortran and have no tests.
- **6 ranks: not run.** The 6-rank Fortran checkpoint run (`lfric_atm.xios-par-notrap`) was refused by the session's permission check; it waits for the owner. The case-script branch was kept out of the commit.
- **Tests and memory.** Eight new tests, peak RSS 704-801 MB each; lines in `test_memory.txt`. thr: 485 of 485 pass (`ctest -j4 --timeout 1500`, 2359 s).

## 2026-12-17 - Climate-case checkpoints (glob-gal10-clim) bit for bit

- The field lists in `checkpoint_field_names` for the climate configuration (offline oxidants, aerosol precursors, GLOMAP-UKCA, emissions, radaer diagnostics), coded from `create_physics_prognostics_mod.F90` last time, were run for the first time against the 1-rank Fortran references `glob-gal10-clim-ckpt-{w2,w3,r2,r3}`: **no port change was needed.** Checkpoints at steps 2 (188 variables) and 3 (215) match header and data bit for bit (`compare_nc_bits`); the restarts to step 4 match every numeric log line and all nine checksums.
- thr: 489 of 489 pass (`ctest -j4 --timeout 1500`, 1789 s). Tests `atm_glob_gal10_clim_ckpt_{w2,w3,r2,r3}` (`port/tests/CMakeLists.txt`); peak memory 1299, 1303, 1199, 1156 MB (lines with +10% in `test_memory.txt`); 17-32 s each.
- **6 ranks: not run.** The coordinator relayed the owner's approval for the 6-rank Fortran checkpoint references (`run_atm.sh glob-gal10-ckpt-w4-mpi6 .../lfric_atm.xios-par-notrap 6`), but the session's permission check refused the command again; per the rules it was not reshaped. The case-script branch for the `-mpi6` cases is still not in `make_glob_cases.sh` (the draft is in the scratchpad).
- **Other groups (casim, LAM/lbc, cosp, strattrop, restart from a start dump): not done.** No existing case has a checkpoint reference; each needs its own Fortran reference and port field lists plus state reading, which this session did not reach.

## 2026-12-18 - GPU: LAM and BiP cases, lazy fences (no gain), MPS

- **LAM and BiP atm cases on the GPU** (single and multi-rank, `build/cuda`): all 15 pass bit for bit except the two 8-rank, 2-thread cases, `lam_ral4_2T_seuk` and `lam_ral4_lbcfile_2T_seuk`, which stop with "CUDA kernel launch failed: out of memory". It is the same with `LFRIC_NO_FIELD_POOL=1 LFRIC_NO_PREFETCH=1`, so neither the pool nor the prefetch causes it: eight ranks, each with its CUDA context and the local-memory reservation for the largest kernel stack (about 12 kB per thread at 128 layers), need about 7 GB, and the desktop already holds 0.9 GB of the 8 GB. With `-DLFRIC_MAX_COLUMN_LAYERS=80` (the cases have 70 layers; build dir `build/cuda80`) both pass bit for bit (35 s and 67 s). Use that build for 8-rank LAM runs; the default stays 128.
- **Lazy fences tried, no gain, not kept.** Dropping the fence after device loops (with `FieldT::data()`, `OperatorT::matrix()` and the halo exchange waiting for the device when host code asks) gave glob_aqua 27.8 s (eager 26.7 s) and mpi6 84.6 s (eager 80.1 s). Other syncs remain in every step (reductions, the zeroing of pooled fields, host loops, prefetch to the host), so the loop fences were not what the ranks waited for.
- **NVIDIA MPS** (`port/tests/gpu_mps_run.sh CMD...`, run inside gpu_run.py: a private MPS daemon with pipe and log directories under $TMPDIR, stopped by a trap on every exit path; no root, no change to the compute mode; checked that no daemon is left). 6 ranks on one card, `build/cuda80`, test wall seconds, results bit for bit in both:

| case | without MPS | with MPS |
|---|---|---|
| glob_aqua_mpi6 | 82 | 31 |
| glob_gal10_mpi6 | 102 | 40 |

  (1 rank: aqua 29, gal10 47; six ranks with MPS are now faster than one.) The remaining 6-rank cost is no longer time slicing.

## 2026-12-18 - GPU: all 20 6-rank atm cases under MPS; device libm survey

- **All 20 `-mpi6` atm cases, `build/cuda` (default 128 layers, 6 ranks fit), bit for bit with and without MPS.** Run as four groups of five, each one `gpu_run.py` call (with MPS: `gpu_mps_run.sh ctest ...`). Test wall seconds:

| case | no MPS | MPS |
|---|---|---|
| glob_aqua | 82.5 | 31.0 |
| glob_gal10 | 102.6 | 39.9 |
| gal10_cons | 21.0 | 10.5 |
| gal10_clim_cosp_out | 31.5 | 13.5 |
| gal10_ukca_long | 153.2 | 58.5 |
| gal10_dump | 21.8 | 11.0 |
| gal10_dump_ancil | 22.1 | 11.3 |
| gal10_dump_ancil_upd | 38.8 | 18.0 |
| gal10_dump_ancil_clim | 53.5 | 22.8 |
| gal10_dump_strattrop | 91.6 | 36.5 |
| gal10_ukca | 27.4 | 12.4 |
| gal10_iau | 35.6 | 15.7 |
| gal10_iau_eda | 40.4 | 19.3 |
| gal10_iau_inst | 35.2 | 15.7 |
| gal10_iau_da | 37.3 | 17.2 |
| gal10_iau_mixed | 36.2 | 16.0 |
| gal10_nudge_newtonian | 34.1 | 15.1 |
| gal10_nudge_spectral | 34.0 | 15.3 |
| gal10_nudge_newtonian_coarse | 34.2 | 14.8 |
| gal10_nudge_spectral_coarse | 34.4 | 15.0 |
| **total** | **967 s** | **409 s** |

  Groups took 391/228/176/173 s without MPS and 153/100/80/76 s with. No MPS daemon was left running. **MPS is now the documented way to run multi-rank GPU tests** (ATM_SUITE_ROADMAP.md).
- **Device libm survey** (static count over the 74 `host_libm` kernels, no code change). Functions the kernels reach (directly or through `science/idealised.hpp`, `science/coordinates.hpp`): `cos` (28 sites, 9 kernels), `sin` (23, 7), `log` (20, 12), `exp` (13, 8), `pow` (11, 10, including `fortran_real_pow`), `acos` (1). `sqrt` (14 sites) is correctly rounded on the device and needs nothing. About 40 of the 74 kernels show no direct call: they reach libm through the coordinate transform (`ChiTransform`) or idealised profiles. Quadrature setup also calls `cos` (host, once).
- **Device libm: done for double precision (2026-12-18, glibc 2.43 downloaded with the owner's OK, never built or run).** `port/src/infrastructure/glibc_libm.hpp` (+ generated `glibc_libm_tables.hpp`, from `port/tools/gen_glibc_libm_tables.py`) ports glibc 2.43's own `exp`, `log`, `pow`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2` and `log10` (LGPL header names the glibc files). On this CPU glibc picks its `_fma` ifunc variants, so the FMA positions were read from GCC's optimized tree dump of the glibc source compiled with `-mfma -mavx2` and written as explicit `fma()` calls; nvcc runs with `--fmad=false`, so only those fuse. `lfric::dlibm` (`device_libm.hpp`) calls the port in device code (double only) and the host libm on the host; `psy::exp` etc. are now `dlibm`. Checks (`port/tests/libm`): host checker 0 mismatches against the installed libm over 360M random samples per function, edge neighbourhoods and a sweep of 2^32 top-bit patterns (pow: fewer samples; atan2: no sweep); device checker 0 mismatches over about 4.4-4.6G inputs each for exp, log, sin, cos, acos, asin, tan, atan, log10, and 303M/305M for pow and atan2 (no sweep).
- **host_libm removed from 68 of 73 kernels.** Two things stopped the rest. (1) Kernels templated on `Real` run with `Real = float` in the mixed-precision solver; CUDA's float `log`, `exp`, `tan` differ from glibc's, and only double is ported, so they declare `host_libm = std::is_same_v<Real, float>` (first attempt without this broke `glob_aqua_dyn`: u differed by 1e-2, found by bisecting the flags). (2) `compute_mass_matrix_w1` and `_w2` need 84,544 and 56,896 bytes of stack per thread on the device (`cuobjdump -res-usage`; all other kernels at most 12,336); CUDA reserves that for every resident thread, about 6 GB per rank, which made 6-rank cases without MPS run out of memory (`gal10_mol`, `hd209458b`, `stph_np6`, `trbdf2`). They stay on the host. Gates on the final tree, bit for bit: all 72 one-rank glob and scm atm cases; all 20 `-mpi6` cases under MPS; CPU thr ctest (see below).
- **Speed** (1 rank, test wall seconds; other jobs were using the CPU during the gate): `glob_aqua` 29 -> 25.5, `glob_gal10` 47 -> 39.6. mpi6 under MPS, `glob_aqua` 31 -> 33.7, `glob_gal10` 40 -> 46.0 (a CPU-contended run, not a clean measurement). Left: float libm (needs glibc's flt-32 routines), cbrt, sinh, cosh, tanh, erf and the like are not ported and must not be called from device kernels; the port matches this CPU's `_fma` variants, not the sse2 or fma4 ones.

- **CPU suite after the final flag edits** (2026-12-18, rerun after the /tmp quota stop): thr 342 of 342 pass.

## 2026-12-18 - Checkpoint and restart on 6 ranks (glob-gal10-ckpt-*-mpi6), bit for bit; the Fortran's 6-rank restart is not reproducible, and the port reproduces that

- **Cases.** `glob-gal10-ckpt-{w4,w5,r4,r5}-mpi6` (the `-mpi6` branch of `make_glob_cases.sh gal10-ckpt-*`, merged by hand into the current script), Fortran `lfric_atm.xios-par-notrap`, 6 ranks, run by the owner. The checkpoint is one file, as on 1 rank. `restart_gal10_*.nc` are git-ignored (`reference/atm/glob-gal10-ckpt-*/restart_*.nc` already covers them).
- **Result: no port change.** `atm_glob_gal10_ckpt_{w4,w5}_mpi6`: log, checksums and checkpoint (header and data, `compare_nc_bits`) identical. `_r4_mpi6`, `_r5_mpi6`: all 240 numeric log lines and the checksums identical. Peak memory 2930, 2954, 2817, 2847 MB (lines with +10% in `test_memory.txt`); 6-9 s each.
- **The finding: the Fortran's 6-rank restart differs from its straight run** (w4, w5 equal the straight 6-rank run to the checkpoint; r4 and r5 differ from it and from each other by step 8), though its 1-rank restart is bit-reproducible. The port reproduces the Fortran's r4 and r5 exactly, so the port carries the same mechanism, and could be used to find it.
- **Cause.** The two runs differ at the first solve of step 5 through `rhs_u`, whose first input to differ is the u increment of the implicit boundary layer (`du_bl`); its input `u_in_w3`/`v_in_w3` (cell-centre winds of `map_physics_winds`) differs at 2626 and 4440 of 120960 owned values on rank 0 at the start of step 5, while `u`, `theta`, `rho`, `exner`, the SI operators and the bl_imp_du inputs `u_physics`, `wetrho_in_w2`, `dA`, `dtrdz` are identical. At the end of a step the Fortran calls `map_physics_fields_alg` (`semi_implicit_timestep_alg_mod.X90:1289`): `map_physics_winds` runs `dg_convert_hdiv_native_kernel_type` over `1..last_edge_cell` and reads u at the faces of the owned cells *without a halo exchange* of u (`physics_mappings_alg_mod_psy.f90`, `invoke_4`: no `halo_exchange` before the loop); only the next call, `split_wind_alg` (`invoke_13`, `wind_proxy%halo_exchange(depth=1)` when dirty), exchanges u and gives every annexed face the owner's value. After a timestep the annexed faces of u hold the rank's own value, which differs from the owner's in the last bits (the same effect as dA, Finding 12/13). So in a straight run `u_in_w3`, `v_in_w3` (and the fields built from them) are made from the unreconciled annexed faces, and u itself is only reconciled afterwards. A checkpoint holds one value per face, the owner's, so a restart builds them from reconciled values. The difference is rounding-level, is invisible to u at the start of the next step (it has been exchanged), and enters through the winds the physics reads. On 1 rank there are no annexed faces.
- **Proof in the port** (temporary instrumentation, not kept): halo-exchanging u (`set_dirty`, `halo_exchange(1)`) at the end of step 4 of the straight 6-rank run, before `map_physics_fields`, gives at step 8 the Fortran r4's checksums exactly (rho 40E24E3F3CE6CCF0, theta 41FF1B9C19B0135B, u 44B860F2C9F530D2); the same at the end of step 5 gives the Fortran r5's (40E24E3F3CE6924F, 41FF1B9C19AE72D0, 44B860F2C94257AB). So the whole r4/r5 difference is that one exchange.
- **Suite.** The four new tests pass; the full thr suite, rerun after the pause (2026-12-18), passes 493 of 493. Logged as UPSTREAM_ISSUES N37.

## 2026-12-18 - Reading the input files through XIOS: the Fortran's read path (map, before any code moves)

Goal: the port reads its start dump, ancillaries, LBC, IAU, nudging and checkpoint files through XIOS as lfric_atm does (each
process receives only its own cells), instead of every process reading whole files with NetCDF. Branch `xios-read`.
Sources read: `lfric_xios_read_mod`, `_file_mod`, `_time_axis_mod`, `_context_mod`, `_metafile_mod`, `_utils_mod`,
`driver_io_mod` (core); `gungho_setup_io_mod`, `gungho_model_mod` (before_context_close, persistor),
`gungho_init_fields_mod`, `init_ancils_mod`, `init_altitude_mod`, `create_fd_prognostics_mod`, `create_lbcs_mod`,
`init_gungho_lbcs_alg_mod`, `create_nudging_fields_mod`, `gungho_time_axes_mod`, `time_dimensions_mod`,
`multidata_field_dimensions_mod`, `variable_fields_mod`, the IAU readers (`create_iau_fields_mod`, `iau_firstfile_io_mod`,
`iau_multifile_io_mod`, `iau_time_control_mod`) and the rose-stem XML (`file_def_*.xml`, the cases' `iodef.xml`).

### Common machinery

- **When.** `init_io` (driver_io_mod) runs right after `init_fem`, before the orography: it initialises the context (calendar,
  UGRID domains and vertical axes of the prime mesh and of any `multires_coupling_mesh_tags` mesh, as `<mesh>_node/_edge/_face`),
  registers every file of `init_gungho_files`, runs `before_context_close` (persistor fields, `sync_multidata_field_dimensions`,
  `sync_time_dimensions`) and closes the definition. Every input read comes after. The port closes its context last in
  `initialise` (after all its NetCDF reads), so the context has to move to where the Fortran makes it.
- **Registration of a read file** (`register_with_context`, none of the input files is given a field list): set `name` (the
  path, no `.nc`), `type="one_file"`, `mode="read"`, the convention (the XML's, else CF if the model says so, else UGRID),
  `time_counter="none"`, `output_freq` (the model's `freq` if any and the XML has none; else the XML's; else an error),
  the field group `<id>_field_group` (or `checkpoint_fields`) found or added, `read_metadata_par=.true.` on the file and
  `read_access=.true.` on the group, then group and file `enabled`. The fields themselves are the XML's. With no field list,
  `close_context_definition`'s `recv_fields` does nothing: every read is an explicit `xios_recv_field` (rank-1 real64 array).
- **read_field_generic** (most reads): receive `last_dof_owned` values; `inverse_format_field` (XIOS's (levels x ndata, columns)
  matrix to column order; real64: `LARGE_REAL_NEGATIVE` (-huge) to RMDI after the copy); `post_read`: halos dirty, and a
  depth-1 halo exchange for horizontally continuous spaces only (W2H here). W3 and Wtheta halos are left dirty. Integer
  fields truncate (`int()`).
- **read_field_time_var** (time axes): receive `<name>_data`, the whole time series (domain `ni` x vertical levels x the
  file's time length x ndata) in one call; `LARGE_DP_NEGATIVE` to RMDI; pick the records `index_data(1:window)`; within a
  column the order is level, ndata, window (window fastest); W2H halo-exchanged. The time windows, alignment, update and
  population dates and the linear interpolation (`time_axis_type`) are LFRic's, not XIOS's; the record dates come from
  `read_time_data`, which reads the file's `time` (or `month_number`) **with NetCDF directly**, on rank 0 and broadcast.
  `sync_time_dimensions` sizes `lbc_axis`, `reynolds_timeseries`, `emiss_axis` and `nudging_time_axis` from those time
  lengths before the context closes; `monthly_climatology` is a fixed 12 (`sync_multidata`); `nudging_levels` is
  `num_ref_data_levels`.
- **Dates.** Init reads happen at the XIOS start date (calendar_start plus `(timestep_start-1)*dt`). `clock%tick` updates the
  XIOS calendar to the step before the step runs, so reads during step N (LBC, nudging, ancils) see `start + N*dt`.

### Per input

| Input | XIOS file id (XML) | Fields received | Routine and time |
|---|---|---|---|
| Checkpoint restart | `lfric_checkpoint_read` (iodef: read, 1ts, cyclic; model: CF, freq ts_start-1 (the XML wins), group `checkpoint_fields`) | `restart_<name>` for every checkpointed prognostic (gungho, then the persistor's extras, then physics), each added by `add_field(RESTARTING)`: dictionary name and precision, `grid_ref`+`_cf` (else `domain_ref`+`_cf`, `axis_ref`), operation `once`, `read_access` | `read_checkpoint(prognostic_fields)` in hash order, each `read_field_generic` (not `checkpoint_read_xios`, which lfric_atm never uses); log "Reading UGRID checkpoint for <name>"; then `combine_complex_prognostics`, `moist_dyn_factors`. Later `temperature_correction_rate` (r_def io_value), `random_seed` (`int()` of reals) and the SPT/SKEB arrays (io_values, size of the array) |
| Start dump | `read_lfric_fd_dump` (iodef: UGRID, read, 1ts) | `read_` + name: `ew_wind_in_w3`, `ns_wind_in_w3`, `dry_rho_in_w3`, `upward_wind_in_wtheta`, `theta_in_wtheta`, `mv/mcl/mcf/mr_in_wtheta`, `area/bulk/liquid/frozen_fraction`, `zh`, `z0msea`, `dust1/2_mmr`; with ancils also the surface, soil, tile and snow fields (`land_tiles`, `soil_levels`, `snow_layers_and_tiles` axes) | `read_state(fd_fields, prefix='read_')`, read_field_generic, hash order, log "Reading <name>"; then `map_fd_to_prognostics`. With ancils, `read_state(ancil_fields)` reads the dump's surface fields |
| Fixed ancils | `orography_mean_ancil` (`surface_altitude`, face, once) first, in `init_altitude`; then `land_area_ancil`, `surface_frac_ancil`, `soil_ancil`, `soil_rough_ancil`, `hydtop_ancil`, `orography_subgrid_ancil`, `soil_dust_ancil`, `urban_ancil`, `emiss_so2_nat_ancil` | names as the XML ids (`land_area_fraction`, `land_tile_fraction` on `land_tiles`, ...) | read_field_generic via `read_state(ancil_fields)` (no prefix); time-varying fields log "Read method for X not set up" there |
| Updating ancils | `plant_func_ancil`, `sea_ancil`, `sst_ancil`, `sea_ice_ancil`, `ozone_ancil`, `aerosols_ancil`, `albedo_*`, UKCA emissions and oxidants, `easy_*` (output_freq: XML or the case's override) | `<field>_data` on grids face x `monthly_climatology` / `emiss_axis` / pft / 3D monthly / bands monthly | time_axis_type per file: setup, align, `update_fields` (read_field_time_var) and populate at init; each step (end of step) `step`, re-read when `next_update <= now`, shift, populate |
| LBC file | `lbc` (file_def_lbcs.xml; case output_freq 4mi, cyclic) | `lbc_theta_data`, `lbc_exner_data`, `lbc_h_u_data` (edge), `lbc_v_u_data`, `lbc_q/qcl/qcf/qrain_data` on `*_time_grid` (`lbc_axis`) | time axis `lbc_time`, interpolating, window 3; `init_lbcs_file_alg` then `update_lbcs_file_alg` at the start of each step |
| IAU | `iau`, `iau_pert`, `iau_surf`, `iau_sst` (file_def_iau.xml, 1ts) | `u_in_w3_inc`, `v_in_w3_inc`, `exner_inc`, `rho_r2_inc`/`rho_inc`, `theta_inc`, `q_inc`, `qcl_inc`, `qcf_inc` (+ `_pert`), the surf and sst increments | `read_state` at init, read_field_generic. Multifile (addinf, bcorr, ainc): **separate XIOS contexts** `multifile_context_<name>`, each with its own step calendar, a file `iau_addinf_fields` / `iau_bcorr_fields` / ... registered with a field list (fields made in code on `w3_grid`/`wtheta_grid`), read at its `close_context_definition` (`recv_fields`), at step `nint(start/dt)+1`, finalised a step later |
| Nudging | `nudging` (file_def_nudging.xml; case 1h, cyclic) | `u_`, `v_`, `temperature_`, `surface_pressure_nudging_ext_ref_data` on `nudging_input_full_grid` / `_2D_grid` (face, or `multigrid_l2_face` for coarse nudging, with `nudging_time_axis`, `nudging_levels`) | time axis `nudging_time`, interpolating, window 3; init after `map_physics_fields`, then each step after the LBCs |

### What the port does today, and where it differs

- All values are read with `nc_get_var_double` of whole variables on every rank and placed by global cell/edge id into every
  local cell, halos included. The Fortran's halos come from XIOS's owned values (W2H by exchange, others dirty until used);
  the values are the same, so this cannot change a result.
- No `-huge` to RMDI replacement (no case file has missing values, so no result depends on it).
- Integers from a checkpoint are rounded (`lround`), the Fortran truncates (`int()`): the same for the integral values stored.
- The time-axis bookkeeping (`time_axis.cpp`) is already the Fortran's, except that the port re-reads the records from NetCDF
  at each population where the Fortran keeps the window from the last update: the values are the same records.
  `read_time_data` stays NetCDF in the Fortran too, so `time_axis.cpp` keeps its NetCDF time read; what moves to XIOS is the
  data. `time_axis.cpp` does not become redundant.
- The XIOS context is created last; `sync_time_dimensions` and `nudging_levels` are not ported; there are no domains for a
  second (coarse nudging) mesh; there is one context only.

## 2026-12-18 - Reading through XIOS, 1: the checkpoint restart

- **The context moves to `init_io`'s place.** `initialise_io` (diagnostics.cpp) now builds and closes the XIOS context right
  after the function spaces and the multigrid chain, before the orography, as driver_io_mod's `init_io` does; every read
  comes after it. `initialise_output` keeps only the output clock's first step and the initial diagnostics. The multidata
  axis sizes need `jules_control_init` (and SOCRATES's set-up) that early, so `AtmPhysics::basic_initialisations` runs them
  from the namelist first (both are idempotent; the physics set-up runs them again later, as before).
- **Machinery** (`io/input.cpp`, `xios_output.cpp`): `register_read_file` is `register_with_context` for a read file;
  `Output::recv` is `xios_recv_field` (`cxios_read_data_k81`); `Output::read_field` is read_field_generic (owned dofs, XIOS's
  (levels x ndata, columns) order to columns, -huge to RMDI, halos dirty, a depth-1 exchange for W0/W1/W2/W2H/Wchi only);
  `read_columns` the same into a plain array (the physics store). The XIOS calls are added to `xios_api.hpp`.
- **The checkpoint.** `lfric_checkpoint_read` is registered as gungho_setup_io does (path, freq `ts_start-1`, which the
  XML's 1ts overrides with the Fortran's warning; CF; group `checkpoint_fields`), and each checkpointed name gets its
  `restart_<name>` field (the persistor's `add_field(RESTARTING)`: the dictionary entry, `read_access`). The prognostics,
  then the energy correction rate, the stochastic physics values and the physics store's fields are received in the
  Fortran's order, each logging "Reading UGRID checkpoint for <name>" (82 for glob-gal10-ckpt-r4, as the Fortran).
  Integers truncate as the Fortran's `int()` (the NetCDF path rounded; the stored values are integral, so the same).
  The physics store's halo columns are left as they are (the Fortran's halos are dirty after the read).
- **The switch.** `LFRIC_READ_NETCDF=1` selects the NetCDF readers (every reader moved so far), for bisection.
  `LFRIC_READ_DUMP=<dir>` writes, per rank, the bit patterns of every owned value a reader filled, so two runs can be
  compared with `cmp`.
- **Value for value.** glob-gal10-ckpt-r4 on 1 rank (1.68 million values) and on 6 ranks (the 1-rank checkpoint read on 6
  ranks: each rank's owned values, and the run's checksums) are identical between the XIOS and NetCDF readers. All 16
  `ckpt` tests pass.
- **Time and memory** (1 rank, threaded build, XIOS / NetCDF): the time is the same within noise (ckpt_r4 13.8 / 13.5 s,
  clim_ckpt_r2 14.8 / 14.7 s). The peak memory rises: 896 / 709 MB for ckpt_r4, 1653 / 1203 MB for clim_ckpt_r2 (the
  read buffers XIOS sizes for the 82 to 200 restart fields, which every process holds; on one process it also still holds
  every cell). The Fortran pays the same.

## 2026-12-18 - Reading through XIOS, 2: the start dump

- `read_lfric_fd_dump` is registered as gungho_setup_io does (the dump's path without `.nc`, the XML's 1ts and UGRID)
  when init_option is fd_start_dump and the run does not restart. The prognostics' FD fields are received by their XML
  ids (`read_ew_wind_in_w3`, `read_dry_rho_in_w3`, `read_theta_in_wtheta`, `read_mv_in_wtheta`, ...; `upward_wind` is
  read and then zeroed, as the Fortran), the physics fields as `read_<field>` (zh, the cloud fractions, z0msea, the
  dust divisions), StratTrop's tracers as `read_<tracer>` (XIOS finds them in `read_chem_start`, which the case's XML
  enables itself), and, with ancillaries, the dump's surface, soil, sea-ice and snow fields as `read_<field>`. All are
  read_field_generic: owned dofs, halos dirty (the Field ones), the physics store's halo columns left as they are.
- Value for value: dump, dump_ancil and dump_strattrop on 1 and 6 ranks: every owned value filled (0.9 to 5.9 million)
  is identical between the XIOS and NetCDF readers. All 143 lfric_atm regression tests pass (1479 s, -j4) with the
  checkpoint and dump readers moved.
- Time and memory (XIOS / NetCDF, peak memory as the harness records it, ranks x the largest process): dump 17.5 / 17.5 s,
  1007 / 967 MB; dump_mpi6 6.9 / 6.6 s, 4129 / 4076 MB; dump_ancil 18.6 / 18.7 s, 1012 / 972 MB; dump_strattrop 65.4 /
  65.6 s, 2151 / 2114 MB; dump_strattrop_mpi6 19.7 / 20.1 s, 5653 / 5595 MB. On these C12 meshes every process still
  holds whole files on either path's other inputs, so the saving per process shows only at scale.

## 2026-12-18 - Reading through XIOS, 3: the fixed ancillaries and the orography

- gungho_setup_io's static ancillary files are registered in its order (orography_subgrid, land_area, surface_frac,
  soil, soil_rough with l_vary_z0m_soil, hydtop, soil_dust with GLOMAP dust, emiss_so2_nat with UKCA updating), on a
  cold start from a dump, and `orography_mean_ancil` with orog_init_option ancil. Each static field is received by its
  XML id (the store field's name: `land_area_fraction`, `land_tile_fraction` on `land_tiles`, `dust_mrel` on
  `dust_divisions`, ...), read_field_generic into the owned columns.
- init_altitude's `surface_altitude` is read the same way; surface_altitude_alg's kernel then reads the W3 field to
  halo depth 1, so its halo is exchanged first, as the PSy layer does (the NetCDF path had filled the halo from the file).
- Value for value: dump_ancil (1 and 6 ranks), dump_ancil_upd, dump_ancil_clim_mpi6 and iau_eda_mpi6: every owned value
  of the static fields and the orography is identical between the two readers; the ten ancillary/orography tests pass.

## 2026-12-18 - Reading through XIOS, 4: the updating ancillaries

- gungho_setup_io's time-varying ancillary files (sst, sea_ice, plant_func, sea with l_sea_alb_var_chl, the observed
  albedos, ozone, aerosols with GLOMAP climatologies, StratTrop's 12 emissions, the UKCA emissions and offline oxidants,
  EasyAerosol) are registered in its order; options it registers that the port does not run (snow_source surf,
  murk_prognostic, the coarse ozone and aerosol files, easyaerosol_cdnc, emissions GC3) stop the run.
- `sync_time_dimensions` is ported (`ancil::add_time_dimensions`): `lbc_axis`, `reynolds_timeseries`, `emiss_axis` and
  `nudging_time_axis` take the length of their file's time variable before the context closes, tolerant of missing axes.
- `read_field_time_var`: at each update (start-up and whenever the axis's update frequency has passed) every field of
  the axis receives `<field>_data`, the whole series of the owned cells (face domain, then the field space's vertical
  axis on a 3D mesh, the time axis, the ndata axis), -huge to RMDI, and keeps the window's records. `populate` then
  interpolates the owned cells from that window, where the NetCDF path re-read the file at each population. The date
  logic (`time_axis.cpp`) is unchanged: it stays, as in the Fortran, where `read_time_data` reads the time variable
  with NetCDF.
- Value for value: dump_ancil_upd (1 and 6 ranks), dump_ancil_clim_mpi6 and dump_strattrop (1 and 6 ranks): every
  populated value, at start-up and at the re-reads during the run (steps 4 and 6 of dump_ancil_upd), is identical
  between the two readers (2.2 to 6.3 million values). The 40 ancillary, LBC, nudging and IAU tests pass.
- Time and memory (XIOS / NetCDF): dump_ancil_upd 39.4 / 41.1 s, 1840 / 983 MB; dump_ancil_clim 64.8 / 55.1 s,
  7029 / 1636 MB; dump_ancil_clim_mpi6 29.6 / 34.9 s, 10492 / 4766 MB (1749 / 794 MB per process). The memory is the
  Fortran's way of reading: each `<field>_data` is the whole series of its file (12 months of 3D aerosol and ozone for
  clim), and XIOS keeps each field's last read; the NetCDF path read one variable at a time and freed it. Per process
  it falls with the number of processes, as the NetCDF path's did not.

## 2026-12-18 - Reading through XIOS, 5: the LBC file

- `lbc` is registered as gungho_setup_io does (lbc_directory/lbc_filename; the XML's 4mi, cyclic). At start-up and at
  each update of the `lbc_time` axis the eight fields of the axis receive `lbc_<name>_data` (read_field_time_var: the
  whole series of the owned columns, `lbc_h_u` on the edge domain, `lbc_v_u` on Wtheta's levels as in the Fortran,
  though the port's v_u is W2V and is zeroed after the read either way), and the window's records are kept;
  populate interpolates the owned dofs, and the W2H wind's halo is exchanged (read_field_time_var exchanges the window
  field; interpolating then exchanging gives the same bits). `lbc_axis` has the file's time length (sync_time_dimensions).
- Value for value: lbcfile_seuk (1 rank) and lbcfile_2T_seuk (8 ranks, 2 threads): every owned value of every population
  (20.9 million) is identical between the two readers; both tests pass.
- Time and memory (XIOS / NetCDF): lbcfile_seuk 104.8 / 110.3 s, 5458 / 3149 MB; lbcfile_2T_seuk 54.8 / 81.8 s,
  10682 / 8301 MB (1335 / 1038 MB per process). Each update receives the whole series per field, as the Fortran does.

## 2026-12-18 - Reading through XIOS, 6: the IAU increments

- `iau` (iau_path), `iau_pert` (iau_use_pertinc), `iau_surf` and `iau_sst` are registered in the main context as
  gungho_setup_io does, before `lbc`. initialise_model_data's read_state reads each collection's fields with their
  names as the XIOS ids (read_field_generic: the owned dofs; the halos are left as they were); the surface and SST
  increments are read into the owned columns of their store fields. A field with no XIOS id in lfric_atm's XML (the
  dry density `rho_inc`: the XML has only `rho_r2_inc`) stops the run.
- The multifile reads are ported as iau_multifile_io does them: each file in an XIOS context of its own,
  `multifile_context_<name>` (the first files of the additive inflation and bias correction named after the file),
  initialised with a step calendar starting at the model clock's step (start_at_zero: the clock reads the first step at
  initialisation and step t during step t), the prime mesh's domains and axes, the file registered with its collection's
  fields made in code (lfric_xios_field register: the space's grid, operation once, UGRID); the definition is closed,
  which reads the fields, then the context is finalised and the main context made current again. The Fortran keeps a
  per-file context open until the following step and advances its calendar there; it reads nothing more, so finalising
  it at once reads the same values.
- Value for value: iau_eda (1 and 6 ranks: the analysis, perturbation, land-surface, SST, both first files and every
  multifile read) and iau_da_mpi6 are identical between the two readers; the ten IAU tests pass.
- LFRIC_READ_DUMP dumps must go to disk, not a tmpfs: tmpfs pages are charged to the run's memory cap, and the writes
  then fail silently (empty dump files compared "equal"). The earlier readers' dumps were checked complete.
- Time and memory (XIOS / NetCDF, the test's run alone): iau_eda 39.2 / 33.9 s, 1870 / 1010 MB; iau_eda_mpi6 15.9 / 15.4 s, 5148 / 4147 MB
  (858 / 691 MB per process). The extra memory is XIOS holding each file's fields (the multifile contexts included); the time is
  within the start-up cost of the extra contexts.

## 2026-12-19 - Checkpoint and restart: start dump with ancillaries, casim, StratTrop, COSP, limited area (1 rank), bit for bit

- **Cases** (`make_glob_cases.sh`, the shared checkpoint branch; Fortran `lfric_atm.fast-debug`, 1 rank): `glob-gal10-dump-ancil-ckpt-{w2,w3,r2,r3}`, `glob-gal10-casim-ukca-ckpt-{w2,w3,r2,r3}`, `glob-gal10-dump-strattrop-ckpt-{w4,w5,r4,r5,w6}`, `glob-gal10-clim-cosp-ckpt-{w2,w3,r2,r3}`, `lam-ral4-seuk-ckpt-{w3,w4,r3,r4}` (analytic LBCs) and `lam-ral4-lbcfile-seuk-ckpt-{w3,w4,r3,r4}` (LBCs from file). Their iodef gets the `grid_def_radaer_ctl.xml` include (without it the Fortran stops on `var_full_face_grid_cf`). Restart files and the case's Fortran outputs are not committed (`.gitignore`).
- **Field lists** (`checkpoint.cpp`): RADAER, CASIM (five fields after `precfrac`), StratTrop emissions and tracers (`strattrop_checkpoint_tracers`), the lightning `flash_potential` (electric = um), COSP `lit_fraction_cosp` (cadence `n_cosp_step`), the analytic LBC fields (written from the LAM state, not read: the port rebuilds them after the checkpoint is read, as `init_lbcs_analytic_alg` does), and the blpert state (`blpert_rand_fld`, `blpert_flag`, made on first use or on read).
- **Restart with a start dump or ancillaries.** `gungho_init_fields` on a restart reads no dump variable, no static ancillary and does not run `process_inputs_alg`; the updating ancillaries only set their time axes up (at the clock's date) and populate on later updates. Populating on restart, even at the shifted date, breaks bit for bit. The step order is model step, diagnostics, ancillary update, then the checkpoint write: the port had written the checkpoint before the update (StratTrop r5 diverged at step 7).
- **XIOS domain coordinates** come from chi before the orography is assigned, so `Model::coordinates_before_orography` is kept for the diagnostics output.
- **Configuration loaded late.** On a restart nothing had called `aerosol_config_mod::init` before the first `jules_exp`, so `glomap_mode` was still unset and the CLASSIC dust emission was skipped; the coarse insoluble dust tracers in one column differed after the restart. `AtmPhysics` now loads the `&aerosol` configuration at set-up.
- **blpert state.** `blpert_flag` was found holding the integer missing-data value on first use (the store creates it so), which XIOS could not write as a short; it is now zeroed on first use unless a restart has set it.
- **LBCs from file on a restart.** The `lbc` time axis is set up and populated at the clock's date, not the calendar start.
- **Results.** All new tests pass: log, checksums and checkpoint (`compare_nc_bits`) for the w cases; log and checksums for the r cases. The 6-rank forms were not run. Fortran defect noted: N38 (COSP with `n_cosp_step` 2).
- **Tests and memory.** thr: 518 of 518 pass (`ctest -j4 --timeout 1500`). 25 tests (`atm_glob_gal10_{dump_ancil,casim_ukca,dump_strattrop,clim_cosp}_ckpt_*`, `atm_lam_ral4_{seuk,lbcfile_seuk}_ckpt_*`); peak memory in `test_memory.txt` with +10%.

## 2026-12-19 - Prognostic murk aerosol (glob-gal10 with the `murk` opt), bit for bit

- **What.** The ral4 suite's `murk` opt (`murk_prognostic`, with aerosol 'um'): the monthly emission ancillary `emiss_murk_ancil` (`murk_source`, a Wtheta field read through `ancil_fill.cpp`), `murk_alg` in the slow physics (`tracer_emission_alg`: the emission scaled by the diurnal factor, the time step and `murk_source_scaling`, divided by rho and layer thickness; then the new kernel `tracer_mix`, UKCA's tr_mix over the boundary layer), advection as a `last_pos` tracer, scavenging by the large-scale precipitation (`ls_ppn` -> `ls_ppnc` `lsp_scav`, new `murk_inputs_mod`) and by the rain and snow falling in CASIM (`casim.cpp`), and the murk in the checkpoint field list.
- **Cases** (`make_glob_cases.sh`; `make_standin_ancils.py --murk`, with the emission amplitude raised to 2e-3 so that the field matters): `glob-gal10-dump-ancil-murk` (4 steps), `-murk-casim` (CASIM, `casim_cdnc_opt` fixed), `-murk-upd` (8 steps, updating ancillaries), `-murk-upd-ckpt-{w2,w3}` (checkpoints). All match the 1-rank Fortran (every numeric log line, all checksums, and the checkpoint header and data, which is the only check of the murk values themselves). New kcap tests `kcap_tracer_mix_*` and `kcap_mphys_*` on the murk case. Not ported / not run: restart (the Fortran's own restart stops with SIGFPE: UPSTREAM_ISSUES N39), the LAM variant (the Fortran cannot read ancillaries with an analytic start; recipe `ral4-murk-seuk` kept in the script), 6 ranks, murk_visibility diagnostics.
- **Tests.** Five regression tests and two kcap tests pass; memory lines in `test_memory.txt` (+10%). Also committed: the `ancil` symlinks of the checkpoint cases that an earlier commit missed, `.gitignore` for the murk checkpoint files.

## 2026-12-19 - Murk cases on 6 ranks, bit for bit

- Cases `glob-gal10-dump-ancil-murk-mpi6` and `-murk-upd-mpi6` (the `-mpi6` branch of `make_glob_cases.sh`; Fortran `lfric_atm.xios-par`, 6 ranks; the stand-in ancillaries converted to NetCDF-4). No port change: every numeric log line and all nine checksums match on the first run. Peak memory in `test_memory.txt` (+10%).

## 2026-12-19 - Start dump + ancillaries checkpoint and restart on 6 ranks, bit for bit

- Cases `glob-gal10-dump-ancil-ckpt-{w2,w3,r2,r3}-mpi6` (new branch of `make_glob_cases.sh`: the 1-rank case's files, the 6-rank NetCDF-4 `ancil` of `glob-gal10-dump-ancil-mpi6`; Fortran `lfric_atm.xios-par-notrap`, 6 ranks, the -r cases read the -w checkpoint copied in). No port change: logs, checksums and checkpoints (header and data) match on the first run; the restarts reproduce the Fortran's 6-rank restart (which, as in N37, is not the straight run). Four tests, memory lines in `test_memory.txt`.
- Still 1 rank only: the casim, StratTrop, COSP and limited-area checkpoint cases.

## 2026-12-19 - Checkpoint and restart on 6 ranks: casim-ukca (fixed a CASIM bug), StratTrop, COSP

- **Cases** (the `-mpi6` branch of `make_glob_cases.sh` now covers them; Fortran `lfric_atm.xios-par-notrap`, 6 ranks): `glob-gal10-casim-ukca-ckpt-{w2,w3,r2,r3}-mpi6`, `glob-gal10-dump-strattrop-ckpt-{w4,w5,r4,r5}-mpi6` (6-rank NetCDF-4 `ancil` of `glob-gal10-dump-strattrop-mpi6`), `glob-gal10-clim-cosp-ckpt-{w2,w3,r2,r3}-mpi6`.
- **Port bug found and fixed: CASIM on several ranks.** `casim.cpp` took its column count from `undf_wtheta / (nlayers + 1)`, which includes the halo columns of a multi-rank run: the kernel ran CASIM on halo columns whose exner and theta are zero, and `qsat_mix` indexed its table with a NaN (segmentation fault). It now loops over `kcap_loop_stop` (the owned cells; a one-rank capture without it keeps the old count), and `um_ukca_init` gets the same count (the environment bounds must equal the field's). No CASIM case had run on 6 ranks before.
- **Result.** `casim_ukca_ckpt_{w2,w3,r2,r3}_mpi6` (checkpoint header and data, log, checksums), `dump_strattrop_ckpt_{w4,w5,r4,r5}_mpi6` and `clim_cosp_ckpt_{r2,r3}_mpi6` match.
- **Open: `clim_cosp_ckpt_{w2,w3}_mpi6` (not registered as tests).** Log and all checksums are identical, but the checkpoint differs from the Fortran's in some GLOMAP aerosol fields (`n_ait_sol`, `ait_sol_su`, `acc_sol_ss`, `cor_sol_ss`, `pvol_su_ait_sol`, `pvol_ss_acc_sol`, `pvol_ss_cor_sol`: 200-460 of 61344 values each, the first at column 0 level 23). The dynamics and the casim-ukca 6-rank aerosol are bit for bit, so it is specific to the COSP/UM-microphysics climate configuration on 6 ranks (candidates: a halo column or an annexed-cell effect in the aerosol chemistry or scavenging; compare N37). Not investigated further: it needs a 6-rank kernel capture (`KCAP_NP=6`) of that case. The case directories are kept for it.
- Memory lines added (+10%). 1 rank cases of these groups are unchanged.

- **Suite (2026-12-19, after the murk and 6-rank checkpoint work).** thr: 541 of 541 pass (`ctest -j4 --timeout 1500`, 2153 s).

## 2026-12-19 - Reading through XIOS, 7: the nudging file

- Nothing was missing from lfric_atm's XML: file_def_nudging.xml (file `nudging`, cyclic, UGRID; its fields
  `<name>_ext_ref_data` on `nudging_input_full_grid` / `nudging_input_2D_grid`), grid_def_nudging(_coarse).xml,
  axis_def_main.xml's `nudging_time_axis` and `nudging_levels`. The case directories already carry them.
- gungho_setup_io registers `nudging` (nudging_directory/nudging_filename) when theta or wind forcing is nudging, as
  `initialise_io` now does. `nudging_levels` is sized with num_ref_data_levels (get_multidata_field_dimension),
  `nudging_time_axis` by sync_time_dimensions (already there).
- Reading is read_field_time_var as for the LBC and ancillaries: at start-up and at each update of the axis the four fields
  (LNSP, T, U, V) receive `<field>_data`, the whole series of the owned cells (face domain, time axis, then for the 3D ones
  the nudging_levels axis, levels outermost as in the file), -huge to RMDI, and keep the window's records; `populate`
  interpolates the owned cells. Halo cells are left zero (the NetCDF path filled them); set_reference_fields therefore
  loops over the owned cells when reading through XIOS (the halos are exchanged before anything uses them).
- Coarse nudging: the file is on the nudging mesh, so the Fortran's init_xios_mesh for a mesh that is not the prime mesh
  is ported: domains `<mesh_name>_node|edge|face` (and _cf), naming the mesh as their UGRID mesh (`init_mesh_domains` with a
  mesh name; `XiosSetup::extra_meshes`). The nudging mesh is therefore built before the I/O context closes
  (`Model::nudging_level`, taken by nudging_initialise), as the Fortran builds every mesh of the multires coupling first.
- Value for value: nudge_spectral (1 rank: 142 million values), nudge_spectral_mpi6, nudge_newtonian_mpi6,
  nudge_spectral_coarse (1 rank), nudge_newtonian_coarse_mpi6: every owned value of every population is identical
  between the two readers (LFRIC_READ_DUMP, on disk). All 20 nudging tests pass through XIOS.
- Time and memory (XIOS / NetCDF): nudge_spectral 19.3 / 18.8 s, 1136 / 714 MB; nudge_spectral_mpi6 7.4 / 7.4 s,
  3286 / 2845 MB; nudge_spectral_coarse 18.5 / 18.7 s, 735 / 708 MB.
- Full suite after the nudging reader (XIOS reads by default): thr 489/489, rsolver64 199/199 (release-rsolver64 preset, binary
  directory port/build/rsolver64).

## 2026-12-19 - The remaining hand loops into psy::invoke (branch psy-remaining)

Goal: convert what is left of the hand-written parallel loops, bit for bit. `PSY_REMAINING.md` (recreated: the 2026-12-18
cleanup deleted the old one, whose list was already all done apart from a handful of rows) has the sweep of every file
outside `infrastructure/`, `io/` and `physics/` and the reason each remaining loop stays.

- **New invoke features.** `GH_SCALAR_ARRAY` (`psy::scalar_array(values)` as the argument; the kernel gets a
  `psy::ScalarArray<T>` with `operator()(i)` counted from 0 and `size()`; test_invoke has a case). A `field(...)` metadata
  overload with both a stencil and `GH_COARSE` (an inter-grid kernel reading the coarse field through a stencil).
- **Nudging** (`nudging_kernels.hpp`): `newtonian_nudging_kernel` and `convolution_2d_kernel` (psykal_lite's loops: owned
  cells, the stencil field exchanged to its depth, increment set dirty), `prolong_scalar_linear_kernel` (CROSS stencil on the
  coarse field), `nudging_ecmwf_vert_interp_kernel` (host_libm, the file's fields as multidata W3 fields on the 2D mesh). The
  tropopause levels are an integer field; the convolution weights a multidata field. All 20 nudge regression tests (one and six
  ranks, coarse, orography, r2/r3) are unchanged.
- **IAU** (`iau_kernels.hpp`): `q_limit_test`, `iau_pc2_cff`, `enforce_upper_bound`; the lower bound uses the existing
  kernel. They run over the owned cells like the generated PSy (the host loops ran over every cell, halo included); the 10 IAU
  tests are unchanged.
- **Not converted, tried or judged** (details in PSY_REMAINING.md): the face-selector set-up (cell order matters, and psykal-lite's
  deep set-up); `convolution_2d_weights` and `print_field_stats` (both need chi on the 2D mesh, which the port does not build);
  the other IAU kernels and the tropopause search (host arrays of the atmosphere store and host-only UM physics routines);
  stochastic physics, atm_physics, ancillary/LBC/checkpoint readers.

## 2026-12-19 - GPU: float libm and the mass matrices on the device; profile and two prefetch experiments

- **Float libm on the device, bit for bit.** `glibc_libm.hpp` now also holds glibc 2.43's `expf`, `logf`, `powf` (the `_fma` ifunc variants this CPU selects; the contractions were read from GCC's optimized tree dump of the flt-32 sources compiled with `-mfma -mavx2`: `kd = xd*c + shift` and `r = xd*c - kd` in expf, `invc*z - 1`, `k*Ln2 + logc` and the polynomial in logf, the log2 polynomial in powf, but not the `y*log2(x)` product, which powf tests bitwise) and `tanf` (CORE-MATH's, not contracted, uses `unsigned __int128` for the big-argument reduction). Tables come from `port/tools/gen_glibc_libm_tables.py` (flt-32 data files added). `lfric::dlibm::exp/log/tan/pow` take the float path when the argument is float. Checks (`port/tests/libm/glibc_libm_f32_check.cpp`, `..._device_check.cu`): host and device, every one of the 2^32 inputs for expf, logf and tanf, 0 mismatches against the installed libm; powf 400M random pairs, every x for 20 fixed exponents (including 0, +-inf, NaN) and every y for 20 fixed bases on the host (0 mismatches), and 74G pairs on the device (random pairs plus every x for 17 exponents), 0 mismatches. A deliberately wrong expf (rounded from double) is flagged with 170,648 mismatches, so the check can fail.
- **`host_libm` is gone from every kernel.** The five Real-templated kernels (`sample_w3_to_wtheta`, `compute_mass_matrix_w_scalar`, `sample_eos_operators`, `project_eos_operators`, `eliminated_theta_q22`) run on the device with `Real = float`.
- **Mass matrices w1 and w2: small stacks.** They kept J b (or J^-T b) for every quadrature point (64 x 54 x 3 doubles, 84 kB; w2 55 kB). Now one point is evaluated at a time and each matrix entry is accumulated in the output operator over the points in the same order (qp2 outer, qp1 inner), so every sum is the same sequence of the same additions. The largest kernel stack is 12,336 bytes again (`cuobjdump -res-usage`), the two mass-matrix kernels are below it.
- **Gates (all bit for bit):** CPU `thr` ctest 342 of 342; GPU 72 one-rank glob and scm atm cases (3 groups of 24) and the 20 `-mpi6` cases under MPS (4 groups of 5). No MPS daemon left.
- **Times** (test wall seconds, 1 rank unless noted; the machine was shared, the GPU lock was taken by a benchmark job between my runs, so +-2 s):

| case | before (2026-12-18 journal, previous commit) | after |
|---|---|---|
| glob_aqua | 25.5 | 24.1 to 24.4 |
| glob_gal10 | 39.6 | 37.3 to 40.3 |
| glob_aqua_mpi6, MPS | 33.7 (CPU-contended) | 28.1 |
| glob_gal10_mpi6, MPS | 46.0 (CPU-contended) | 36.7 to 37.4 |

  Moving the last kernels to the device changes little: they are cheap loops, and the fields they touch were already prefetched to the host for them only now and then.
- **Profile (`LFRIC_PROFILE`, `LFRIC_PHYS_TIMING`; 1 rank).** glob_aqua, time steps 22.2 s: loops 7.7 s (device compute 3.2 s of that, prefetches 1.8 s, set-up 0.3 s), ordered reductions `X_innerproduct_Y` 1.3 s in 15,923 calls, field allocation 1.1 s in 31,621 calls, translated physics on the host 7.6 s (lw 2.1, mphys 1.4, sw 0.9, conv_gr 0.8, sw_rad_tile 0.5), the remaining 3 to 4 s is other host code. glob_gal10, time steps 34.5 s: loops similar in kind, reductions 2.1 s in 16,304 calls, physics 12.9 s (lw 3.3, conv_gr 2.1, sw 1.6, mphys 1.6). So a third to a half of the time is the host physics kernels, which are the same Fortran-translated code the CPU build runs; the next real gain is running them on several host threads or on the device (neither done: the translated code's thread safety has not been checked). gal10_mpi6 under MPS: 37 s.
- **Tried, no gain, not kept (both measured A/B back to back, same binary, env switch):**
  1. One `cudaMemPrefetchBatchAsync` per loop instead of one `cudaMemPrefetchAsync` per argument: aqua 26.2 / 25.8 s against 23.9 s, gal10 41.6 / 39.3 s against 36.9 s. The batch call costs more than the calls it replaces.
  2. Skipping a prefetch when the same allocation was last prefetched to the same place (tracked per pointer, host touches by page fault unseen): aqua 27.4 s, gal10 50.0 s against about 24 and 37 s. Host code (halo exchange, physics import/export, diagnostics) moves pages without telling the tracker, so the skipped prefetches turn into page-fault migrations.
- **Left:** host physics (7.6 s and 12.9 s of 22 s and 34 s); the ordered reductions (a serial sum over a vector the device wrote; the products could be formed on the device and only the in-order sum done on the host); field allocation (31k zero-fills, 35 us each); `cbrt`, `sinh`, `cosh`, `tanh`, `erf` and float `sin`, `cos`, `atan`, `acos`, `asin`, `log10` are still not ported (calling one from a device kernel uses CUDA's, which differs from glibc's).

## 2026-12-19 (later) - GPU: libm lint, device inner products (no gain), host physics on 8 threads

- **The uncommitted diff** was two things: (1) `port/tools/check_device_libm.sh`, registered as ctest `lint_device_libm`, which fails when a kernel header (`apps`, `science`) names a libm function directly (`Kokkos::tanh`, `std::erf`, bare `cbrt(`...) instead of going through `psy::` / `lfric::dlibm`, plus a `static_assert` that float `atan2` (not ported) is never compiled for the device; (2) `ordered_innerproduct_device` in `builtins.hpp`: the products x(df) y(df) are formed on the device, only the product buffer goes to the host where the in-order sum is taken. Bug found and fixed: the buffer was a static `View`, destroyed after `Kokkos::finalize` (abort 134 at exit); it is now never destroyed.
- **Device products: bit for bit (glob_aqua, glob_gal10 pass) but no faster**, so off by default (`LFRIC_DEVICE_PRODUCTS=1` turns it on). Back to back, same binary, test seconds: aqua 24.6 / 25.4 without, 28.5 / 26.1 with; gal10 38.4 / 38.6 without, 45.9 / 38.4 with. The extra kernel, fence and buffer prefetch cost what the field round trip did.
- **Host physics on threads.** The physics kernels already run their column chunks (fixed size 32, so the arithmetic does not depend on the thread count) on the host threads; the GPU cases only ever ran with `OMP_NUM_THREADS=1`. Added `atm_glob_aqua_threads_8` and `atm_glob_gal10_threads_8` (bit for bit on the GPU). `LFRIC_PHYS_TIMING` sum of the physics call sites, test wall seconds (the machine was shared with other agents' CPU jobs, load 7 to 13):

| case | threads | physics call sites | test wall |
|---|---|---|---|
| glob_aqua | 1 | 7.9 s | 24.4 s |
| glob_aqua | 8 | 3.0 s | 21.4 s |
| glob_gal10 | 1 | 14.2 s | 39.0 s |
| glob_gal10 | 4 | 6.2 s | 30.5 s |
| glob_gal10 | 8 | 6.0 s | 30.5 s |

  Moving the translated physics itself to the device was not attempted: it is large Fortran-translated code (lw, sw, mphys, conv_gr) with heap scratch and deep call trees, and the one-rank run is now 3 to 6 s of physics on threads.
- **Gates (2026-12-19, tree 5b48f7d-equivalent, bit for bit):** CPU `thr` ctest 345 of 345 (incl. the two new 8-thread cases and `lint_device_libm`); GPU `build/cuda`: 86 one-rank atm cases (4 groups of 22), 21 `-mpi6`/np6 atm cases under MPS (4 groups), and the 236 non-atm tests: 223 pass. The 13 that fail on the default 128-layer build are the known planar limits (`too many layers for the kernel`, or 10 ranks out of memory): agnesi_mountain, warm3dbubble, robert_moist (5 variants), robert_moist_lam (2), three 10-rank cases and the 300-level case; they need `cudatall` / `cuda80` style builds and are unchanged by this work. Not rerun: the two 8-rank 2T LAM cases (need `build/cuda80`). No MPS daemon left.

## 2026-12-19 - COSP climate checkpoint on 6 ranks (`clim_cosp_ckpt_{w2,w3}_mpi6`) bit for bit: SKEB exchanged a copy of `u_physics`

- **Cause.** The GLOMAP aerosol fields differed at about 28 columns on the rank boundaries, at the last bits (relative 1e-15). A 6-rank Fortran kernel capture (`capture_atm.sh glob-gal10-clim-cosp-ckpt-w2-mpi6`, `KCAP_NP=6`, kernels `aerosol_ukca,bl_imp_du,glomap_aerosol`, calls 1-4) against the port's own (`LFRIC_KCAP_DIR`) showed that every input of `aerosol_ukca` at step 2 was identical except `wspd10m` (the 10 m wind speed: sea-salt emission, which feeds the Aitken sulphate and number through the mode interactions), at the owned cells next to a rank boundary. Its source, `bl_imp_du` at step 2, outer iteration 2 (call 4), had all inputs identical except `u_physics` at the annexed faces (call 3, the first outer iteration, was identical, as were both outer iterations of step 1). In the Fortran the stochastic physics (this configuration has `stochastic_physics_placement='fast'`) runs `skeb_main_alg`, whose `skeb_vort_div_kernel` reads `u_physics` through a stencil, so the PSy layer halo-exchanges the derived field `u_physics` itself; the exchange gives each annexed face the owner's value, and every later reader (the implicit boundary layer of the next outer iteration, whose 10 m wind map reads the annexed faces without an exchange, N37) sees the reconciled values. The port's `skeb_main` copied the field (`Fld u_phys = store["u_physics"]`) and exchanged the copy, so the stored `u_physics` kept the local values. The dynamics did not show it (the faces' owner value wins in `u`), and aerosol is one-way, so only the aerosol (through `wspd10m`) differed. Not a Fortran problem.
- **Fix.** `skeb_main` exchanges `store["u_physics"]` itself (`stochastic_physics.cpp`).
- **Tests.** `atm_glob_gal10_clim_cosp_ckpt_{w2,w3}_mpi6` registered (log, checksums, checkpoint header and data identical). The 6-rank Fortran kernel capture of `bl_imp_du`, `aerosol_ukca` is kept in `reference/atm/glob-gal10-clim-cosp-ckpt-w2-mpi6/kcap`.
- **Suite (2026-12-20).** thr: 543 of 543 pass (`ctest -j4 --timeout 1500`, 3059 s). Memory lines for the two new tests added.

## 2026-12-20 - Decision: the NetCDF input readers are removed; XIOS memory use is accepted

- **Decision (the owner's, relayed by the coordinating session):** "XIOS higher memory is acceptable. Delete the netcdf path." The input readers (checkpoint, start dump, fixed and updating ancillaries, orography, LBC file, IAU files, nudging file) now read through XIOS only, as `lfric_atm` does. The higher memory of the XIOS readers than the NetCDF ones (see "Reading through XIOS" above) is accepted and is no longer an open item.
- **Removed:** the `LFRIC_READ_NETCDF=1` switch (`read_with_netcdf()`), and every reader behind it: the NetCDF checkpoint reads (`field_from_file`, `read_checkpoint_prognostics_netcdf`, the NetCDF branches of `read_checkpoint_physics` and `read_checkpoint_encorr`, `checkpoint_read_path`, `read_variable`), the start-dump `read_variable`/`filled_field` and `chemistry_file` (the iodef.xml regex that found the chemistry file for the NetCDF path), the ancillary `read_variable`/`read_cells`/`fill_static`/`fill_time`/`fill_time_ndata_first`/`fill`, the IAU `fill_cells`/`read_set`/`read_surf_variable` and name tables, the LBC `fill_cells`/`fill_edges`, and the nudging `fill_ext`. Also the `LFRIC_READ_DUMP` comparison scaffolding (`io::dump_read_values`, `dump_read_field`, `dump_owned`, `dump_set`, `dump_surf`, `dump_restart_prognostics`), which only served the comparison of the two readers.
- **Kept:** NetCDF where the Fortran uses it too: `time_axis.cpp` (the time dimensions, `sync_time_dimensions`), the UGRID mesh reading (`global_mesh.cpp`), and the output and compare tools (`compare_nc_bits`, `compare_nc.sh`).

## 2026-12-20 - Integration of the four branches

- **What.** `ccr-a4d2ec8d-l8v8wn` (lfric_atm physics, murk, 6-rank checkpoints), `xios-read`, `psy-remaining` and `gpu-port`, each forked from main separately, merged one at a time with `--no-ff` into `integration`, in that order; then the atm branch again for its later commit (SKEB exchanges the stored `u_physics`; `clim_cosp_ckpt_{w2,w3}_mpi6`); then the owner's decision to delete the NetCDF readers (entry above).
- **Conflicts and how they were resolved.** JOURNAL.md in every merge (entries kept, date order; gpu-port's updated "device libm: done" bullet replaces the older "not started" one). `ancil_fill.cpp`, `lbc_file.cpp`, `diagnostics.cpp` (atm x xios-read): the restart skips of the atm branch (a restart reads no static ancillary and does not populate) kept on top of the XIOS readers; the I/O context is made once in `initialise_io` (xios-read), which sees the flat coordinates, so the atm branch's pre-orography coordinates are no longer needed there. `nudging.cpp` (xios-read x psy-remaining): the file's fields are psy `Field`s, filled from the XIOS window records, and the vertical interpolation is the `nudging_ecmwf_vert_interp_kernel` invoke over the owned cells. No source conflict with gpu-port. Two semantic breaks that git did not flag: the murk emission ancillary was still "not ported" in the XIOS read-file list (added `emiss_murk_ancil`), and the restart dump loop looked up the analytic LBC fields, which are not in the store.
- **Build set-up.** The worktree's `reference/` holds the tracked Fortran references only; the large untracked reference data (kcap, checkpoints, ancillary links) are symlinks into another worktree's checkout, and `reference/run-kgo` / `reference/src` are the shared ones.
- **Results (after the NetCDF removal).** thr (Release, OpenMP + Serial): 547 of 547 pass (`ctest -j4 --timeout 1500`, 2835 s). The merge before the removal, also 547 of 547 (2386 s). GPU (`build/cuda`, 128 layers, through the GPU queue in pieces; 6-rank cases under MPS): non-atm 350 tests, 337 pass; the 13 failures are the known ones (agnesi_mountain, warm3dbubble x2, robert_moist x5 incl. the 300-level case, robert_moist_lam x2: too many layers for the 128-layer build; three 10-rank planar cases: out of memory); 1-rank atm 147 tests, 145 pass, the two 8-rank 2-thread LAM cases (`lam_ral4_2T_seuk`, `lam_ral4_lbcfile_2T_seuk`) fail as before (they need `-DLFRIC_MAX_COLUMN_LAYERS=80`; not rerun on this tree); 6-rank atm 50 of 50 under MPS; unit and kcap tests all pass. The `rsolver64` build was not configured.

## 2026-12-20 - Loose ends: rsolver64 suite, GPU builds for the tall and 8-rank cases, the last psy::invoke loops, stale docs

- **rsolver64.** The `release-rsolver64` preset configured and built; its full suite passed, 203 of 203 (`ctest -j4 --timeout 1500`, 546 s), with no port change.
- **Docs.** `ATM_SUITE_ROADMAP.md` and `reference/kcap/ANCIL_PORT_NOTES.md` said the murk and the restart from a start dump were not ported. Both are (checkpoint header and data bit for bit; the Fortran's own restart with murk stops with SIGFPE, UPSTREAM_ISSUES N39). Corrected against this file.
- **psy::invoke: a `sequential` kernel flag.** A kernel declaring `static constexpr bool sequential = true` runs in cell order on one host thread on every backend, also over the halo (what the unthreaded Fortran PSy loop does; PSyclone would colour it when threaded). Used by the FFSL face selectors (`face_selector_kernel`, `face_selector_halo_kernel`, with `int_setval_c_annexed_kernel` and `invoke_deep_int_setval_c`'s depth in `ffsl.cpp`): the first cell to reach a face claims it, so the result depends on cell order. Test: `invoke: a sequential kernel runs in cell order on every backend, also over the halo`.
- **Two more loops converted.** `pre_print_field_stats` (`compute_latlon_kernel`, `field_stats_kernel`, `field_stats_kernels.hpp`; the chi height is now the real chi3 as in the Fortran, where the host loop used 0; the planar path keeps `setval_c(f_lat/f_lon)`) and the spectral nudging `convolution_weights` (`convolution_2d_weights_kernel`, REGION stencils of chi and panel_id, calling libm through `psy::exp/acos/sin/cos`). `PSY_REMAINING.md` updated: no hand-written cell loops left that have a Fortran kernel, apart from the SERIAL and ATM-STORE rows. CPU: invoke, ffsl, nudging (newtonian and spectral, 6 ranks), SCM and baroclinic cases all bit for bit.
- **Bug found by the GPU run.** The face-selector fields' data went back to the field pool when the fields went out of scope, while `FfslMeshConstants` kept only the views: on the device `split_w2_field` then faulted (segmentation fault, invalid permissions). The constants now keep copies.
- **GPU, 80 layers (`build/cuda80`, `-DLFRIC_MAX_COLUMN_LAYERS=80`).** `lam_ral4_2T_seuk` (46 s) and `lam_ral4_lbcfile_2T_seuk` (81 s), 8 ranks with 2 threads, pass bit for bit (run without MPS). The libcudart path is `LD_LIBRARY_PATH=$HOME/cuda-13.1/usr/local/cuda-13.1/lib64`.
- **GPU, the ten "too many layers" cases.** The cases have 150 layers (warm3dbubble, robert_moist, robert_moist_lam), 200 (agnesi) and 300 (the 10-rank case). `build/cuda160` (160 layers): 8 five-rank cases pass bit for bit under MPS (warm3dbubble x2, robert_moist no-smagorinsky, smagorinsky, smagorinsky threads, 100 steps, lam x2; 15 to 150 s each). `build/cudatall` (320 layers): `agnesi_mountain` passes (6 s, 1 rank). With 320 layers the five-rank cases stop with "CUDA kernel launch failed: out of memory", as does `robert_moist_smagorinsky_300_levels_mpi_10`: the local-memory reservation per rank grows with the layer count and ten contexts at 300 layers do not fit the 8 GB card (160 layers at 5 ranks fit; 320 layers at 5 ranks do not). That case cannot run on this GPU; it passes on the CPU.
- **Final gates (2026-12-20, after the face-selector fix).** thr (release): 548 of 548 pass (`ctest -j4 --timeout 1500`, 2760 s). `release-rsolver64`: 204 of 204 pass (the 203 above plus the sequential-kernel test).

## 2026-12-20 - UKCA chemistry options: solar cycle file, non-PC2 convective cloud, easyaerosol_cdnc, GC3 emissions (branch chem-options)

- **Cases (Fortran, 1 rank, 8 steps, `make_glob_cases.sh`):** `glob-gal10-dump-strattrop-{solcyc,solcyc-avg,nopc2,pseudo}` (StratTrop with `fjx_solcyc_type` 1 / 2, the bimodal cloud scheme, and `photol_scheme 'prescribed'`), `glob-gal10-dump-ancil-clim-{cdnc,gc3}` (easyaerosol_cdnc with a stand-in `cloud_drop_no_conc` climatology; `emissions = 'GC3'` with stand-in so2_high 2D and BC/OM biomass 3D files, `make_standin_ancils.py --cdnc` / `--gc3-emissions`). Each writes a checkpoint at step 8, which the port's run is compared with (the restart files stay untracked, as for the other checkpoint cases).
- **Ported, bit for bit (`ctest`, all five new registered tests pass):** `atm_glob_gal10_dump_strattrop_nopc2` (the convective cloud lwp and amount enter the photolysis: environment request, `photol_code` and `photol_step_control` unpacking, `fastjx_set_arrays` optical depths), `..._solcyc` and `..._solcyc_avg` (the solar cycle file reader `fastjx_rd_sol_file`, `n_solcyc_ts` from `fjx_solcyc_months`), `atm_glob_gal10_dump_ancil_clim_cdnc` (the five-daily `cloud_drop_no_conc` axis, file under `ea_ancil_directory`; the EasyAerosol fields on the checkpoint list), `atm_glob_gal10_dump_ancil_clim_gc3` (the so2_high axis and the 3D `emiss_bc_biomass` / `emiss_om_biomass` axes, the GC3 file list and checkpoint list, the two 3D branches of `aerosol_ukca_code`). The new checksums differ from the base cases', so each option is exercised.
- **Not portable:** the prescribed photolysis (`photol_scheme 'prescribed'`): the Fortran stops with SIGFPE at the first chemistry step (the PSy of `map_pseudophotol_kernel` passes dofmaps and sizes in an order that the kernel's dummy arguments do not match, so the single-level `photol_rate_single` is indexed with the Wtheta map): UPSTREAM_ISSUES N40; the case directory is kept as proof, no test. The solar cycle has no effect in the Fortran at all (`um_ukca_init` never passes `i_solcylc_type`): N41; the cases are tests that the port reads the file and gives the Fortran's checksums.
- **Hand edits** to the generated UKCA code are recorded in `ukca/hand/reapply.py` so a regeneration keeps them.
- **Suite (2026-12-20, branch chem-options).** thr: 552 of 552 pass (`ctest -j4 --timeout 1500`, 2759 s), including the five new cases.

## 2026-12-20 - Coarse nudging with ancillary orography, IAU outer loop; 6-rank LAM checkpoints not possible in the Fortran

- **Coarse nudging + `orog_init_option 'ancil'`.** The Fortran (`setup_orography_alg_mod.x90`) maps the W3 surface altitude to the nudging mesh (`map_scalar_intermesh`), takes it to W0 and runs `assign_orography_field` on that mesh, and the tropopause search then reads the nudging mesh's heights. The port stores the surface altitude on the model, maps it (`ancil::map_surface_altitude`) and assigns the orography on the nudging level. New Fortran cases `glob-gal10-nudge-{newtonian,spectral}-coarse-aorog` (dump + ancillary base, stand-in nudging file with the theta profile of the base case via `--profile-from`). With the suite's stretching height the orography never reaches the tropopause levels (32-50), so the cases set `extrusion.stretching_height=80000`; a control build with the assignment removed fails both tests, the real one passes. Registered `atm_glob_gal10_nudge_{newtonian,spectral}_coarse_aorog`.
- **IAU `iau_outerloop`.** Cases `glob-gal10-iau-{inst,da}-outer` run in the Fortran and match the port bit for bit (`atm_glob_gal10_iau_{inst,da}_outer`). `time_window` and `time_mixed` with it stop with SIGFPE in the Fortran (increment fields never filled, UPSTREAM_ISSUES N45); the port refuses them.
- **6-rank limited-area checkpoints.** The Fortran cannot partition the 64x64 `seuk_MG` mesh on 6 ranks, with auto or 3x2/2x3/6x1 layouts (UPSTREAM_ISSUES N46), so there is no reference to match.
- **Murk visibility diagnostics (`bl_extra_diags`, 2026-12-20).** `output_diags_for_bl_extra` runs after `jules_extra_alg` when `write_diag` and `use_xios_io` are on and any of its diagnostics is sampled. Ported: the kernel (`kernels/bl_extra_diags.cpp`: thermal speed, the two wind gusts, the visibility without precipitation, with precipitation over all, land and sea, with dust, the fog fractions, the 5 km probability, the dew points), `visbty`, `vistoqt`, `fog_fr`, `vis_precip`, `vis_dust`, `beta_precip` (not CASIM: refused), `dewpnt`, `visbty_constants_mod`; the algorithm `AtmPhysics::bl_extra_diags_alg` writes the sampled fields in the module's order. New Fortran case `glob-gal10-dump-ancil-murk-vis-out` (the murk case with `lfric_vis`, a 4-step average of all 16 diagnostics, Fortran `lfric_atm.xios-par-notrap`). The kernel is bit for bit on the four captured calls (`kcap_tests --kernel bl_extra_diags`), and the file is compared bit for bit (`atm_glob_gal10_dump_ancil_murk_vis_out`). The Fortran's `vis_dust` reads the first element of the whole `t1p5m`, `acc_ins_du` and `cor_ins_du` arrays instead of the column's (UPSTREAM_ISSUES N47); a control that reads the column's values fails all four calls. The kernel capture of this case needs the lfric_vis file not to be written (the serial XIOS stops on a UGRID file): its iodef `output_freq` is changed to `1d` in the scratch capture copy.
- **The 1.5 m screen diagnostics of `jules_imp` (2026-12-20, needed by the visibility file).** The kernel used to refuse `t1p5m`, `q1p5m`, `qcl1p5m`, `rh1p5m` (grid box, `_ssi`, `_land`) and the two tile fields. Now ported: `screen_tq` stores the grid-box, sea and tile temperatures and humidities in `strnewsfdiag` (including the re-zeroed and re-summed decoupled points), `jules_imp` converts the humidities to specific, calls `ls_cld` (one level, whole domain: the kernel runs as one chunk when a screen field is requested, because `ls_cld` reads the module bounds, which are saved and restored) and writes the fields. `ls_cld_c` had a branch (`l_mixing_ratio` false, `qsat_wat`) that the BOMEX case never ran: ported. Not ported (still refused): `t10m_ssi`, `q10m_ssi`, the snow melt, soil and radiation diagnostics. The `murk_vis_out` regression test now compares `lfric_vis.nc` bit for bit (29 variables).
- **Full thr suite after the four option tasks (2026-12-20):** 552 of 552 tests pass (100%).

## 2026-12-20 - GPU: field allocation, device halo exchange, first physics on the device

Branch `gpu-next`. All results bit for bit (`RESULT: IDENTICAL`), no tolerance.

- **Field allocation**: pooled fields were re-zeroed with a deep_copy (a kernel and a fence each) on every hand-out, 31,621 times
  per glob_aqua run. The zeroing is now deferred: the block is recorded and a single batch of `cudaMemsetAsync` plus one
  synchronise runs on the first `data()` access. `alloc:field` 1.415 s to 0.118 s (LFRIC_PROFILE total 18.9 s to 17.3 s). Test wall
  time is inside the +-1 s noise of this shared machine. `LFRIC_EAGER_FIELD_ZERO=1` restores the old behaviour.
- **GPU-aware MPI halo exchange**: the exchange gathers into one device send buffer, hands it to MPI, and scatters from the receive
  buffer, all on the device. Mode: `LFRIC_GPU_AWARE_MPI` (`0`/`off`, `test` = managed buffers, which works with any MPI and so
  exercises the new code path, anything else = device buffers), else `MPIX_Query_cuda_support`, else `MPICH_GPU_SUPPORT_ENABLED` /
  `MV2_USE_CUDA`, else off. glob_aqua_mpi6 under MPS is identical in all modes (wall 36 to 55 s baseline, 38 to 41 s new, 44 to 46 s
  with `test`, noisy machine). **Caveat**: the local Open MPI is not CUDA-aware, so true device-buffer transport was not
  exercised, and speed on H100 nodes is untested. On one GPU this only proves correctness.
- **Physics on the device**: the Record copy architecture made device physics slower than host unless the data flow is zero copy.
  Fld storage is now a managed-memory vector, kcap Records can reference fields in place (`put_r8_ref`), and a kernel registered with
  `LFRIC_KCAP_DEVICE_KERNEL` runs one thread per column with scratch in managed memory (`physics/device_physics.hpp`;
  `LFRIC_PHYS_DEVICE=0` disables). Moved so far: `pc2_checks` and `pc2_conv_coupling` (with `pc2_hom_conv`, via cfg structs for the
  module globals and a device copy of the es_wat table). Both are bit for bit. They are small, so there is no speed gain yet
  (pc2_checks 0.083 s device vs 0.081 s host); the point is the framework.
- **Not moved** (blocked by `std::vector` / A1-A2 heap scratch, module-global state and deep cross-TU call trees): lw and sw
  radiation (SOCRATES, 32k lines), mphys (LSP, about 3.5k lines plus helpers), conv_gr (1.6k lines), bl_exp. Baseline host cost on
  glob_aqua: lw 3.5 s, mphys 2.4 s, sw 1.6 s, conv_gr 1.5 s, sw_rad_tile 0.85 s, bl_exp 0.48 s.
- GPU suites: only the known failures (planar default-128-layer and memory cases: agnesi_mountain, bryan_fritsch x2, grabowski_clark,
  warm3dbubble x2, robert_moist x5, robert_moist_lam x2 and the 300-level case; the two 8-rank 2T LAM cases need `build/cuda80`).

## 2026-12-20/21 - Six repositories, as the Fortran's

The Fortran is in separate repositories: lfric_core, lfric_apps, and the physics libraries JULES, SOCRATES, UKCA and
CASIM, with lfric_apps' `dependencies.yaml` pinning the others. The port was one repository (`port/src`, with the
physics of all of them under `src/physics`). It is now split the same way.

- **Stage 1, in the monorepo (branch `repo-split`).** First a commit of pure moves (`git mv`, 5079 renames, no content
  change) into top-level folders named as the Fortran repositories: `lfric_core/`, `lfric_apps/`, `jules/`,
  `socrates/`, `ukca/`, `casim/`. Each file went where its Fortran original is (an index of the Fortran sources by
  module and routine name); the physics kernels went to `lfric_apps/interfaces/{physics_schemes_interface,
  jules_interface,socrates_interface}/kernel`, as the Fortran's kernels are in lfric_apps' interfaces. Then the
  include strings were rewritten to start at each repository's root (9870 includes in 1986 files), and the
  crossings fixed (below). Each folder is a CMake project; lfric_apps adds the others with `add_subdirectory`.
- **Where the files went.** lfric_core: `infrastructure/`, `components/driver`, `components/lfric-xios` (the I/O),
  `components/science` (the finite-element science the applications share: kernels, operators, solvers, builtins,
  algorithms), `applications/simple_diffusion`. lfric_apps: `applications/{gungho_model,gravity_wave}`,
  `science/gungho` (dynamics, idealised), `science/physics_schemes/{um,comorph,hoc,stph,f2c}`, `interfaces/`,
  `tests/`, `tools/`, `reference/` (moved whole; no data file changed), the documents and `compare.py`. The
  externals: `<name>/<name>/...` (so includes read `jules/...`, as abseil does it).
- **The port's support code** (the glibc libm port, `gfortran_random`, `fortran_format`, `gfortran_matmul`,
  `fortran.hpp`/`fortran32.hpp`, `farray.hpp`, the f2c runtimes `f2c_rt.hpp`/`cm_rt.hpp`, the allocators,
  `column_chunks`, `device_physics`, `kcap`): a folder `lfric_core/support` and an object library
  `lfric_support`, not a seventh repository. Every repository uses it, as every repository uses lfric_core, so a
  separate repository would only be one more pin to keep in step.
- **Crossings, and how each was untangled.** The rule: the externals depend only on lfric_core; lfric_apps may use
  everything; lfric_core uses nothing else. A script checks every `#include` against it: zero crossings now.
  - Glue moved to lfric_apps by the Fortran origin of the code: the UKCA and RADAER set-up (`um_ukca_init`,
    `radaer_init`, `glomap_clim_init`), `socrates_setup`, `socrates_init_mod`, `casim_init`, `casim_ukca_aerosol`, the
    JULES routines translated for UKCA's dry deposition (`sparm`, `tilepts`, ...; only `aerosol_ukca_kernel_mod` uses
    them), and the lfric_atm-side modules that had been filed with an external. The UKCA headers that only declare
    the callbacks of UKCA's API stay in ukca, their definitions are in lfric_apps (as the Fortran's callback pattern).
  - Host interfaces (`jules/jules/host`, `ukca/ukca/host`, `casim/casim/host`): what an external needs from the UM,
    declared by the external and defined by lfric_apps. Variables (planet constants, time step, `l_mr_physics`,
    `co2_mmr`, `delta_lambda`/`delta_phi`, `tdims`, `i_ukca_radaer_prescribe_ssa`, `printstatus`, `ummessage`) are
    `extern` in the host header, and lfric_apps' module mirrors turned their `inline` definitions into `extern` plus
    one definition in `science/physics_schemes/um/modules/host_module_variables.cpp`. Parameters (water constants,
    conversions, `vkman`, `rv`, `max_stress_grad`, `do_not_prescribe`, the print levels) are `constexpr` copies
    (JULES: namespace `lfric::physics::jules_host::<module>`, reached by prefixing `<module>::` in the JULES files;
    UKCA: `lfric::physics::uk::<module>`, which UKCA's code finds first), and `host_module_variables.cpp`
    `static_assert`s each copy equals the UM's. Kept constexpr on purpose: a run-time load would stop GCC folding
    the libm calls on them, which could change bits. `qsat_mod` and `lsp_sedim_eulexp` (CASIM) are declared in the
    host headers. The `array_dims` type (UKCA) is defined in UKCA's host header and lfric_apps' `atm_fields_bounds_mod`
    uses it.
  - `stochastic_physics_run_mod` (mostly JULES's random-parameter arrays) moved whole into `jules/host`; the
    stochastic physics in lfric_apps writes it.
  - UKCA's `l_dust`/`l_twobin_dust` (from JULES's `dust_parameters_mod`: UKCA may not use JULES) are now
    `ukca_um_legacy_mod` parameters, checked against JULES's at compile time.
  - SOCRATES's `rad_ccf::repsilon` stays in SOCRATES; lfric_apps' `set_socrates_constants` sets it from the planet
    constants (SOCRATES included `planet_constants_mod` before).
  - lfric_core to lfric_apps: `kcap::site_args` (the call-site table generated from `reference/kcap/manifest.json`)
    is declared in `support/kcap.hpp` and defined in lfric_apps
    (`interfaces/physics_schemes_interface/kcap/kcap_sites.cpp`); `devphys::qsat_es_wat` (the UM's saturation table
    in managed memory) moved to `science/physics_schemes/um/qsat_device.cpp`; `xyz2llr`, used by the driver and the
    XIOS output, moved from the gungho idealised code to `components/science/coordinates.hpp` (`idealised` has a
    `using`).
  - The compiled sources are the old ones plus the three new files (`kcap_sites.cpp`, `qsat_device.cpp`,
    `host_module_variables.cpp`), checked against the compile database of the old build.
- **Build.** lfric_apps' CMake finds each repository beside it (`../lfric_core`, `../jules`, ..., or `../elf-rick-*`),
  or at `LFRIC_<NAME>_DIR`. `dependencies.yaml` has the Fortran's format; `tools/fetch_dependencies.py` clones the
  pinned commits beside lfric_apps. Each external also configures on its own (it then adds lfric_core) as a check
  that it needs nothing else. All the physics is in object libraries (`lfric_physics`, `lfric_support`,
  `lfric_<name>`), linked into `gungho_model` and `kcap_tests`, so no static kcap registration is dropped.
  `LFRIC_PHYSICS_EXCLUDE` (empty since 2026-12-06) is gone. All 558 tests stay in lfric_apps (the unit tests need its
  reference mesh), with the same names.
- **Paths.** `port/` is gone: the presets, `tests/CMakeLists.txt`, `check_device_libm.sh` (now scans the
  applications and dynamics of both lfric_apps and lfric_core, the same files as before), `kcap_check.sh`,
  `kcap_matrix.sh`, the reference scripts and `gen_sites.py` follow the new layout. Not updated: the f2c translators
  (`f2c.py`, `f2c_ext.py`, the `*_files.txt` lists) still write the old `src/physics/...` paths; a regeneration needs
  them moved to the new layout first. The one-off `tools/kcap_deps_*.sh` scripts were left as they were.
- **Problem: the reference links.** 180 tracked symlinks in `reference/atm/*` (`lut`, `precalc`, `ancil`, ...)
  pointed out of the repository, `../../../../lfric-kokkos/reference/data-incoming/...`, which only resolved with the
  main clone named `lfric-kokkos` beside the worktrees. One level deeper they broke and 55 UKCA/dump/ancillary
  regressions failed to start (`um_read_radaer_lut: Problem opening file lut/nml_ac_lw`). They now point to
  `../../data-incoming/...`, inside `reference/` (gitignored, where the Met Office data is copied). Only link
  targets changed.
- **Problem: the CUDA flags.** The first CUDA build gave different bits in gravity_wave (`bicgstab` residuals from
  the first iteration). `--fmad=false --expt-relaxed-constexpr` were never in the CMake files: the old build had them
  in its `CMAKE_CXX_FLAGS` cache. TESTING.md now gives the full configure line.
- **Stage 1 gates.** thr (release, 558 tests, `ctest -j4 --timeout 1500`): 503 passed on the first run, the 55
  failures all the missing `lut` link above; after the link fix the 55 pass (`--rerun-failed`), so 558 of 558.
  `release-rsolver64`: 204 of 204.
- **GPU gate (stage 1).** CUDA build (`nvcc_wrapper`, Ampere 86, 128 layers, `--fmad=false`), run through the GPU
  queue in groups of at most 40 tests, the 6-rank ones under MPS: 15 failures, exactly the known ones and the same
  list as the integration build's gate (agnesi_mountain; bryan_fritsch dry and moist mpi_10, grabowski_clark mpi_10,
  warm3dbubble x2, robert_moist x6 including 300_levels_mpi_10, robert_moist_lam x2; `lam_ral4_2T_seuk` and
  `lam_ral4_lbcfile_2T_seuk`), so 539 of the 554 tests the gate selects pass. The gate selects tests by an anchored
  regular expression of their names, which misses 4 unit tests whose names have parentheses, as in the integration
  gate. No MPS daemon left running.
- **Stage 2: six repositories.** `git filter-repo` on fresh clones of the monorepo branch, one per repository, keeping
  the history of every file under all its earlier names (followed through the renames; lfric_apps also keeps the
  history of deleted files), then the repository's folder moved to the root. Each tip's tree is identical to the
  monorepo folder. Private repositories `wiggyoats/elf-rick-{core,apps,jules,socrates,ukca,casim}`;
  `dependencies.yaml` in elf-rick-apps pins the commits of the other five. From fresh clones (elf-rick-apps, then
  `tools/fetch_dependencies.py`), `cmake --preset release`, `ctest -j4 --timeout 1500`: 558 of 558 pass (2755 s).
  Each physics library also configures and compiles on its own with only lfric_core beside it. The GPU suite was not
  rerun on the split repositories (their trees are identical to the monorepo branch that passed it).

## 2026-12-21 - Device microphysics (mphys), WIP, paused

- **lw judged blocked** (about 18-20k lines in the call tree, std::vector based storage, derived types, throws, one call per segment, `runes()` with about 500 arguments; whole physics call sites are only about 3 s of 21 s at 8 threads), so mphys went first.
- **Design.** `lfric_apps/tools/gen_mphys_device.py` generates `science/physics_schemes/um/mphys_device_gen.hpp` (namespace `mdev`) from the host column code, which is untouched. Work arrays are `devarena::dvec` over a per-thread slice of a managed buffer (`lfric_core/support/dev_arena.hpp`, freed blocks come back once the blocks above are freed). Module variables get replica namespaces, libm goes through `lfric::dlibm`, throws become `fail()` (trap), one column per thread. `mphys.cpp` gets `run_device()` plus `LFRIC_KCAP_DEVICE_KERNEL("mphys")`. Falls back to the host for diagnostics, process rates, random parameters, first-call constants and the orographic scheme (`orog_rain`, which needs float `sin`/`acos`, not ported; all gal10 configs use it, so gal10 always runs on the host).
- **Verified (CUDA build, devphys).** `regression_atm_glob_aqua` bit for bit with the device path on (arena peak 18.9 kB of 39.8 kB per thread). Full GPU gate with `LFRIC_MPHYS_DEVICE=1`: 558 tests, exactly the known 15 failures (agnesi_mountain, bryan_fritsch dry/moist mpi_10, grabowski_clark mpi_10, warm3dbubble x2, robert_moist x6, robert_moist_lam x2, lam_ral4 2T x2), nothing new. CPU release build: 558/558 (3500 s).
- **Timing (glob_aqua_threads_8, GPU build, OMP 8): the device path is slower.** mphys 7.66 s device vs 0.58 s host (24 calls; precipitating calls take about 0.29 s each for 864 columns, one thread each, 255 registers and 5 kB stack). A C12 grid gives too few threads for the long serial per-column work. gal10 falls back to the host (0.69 s vs 0.79 s, noise). So the device path is **opt-in** (`LFRIC_MPHYS_DEVICE=1`); the default is the host.
- **Not done.** Speed-up (would need parallelism inside a column or much larger grids), float `sinf`/`acosf` port (glibc 2.43 sources in `~/src/glibc-2.43`), gal10 device timing, rsolver64 (solver untouched), build directories not yet deleted. Other schemes untouched.
- A shared-CPU note: the `split` worktree's build directory was deleted by another session while this CUDA build used its Kokkos sources; worked around with a symlink to a copy.

## 2026-12-21 - The Fortran-to-C++ translators follow the six-repository layout

- **What changed.** `f2c_parse.py` (the five copies: `science/physics_schemes/{f2c,comorph/f2c,hoc/f2c}`, `ukca/ukca/f2c`,
  `casim/casim/f2c`) no longer assumes the monorepo. `ROOT` is the lfric_apps clone (`LFRIC_APPS_DIR`, else the
  enclosing `lfric_apps`/`elf-rick-apps`, else a clone beside this repository), so `reference/` and the Fortran
  sources are found from the script's own place. Headers are named by `inc('physics/um/modules/x.hpp')`-style calls
  that look the header up in the clones (lfric_apps, lfric_core, jules, socrates, ukca, casim; `elf-rick-<name>` too):
  `support/`, `science/physics_schemes/...`, `interfaces/...`, `jules/host`, `ukca/host`. The UKCA and CASIM copies see the
  UM only through their `host/` shims, as the committed code does. `modgen` and `um_module_header` search the same
  places instead of `port/src/physics`. The `*_files.txt` lists hold paths relative to the repository that holds the
  files. The Fortran index cache is in the temp directory (`F2C_CACHE`), not `port/build`.
- **Kernel wrapper not overwritten.** `f2c.py` (conv_gr) used to write `kernels/conv_gr.{cpp,hpp}`. The committed
  `interfaces/physics_schemes_interface/kernel/conv_gr.cpp` was edited by hand after generation, so the draft now goes to
  `F2C_KERNEL_DIR` (default a scratch directory).
- **Byte-identical regeneration is not possible, and was not at the commit before the restructure either.** The
  committed C++ was generated from coverage that no longer exists (per-case gcov trees, `/tmp` scripts), edited by
  hand, and filled from other cases with `splice_stubs.py` (that script's own header says so). I ran each
  translator before the restructure (worktree at the commit before it, old paths) and after, with the same
  coverage, roots and scratch output, and compared: same file set, same bodies (includes aside), same files
  differing from the committed ones, and every include resolves.
  - conv_gr (`gen.sh`, default BOMEX coverage): 17 of the 40 listed files regenerate identically, 23 differ
    (stubs for lines the BOMEX run did not execute), before and after alike. The kernel wrapper differs (hand-edited).
    Six extra module headers appear (`constants_mod`, `sci_constants_mod`, ...) before and after.
  - CoMorph (`f2c.py <out> conv_comorph_code`, `COVCASE=comorph_dev_toga`): 313 of 321 files identical; the 8 that differ
    (`assign_fields`, `conv_comorph_kernel_mod`, `env_half_mod`, `limit_turb_perts`, `melt_ctl`, `set_det`, `toggle_melt`,
    `comorph_constants_mod`) differ the same way as before.
  - HoC (`bl_hoc_exp_code smith_code`, `F2C_CAT=/bin/false` for no coverage, as no coverage case runs HoC): 58 of 116
    identical, 19 differ, the rest are routines the committed set left out; identical before and after.
  - UKCA (`ukca_main1 ukca_step_control ukca_calc_coag_kernel`, `COVCASE=glob-gal10-ukca-long`): 175 of 258 identical. The
    roots of the committed set are not recorded, so this is a guess; before and after agree.
  - CASIM: `casim/f2c/f2c.py` is an early copy of the UM translator. None of the committed CASIM C++ is generated by it
    (those files are hand-written ports; none says "draft by f2c.py"), and `lfric_atm/working` has no CASIM sources, so
    it translates nothing now. Its `conv_gr_files.txt` only recorded a scratch test (`um/accretion.cpp`, a file that
    never existed here), so I removed it; the translator now writes that list to its output directory.
  - The generated files in the tree were therefore left alone (nothing recompiled, no test run). The three
    `*_files.txt` lists were rewritten to the new paths by `sed`, not regenerated (their file sets are not what a run
    with today's coverage produces).
- **One-off scripts.** `tools/kcap_deps_*.sh` find lfric_apps from their own place, the JULES sources in `../jules/jules`
  and the UM sources in `science/physics_schemes/um`; all 131 files they name exist.
- **Not done.** `f2c_soc.py` (SOCRATES translator, five identical copies), `gen_config.py`, `gen_gascalc.py`, `gen_wrap.py`
  and `fdbg.py` still use the old paths (`../socrates/modules`, `physics/socrates/...`, `physics/kernels`). They were not in
  the task's list and need a coverage case (`SOC_ANNOTATE`) to test.

## 2026-12-21 - Options the suite reaches: horizon topography, lake water conservation, CASIM murk visibility, 3D murk

A survey of the suite's 101 task configurations against the values the reference cases cover (list and decisions in ATM_SUITE_ROADMAP.md,
"Options the suite reaches that still hit a refusal") left four things worth porting; all are bit for bit against new Fortran cases.

- **Radiation topography `horizon`** (all 13 RAL tasks). Needs the horizon angles and aspects read from the orography ancillary, `set_topography`
  (the Fortran runs it only for a start dump, so the base is the dump + stand-in-ancillary case), the horizon-shaded solar insolation in
  `illuminate` (`solinc` with `l_shading`: the first-occurrence minloc/maxloc and the three branches), and the skyview correction of the net
  surface longwave in JULES (`l_skyview`, explicit and implicit). The Fortran's `file_def_ancil_gal.xml` has no horizon fields (`file_def_ancil_ral.xml`
  has), so the case makes a local copy of the file definition with them; `make_standin_ancils.py --horizon` writes the two multidata fields
  (16 angles, 16 aspects). The multidata axes `horizon_angles` and `horizon_aspects` are now sized by the run (they were left at the capture's 1).
  One layer only (`n_horiz_layer` 1, as the suite). Cases `glob-gal10-dump-ancil-horizon` and `-mpi6` (the 6-rank case on `lfric_atm.xios-par`).
- **`lake_water_conservation`** (nwp_gc6, clim_gc6). The global lake evaporation (cell area times evaporation, summed, times dt) is taken from the bottom
  soil layer of the moist land points (`generate_land_frac`, `generate_moist_mask`, `apply_lake_correction`). The Fortran writes `surface__lake_evap`
  unconditionally and stops with "write_method not set up" unless diagnostics are on, so the case turns `write_diag` on with a `lfric_lake` file
  (lake evaporation and soil moisture change, 4-step average) which is also what the test compares. 1 and 6 ranks (`xios-par-notrap`).
- **CASIM in the visibility diagnostics** (ral4-uk_MG): `beta_precip`'s CASIM branch (rain and snow extinction from the rain mass, the snow mass and the
  two numbers; the Fortran also assigns the snow's `c_x`, `d_x` to the module variables `ai`, `bi`, which the convective snow term then uses) and the
  kernel's rain and snow numbers. Case `glob-gal10-dump-ancil-murk-casim-vis-out`: 641 of the 863 cells differ between the visibility with and without precipitation, so
  the branch matters in the file.
- **3D `aerosol__murk` output**: written whole as a column per owned cell. Case `glob-gal10-dump-ancil-murk-3d-out`.

Not done: `coarse_rad_aerosol` (2 tasks; a second mesh and 14 inter-mesh maps), see the roadmap. `iau_ts_start` > 1 stays refused (no suite task uses it; N27).

## 2026-12-21 - Boundary layer on the device: bl_exp and bl_imp (branch device-bl)

- **What runs on the GPU.** `bl_exp` and `bl_imp`, one thread per column, with the scratch in a per-thread arena, as the other
  device kernels (`LFRIC_KCAP_DEVICE_KERNEL`; `LFRIC_PHYS_DEVICE=0` runs the host code). The device code is generated from the
  host code by `tools/gen_bl_device.py` into `science/physics_schemes/um/bl_device_gen.hpp` (`--check` compares it with the tree):
  the host functions are copied into `lfric::physics::bdev` (`V1..A3` arrays over `support/farray_dev.hpp`, `std::exp`/`log`/`pow`/
  `tanh` etc. replaced by `lfric::dlibm`, `throw` by a trap), with the module variables they read as `__constant__` copies filled
  by `bdev::upload` (static, one copy per translation unit: it was `inline` at first, so the linker kept one translation unit's
  copy and `bl_imp` saw `bl_levels == 0`).
- **libm.** `tanh` and `expm1` were the only unported functions the call tree needs. Ported bit for bit into
  `support/glibc_libm_tanh.hpp` (the x86_64 FMA variant of glibc 2.43's expm1, an Estrin-scheme polynomial, read from the disassembly
  of `__expm1_fma`, and tanh over it) and `support/device_libm_tanh.hpp`; the host check (`tests/libm`) gave 0 mismatches over
  millions of samples and the 2^32 top-bit sweep. The device check (`glibc_libm_device_check.cu`) was extended; see the results below.
- **Stays on the host.** `bl_exp` when `l_use_surf_in_ri`, `cldbase_opt_dp == 3`, `cldbase_opt_md == 3`, `l_rp2` (the stochastic
  physics `ritrans` write) or a non-scalar `zht`/`oblen`/`cape` argument is in use; none of these is in a suite case.
- **Not moved.** `bl_imp2` (about 3000 lines of closure: ls_cld, bm_*, the HoC types), `bl_exp_du`/`bl_imp_du` (they update dofs
  shared between cells, so the columns are not independent) and `sw_rad_tile` (JULES surface tiles).
- **Tests.** `kcap_bl_exp_*` and `kcap_bl_imp_*` (bomex, bomex-rand, gal10_bomex): 6 of 6 identical on the GPU. `regression_atm_glob_aqua`
  and `regression_atm_glob_gal10` pass with the device path on and off.
- **Timing: the device is slower here.** glob-aqua and glob-gal10 on the RTX 3070, `LFRIC_PHYS_TIMING=1`, kernel seconds over
  the 24 steps (host code with 4 threads, `LFRIC_PHYS_DEVICE=0`, against the device):

  | kernel | aqua host | aqua device | gal10 host | gal10 device |
  |---|---|---|---|---|
  | bl_exp (24 calls) | 0.255 | 0.301 | 0.434 | 0.635 |
  | bl_imp (96 calls) | 0.087 | 0.387 | 0.123 | 0.622 |

  The C12 meshes have a few hundred columns, so there is too little work per launch: one thread per column with each thread
  working through a per-column arena, and the managed-memory mirrors of about 100 arrays per call, cost more than four host
  threads. Moving these kernels would pay off only with many more columns per rank; the work is in place, bit for bit.

## 2026-12-22 - Review of the device boundary layer and the four suite options, by reading (branch review-fixes)

Read against the Fortran: the device boundary layer (`git diff ef56ff2e 6c60d80e`) and the options merged by b1842519. NOT BUILT, NOT TESTED.

- **Fixed: refusals that were traps on the device.** `run_device` in `bl_exp.cpp` tested four options, but `bl_device_gen.hpp` turns some forty
  refusals of the host call tree into traps. With `sbl_opt='lem'`, for example, a CUDA run ended with "CUDA kernel launch failed" where the host
  names the option. `device_options_ok` now tests the condition of each and leaves the call to the host code. `bl_imp`'s call tree has none.
- **Fixed: options that were ignored.** `l_elev_lw_down=.true.` (`jules_land_sf_explicit_jls.F90`: the downward longwave corrected for the tiles'
  elevation), `blayer_placement='slow'` and `convection_placement='slow'` (`slow_physics_alg_mod.X90`) ran as if off or 'fast'. They are now refused.
  Older than the reviewed changes; no reference case sets them.
- **Upstream notes:** N48 (lake evaporation written unconditionally), N49 (`set_topography` with several horizon layers), N50 (`beta_precip` writes
  `ai` and `bi`).
- **Arena, counted from the declarations:** about 990 bytes a level plus 12 kB on `bl_exp`'s deepest call chain against 2400 a level plus 64 kB;
  210 plus 1.2 kB on `bl_imp`'s against 4000 plus 64 kB.

To verify: build (host and CUDA), then in the CUDA build
`ctest -R "kcap_bl_exp|kcap_bl_imp|regression_atm_glob_(aqua|gal10)$"`, and check that `bl_exp` still runs on the device for them (`LFRIC_BDEV_PEAK=1`
prints a line for each call); a copy of `glob-gal10` with `blayer.sbl_opt='lem'` should stop with "ex_coef: sbl_op not ported" on the CUDA build. The
whole suite on the host for the three new refusals. `python3 lfric_apps/tools/gen_bl_device.py --check`.

## 2026-12-22 - Audit of the namelist options (branch review-fixes)

By reading; NOT BUILT, NOT TESTED (`gungho_model.cpp` and `smagorinsky.cpp` syntax-checked only). The table of all 1472 options is `OPTION_AUDIT.md`, the
script that lists them `tools/option_audit.py`.

- **Were ignored, and set by tasks of the suite (refused by name until ported):** `surf_temp_forcing='int_flux'` and
  `ancil_option='idealised'` (camembert_case3_gj1214b-C12), `init_option='checkpoint_dump'`, which runs as 'analytic' (the three nwp_gal10 DA tasks).
  All four tasks stopped before for another reason.
- **Refused now** (`refuse_ignored_options`, at the start of `Settings::from_file`): `spinup_alpha`, `broken_w2_projection`, `calculate_detj='averaged'`,
  the departure-point methods other than 'ffsl' / 'timeaverage', `n_orog_smooth`, `coarse_aerosol_transport`, an orography mesh other than the prime
  mesh, `w0_multigrid_mapping` with coarse nudging, `calendar_type='d360'` with physics, `mphys_erosion`, `llcs_first_outer`, `l_point_data`,
  ancillaries with an analytic start, `init_option='fe_start_dump'`, `internal_flux_method='non_uniform'`. `smag_l_calc='use_geo'` had a refusal that
  compared with 'UseGeo' and never fired. No reference case or suite configuration sets one of these values (a script evaluated the conditions over them).
- **`gen_bl_device.py`** now stops, when it writes and with `--check`, if a trap of `bl_device_gen.hpp` is reached under a condition for which
  `device_options_ok()` does not return false (`tools/bl_device_traps.py`). It works on the text of the conditions. Four conditions it cannot see
  from the options are listed in it with the reason.
- **Doubts:** the integers and reals marked "used" were checked by name, not by comparing the arithmetic; the `gungho_model` tasks of the suite had no
  configurations to check.

To verify: build, then the whole suite on the host (no case may stop with "is not ported" that ran before), and copies of a case with a refused value,
e.g. `glob-gal10` with `calculate_detj='averaged'` and a Smagorinsky case without boundary layer with `smag_l_calc='use_geo'`, which must stop with the
option's name. `python3 lfric_apps/tools/gen_bl_device.py --check` and `python3 lfric_apps/tools/bl_device_traps.py`.

## 2026-12-22 - The rest of the translator scripts follow the six-repository layout (branch f2c-paths-2)

Closes the "Not done" of the 2026-12-21 entry on the translators. Python and shell scripts and docs only: no C++ changed, nothing built, no
test or model run. The translators themselves were run, into a scratch directory.

- **Where the scripts live.** `f2c_soc.py`, `gen_config.py` and `gen_gascalc.py` existed in five identical copies. Their output is SOCRATES and
  `interfaces/socrates_interface` code, and the Fortran and coverage they read are under `lfric_apps/reference`, so the one copy kept is in
  `lfric_apps/science/physics_schemes/f2c`; those in `comorph/f2c`, `hoc/f2c`, `ukca/f2c` and `casim/f2c` are removed. `fdbg.py` reads the
  Fortran with the `f2c_parse.py` beside it, so it stays with each translator in use (UM, CoMorph, HoC, UKCA), now the same file in all four:
  the UM and CoMorph copies were an older version without the `use f2c_dbg_mod` line that `build_lfric_atm_dbg.sh` needs. CASIM's copy is
  removed (its parser is the UM one: use `F2C_DIR=.../science/physics_schemes/f2c`). `gen_wrap.py` (HoC only) names no paths and is unchanged.
  `comorph/f2c/conv_gr_files.txt` was an old list that nothing reads (`comorph/gen_files.txt` is the current one): removed.
- **Paths.** Headers through `inc()` / `find_header()`; the lw/sw kernels go to `F2C_KERNEL_DIR` (default `<outdir>/kernel`); `F2C_OUT` for the two `gen_*`.
  `SOC_ANNOTATE` defaults to `reference/kcap/annotate_case.sh`; `COVCASES` must be set, and a case without a coverage tree now stops
  the run (it was skipped silently, which left every file without coverage).
- **Bugs found.** (1) The kcap runner template had one argument too many, so any run that reached
  `lw_code` or `sw_code` stopped with a TypeError. (2) `RESHAPE(..., ORDER=...)` lost its ORDER: a regeneration would have written `gk4` of
  `scale_wenyi` in the wrong order without a word. The committed table is right; the translator now gives the same values. (3) Since the
  2026-12-21 change `f2c.modgen` looked for committed UM mirrors first, so `f2c_soc.py` could have appended to them; it now passes `search=False`.
- **Compared with the committed code.** Existing coverage trees were used (`COVCASES=glob-gal10-dump,lam-ral4-seuk,glob-gal10-clim-cosp`, roots
  `lw_code sw_code lw_inc_code sw_inc_code lw_mts_code sw_mts_code socrates_init`; the original roots are not recorded and the `rad_gas`
  coverage is gone, so this is a guess). `f2c_soc.py` writes 184 files. Before the restructure (old tree, with only bug 1 fixed) and now: same
  files, same bodies apart from `scale_wenyi` (bug 2). Against the committed files: 98 identical, 80 differ, 6 have no committed file of that name
  (`lw_inc_kernel_mod`, `sw_inc_kernel_mod`, `socrates_bones`: committed as `kernel/lw_inc`, `kernel/sw_inc`, `bones`; the includes of these three
  headers are the only ones that do not resolve). Of the 80, 60 have stubs for lines these three cases do not run; the other 20 are mostly module
  mirrors and headers with additions from other runs or by hand. I did not go through the 80 one by one.
  `gen_config.py` (both mirrors) and `gen_gascalc.py` regenerate byte for byte, the latter after `any_time_varying()`, written by hand in the header, was added to it.
- **Cloned separately.** The same runs from scratch copies laid out as `elf-rick-{core,apps,jules,socrates,ukca,casim}` gave the same files (before the fix of bug 2).
- **Other scripts that still had the old layout:** `tools/gen_atm_sites.py` and `comorph/hand/annotate_union.py` (wrong root), `ukca/hand/reapply.py` (8 of its files are
  now in lfric_apps; a run on the committed code changes nothing), `reference/scripts/setup_cloud.sh` (`cd port`), `make_scm_survey_cases.sh` (RADAER links).
  The two shell scripts were edited, not run.
- **Docs.** The roadmap's GPU section as of 2026-12-21 (four device physics kernels, the timings, what is left). It said that no kernel keeps `host_libm`; three do
  (`nudging_kernels.hpp`, two in `skeb_kernels.hpp`). Old `port/` paths replaced in `ATM_PLAN.md`, `HPC_BENCHMARK_PROMPT.md`, `PSY_REMAINING.md` and `reference/kcap/*.md`.
- **Left.** `casim/f2c/f2c.py` and its `f2c_parse.py` still generate nothing that is committed. `TESTING.md` and `README.md` still say that loops calling
  `exp`, `sin` and the like run on the host in the GPU build, which has not been so for most of them since 2026-12-18.

To verify (NOT BUILT, NOT TESTED; no compiled file changed): `cmake --preset release && cmake --build --preset release -j8` in lfric_apps; and the
translator, from `science/physics_schemes/f2c`:
`COVCASES=glob-gal10-dump,lam-ral4-seuk,glob-gal10-clim-cosp python3 f2c_soc.py <scratch dir> lw_code sw_code lw_inc_code sw_inc_code lw_mts_code sw_mts_code socrates_init`,
`F2C_OUT=<scratch dir> python3 gen_config.py radiation_config_mod:radiation_config_mod_all radiative_gases_config_mod`, `F2C_OUT=<scratch dir> python3 gen_gascalc.py`.

## 2026-12-22 - TESTING.md and README.md: libm on the GPU, and the 15 GPU failures listed

Docs only (NOT BUILT, NOT TESTED). Both files still said that kernels calling libm run on the host in the CUDA build; they now describe
`lfric::dlibm` as the code has it (functions read from `device_libm.hpp` and `device_libm_tanh.hpp`, `host_libm` from a search of the kernels).
TESTING.md lists the 15 known GPU failures with ranks, layers (from each case's `configuration.nml`), cause and the build in which they pass,
from the entries of 2026-12-18, 2026-12-20 and 2026-12-21. The 2026-12-20/21 entry's "robert_moist x6 including 300_levels" is a miscount: there are
five such tests (`tests/CMakeLists.txt`), and with five the list adds up to its 15.

## 2026-12-22 - The last three `host_libm` kernels run on the device (branch host-libm)

NOT BUILT, NOT TESTED. `nudging.cpp` and `stochastic_physics.cpp` were syntax-checked with g++ (release flags); no CUDA compiler was run.

- **Why each was on the host.** None needs a function that `lfric::dlibm` lacks, so nothing was ported from glibc and `tests/libm` is unchanged.
  Every libm call they reach is in double precision:

  | kernel | libm it reaches | why it was on the host |
  |---|---|---|
  | `nudging_ecmwf_vert_interp_kernel` | exp, log, pow | written on 2026-12-19 on a branch without the device libm; and a second reason, below |
  | `dg_convert_hdiv_field_kernel` | tan, sin, cos, asin, atan (the Jacobian) | written on 2026-12-17, the day before the device libm, on another branch |
  | `project_ws_to_w1_operator_kernel` | the same, with atan (`chi2llr`) and sin, cos (`sphere2cart_vector`) | the same |

  The 2026-12-19 entry's "`host_libm` is gone from every kernel" was true of its branch; these came in with the merge of 2026-12-20.
- **The nudging kernel could not simply lose the flag.** Its `ak_ec`, `bk_ec` were raw pointers to the constant tables of `ecmwf_levels.hpp`, host
  memory that a device kernel cannot read. They are now `psy::ScalarArray`s (managed memory in a CUDA build), copied once in
  `nudging_initialise` and kept in `NudgingState`. The arithmetic is unchanged. Its column arrays hold `max_column_layers` layers (128 on CUDA) and nothing
  checked that; a longer column now stops with "nudging: too many layers for the kernel" (on the CPU the limit is 512).
  Its arrays take about 6.4 kB of stack, below the 12.3 kB of the largest kernel of 2026-12-19, so the local-memory reservation should not grow (not measured).
- **The two SKEB kernels** only lose the flag: their other code (Jacobian, `matmul_step`, `matmul_transposed_dot`) already runs on the device in other
  kernels, and they write to discontinuous spaces or per-cell operator entries, so no two cells write the same value.
- **The mechanism stays** (`psy::HostLibm`, `KernelSpace`) for a kernel that needs an unported function; `psy.hpp`'s comment no longer names exp, log, pow and tan in single
  precision as missing. `tools/check_device_libm.sh`: only the description changed. It now states the rules, that it has no exemption for `host_libm`
  kernels, and what it does not scan (the physics, including its device kernels). Its pattern, run as a plain grep, finds nothing.
- **Doubt.** `device_libm.hpp`'s comment still lists tanh as uncovered (it is in `device_libm_tanh.hpp`); left alone because device-physics-2 is editing that file.

To verify, in lfric_apps:
- CPU: `cmake --build --preset release -j8 && ctest --preset release -R 'nudge|stph_fe|lint_device_libm'`.
- GPU (configure line in TESTING.md), through `gpu_run.py`, the 6-rank ones under `tests/gpu_mps_run.sh`:
  `ctest --test-dir build/cuda -R 'regression_atm_glob_gal10_(nudge|stph_fe)'`; then `cuobjdump -res-usage build/cuda/gungho_model` for the largest kernel stack.

## 2026-12-21 — conv_gr on the device (WIP, paused, NOT verified)

Work paused at the owner's request. State of branch `device-conv`:

- **Done and compiles:** `tools/gen_conv_device.py` generates `science/physics_schemes/um/conv_device_gen.hpp`
  (44 convection files plus conv_gr, namespace `cdev`, one CUDA thread per column, arena from `dev_arena.hpp`).
  `conv_gr.cpp` dispatches to it under `KOKKOS_ENABLE_CUDA` when `devphys::enabled()` and `device_ok()`
  (host fallback for UKCA tracers, deep convection, smagorinsky, optional-output arrays). The CUDA build compiles clean.
- **Verified:** host path unchanged (`LFRIC_PHYS_DEVICE=0`, kcap bomex passes).
- **Not verified:** the device kernel has never completed. `kcap_conv_gr_bomex` hangs (GPU 100%, host spinning).
  The trace trap never fired, so threads hang early in `conv_gr_code`, before the second function entry. No bit-for-bit
  result, no CPU suite (558), no GPU gate, no timings, no arena/stack calibration.
- **Debug leftovers:** the generated header carries `LFRIC_CDEV_TRACE` instrumentation (off unless
  `LFRIC_CDEV_TRACE_ON`). The `cdev_fail` printf has a cosmetic `\\n` escape bug in the generator.
- **Next step:** find the hang. Write stage markers to managed memory so the host can read them after a timeout,
  unit-test the arena alloc/release, and check module constants upload. Then bit-for-bit, calibrate, suite, gate, timings.

### 2026-12-21 (later) - conv_gr device: what the hang is (paused again, NOT fixed)

- **The "hang" is a trap, not a loop.** Stage markers (mapped host memory, one int per column thread, debug-only via
  `CDEV_STAGES=1 tools/gen_conv_device.py`, which defines `LFRIC_CDEV_STAGES` in the header, adds a 30 s watchdog and an
  upload read-back in `run_device`) showed all threads at `cor_engy_6a`. A second run (markers on every statement) no longer
  hung: it printed `conv_gr device code: unsupported path at conv_device_gen.hpp line 1765` for every column, then
  `cudaErrorLaunchFailure`. The old hang came with the broken `\\n` in `cdev_fail`'s printf (fixed in the generator PRELUDE).
- **Line 1765 is the `else` of `if (l_mr_physics || l_improve_cv_cons)` in `cor_engy_6a`** (host: "lines 433-445 not
  ported", never reached on the host). The outer condition (`cor_method` mx_rho or rho) was true on the device and the inner
  false, so on the device `l_mr_physics` and `l_improve_cv_cons` both read false (host: `l_improve_cv_cons` defaults true).
  Most likely the `__constant__` replicas do not hold the uploaded values (upload ineffective), or `l_mr_physics` is false on
  the host in a conv-only run while the host path never reaches the branch for another reason.
- **Next step:** build with `CDEV_STAGES=1` (generator now has `verify_upload()`, reads every replica back and prints
  `upload mismatch: <module>::<var>`; that build was started but killed unfinished), run kcap_conv_gr_bomex via gpu_run.py,
  fix the upload (check `cudaMemcpyToSymbolAsync` ordering in `run_device`), then regenerate WITHOUT `CDEV_STAGES` for
  the final commit. The committed header is currently the stage-instrumented one (WIP). Then bit for bit, CPU suite, timings.

### 2026-12-22 - conv_gr device: the cause of the trap, generator checks, optional outputs (NOT BUILT, NOT TESTED)

- **The upload was never wrong.** `l_mr_physics` and `l_improve_cv_cons` were not read as false; the entry above
  misread the message. `correct_small_q_conv`, the call after `cor_engy_6a` in `shallow_conv_6a` and `mid_conv_6a`, takes two
  `std::string` arguments. Their constructor is a host function. nvcc only warns about calling one from a host-device function,
  and treats the device code from the call on as unreachable.
  - Read from the `kcap_tests` binary of the failing run (its `conv_gr` cubin, instruction words decoded by hand: no `nvdisasm` here):
    the shallow path calls `cor_engy_6a` with no test of `l_cv_conserve_check` (no instruction reads that constant), nothing of
    `shallow_conv_6a` after the call exists, and the next block in memory is the "line 1765" printf and trap of the copy of
    `cor_engy_6a` inlined into `mid_conv_6a`. So `cor_engy_6a` returned normally and each column fell into that block.
  - The same binary has all 165 replicas, and `upload()` passes the right host address and size for the two flags.
  - The first "hang" (before the markers) is probably the same fault falling into some other block; not shown.
- **Generator** (`tools/gen_conv_device.py`): a character argument becomes `cdev::Str` (a literal's pointer). It now stops with an
  error for: a call, `std::` name or statement not known to be right on the device; a module name with no replica; a module
  variable the device code writes; one that `conv_gr.cpp` sets after the upload. I checked that it rejects the old
  `std::string` code, a write of `l_wtrac_conv`, and a variable missing from the replicas. `-DLFRIC_CDEV_STRICT` turns nvcc's
  own two warnings into errors (opt-in: it may also hit harmless host-pass calls such as `devarena::detail::alloc`).
  Two runs give the same file and `--check` passes; markers, watchdog and read-back are only in the `CDEV_STAGES=1` header.
- **Runner.** Upload errors throw. `upload` is `static`, so the one-copy-per-unit bug of the boundary layer cannot occur if a second
  file includes the header. The 24 kB stack limit is only set when `LFRIC_CONV_STACK_BYTES` is given, and before the upload: the
  driver raises the stack itself, and that binary's entry asks for 12.7 kB (more now that the dropped code is back).
- **Arena.** Counting the arrays declared along the deepest call chain gives about 2.9 kB per level plus 16 kB for one column
  (218 kB at 70 levels). The slice is now 32 kB + 4 kB per level (was 64 kB + 12 kB), so more columns fit a batch.
- **Optional outputs, Smagorinsky.** The 40 optional diagnostics that threw in `conv_gr_code`, and `delta_smag`, are now written from
  `conv_gr_kernel_mod.f90` for host and device; they run only when asked for. `device_ok()` therefore refuses only the
  UKCA/dust tracers on the last outer iteration, `iconv_deep > 0` (not ported on the host either), and a derived diagnostic asked for
  without its inputs (the host throws).
- **Checked:** `g++ -fsyntax-only` on `conv_gr.cpp`, and on the generated header with stand-ins for the CUDA names. Nothing by nvcc.
- **Doubts.** `kmax_term` in `shallow_conv_6a` is a maximum over the segment on the host and the column's own value on the device;
  the downdraught loops mask by column, so I expect equal results. No reference case covers the new diagnostics or Smagorinsky.
- **To verify** (from `lfric_apps`; GPU runs through `gpu_run.py`):
  - `python3 tools/gen_conv_device.py --check`
  - CUDA build as in TESTING.md; look for warnings 20011 and 20014 in `conv_gr.cpp`, or add `-DLFRIC_CDEV_STRICT`.
  - `LFRIC_CONV_ARENA_REPORT=1 ctest --test-dir build/cuda -R kcap_conv_gr --output-on-failure`, then with `LFRIC_PHYS_DEVICE=0`.
  - If it still stops: `CDEV_STAGES=1 python3 tools/gen_conv_device.py`, rebuild, rerun; regenerate without it before committing.
  - `flock ~/game-opt/.lfric-ctest.lock ctest --test-dir build/release -j4 --timeout 1500`, the GPU gate, then timings.

### 2026-12-22 (later) - conv_gr device: refusals, segment dependence, unverified options (NOT BUILT, NOT TESTED)

- **Unverified options refused again.** The 40 optional diagnostics (on the last outer iteration) and `smagorinsky` throw by name in
  `run()`, for host and device alike, unless `LFRIC_UNVERIFIED=1`, which prints one warning. This replaces "they run only when asked
  for" above. The generator checks that `unverified_outputs` in `conv_gr.cpp` holds every optional array but `cv_top` and `cv_base`.
- **Segment dependence: one real case, in the Fortran too.** `shallow_base_stress` has `omg2_jump=0.0` (and `omg1_jump=0.0`), a
  whole-array assignment, inside its loop over columns. When a column has `c == 0` and `du == 0` or `dv == 0` (no surface stress and no
  shear, e.g. `v = 0` everywhere), every column before it in the segment's list loses its jump. So the result of the host and of the
  Fortran depends on `conv_gr_segment` whenever only some columns of a segment do this. A device thread sees one column, so each
  column now notes whether it was in the list and took that branch; `segments_agree()` replays the host's segments
  after the launch, and if a column had a value to lose, the arrays are put back and the host code runs the call.
- **Every other quantity taken over the segment** (all bodies of the call tree read; none changes a column's result):
  - `kmax_term` for `dd_all_call_6a`: above its own `kterm` a column has no downdraught (`bddi_c`, `bdd_on_c` false) and `precip` is zero (at
    `kterm + 1` because `parcel_6a` zeroes `flxkp1` and the condensate at termination). `chg_phse` and `pevp_bcb` then change
    nothing with the allowed `pr_melt_frz_opt`. `kmin`, the one state carried down, is reset at the column's `kterm`.
  - `kmax_term` for `evap_bcb_nodd_all_6a`: a column only joins `index2` from `kterm + 1` down.
  - Counts used as list lengths or to skip a call with nothing in it: `n_shallow`, `n_mid`, `n_congestus`, `ncposs`, `nconv`, `nterm`, `ndet`,
    `npossdd`, `nnodd`, `nddon`, `nddon_tmp`, `nsofar`, `nmid`, `n_mdcld`, `n_mdcld_mult`, `nconv_all`.
  - `calc_w_eqn` clears `w2p(:, k+1)` for all columns when any convects at level k: it is still zero for the others.
  - `flag_correct` is used for water tracers only, the "any" test in `convec2_6a` for UKCA tracers only (neither on the device).
  - `error_point`: a refusal. `qsat` over `npnts` also computes unused points. `ntpar_max` is `nlev - 3`.
  - `anv_lev` in `calc_3d_cca` can keep the previous column's value when `anv_opt = anv_limited_pressure_depth`: segment dependent on the
    host as well, never set by the port (`anv_opt = 0`), and sent to the host.
- **Refusals.** The generator follows the call tree from `conv_gr_code` with the arguments of each call and works out which module
  options let each refusal be reached. It writes them as `conv_dev::host_only_option()`, asked by `device_ok()`: 79 tests, none true for the
  options the port sets. Five refusals depend on a column's values (negative q at level 1; `w2p <= 0` in an ascent, shallow and mid;
  mid-level convection at the model top, and its `error_point`). There the column notes it and carries on, and
  `run_device()` puts the arrays back and lets the host refuse by name. The generator and `--check` fail for a refusal with neither, for
  one that would send every call to the host, for a missing call in `conv_gr.cpp`, and for a new whole-array assignment inside a column loop. I
  tried these on altered sources.
- **Also found.** Without `l_mom` the scheme runs on `nlayers` levels and `init_6a_npnts` sets `du_deep` .. `dv_midlev` one level past
  their end. The port always sets `l_mom`; the device refuses it false. The host overrun is not fixed.
- **Runner.** Arrays the kernel writes (found from its source) that the record holds by reference are copied on the device before the
  launch, for putting back: extra device memory and one copy per array. Only written arrays are copied out.
- **Deep convection: not ported, because nothing reaches it.** `um_physics_init_mod.f90` sets `iconv_deep = 0` for every configuration
  (`imdi` with CoMorph), no other code assigns it, `Run_Convection` is never read (only `check_run_convection` is called), and no
  rose-meta item exists. A Fortran reference case would need a changed Fortran source.
- **Checked:** `g++ -fsyntax-only` as in the previous entry. The `#ifdef KOKKOS_ENABLE_CUDA` parts of `conv_gr.cpp` and the
  `__CUDA_ARCH__` lines (status word) have not been seen by any compiler.
- **To verify:** the list of the previous entry, and:
  - `LFRIC_CONV_ARENA_REPORT=1` says when the host code was used or device results were dropped. If `kcap_conv_gr_bomex` drops them, the
    test passes without having tested the device.
  - A run with `conv_gr_segment=1` against 16 shows whether a case meets the `shallow_base_stress` dependence.

### 2026-12-22 (third) - Results that depend on the segment or chunk size: all host physics (read, NOT BUILT, NOT TESTED)

- **Method.** A script (not kept) read the preprocessed Fortran of every routine whose name the port defines (UM, HoC, CoMorph, CASIM,
  JULES, UKCA, SOCRATES with COSP, and the kernels). In each loop over columns it listed: whole arrays or sections assigned without the
  loop index; scalars read before they are surely set in that turn of the loop; scalars left by such a loop and read after it; and every
  `maxval`, `minval`, `any`, `all`, `count`, `sum`. It finds the known `shallow_base_stress` case. I read the source of each hit that was not
  plainly a counter, a list length, a loop over species, bands or levels, or a print.
  **It does not see:** arrays by level kept from the previous column, components of derived types, module variables written in a callee, and
  routines the port has under another name. CASIM's shared aerosol (below) was found by reading.
- **Where the size changes a result, or could:**

| Where | What | The port's split | Threads |
| --- | --- | --- | --- |
| `shallow_base_stress` (`conv_gr`) | whole-array `omg1_jump=0.0`, `omg2_jump=0.0` (N60) | the Fortran's segments: `conv_gr_segment` | no effect |
| `calc_3d_cca` (`conv_gr`) | `anv_lev` kept from the previous column (N63) | the same | no effect; option 3 is not allowed |
| CASIM `microphysics_common` | aerosol properties and sedimentation substeps shared by a block of `nxy_inner` columns (N62) | `nxy_inner = 1`, as the Fortran | no effect |
| UKCA `asad_spimpmjp`, `asad_ftoy` | convergence tested on the largest error of the call; the source says so | one call per column (or `ukca_chem_seg_size` levels of one), as the Fortran; `l_ukca_asad_full` is refused | no effect |
| COSP `lidar_simulator` | point 1's pressure used for every point (N24) | one call per cloud-layer group, as the Fortran; the output it feeds is not ported | no effect |
| JULES `jules_extra`, `hydrol` | early return without land; branch on `soil_pts` | flags for the whole domain are worked out before the chunks (entry of 2026-12-09) | no effect |

- **The size only decides which work is skipped, or how long a loop runs:** `kmax_term`, `ntpar_max`, `kterm_max` in convection; `any(prekp1 > 1e-30)`;
  `L_chop2` in `gw_ussp_core`; CoMorph's `any(temperature < melt_temp)`, `all(l_within_bl)`, `i_next_max`, `n_conv_layers`, and its root
  finder, which tests convergence point by point; `lw_rad_tile`'s `update_required` (without snow the factor is zero either way);
  UKCA `asad_hetero`'s `any(cld_l > qcl_min)`; SOCRATES `n_cloud_top`; and `cloud_gen`'s `k_top` and `k_base`. In `cloud_gen` a layer uses up random
  numbers, but the segments hold only columns with the same `n_cloud_layer`, so `k_top` is the same for all of them.
- **Scalars that looked kept but are set again under the same condition:** `ex_coef` (`zbot`, `ztop`, `kb`), `excf_nl_9c` (`wslng`, `wqwng`, `z_pr`,
  `zh_pr`), `kmkhz_9c` (`z_cbase`, `dsl`, `dqw`, `w_m`), `bm_cld` (`idn`, `iup`: the iterations are inside the loop over points), the PC2 erosion terms
  (`g_mqc`, `qc`, `al`, `dcl`, `dqcl`), `calc_w_eqn`, `visbty`, `vistoqt`, `albpft`, `ukca_rainout`.
- **Does the port split as the Fortran does?** `conv_gr`, `ls_ppnc`, `orographic_drag`, GLOMAP (`ukca_mode_seg_size`) and the `lw`/`sw` segments: yes. The last
  take their number from the thread count, in both codes. CoMorph runs one segment; the Fortran runs as many as it has threads. The kernels with
  `for_column_chunks` run chunks of 32 (mphys 128) where the Fortran takes the rank's columns together. None of the last two groups
  has an item of the first table that the size reaches, so I found **no difference to fix in the port, and no result
  that depends on its thread count**. The chunk sizes are constants.
- **`l_mom = .false.` is refused** by name in `conv_gr`'s `run()`. The overrun of `init_6a_npnts` is in the Fortran too (N61). No configuration can set
  it: there is no namelist item, and `um_physics_init_mod` and `init_gr` set it true.
- **UPSTREAM_ISSUES:** N60 to N63 added, and a line on ASAD under reproducibility.
- **To verify** (from `lfric_apps`): `python3 tools/gen_conv_device.py --check`; build; `ctest --test-dir build/release -R 'kcap_conv_gr|atm_glob_gal10'`. To test
  the claim itself: `regression_atm_glob_gal10_threads_4`, and a `glob-comorph-tb` run with `segments` in `conv_comorph_kernel_mod.cpp` set to 4 by hand.
- **Checked:** `g++ -fsyntax-only` on `conv_gr.cpp` (host) and the generator's `--check`.
- **Read against the host code, no defect found:** the device ports on `device-physics-2` (at `8853e575`), `device-radiation` (`bf08adf6`) and
  `device-bl-2` (`495f913f`). Reading only; later commits on `device-radiation-2` and `device-bl-3` were not read.

## 2026-12-22 - Device microphysics: sinf and acosf, new storage and transfers (branch device-physics-2). NOT BUILT, NOT TESTED

Coding only: g++ `-fsyntax-only` on the host build of `mphys.cpp`, and on the device branch with stand-ins for the CUDA names (types and
calls; the `<<<>>>` launches removed). nvcc has not seen any of it, nothing has run, and there is no new timing.

- **libm.** `lfric_core/support/glibc_libm_sincosf.hpp` ports glibc 2.43's `sinf` and `acosf`, `device_libm_sincosf.hpp` adds
  `lfric::dlibm::sin(float)` and `acos(float)`. The installed libm (2.43-2ubuntu2.8) picks `__sinf_fma` by ifunc on this CPU (FMA and
  AVX2); the fused operations are the ones in its disassembly. `acosf` has no ifunc variant and its code has no fused operation. The
  coefficients and tables were compared with the bytes of the installed library. `cosf` is not used by the orographic scheme and is not
  ported. `tests/libm/glibc_libm_f32_check.cpp` and `glibc_libm_f32_device_check.cu` cover both functions over all 2^32 inputs (not run).
- **`orog_rain` no longer falls back to the host** in the device path, so the gal10 cases will run on the device for the first time
  when `LFRIC_MPHYS_DEVICE=1` (`lsp_froude_moist` and `lsp_orogwater` have never run there).
- **Why the first version was slow (reasoning from the code, not a measurement).** The code allocates about 400 one-element arrays per
  level (`lsp_ice` 90, `ls_ppnc` 85, six in each `lsp_moments`). Each one was a block in the thread's arena, whose headers and data
  are in global memory: about ten dependent accesses per allocation and release, each touching 32 cache lines per warp because the
  slices are contiguous. At 70 levels that is a few hundred thousand serial round trips, 0.1 s or more per call, the size of the
  0.29 s measured. Next to that, page migration, the 134 separate constant uploads and the NaN fill (39 arrays) look small.
- **Storage** (`lfric_core/support/dev_column.hpp`, new; `dev_arena.hpp` and so the boundary layer are unchanged). The generator makes
  the point counts the constant 1, so work arrays over the points are `pvec` (registers or stack), those over the levels `lvec` in an
  arena interleaved by warp (`lptr`, stride 32), in device memory instead of managed. Functions with one call site are forced
  inline. The NaN fill is dropped on the device (the host keeps it, and it is what shows that nothing reads an unset element). The
  generator stops on an array length, a struct field or a point count it does not know. No arithmetic statement changed.
- **Transfers** (`mphys.cpp`). The arguments are copied to one block of device memory and the written ones copied back, so managed pages do
  not move; `LFRIC_MPHYS_STAGE=0` uses the fields in place with prefetches, as before. The four process-rate arrays are not sent.
  Module variables are uploaded only when they changed. One warp per block; chunks of up to 8192 columns (arena at most 256 MB).
- **Timing hook.** `LFRIC_MPHYS_TIMING=1` prints upload, launch, kernel and copy-back seconds at exit (`=2` each call as well). It waits for the
  device between the parts. `LFRIC_MDEV_PEAK=1` now prints arena words.
- **Kernel not split.** Set-up, level loop and output share about 35 level arrays, and the level loop, which holds nearly all the work, cannot
  be split without storing `lsp_ice`'s state between kernels. Worth another look only if the timing shows spills dominate.
- **Doubts.** nvcc may warn or refuse where a `__constant__` replica is passed by reference to `ConstantCache::update` (host code; the
  CUDA header's own template does the same). Forced inlining may raise compile time and memory. Double precision is slow on a GeForce
  (the ported `powf`, `expf` use it), so the device may still lose on a C12 grid. Refused options: next item.
- **Refusals.** Each `throw` in the copied code is a trap on the device. `tools/device_traps.py` (new) makes the generator pair each one
  with a host-side condition (`REFUSALS` in `gen_mphys_device.py`) and write `mdev_host::device_options_ok()`, which `run_device` tests:
  a refused option goes to the host code, which refuses by name. The generator, also with `--check`, stops when a refusal has no
  entry, its condition in the code differs from the entry's, or an entry has no refusal left.

To verify (from `lfric_apps`, CUDA environment and configure line as in TESTING.md):

- `python3 tools/gen_mphys_device.py --check`
- `g++ -O2 -mfma -ffp-contract=off -std=c++20 -pthread -I ../lfric_core/support tests/libm/glibc_libm_f32_check.cpp -o fcheck`, then
  `./fcheck sinf 8` and `./fcheck acosf 8`
- `nvcc -O2 --fmad=false -std=c++20 -arch=sm_86 -I ../lfric_core/support tests/libm/glibc_libm_f32_device_check.cu -o dfcheck`, then
  `gpu_run.py -- ./dfcheck sinf` and `gpu_run.py -- ./dfcheck acosf`
- CUDA build, then with `LFRIC_MPHYS_DEVICE=1 LFRIC_MDEV_PEAK=1`: `regression_atm_glob_aqua`, `regression_atm_glob_gal10`; no
  "host fallback" line should appear for gal10 except where a diagnostic is due
- the same two with `LFRIC_MPHYS_TIMING=1`, with and without `LFRIC_MPHYS_STAGE=0`, against `LFRIC_PHYS_TIMING=1` without the device path
- the GPU gate with `LFRIC_MPHYS_DEVICE=1`, and the CPU suite (`mphys.cpp` changed only inside `KOKKOS_ENABLE_CUDA`, and in its includes)

## 2026-12-22 - Radiation on the device, first stage: the k-term loop, lw and sw (branch device-radiation)

**NOT BUILT, NOT TESTED.** The four changed or new .cpp files pass `g++ -fsyntax-only` with the CPU flags; nothing has been through nvcc,
and no kernel has been run on anything. Opt-in: without `LFRIC_RAD_DEVICE` the host code runs as before.

- **What the suite runs.** gal10 and aqua: McICA, combined ice and water cloud, `scatter_method_lw = hybrid`, k_eqv_scl gas overlap (runes'
  default), two-stream (Elsasser lw, PIFM80 sw), `sp_{lw,sw}_ga9`. Segments whose `n_cloud_layer` is 0 run as `ip_cloud_clear`. ral4: `scaling` with
  `maximum_random`, that is `mix_column` / `solver_mix_direct_hogan`, plus the `*_inc` kernels; not covered here.
- **Call tree** (lines of the translated files, including the branches the suite does not take): `runes` and the `set_*` routines 6700;
  `radiance_calc` 1130; the preparation of a band (`grey_opt_prop`, `opt_prop_*`, `scale_absorb`, Planck, look-ups) 3500;
  `solve_band_k_eqv_scl` 706; everything below its k-term loop on this path 2560; `augment_*` 1860. The ral4 solver adds about 1500. The k-term loop's libm
  use is `exp` and `sqrt` only.
- **The second dimension** (from the spectral files and `mcica_data`): lw 9 bands, 81 major k-terms, 87 sub-columns: 168 solutions per
  column and call. sw 6 bands, 41 k-terms, 51 sub-columns: 92 solutions. A band has 5 to 17 k-terms (lw).
- **The split.** Everything up to the k-term loop and the sums after it stay in the host code, which has the derived types, strings and options;
  the k-term loop goes to the device with flat arrays. All the segments of a call go through the bands together (their columns make one batch), because
  the segments are grouped by cloud top and are far too small one by one. A launch per band and step:

  | kernel | threads |
  |---|---|
  | MinorLayer, ClearLayer, CloudLayer (all the `exp`, the two-stream coefficients) | column x layer x (k-term or sub-column) |
  | MinorColumn (fluxes of the minor gases, k-weighted sums) | column x gas |
  | ClearSolve, CloudSolve | column x (k-term or sub-column) |
  | GreyLayer, Combine | column x layer, column x level x k-term |

  Every sum is taken in the host's order: over the k-terms of a gas inside one thread, over the gases and sub-columns inside one thread, and over the
  k-terms and bands by the host's own `augment_radiance` from the stored fluxes of each k-term.
- **Memory**, estimated for 70 layers in lw band 1 (17 k-terms, 17 sub-columns): per column about 70 KB of sub-column cloud (`c_sub`, 64 x 2 types),
  20 KB of band inputs, 130 KB of work, 40 KB of fluxes. A batch of 2048 columns (`LFRIC_RAD_DEVICE_COLUMNS`) is about 0.5 GB on the device. The host holds the
  state of all its segments at once, of the order of 0.2 MB per column.
- **Files.** `socrates/socrates/rad_device_kernels.hpp` (the kernels, by hand), `rad_device.{hpp,cpp}` (checks, staging, launches),
  `rad_device_fluxes.hpp`; `rad_device_gen.{hpp,cpp}` and `kernel/{lw,sw}_device_gen.hpp` from `tools/gen_rad_device.py`. The generated code is host code:
  `runes` and `radiance_calc` cut into phases with their locals as members, and the end of `solve_band_k_eqv_scl`, statement for statement. `lw.cpp` and `sw.cpp` got
  a dispatch block; the host path in them, and every other host routine, is unchanged.
- **Fall-back.** `lw` and `sw` do not enter the path unless the cloud is off or McICA with ice/water representation. Inside it, `check_segment` and
  `make_terms` test every option the kernels lack, by name; a segment or band refused there is solved by the host's `solve_band_k_eqv_scl`.
  `LFRIC_RAD_DEVICE_REQUIRE=1` turns that into an error that names the option, so a test cannot pass by falling back.
- **Checks in the generator** (after the other device branches' findings: nvcc only warns about a host function called from device code, and drops
  what follows the call). It refuses any call in the kernels that is not known to run on the device, functions without `KOKKOS_INLINE_FUNCTION`, qualified names
  that are not constants (they would need a device copy), writes to the options and tables, and a missing refusal for a listed option. The kernels have no trap.
  Tried on seven deliberate mistakes: each was reported. The list of options (`REFUSED`) was made by reading the call tree, so it is only as complete as that reading.
- **Kernels on the host.** They are ordinary Kokkos functors: a CPU build with `LFRIC_RAD_DEVICE=1`, or a CUDA build with `LFRIC_RAD_DEVICE=host`, runs
  them on the host's threads. A difference there is in the rearrangement; one only on the GPU is in the device build or libm.
- **Doubts.** (1) Speed is unknown: the preparation of the bands, the McICA generator and the sums stay on the CPU, and the fluxes of every k-term come back
  each band. `LFRIC_RAD_DEVICE_TIMING=1` prints the parts; if the sums or the copy dominate, `augment_channel` is the next thing to move. (2) The segments
  are 32 columns, not the host's size: the results should not depend on it, as they do not depend on the thread count. (3) The clean and the main
  `radiance_calc` of a segment (`l_clean`) are interleaved by band; they share `atm`, `cld`, `aer` and `bound`, which I found nothing in the call tree to modify.
  (4) `n_pathway` is taken to be 0 for `sp_sw_ga9` (no photolysis block in the file); otherwise `l_actinic` sends sw to the host.

To verify, in this order (`--check` first: it needs no build):

```
python3 tools/gen_rad_device.py --check
cmake --preset release && cmake --build --preset release -j8
ctest -R 'rad_host|rad_device'                                   # CPU: host code, then the kernels on the host's threads
ctest -R 'kcap_(lw|sw)'                                          # the host path is unchanged
LFRIC_RAD_DEVICE=1 LFRIC_RAD_DEVICE_REQUIRE=1 ctest -R 'regression_atm_glob_(aqua|gal10)$'
# CUDA build (TESTING.md), through gpu_run.py; look for nvcc warnings 20011, 20014 in rad_device.cpp
ctest -R 'rad_device_host'
ctest -R 'rad_device$'
LFRIC_RAD_DEVICE=1 LFRIC_RAD_DEVICE_TIMING=1 LFRIC_PHYS_TIMING=1 ctest -V -R 'regression_atm_glob_gal10$'
```

### Review of the first stage against the host code (same day)

NOT BUILT, NOT TESTED; `rad_device.cpp` syntax-checked again after the fixes.

- **Is every option implemented or refused by name?** Now checked by the generator instead of by memory (`check_options`). It reads the 22 host routines the
  kernels replace, takes every name their conditions test and every routine they call, and stops unless each is in a table that says "implemented" or
  gives the refusal that covers it. The accepted values are lists of what is allowed, so a value nobody thought of is refused. `runes`, `radiance_calc` and the sums need
  no such table: their statements are the host's own. The table itself is still my reading: it says that an option is covered, not that its kernel is right.
- **Found and fixed.** (a) The sub-column tables of the k-terms came from the first cloudy segment without comparing the others; now compared, and a
  k-term without a usable sub-column is a refusal, not a stop. (b) A cloudy segment solved by the host in a band where only cloud-free segments use the kernels
  would have made `Combine` read sub-columns that do not exist. Neither can happen in a suite case as far as I can see.
- **Do the results depend on the segment size? By reading, no**, given three things that hold for these kernels. Only column loops with a value shared between the
  columns can make them; listing those over the reachable routines leaves index lists (`n_list`, `indx`, `i_cloud_profile`: each column is then treated alone) and:
  - `cloud_gen`'s `k_top` and `k_base`, the first and last layer where any column of the segment has cloud above epsilon. They only skip layers. Inside them a column acts
    where its own cloud fraction is above 0, and `set_cld` leaves it either 0 or above 0.001, so the skipped layers never held anything. Its random
    numbers are a sequence per column, from the column's own seed.
  - `n_cloud_top` in `cloud_abs_diag` and `cloud_ext_diag`: layers above it have no cloudy column, and the loops run over the cloudy columns only.
  - `id_cloud_top` and the solver's `n_cloud_top`: from `n_cloud_layer`, which is the same for all the columns of a segment, here as in the host's grouping.
  The three conditions: `n_cloud_layer` is passed (so `l_global_cloud_top` is true), `l_profile_last` is true (the other array layout does use the segment's size as a
  stride), and `exp` is called one value at a time (no vector libm; the flags have no `-ffast-math`).
- **Do the clean and main calculations disturb each other?** No routine under `radiance_calc` that this path reaches assigns to `atm`, `cld`, `aer` or `bound`, directly or
  through a dummy argument.

## 2026-12-22 - The aerosol mesh: coarse_rad_aerosol and the coarse ancillaries (branch coarse-rad-aerosol). NOT BUILT, NOT TESTED

Written with no build, test or model run. Every changed C++ file of `gungho_model` was put through `g++ -fsyntax-only` with the release flags; nothing
was compiled for CUDA. The design is in ATM_SUITE_ROADMAP.md, "The aerosol mesh".

- **Written.** `coarse_aerosol.{hpp,cpp}` (the second store, the maps, the GLOMAP, stratospheric and RADAER calls), `intermesh_kernels.hpp` (weighted restriction, its
  weights, the masked linear prolongation), the mesh and its shifted mesh, orography and I/O domains in `gungho_model.cpp` and `diagnostics.cpp`, the coarse ozone and aerosol
  files in `ancil.cpp` and `ancil_fill.cpp`, and the checkpoint fields. Reused: the coarse nudging's mesh set-up, surface altitude mapping and linear prolongation kernel, the
  multigrid restriction and injection, and `obtain_shifted_rho`.
- **Also written, because both suite tasks run on C48_MG:** the ancillary surface altitude for a multigrid chain, which `read_surface_altitude` refused.
- **`glomap_mode 'climatology'`** (the no_dust opt of the threaded task) was still refused in `Settings::from_file`, although the roadmap called it supported. It is now
  accepted together with `coarse_rad_aerosol` only.
- **Decisions.** Only the vapour and snow of the mixing ratio bundle are mapped (the chain reads no other). The dust that `glomap_aerosol_alg` reads through the wrong dofmap is reproduced
  (N51). Everything unported is refused by name.
- **Doubts.** (1) N51's reproduction needs the port's local cell order to be the Fortran's on both meshes. (2) The moisture maps take a Wtheta column and a shifted W3 column to be numbered alike.
  (3) The checkpoint's `_cf` grids for the aerosol mesh have not been tried in XIOS. (4) `lfric_atm` may refuse a two-mesh multigrid chain (`-mg`).
- **Seen in passing, not changed.** `glomap_aerosol_alg` clips negative dust to zero at every call; the port's prime-mesh path does not, so it could differ from the Fortran in a run where
  the transport leaves negative dust (the present cases match). (Corrected 2026-12-22: `nudging.cpp`'s always linear
  prolongation, listed here as a gap, is right: `nudging_alg_mod.X90` 199-201 passes `recovery_order_linear` itself, not the namelist's `recovery_order`.)

**To verify** (the `caero` cases need `glob-gal10-dump-ancil` and `glob-gal10-dump-ancil-upd` made first; the `-mpi6` cases need `lfric_atm.xios-par`):

```
cd lfric_apps
cmake --preset release && nice -n 10 cmake --build --preset release -j8
cd reference/scripts
bash make_glob_cases.sh gal10-dump-ancil-caero gal10-dump-ancil-caero-nodust gal10-dump-ancil-caero-upd gal10-dump-ancil-caero-mg
for v in "" -nodust -upd -mg; do bash run_atm.sh glob-gal10-dump-ancil-caero$v; done
bash make_glob_cases.sh gal10-dump-ancil-caero-mpi6 gal10-dump-ancil-caero-nodust-mpi6 gal10-dump-ancil-caero-upd-mpi6 gal10-dump-ancil-caero-mg-mpi6
for v in "" -nodust -upd -mg; do bash run_atm.sh glob-gal10-dump-ancil-caero$v-mpi6 "$PWD/../install/lfric_atm.xios-par" 6; done
cd ../.. && cmake --preset release      # registers the tests that now have checksums
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R caero
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500    # nothing else changed
```

Start with `-nodust` on 1 rank (no dust indexing), then the plain case, then 6 ranks. A CUDA build has to compile `intermesh_kernels.hpp` for the device.

## 2026-12-22 - More boundary layer and surface kernels on the device, and cheaper launches (branch device-bl-2, opt-in)

**NOT BUILT, NOT TESTED.** Written without a build or a run. The CPU side of the changed files and, with stand-ins for the CUDA
names, the CUDA side were put through `g++ -fsyntax-only`; nvcc has not seen any of it. Everything new needs
`LFRIC_BL2_DEVICE=1`; without it `bl_exp` and `bl_imp` mirror and upload on every call as before (through the shared
`launch_columns`), and the four other kernels run on the host.

- **sw_rad_tile** (`sw_rad_tile_device_gen.hpp`): the tile albedos with `jules_land_albedo`, `albpft`, `albsnow_ts`, `jules_ssi_albedo`
  and the Jin et al. sea albedo. Host: `l_urban2t`, `l_rp2`, elevated ice or rock tiles, the options JULES refuses, and calls with
  values the Jin routines refuse (the sun's cosine outside 0-1, too much chlorophyll, wavelengths past the tables).
- **bl_exp_du, bl_imp_du** (`bl_du_device_gen.hpp`): the Fortran runs the cells uncoloured, because the face selectors give each face
  to exactly one cell. So no sum is shared, and the order of the cells cannot matter as long as that holds. The runners test it on
  the maps of each call (`ranges_disjoint`: no two cells write the same dof) and use the host loop when it does not.
- **bl_imp2** (`bl_imp2_device_gen.hpp`): PC2, or no cloud scheme. Host: the Smith scheme (`ls_arcld` reads bounds of the whole domain),
  the bimodal scheme (`bm_cld` calls `erf`; glibc's is not ported), HoC, the Leonard terms and water tracers.
- **Generator.** `gen_bl_device.py` has a table of targets for the three headers and writes each kernel's functor from its signature.
  For all four headers it now stops at a call not known to run on the device (nvcc only warns, and drops the code after it), a
  string, a `std::` name without a device version, and a write to a module variable. For the three new ones it also stops when the
  number of traps in a function changes: each trap has a condition in the runner's `device_options_ok`.
- **Why a launch was expensive** (from the code, not measured): the arena limit cut 864 columns into two launches in both kernels
  (the second of `bl_exp` had about a dozen columns and takes as long as a full one); `bl_imp` reserved about 20 times the arena it needs; the
  dofmaps and integer fields were rewritten in shared managed buffers and faulted in again on every call; every input was
  sent back to the host after every launch; `bl_exp` and `bl_imp` uploaded over 100 module constants per call.
- **What replaces it** (`lfric_core/support/device_mirror_cache.hpp`, which states the rules): value-held arrays keep a device buffer
  with a shadow of its bytes, compared in full on every call; an entry the kernel can write is invalid from before the launch until
  it has been copied back. Constants are compared the same way. Fields held by reference are never cached (managed memory is
  coherent); inputs get the read-mostly advice (removed on 2026-12-23: wrong results on a full card), and what the next device kernel reads is not sent back. The arena is one device buffer.
- **With the switch off** `bl_exp` and `bl_imp` do what the tested code of `device-bl` did, statement for statement, through the shared
  code: `MirrorSet` calls the same `devphys::mirror(r, name, slot++)` in the same order (so the same slots), `launch_columns` has the same
  chunk size, managed arena slot and launch loop, then `wait()`, then `Mirror::out()` for the outputs and `Mirror::done()` for the inputs. What
  differs: `bl_exp` tests more options before it launches (`cc22309c`); a failed constant upload throws at once, not at the next
  `wait()`; the constants' bytes are also recorded, but every one is still sent; `LFRIC_BDEV_PEAK` times from just after the uploads.
- **Can a field left on the device be read stale? No, by these steps.** (1) `stay` only leaves out a prefetch. The field is the store's own
  `Fld::r`, in managed memory: there is no second copy, and a host read after `wait()` gets the kernel's values wherever the pages are.
  An array the record holds by value (the integers; all of them if one field is named twice in a call) is copied back whatever
  `stay` says. (2) What `bl_imp` leaves for `bl_imp2`: `dqw`, `dtl`, `dqw_nt`, `dtl_nt`, `ct_ctq`. The driver names these five in one place,
  where `bl_imp_alg` allocates them before the loop. Between the two calls it creates `latent_heat`, `surf_heat_flux`, `canopy_evap`,
  `water_extraction` and `lake_evap`, and calls `jules_imp`, which takes none of the five. Diagnostics, checkpoints, stochastic
  physics, halo exchanges and convection all run outside that loop. (3) What `bl_imp2` leaves after loop 1 (`fqw`, `ftl`, the star fluxes, the
  moisture and cloud fields, `cca`, `ccw`, `z_lcl`, `dtheta`) is read by the `bl_imp`, `jules_imp` and `bl_imp2` of loop 2, and loop 2 sends its outputs
  home; the host readers after the loop (`bl_imp_diag`, `setval_X` of the fluxes) come after that. (4) The kernel shadows can go stale only if the
  device writes through a pointer to const: the generated code has no `const_cast`.
- **Not done.** The arena still gives each column its own contiguous slice, so the threads of a warp touch separate cache lines; an
  interleaved arena would need strided arrays. `atm_fields.cpp` still rebuilds every dofmap on every call. The host loops of
  `bl_exp_du` and `bl_imp_du` are serial and could use the same disjointness test to run in chunks.
- **Doubts.** (1) The arena sizes are counted by hand: too small a one traps, it does not corrupt. (2) The read-mostly advice may
  cost more than it saves where the host rewrites a field between launches. (3) The constant cache assumes nothing reloads the
  CUDA module. (4) `sw_rad_tile` has captured calls but
  no kcap test is registered for them on this branch (`device-bl-3` adds them).

**To verify** (in `lfric_apps`, after the CUDA configure of TESTING.md; nvcc and GPU queue rules as usual):

```bash
tools/gen_bl_device.py --check
cmake --build build/cuda -j8 2>&1 | tee build.log; grep -E "2001[14]" build.log     # expect no output; -DLFRIC_BDEV_STRICT makes them errors
ctest --test-dir build/cuda -R 'kcap_bl_(exp|imp|imp2|exp_du|imp_du)_'                # switch off: as before
LFRIC_BL2_DEVICE=1 LFRIC_BDEV_PEAK=1 ctest --test-dir build/cuda -V -R 'kcap_bl_(exp|imp|imp2|exp_du|imp_du)_'  # prints the arena peaks
LFRIC_BL2_DEVICE=1 LFRIC_PHYS_TIMING=1 ctest --test-dir build/cuda -V -R 'regression_atm_glob_(aqua|gal10)$'
```

The `LFRIC_BDEV_PEAK` lines also show which kernels really ran on the device; a missing kernel fell back to the host. Then the four
`l_albedo_obs` cases, a bimodal, the Smith, an urban and the HoC case with the switch on, and the full CPU suite.

## 2026-12-22 - Column arrays sized at run time (branch column-scratch): one CUDA build for 80 to 300 layers

NOT BUILT, NOT TESTED; syntax-checked with g++ only. Off by default (`LFRIC_DYNAMIC_COLUMN_SCRATCH`); without it every array is
declared as before (`T name[max_column_layers]`), on the CPU and on CUDA.

- **Who uses `max_column_layers`.** 20 kernels. Bytes per layer from the declarations; the stack is the compiled one, read with
  `cuobjdump -res-usage` from the 128-layer CUDA build of 2026-12-21 (so with everything else the kernel holds):

  | kernel | arrays | bytes per layer | at 128 layers | stack |
  |---|---|---|---|---|
  | `apply_variable_hx` (float) | 24 float | 96 | 12288 | 12336 |
  | `ffsl_flux_xy_special_edge` | 8 double, 4 int | 80 | 10240 | 11648 |
  | `compute_vertical_linear_coef`, `compute_vertical_cubic_coef` | 7 double, 3 int | 68 | 8704 | 8720 |
  | `polyv_wtheta_koren` | 8 double | 64 | 8192 | 8208 |
  | `polyv_w3_koren` | 5 double | 40 | 5120 | 5136 |
  | `operator_tri_solve` | 5 double | 40 | 5120 | 5120 |
  | `vertical_cubic_sl` | 5 double | 40 | 5120 | 5120 |
  | `leonard_term_u` | 4 double | 32 | 4128 | 5288 |
  | `hori_dep_dist_ffsl_sphere` | 2 double, 4 int | 32 | 4096 | 4800 |
  | `ffsl_flux_z_nirvana` | 3 double | 24 | 3072 | 3072 |
  | `leonard_term_th`, `ffsl_flux_z_ppm`, `consistent_wind` | 2 double | 16 | 2048 to 2064 | 2048 to 2064 |
  | `nudging_ecmwf_vert_interp` | 2 double, and 4 x 137 double whatever the column | 16 | 2048 + 4384 | on the host in that build |
  | `tri_solve` (float), `restrict_scalar_unweighted`, `_masked` (double) | 2 float; 1 double | 8 | 1024 | 1024 |
  | `apply_mixed_wp_operator`, `apply_mixed_lu_operator` (float) | 1 float | 4 | 512 | below 1024 |

- **Design.** One device buffer per process. `invoke` launches the cell loop of a kernel that has column arrays in batches, and cell i of a batch
  uses slice i, so the memory is (cells in the batch) x (the kernel's bytes for this column), with no thread index. Rejected: Kokkos team scratch
  (every cell loop would become a team loop, and one cell per team leaves the card's threads idle), and a pool per active thread
  (`UniqueToken`, or a thread index): it must cover every thread the card can hold resident, which is the cost we want to be rid of.
- **What a kernel changes.** Its declarations (`LFRIC_COLUMN_SCRATCH(col)`, `LFRIC_COLUMN_ARRAY(T, name, n)`) and one function,
  `column_scratch_bytes(levels)`. Two helpers (`hori_dep_dist_1d`, `sl_departure_column`) take the `Column` instead of its number of layers, and
  `ffsl_flux_xy_1d` takes it as well. No loop or arithmetic is touched. `Column` carries the slice (with the option only).
- **Errors, not overruns.** A kernel that takes more than it declared, or declares nothing, aborts with a message; so does a column that needs
  more than the whole pool, or a pool that cannot be allocated. `LFRIC_COLUMN_SCRATCH_CHECK` checks every index. Arrays are 8 longer than the
  column has layers; the most any kernel needs is 5.
- **Host loops** (sequential and coloured reference-order loops, `LFRIC_SERIAL_KERNELS`) take a buffer per host thread. That is also what a CPU build with
  the option uses, so the kernels' side can be tested bit for bit without the GPU.
- **Memory: estimates, not measurements.** The entry of 2026-12-17 gives about 2.4 GB per process for 49 kB of stack, so about 49 kB of card memory per
  byte of the largest stack launched. Now 12336 bytes, 0.60 GB. With the option the largest left are `compute_energetics` (7840) and the
  `poly1d` coefficient, curl and `gp_vector_rhs` kernels (6100 to 6340): 0.31 to 0.38 GB, whatever the number of layers. The rest of a process was about
  0.3 GB in glob_aqua_mpi6 (874 MiB in all).
  - *The two eight-rank LAM cases* (70 layers, 64 x 64 cells, 512 per rank): 0.22 to 0.29 GB less per rank, 1.8 to 2.3 GB over the eight, for pools of about
    4 MB per rank (7488 bytes x 512 cells). That puts them at or below what the 80-layer build needs, in which they pass.
  - *The ten "too many layers" cases*: the limit is gone. At 300 layers `apply_variable_hx` takes 29.6 kB per column, about 5 MB for 160 cells, where the
    320-layer build reserves about 1.5 GB per process.
  - *The three ten-rank cases at 100 layers, and the 300-level one*: about ten times 0.6 to 0.7 GB, against roughly 7 GB free. Too close to call.
- **Doubts.** (1) Speed: a slice is contiguous, while the card interleaves local memory between threads, so neighbouring threads no longer
  read neighbouring addresses. If this costs time, interleave the slices behind `ColumnArray::operator[]` (code that takes a plain pointer to an
  array, as `polyv_w3_koren` and `ffsl_flux_xy_1d` do, would then need it too). (2) `CellBody` and the batches have not been seen by nvcc. I did
  compile the batch loops' code with g++, with a copy of the pool in host memory. (3) A new kernel with column arrays must declare
  `column_scratch_bytes`.
- **Lint.** `tools/check_column_scratch.py` (ctest `lint_column_scratch`) works out from the source what every kernel holds at one time, through scopes and the
  functions it calls, for several column lengths and both precisions of `Real`, and fails if it declares nothing or less, or if an array still has
  `max_column_layers` as its length. For all 20 kernels the declared bytes equal the derived ones. Tried on copies with five faults put in (a
  declaration removed, one array too few, `levels` for `levels + 1`, an array added to a helper, a plain array): each is reported.

To verify, in lfric_apps:
- Default CPU build unchanged: `cmake --preset release && cmake --build --preset release -j8 && ctest --preset release`.
- The option on the CPU: `cmake --preset release -B build/scratch -DLFRIC_DYNAMIC_COLUMN_SCRATCH=ON -DLFRIC_COLUMN_SCRATCH_CHECK=ON && cmake --build build/scratch -j8`,
  then `ctest --test-dir build/scratch -j4 --timeout 1500`.
- CUDA: the configure line in TESTING.md with `-B build/cudascratch -DLFRIC_DYNAMIC_COLUMN_SCRATCH=ON`; `cuobjdump -res-usage build/cudascratch/gungho_model` (the
  largest stack should be 7840); then, through `gpu_run.py`, the 15 known failures (TESTING.md) and the whole GPU gate, and the times of glob_aqua and
  glob_gal10 against the default build.

## 2026-12-22 - Integration rehearsal: the nine branches of the day on merge-bl (branch integration-next)

NOT BUILT, NOT TESTED. One merge commit a branch, on 6c60d80e (merge-bl), in this order. Every generator's `--check`, both Python and shell lints and the
completeness of this file (every line of every branch's version is in it) were checked after each merge.

| branch | commit | conflicts beside this file |
|---|---|---|
| review-fixes | b97ed362 | none |
| f2c-paths-2 | 754ba48f | none |
| host-libm | ba4b99c1 | none |
| device-conv | 0b0868ba | none |
| device-physics-2 | 8853e575 | none |
| device-radiation | bf08adf6 | none |
| coarse-rad-aerosol | a176ec50 | `gungho_model.cpp`, `UPSTREAM_ISSUES.md` |
| device-bl-2 | 8c6607e3 | `tools/gen_bl_device.py` |
| column-scratch | 57460957 | `tests/CMakeLists.txt` |

Clashes that git did not see, and what was done:

- **`w0_multigrid_mapping` with the aerosol mesh.** review-fixes refused it for the nudging mesh, coarse-rad-aerosol for a multigrid chain; with the aerosol mesh
  and no chain it would have been ignored. `refuse_ignored_options` now covers the aerosol mesh. `OPTION_AUDIT.md` said that the options of the aerosol mesh
  are refused; it now says which are used.
- **A new kernel with a fixed column array.** `restrict_scalar_weighted_kernel` (coarse-rad-aerosol) used `max_restrict_layers`; `lint_column_scratch` found it. It now declares
  its scratch.
- **`conv_gr` on the device was on by default**, though it has never given a result; the other new device paths are opt-in. It now needs
  `LFRIC_CONV_DEVICE=1` (a commit of its own after the merges).
- **Looked at and left:** three tools with the same purpose (`bl_device_traps.py`, `device_traps.py` with `device_checks.py`, the checks inside `gen_conv_device.py`),
  and two launch supports (`dev_arena.hpp` with `device_mirror_cache.hpp`, `dev_column.hpp`), which could be one; the names do not collide. `bl_du_device_gen.hpp` is
  included by two files, each with its own `static` upload and constants. The switches of the branches have different names. `N21` is used twice
  in `UPSTREAM_ISSUES.md`, since before these branches (the second, the `emiss_*` fields, has been N72 since 2026-12-26).

Syntax-checked (g++, one file at a time): `gungho_model.cpp`, `atm_physics.cpp`, `ancil.cpp`, `coarse_aerosol.cpp`, `nudging.cpp`, `stochastic_physics.cpp`, `bl_exp.cpp`,
`bl_imp.cpp`, `conv_gr.cpp`, `mphys.cpp`; the ones with column arrays also with `LFRIC_DYNAMIC_COLUMN_SCRATCH`. No CUDA code was seen by a compiler.

To verify: the entries of the nine branches, in the order of the plan kept beside the worktrees (`verify/PLAN.md`).

## 2026-12-22 The aerosol mesh read again against the Fortran (branch `coarse-rad-aerosol`; NOT BUILT, NOT TESTED)

The diff was re-read as a reviewer, with the four doubts of the entry above settled by reading:

- **Cell order on 6 ranks: the same.** `partitioner_rectangular_panels` and the port's `Partition::rectangular_panels` order the owned cells as inner, then edge, each sorted by global id. With
  `generate_inner_halos=.false.` (every configuration here) that does not depend on the halo depth, so neither the prime mesh's deeper halo nor the aerosol mesh's depth of 2 changes it. N51's reproduction rests on this.
- **Wtheta and shifted W3: numbered alike.** In `dofmap_setup` both take `nlayers + 1` values (of the prime mesh's `nlayers`) a cell, in cell order, counting down for the halo cells.
- **The `_cf` grids are right.** In `lfric_dictionary.xml` the climatology fields use `var_full_face_grid`, whose `_cf` grid `grid_def_radaer_coarse.xml` puts on `multigrid_l2_face_cf`; the dust and the droplet
  number use `full_level_face_grid`, the prime mesh's. XIOS itself has still not run it.
- **A chain of two meshes is accepted.** `init_multigrid_fs_chain`, `get_multigrid_tile_size` and the preconditioner take any length, and the suite has one (`rose-app-BiP100x8-10x10.conf`).

Two faults found and fixed, neither in the prepared cases: the aerosol mesh takes the nudging mesh's halo depth when they are the same mesh (with inner halos the orders would have differed), and a number of ranks on which
the coarse and fine partitions do not line up is refused (the Fortran's `enforce_constraints` avoids it; the port's decomposition does not know it, nor for multigrid chains, which are unchanged).

**To verify**: as in the entry above.

## 2026-12-22 Aerosol differences from the Fortran on the model's own mesh (branch `aerosol-gaps`, from `coarse-rad-aerosol`; NOT BUILT, NOT TESTED)

- **Negative dust.** `glomap_aerosol_alg` (247-251) sets values below zero of `acc_ins_du`, `n_acc_ins`, `cor_ins_du` and `n_cor_ins` to zero: the prognostic fields themselves, all levels, after `mr_ice` is made and
  before the kernel, at every call. It is called every step in `slow_physics_alg` when aerosol is `um`, microphysics or radiation is on, `glomap_mode` is `climatology` or `dust_and_clim`, and
  `activation_scheme` is `jones` or `l_radaer` is on; never with `ukca`. The port now does it (`atm::clip_negative`). The cases on this path are the `dust_and_clim` ones: `glob-gal10-glomap`, `-dump`, `-dump-ancil` and its
  variants without `-clim`, `-iau-eda`, and the coarse nudging ones with the ancillary orography. The dust is transported in `pos_tracer`, which is clipped at zero (`enforce_min_value`), so only the physics after the
  transport can leave a negative value. The step 3 checkpoint of `glob-gal10-dump-ancil-ckpt-w3` holds none in the four fields (0 of 61344 values each). That is one case at one time; the
  others show it only through their checksums.
- **Nudging.** Nothing to do: the Fortran fixes the linear recovery itself. The entry of `coarse-rad-aerosol` that called it a gap was wrong and is corrected.
- **Diagnostics.** They were silently left out of the output. First (own commit) every one is refused by name when a file requests it; then written: the fields of `glomap_aerosol_alg` and `aerosol_ukca_alg`, the condensation nuclei
  and dust concentrations (`glomap_ccn_diag_kernel`), the 12 modal optical depths (`ukca_radaer_compute_aod`, by hand) and `processed__trop_level`. EasyAerosol's own stay refused (no suite file has them). XIOS takes a field
  once a step, so with `dust_and_clim` a file gets the values of the slow physics, not those at the end of the step.
- **N54**: the optical depth routine takes the levels upside down in LFRic. Reproduced.
- **Still silently missing:** the `chemistry__*` diagnostics of `aerosol_ukca_alg`, and `aerosol__dust_flux` (`jules_exp_diags_mod`).
- **Doubts.** (1) The optical depths: no capture of the kernel has them, so the first check is the new cases. (2) The `lfric_aero` file on the aerosol mesh has two UGRID meshes in one file, which no case has written.
  (3) Whether the checkpoint fields and `var_face` grids of `grid_def_radaer_ctl.xml` sit well beside `grid_def_aero_ctl.xml` in one iodef.

**To verify** (after the `caero` cases and tests of `coarse-rad-aerosol`; needs `glob-gal10-dump-ancil`, `-clim` and their `-mpi6` cases made, and `lfric_atm.xios-par-notrap`):

```
cd lfric_apps
cmake --preset release && nice -n 10 cmake --build --preset release -j8
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500      # nothing existing may change
cd reference/scripts
for v in "" -clim -caero -caero-nodust; do
  bash make_glob_cases.sh gal10-dump-ancil$v-aero-out gal10-dump-ancil$v-aero-out-mpi6
  bash run_atm.sh glob-gal10-dump-ancil$v-aero-out "$PWD/../install/lfric_atm.xios-par-notrap" 1
  bash run_atm.sh glob-gal10-dump-ancil$v-aero-out-mpi6 "$PWD/../install/lfric_atm.xios-par-notrap" 6
done
cd ../.. && cmake --preset release                                                  # registers the tests that now have checksums
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R aero_out
```

## 2026-12-22 Diagnostics audit, partitions of mapped meshes, and the GLOMAP climatology (branch `aerosol-gaps`; NOT BUILT, NOT TESTED)

- **Diagnostics.** A run whose output files ask for something the port does not write now stops at the start and names all of it (`diagnostic_requests.cpp`; the table is `diagnostic_table.inc`). It reads the XML itself, included files,
  zooms and expressions too. Of 1131 ids the port writes 435 and XIOS makes another 61 from them; the suite asks for 171 that are refused. `DIAGNOSTIC_AUDIT.md` lists all of them, `tools/diagnostic_audit.py` makes it.
  By the script none of the 401 reference configurations is refused.
- **`AtmPhysics::sampled`** uses the same reader. It ignored files the XML includes, so with the suite's own iodefs it would have found nothing sampled. For the 41 ids it is asked about, a script found the same answer at every step of the 213 `atm`
  cases.
- **Correction:** the aerosol block of the slow physics on the prime mesh lacked the Fortran's condition (UM microphysics or Socrates). Found in review; every case has both on.
- **Partitions.** The Fortran's `enforce_constraints` was not only ignored, it matters: with a multigrid chain the port chose each mesh's shares separately. For `nwp_gal10_3n_2T-C192_MG` (192 ranks: 4 x 8 a panel on the
  fine meshes and 8 x 4 on the coarse, where the Fortran has 8 x 4 throughout) and `ral4-ukv_MG` (2560 ranks) the maps between the meshes would have pointed at cells of other ranks. Ported (`Partition::Alignment`), not refused. By a script of both
  rules nothing changes for the rank counts of the tests. `custom` and `auto_nonuniform` (`nwp_gal10_ragged-C48_MG` on 30 ranks) were already refused by name.
- **`glomap_mode='climatology'`** on the model's own mesh: see the roadmap, "The tasks with the GLOMAP climatology". The refusal's message now names `glomap_mode`, and `sst_source` and `sea_ice_source` are named one by one.
- **Doubts.** (1) The value of a plain diagnostic at the moment it is sent: checked by reading the order of the calls, field by field for the surface, boundary layer and convection sites, less so for the rarely used ones. (2) `init_height_*`,
  `m_*` and the derived fields are sent from the driver's place at the end of the step. (3) A diagnostic that is empty in a configuration stops the run when asked for; the Fortran would send whatever is there.

**To verify:**

```
cd lfric_apps
cmake --preset release && nice -n 10 cmake --build --preset release -j8
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500       # nothing existing may change: gm_xios_output, the COSP, lake and visibility cases first
python3 tools/diagnostic_audit.py reference/src/lfric_apps --cases reference
cd reference/scripts
for t in dump-ancil-fields-out dump-ancil-clim-fields-out dump-strattrop-fields-out dump-ancil-nodust dump-ancil-nodust-upd dump-ancil-nodust-casim \
         dump-ancil-nodust-ckpt-w2 dump-ancil-nodust-ckpt-w3 dump-ancil-nodust-ckpt-r2 dump-ancil-nodust-ckpt-r3 dump-ancil-nodust-aero-out; do
  bash make_glob_cases.sh gal10-$t gal10-$t-mpi6
  bash run_atm.sh glob-gal10-$t "$PWD/../install/lfric_atm.xios-par-notrap" 1          # (a -r case needs the -w case's checkpoint: run the -w cases first)
  bash run_atm.sh glob-gal10-$t-mpi6 "$PWD/../install/lfric_atm.xios-par-notrap" 6
done
cd ../.. && cmake --preset release
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R 'fields_out|nodust'
```

No existing test shows the partition change. The cheapest check is a C24_MG case with the four-mesh chain (`gm-baroclinic-c24`'s configuration) on 18 ranks against the Fortran: the port used to share the third mesh 3 x 1 and
the others 1 x 3; the Fortran shares them all 1 x 3.

## 2026-12-22 - Surface and gravity-wave kernels for the device (branch device-surface). NOT BUILT, NOT TESTED

Coding only, as the entry before: g++ `-fsyntax-only` on the host builds, and on the device branches with stand-ins for the CUDA names and the
launches removed. nvcc has not seen any of it, nothing has run, there is no timing. Host code unchanged; every path is opt-in.

- **Which kernels.** By the quiet-machine table (glob-gal10, 24 steps, 1 thread / 4 threads) and the note on the drag, the dearest kernels nobody
  is moving are `jules_exp` (0.48 / 0.14 s), `orographic_drag` (0.26 / 0.08 s) and `spectral_gwd` (0.21 / 0.06 s). All three are here. They
  are small beside radiation and convection, so the possible gain at C12 is a few tenths of a second per run at most.
- **`jules_exp`: are the columns independent?** Yes, once the whole-domain fields are given. The sea, ice and land lists are within one column's
  points, and the Monin-Obukhov iterations have a fixed count per point. The one coupling is `buddy_sea`: a coastal column reads its
  neighbours' land fraction, winds and currents. The host builds those five fields for the domain, with the same lines as `jules_exp_code`
  (`surface_host::whole_domain`), and the device reads them.
- **Generators.** `tools/gen_surface_device.py` (jules_exp), `tools/gen_orographic_drag_device.py`, `tools/gen_spectral_gwd_device.py`, each with
  its own header next to the kernel. A refused option goes to the host (`device_options_ok`, from each script's `REFUSALS`).
- **Generator checks** (`tools/device_checks.py`, also in `gen_mphys_device.py`). nvcc only warns about a host function called from device
  code and drops what follows it. The generators stop on a call not known to run on the device, a `std::` name or character literal,
  a module variable or namespace without a device copy, and a write to a module variable. The new headers also make warnings 20011
  and 20014 errors.
- **Arrays.** `lfric_core/support/farray_column.hpp`: the `A1`..`A4`, `V1`..`V4` of `farray.hpp` over `dev_column.hpp`'s interleaved arena. An array
  of one element is in the object, on the thread's stack. The signalling-NaN fill is kept here, because `jules_exp` writes unset tile
  values to its output fields. `support/device_run.hpp` holds the transfers and timing that were in `mphys.cpp`.
- **Switches.** `LFRIC_SURFACE_DEVICE=1`, `LFRIC_OROGRAPHIC_DEVICE=1`, `LFRIC_SPECTRAL_DEVICE=1`; `..._TIMING=1` (2: each call) prints the split
  between upload, launch, kernel and copy-back; `..._STAGE=0` uses managed fields in place; `LFRIC_MDEV_PEAK=1` prints the arena use and fallbacks.
  The three kernels are not registered with `LFRIC_KCAP_DEVICE_KERNEL`, so the integration still hands them copies.
- **Doubts.** (1) Arithmetic on a NaN gives another payload on the GPU than on x86, so an output that holds a computed NaN would differ.
  (2) `jules_exp`'s stack per thread may be large (some 150 array headers and long argument lists), and CUDA reserves it for every thread
  the device can hold. (3) `jules_exp_words()` is an estimate: check it with `LFRIC_MDEV_PEAK`. (4) Whether the module replicas (65 tables of 32
  values and the real64 saturation tables) fit the 64 kB of constant memory with the rest is an estimate too, about 45 kB. (5) The
  host's `sin(x) * cos(x)` in `gw_wave` may be compiled to `sincos`, assumed to give the same bits.
- **Not done.** `jules_imp` (0.07 / 0.03 s) would be next. `jules_extra` branches on whether the domain has any land or soil points, so
  one column at a time needs those flags passed in (see 2026-12-08).

To verify (from `lfric_apps`, after the libm and mphys steps of the entry before):

- `for g in mphys surface orographic_drag spectral_gwd; do python3 tools/gen_${g}_device.py --check; done`
- the CUDA build, then with `LFRIC_SURFACE_DEVICE=1 LFRIC_OROGRAPHIC_DEVICE=1 LFRIC_SPECTRAL_DEVICE=1 LFRIC_MDEV_PEAK=1`, first one switch at a time:
  the `kcap_jules_exp*` tests if the build has them, `regression_atm_glob_aqua`, `regression_atm_glob_gal10`
- the same with the `_TIMING=1` switches, against `LFRIC_PHYS_TIMING=1` on the host
- the GPU gate with the switches on, and the CPU suite (host builds change only in includes)

### Later the same day: NaNs and stack of `jules_exp` on the device. NOT BUILT, NOT TESTED

- **How NaNs are compared.** By their bits, everywhere: `kcap_main.cpp` uses `memcmp` per element, `compare_nc_bits` compares bytes,
  `compare.py` compares the checksum's hexadecimal pattern and the log lines as text. So a NaN with another payload or sign is a failure.
- **Doubt (1) above is settled by reading: no output of `jules_exp` holds a computed NaN, so nothing had to change.** Each array filled with
  the signalling NaN and copied to a field is set first at every point copied:
  - land tiles, all land points: `alpha1`, `resfs`, `chr1p5m`, `z0m`, `ftl`, `fqw` are zeroed in `jules_land_sf_explicit_land`; `gc_surft`,
    `canhc_surft`, `wt_ext_type`, `resp_s_soilt` and `smc_soilt` in `physiol`; `hcons_soilt` is set in `heat_con`; `fracaero_*` and `z0h`
    start at 0. `ashtf_prime`, `dtstar`, `rhokh` and `wt_ext` are copied only for the tiles present, where `sf_flux` and `physiol` set them;
  - sea and ice, all points: `fcdch` zeroes `recip_l_mo`; `alpha1_sea`, `alpha1_sice`, `rhokh_1_sice_ncats`, `rhokm_ssi`, `z0h_sea` and
    `chr1p5m_*` start at 0 or are set; `ashtf_prime_*` and `dtstar_*` are copied only at sea or ice points. `rhokh_sea` is set only with several ice
    categories, which is also the only case where it is copied.

  Arithmetic on unset values does happen (`v_layer` at absent soil layers, `fsmc` off the tile points) but stays in local arrays. Points the
  kernel does not write go to the device and back as bytes. What remains is an invalid operation (0/0) at a point in use, which would
  be a NaN in the Fortran too. The fill is kept: it costs little and keeps the host's bits if a path was missed.
- **Stack (doubt 2).** There are no large automatic arrays: long arrays were in the arena already, and what fills the stack is array headers
  and views passed by value. The array headers no longer repeat the element count and the views have 16-bit bounds (`farray_column.hpp`): `A2` 24
  to 16 bytes, `A3` 32 to 24, `V2` 32 to 16, `V3` 40 to 24. Counted from the generated text, with nothing inlined or kept in registers,
  the deepest chain (`jules_exp_column` to `leaf`) goes from 13.6 to 8.9 kB. The real figure is nvcc's (`-Xcuda "-v"` or
  `cudaFuncGetAttributes`). If it is still too much, the next step is to pass views by reference in `physiol`.

To verify: the list of the entry above, and `compare.py`/`kcap` results on a case with land and land ice (glob-gal10) for the first point.

### Review of device-surface: columns of a warp that allocate differently. NOT BUILT, NOT TESTED

- **Arena bug, found by review, fixed.** `col_array` packed types narrower than 8 bytes, 32 ints to half a row, so a thread's int lay in
  another thread's word. That is right only while all 32 threads have allocated the same. In `jules_exp` a land column takes five words for
  `surft_index` and a sea column none, so the sea threads' `l_lice_surft` overwrote the land threads' tile indices. Every element now has a word of its
  own (`element_stride` in `dev_column.hpp`), and a thread's arrays lie only in its own lane. `lvec`, and so `mphys`, takes 8-byte elements only and
  never had the fault.
- **Test.** `tests/dev_column_lanes.cpp` (ctest `dev_column_lanes`, host builds, no data): 64 threads stand for two warps, allocate and release random
  sequences of int, bool, char, float and double arrays, and check after each step that no element changed and that each lies in its lane.
- **Arena sizes with a word per element.** `orographic_drag`: 47 arrays over the levels, the generator's count, exact, with 64 words spare. `spectral_gwd`: 42 a
  level and 56 words of short arrays, so 46 a level and 64 are given (44 before). `jules_exp`: about 1300 words along the deepest chain by a count of the
  declarations, 6200 given. `mphys`: unchanged.
- **Also.** `LFRIC_MDEV_PEAK` reports the most over all launches, not the last one. `orographic_drag` hands a record of several calls with
  the stress diagnostics to the host, which refuses it. The three launches here share `devrun::launch_columns` and one arena.
- **Which regression shows what.** `glob_aqua` has no land and `glob_gal10` has the same half-land surface in every column, so neither has land beside sea in a warp
  nor uses the coastal average of `buddy_sea`. `regression_atm_glob_gal10_dump_ancil_murk` has real coasts: the lists above are not enough without it.

To verify, first of all: `ctest -R dev_column_lanes` (host build); then, in the CUDA build with `LFRIC_SURFACE_DEVICE=1 LFRIC_OROGRAPHIC_DEVICE=1
LFRIC_SPECTRAL_DEVICE=1 LFRIC_MDEV_PEAK=1`, `ctest -R "regression_atm_glob_(aqua|gal10|gal10_dump_ancil_murk)$"`.

## 2026-12-22 - jules_imp and jules_extra on the device, and what bounces between the kernels (branch device-surface-2). NOT BUILT, NOT TESTED

Coding only again: g++ `-fsyntax-only` on the host builds, and on the device branches with stand-ins for the CUDA names. Host code unchanged.

- **`jules_imp`** (`tools/gen_surface_imp_device.py`). The columns are independent, and both calls (`loop` 1 and 2) run. To the host: a call that wants a 1.5 m
  diagnostic (its cloud scheme works on the whole domain), the diagnostics and coupled ocean points the host refuses, and the refused options.
- **`jules_extra`** (`tools/gen_surface_extra_device.py`). The two facts about the whole domain, whether it has land and whether it has soil points, are counted on the host
  with the kernel's own lines (`extradev_host::domain_points`). Without land nothing is launched. `soil_pts_domain` goes to the device, where
  `hydrol` takes the soil branch at land-ice points as the whole-domain call does. The note of 2026-12-08 expects a NaN in `sub_surface_runoff` at
  land-ice points: by reading there is none, because `stf_sub_surf_roff` is true and `soil_hyd_wt` then sets the runoff of all land points to 0 first.
- **Shared.** `tools/surface_kernels.py` writes both headers, with the checks of the earlier generators. Arguments the device code does not read are not sent.
- **Unset values.** Neither kernel writes one, by the same reading as for `jules_exp`; arrays of absent tiles are zeroed or copied through.
- **Switches.** `LFRIC_SURFACE_IMP_DEVICE=1`, `LFRIC_SURFACE_EXTRA_DEVICE=1`, with `..._TIMING` and `..._STAGE` as for the other kernels, and `LFRIC_MDEV_PEAK=1`. Arena words along
  the deepest chain, by a count of the declarations with 9 tiles: about 540 of 1780 given (`jules_imp`), 560 of 2200 (`jules_extra`). Stack: about 4.5 kB each,
  counted as for `jules_exp`.
- **kcap tests** (`tests/CMakeLists.txt`): the three JULES kernels on the captured globes (`dump-ancil-murk` has land beside sea), snow, desert, sea ice and urban cases;
  `orographic_drag` and `spectral_gwd` on two globes. They have not been run on the host either: a failure there is not the device's.
- **Doubts.** (1) The host's own `jules_imp` and `jules_extra` take 0.07 and 0.05 s of a run with one thread, so on their own a launch probably costs more than it
  saves; the reason to have them is the next section. (2) `hydrol` passes about 85 arguments. nvcc may not inline it.

### Which fields go back and forth in a physics step

On paper, for `glob-gal10` (864 columns, 70 levels, PC2, 2 outer iterations, a step without a full radiation call), with every device switch of all the branches on.
Method: each call's fields and sizes from `atm_sites.inc`, read or written from the Fortran kernels' metadata, and the host loops between them from `atm_physics.cpp`.
"Now" is each launch sending every field argument and bringing back what it writes. "Kept" sends a field only when the other side
has written it since. `lw` and `sw`, dofmaps and halos are left out; the sizes scale with the number of columns.

- **Now: about 520 MB a step. Kept: about 120 MB.** So 400 MB is fields that nobody on the host touches between two device kernels.
  The host also copies each field into the call's record and back (`Store::call`), inputs too, for the kernels not registered as device kernels.
- By kernel, MB up and down over its calls: `bl_imp2` 84 + 41 (4 calls), `conv_gr` 60 + 40 (2), `bl_imp` 45 + 18 (4), `bl_imp_du` 38 + 9 (2), `jules_imp` 31 + 7 (4), `bl_exp` 24 + 10,
  `mphys` 19 + 8, `pc2_conv_coupling` 14 + 6 (2), `bl_exp_du` 11 + 2, `jules_exp` 12 + 4, `pc2_checks` 9 + 4, `orographic_drag` 8 + 3, `spectral_gwd` 5 + 2, `jules_extra` 2 + 2.

**Fields that need not move at all between kernels** (MB a step now, about 0 to 2 when kept), in order:

| fields | MB | who shares them |
|---|---|---|
| `dqw`, `dtl`, `dqw_nt`, `dtl_nt`, `ct_ctq` | 39 | `bl_imp`, `bl_imp2`, both loops; no host code reads them |
| `height_wth`, `height_w3`, `rdz_w3`, `rdz_fd1`, `dtrdz_tq_bl` | 33 | nearly all; set once a run or once a step |
| `cca`, `ccw`, `tau_w2`, `rh_crit`, `rhokh` | 31 | `conv_gr`, `bl_exp`, `bl_imp_du`, `bl_imp2` |
| `fqw`, `ftl` | 23 | `bl_imp`, `jules_imp`, `bl_imp2`, both loops; the host only copies them in and out around the pair |
| `qw`, `tl` | 20 | the same loops |
| `exner_in_wth` | 11 | nearly all; set once a step |

**What is left, by the host code that causes it** (MB a step, both directions):

| host code between device kernels | MB | fields |
|---|---|---|
| `bl_imp_alg`: before and after `bl_imp_du` | 23 | `du`, `dissip`, `u_physics_star`, `diss_u`, `diss_v`, copies of fluxes and ice |
| `conv_gr`: zeroing its outputs, the ice copy, the latest winds | 16 | 17 `*_conv` and flux fields, `mr_ice` |
| after `conv_gr`: adding the increments | 16 | `d*_conv`, `mr`, cloud fractions, `theta_latest` |
| the slow physics' sums before and after `pc2_checks` | 11 | `mr`, `dmr_mphys`, cloud fractions, `*_pc2_checks` |
| `map_physics_fields` (start of the step) | 9 | the state, from the model's own fields |
| drag sums and `set_wind` | 9 | `d*_orog_*`, `d*_spectral_gwd`, `fd_tau*`, `d*_conv` |
| zeroing `dmr_mphys` and the drag increments | 8 | fields that are overwritten or added to on the device |
| the fast physics' first and last lines | 7 | `mr`, `theta_latest`, to and from the stepper |
| `interp_bl` (a kernel still on the host) | 6 | `rhokm`, `ngstress`, `wetrho` and their W2 copies |
| host kernels `fsd_condensate`, `pc2_homogeneous`, `sw_mts`, `lw_mts` | 5 | `f_arr`, cloud fractions, heating rates |
| `dtl_mphys`, `dmt_mphys` | 4 | |

What this says for a design that keeps the state on the device:

1. Most of the gain needs no new kernels: a mark per field of the store saying which side wrote it last, tested in `Store::call` and in the store's host loops. That takes 520 MB to 120.
   A miss gives stale data, so every host access to `Fld::r` has to go through it. `device_mirror_cache.hpp` (`device-bl-2`) does this by hand for `dqw`, `dtl`, `dqw_nt`, `dtl_nt` and `ct_ctq`.
2. Next, the store's elementwise loops (`setval_c`, `setval_X`, `inc_X_plus_Y`, `X_times_Y`, `import_field`, `export_field`), about ten of them, as device loops. They
   cause nearly all of the second table, are sums and copies with no libm, and bring the 120 MB to about 11.
3. Then the host kernels: `interp_bl` first (it adds to shared faces, so its order must be kept), then `fsd_condensate` and `pc2_homogeneous`.
4. `jules_imp` and `jules_exp` read one or two levels of whole 3D fields. With 1 that no longer matters.

At about 10 GB/s, a figure assumed and not measured, 520 MB is some 50 ms a step, more than a second over 24 steps.

To verify (from `lfric_apps`, CUDA environment as in TESTING.md, GPU runs through the queue):

- `for g in mphys surface surface_imp surface_extra orographic_drag spectral_gwd; do python3 tools/gen_${g}_device.py --check; done`
- host build: `ctest -R "dev_column_lanes|kcap_(jules_(exp|imp|extra)|orographic_drag|spectral_gwd)_"`
- CUDA build (look for 20011 and 20014 in its log), then with `LFRIC_SURFACE_DEVICE=1 LFRIC_SURFACE_IMP_DEVICE=1 LFRIC_SURFACE_EXTRA_DEVICE=1 LFRIC_OROGRAPHIC_DEVICE=1
  LFRIC_SPECTRAL_DEVICE=1 LFRIC_MDEV_PEAK=1`, first one switch at a time: the same kcap tests, then
  `ctest -R "regression_atm_glob_(aqua|gal10|gal10_dump_ancil_murk)$"`; "host fallback" lines are expected only from calls that want diagnostics
- the same with the `_TIMING=1` switches and `LFRIC_PHYS_TIMING=1`

## 2026-12-22 - erf on the device, all three cloud schemes in bl_imp2, kept dofmaps, interleaved arrays (branch device-bl-3)

**NOT BUILT, NOT TESTED** (syntax-checked only; the CUDA parts with stand-ins for the CUDA names). The device kernels still need
`LFRIC_BL2_DEVICE=1`. The kept dofmaps are the one change that every build and run gets.

- **erf** (`lfric_core/support/glibc_libm_erf.hpp`, `_tables.hpp`, `device_libm_erf.hpp`): glibc 2.43's `s_erf.c` and `s_erf_common.c`
  (from CORE-MATH). The installed libm's `erf` is one function, not an ifunc, built for baseline x86-64: its disassembly has every
  product and sum of the C source separate and calls libm's `fma` where the source does, so the source as written is the variant to port.
  `tools/gen_glibc_erf_tables.py` makes the tables and found each one byte for byte in the installed library (a comparison of files;
  no erf value has been compared). `tests/libm` has the host and device checks: random, all interval ends, the exceptional inputs, the sweep.
- **bl_imp2 with the bimodal and Smith schemes.** Bimodal: `bm_ctl` and its four routines, with `erf`. Smith: `ls_arcld`, `ls_cld` and
  `ls_cld_c` take their array bounds from `atm_fields_bounds_mod`, which the host sets to the whole domain; a device thread gets the
  bounds of one column. By reading, these routines only loop over the columns, and the one test on their number (`multrhc`) picks
  `rhcrit(1,1,k)`, the column's own value. Still on the host: HoC, the Leonard terms, water tracers.
- **Kept dofmaps** (`Store::cell_map`, `stencil_map` in `atm_fields.cpp`): every physics call rebuilt its dofmaps. Now each is made
  once per (function space, dofs per cell, values per dof, cells), which is everything `fortran_map` reads. Why it cannot go stale: a
  `FunctionSpace`'s dofmap is written by its set-up functions, which are private and called by the constructor alone, and fields hold it as
  a pointer to const; an entry holds the space, so its address cannot be reused by another; the number of cells is in the key; a call copies
  the map into its record, so no kernel can change the kept one. The aerosol mesh of `coarse-rad-aerosol` has its own spaces
  (`CoarseAerosol::fs`) and its own `Store`, so nothing is shared; were a store to hold fields of two meshes, their spaces would
  still be different keys.
- **kcap tests.** `sw_rad_tile` has had captures all along, but no test used them. Added: `sw_rad_tile` on eight cases, the boundary-layer kernels on
  `glob-gal10` (and the two `du` kernels on `glob-aqua`: cells that share faces), `bl_imp2` on a bimodal and a sea-ice case. No case
  with the Smith scheme or `l_albedo_obs` has captures: `reference/scripts/capture_bl_surface.sh` makes them, and the tests appear at the
  next configure.
- **Interleaved arrays: would bl_exp gain?** Probably, by reading. Its call tree declares about 300 one-element arrays and 200 over
  the levels. Each is a block in the thread's contiguous slice, with a 16-byte header in global memory that is written on
  allocation and read and written on release, and a warp's 32 threads touch 32 cache lines at every access. With `dev_column.hpp` (taken unchanged from
  `device-physics-2`) a level array's access is one 256-byte row, and one-element arrays need no memory traffic. It fits this
  code because `bl_exp` and `bl_imp` use arrays only through `(i, k)` and hand a raw pointer only to `qsat` for one point; the
  generator now checks that. The other kernels index raw pointers and keep the contiguous arrays. The signalling-NaN fill stays, so
  about 200 level arrays are still written once before use. `gen_bl_device.py --interleaved` turns it on; measure before making it the default.
- **Doubts.** (1) `erf`'s slow path runs for about one argument in 60000 (error bound 2^-69 against 2^-53), so a mistake there shows only in the
  checks of the exceptional inputs and the sweep. (2) The interleaved mode puts some 300 small objects on the thread's stack; if nvcc warns that it
  cannot size the stack, compare the peak with the limit. (3) The new kcap tests have not been run on the host either: a failure in one
  is not necessarily the device's.

**To verify** (in `lfric_apps`; CUDA configure as in TESTING.md, GPU runs through the queue):

```bash
tools/gen_bl_device.py --check
g++ -O2 -mfma -ffp-contract=off -std=c++20 -pthread -DHAVE_TRIG -DHAVE_ACOS -I ../lfric_core/support tests/libm/glibc_libm_check.cpp -o check && ./check erf 50000000 4 sweep
nvcc -O2 --fmad=false -std=c++20 -arch=sm_86 -I ../lfric_core/support tests/libm/glibc_libm_device_check.cu -o dcheck    # then: gpu_run.py -- ./dcheck erf 200 sweep
ctest --preset release                                             # the kept dofmaps: the whole CPU suite, and the new kcap tests on the host
reference/scripts/capture_bl_surface.sh                            # Fortran captures: Smith, l_albedo_obs; then configure again
LFRIC_BL2_DEVICE=1 LFRIC_BDEV_PEAK=1 ctest --test-dir build/cuda -V -R 'kcap_(bl_(exp|imp|imp2|exp_du|imp_du)|sw_rad_tile)_'
LFRIC_BL2_DEVICE=1 LFRIC_PHYS_TIMING=1 ctest --test-dir build/cuda -V -R 'regression_atm_(glob_(aqua|gal10)|lam_3dte_seuk|lam_ral4_seuk)$'
# interleaved: tools/gen_bl_device.py --interleaved, build, the last two commands again, then regenerate without the option
```

## 2026-12-22 - A benchmark kit for the device kernels, and a layout fault in the interleaved arrays (branch device-gwd-bench). NOT BUILT, NOT RUN

- **`tests/bench/`** (`run_bench.py`, `README.md`) answers at how many columns each device kernel overtakes the host: `glob-aqua` and `glob-gal10` on
  C12 to C48, the CPU build, the CUDA build with host physics, and each device switch the binary has. A switch whose name is not in the binary is
  skipped. Every device run's checksums and end-of-run checkpoint are compared with the host's bit for bit, and a run that differs
  gives no times. One `gpu_run.py` call per run, 28 minutes at most, finished runs kept.
- **Memory.** Scaled from the C12 runs' peak on the CPU: `glob-gal10` needs about 2.5 GB on C24, 6.8 GB on C40 and 9.8 GB on C48; C96 needs 22 GB
  (aqua) and 39 GB (gal10), so it is left out, and gal10 stops at C40 unless `--allow-paging` is given.
- **Fault found by reading: narrow elements in the interleaved arena.** `farray_dev_col.hpp` (the `--interleaved` mode of `gen_bl_device.py`, off by
  default) packed 32 ints into 128 bytes, so a thread's int lay in another thread's 8-byte word. That is harmless only while all the
  threads of a warp have allocated the same sizes. After a branch that allocates in some columns only, it can overwrite a live array of
  another column. Now every element has a word of its own. `farray_column.hpp` on `device-surface` has the same fault through `col_array`
  (`dev_column.hpp`), where `jules_exp` reaches it as soon as a warp holds land and sea columns.
- **Doubts.** (1) The memory estimate is of the CPU build; the card's use has not been measured. (2) The table logic was tried on made-up
  results only. (3) Neither bench case has land and sea columns side by side, so equal fields there do not clear `jules_exp`.

**To verify** (in `lfric_apps`):

```bash
tests/bench/run_bench.py prepare --meshes 12,24 && tests/bench/run_bench.py plan
tests/bench/run_bench.py run --cases aqua --meshes 12,24 && tests/bench/run_bench.py table --cases aqua --meshes 12,24     # small first
tests/bench/run_bench.py run && tests/bench/run_bench.py table
# the interleaved arrays: tools/gen_bl_device.py --interleaved, CUDA build, then
LFRIC_BL2_DEVICE=1 LFRIC_BDEV_PEAK=1 ctest --test-dir build/cuda -V -R 'kcap_bl_(exp|imp)_|regression_atm_(glob_(aqua|gal10|gal10_dump_ancil_murk)|lam_ral4_seuk)$'
```

## 2026-12-22 - Radiation on the device, second stage (branch device-radiation-2)

**NOT BUILT, NOT TESTED** (syntax-checked as host C++ only), like the first stage, which it builds on.

### Sums over the k-terms

- `SumFields` (column x level) makes the sums of `augment_channel`, `augment_radiance` and `augment_channel_tile` in the k-terms' order: the channel fluxes, their
  divergence with the slope correction, the clear-sky set, the fluxes of each band, the blue-band surface fluxes and the tiles' upward fluxes. `sum_fields()` in `rad_device.cpp`
  lists each one with the options that ask for it, its weight, and the flag that says whether it starts with this band.
- **The running totals stay on the host.** They go to the device and come back once per band, instead of the fluxes of all its k-terms (up to 17 in lw). Keeping them on the
  device for the whole call would save that too, but between two bands the host's `adjust_ir_radiance` adds the Planck flux to the same totals, and a band may be solved
  by the host; each addition has to follow the last one, so the totals must be where the next one is made. The transfer is a few arrays of a column's levels.
- `LFRIC_RAD_DEVICE_SUMS=host` is the first stage's way: the fluxes of every k-term come back and `augment_radiance` adds them. Refused by name, and then summed so:
  `l_map_sub_bands`, a tile list that is not the segment's columns, and a direct flux of a band in lw (which the host adds up from an array it never sets).
- The generator's option table now covers the three `augment_*` routines as well.

### ral4: a clear and a cloudy region in each layer, and lw_inc / sw_inc

- `scaling` inhomogeneity with `maximum_random` overlap is `mix_column` with `solver_mix_direct_hogan`; the incremental longwave (`scatter_method_lwinc = approx`) is
  `mix_column` with `mix_app_scat`. Both are in `MixLayer` (coefficients of the cloudy part, column x layer x k-term) and `MixSolve` (column x k-term, with
  `mixed_solar_source` in the shortwave). The scaling itself, the properties of each cloud type and the overlap coefficients (`overlap_coupled`) come from the host. The
  other overlap choices that end in two regions (`ip_cloud_mix_random`, `ip_cloud_part_corr`) only change those coefficients, so they are accepted too.
- One difference that is easy to miss: `mix_column` calls `two_coeff` for the k-terms without scattering too, where `mcica_column` and `two_stream` call
  `two_coeff_fast_lw`; the formulas round differently. `layer_coef` takes that as an argument, and cloud-free columns of the same batch use the fast one.
- Refused by name: `solver_mix_direct` (`cloud_entrapment = max`, one configuration), `k_clr` other than 1, the three-region solvers.
- `lw_inc` and `sw_inc` dispatch as `lw` and `sw` do. Their spectral files have one and two bands with one gas each, so there is little to gain there: they are on the
  path so that a radiation step is computed in one place.
- Tests: `lw`, `sw`, `lw_inc` and `sw_inc` on scm-ral4_constrain, scm-ral4_moruses and scm-ral4_urban2t, single columns; there is no capture of a ral4 case with many
  columns, so `regression_atm_lam_ral4_seuk` is the test of the batches.

### Preparation of the bands: what is worth moving

- **Count** for one column of 70 layers and one lw call (9 bands), from the source and the spectral file. The times are my estimates of scalar host code, not
  measurements; `LFRIC_RAD_DEVICE_TIMING=1` will say:

  | part | work | estimate |
  |---|---|---|
  | (already on the device) k-term loop | 168 solutions, 86 minor k-terms, 70 layers | 700 us |
  | gas tables: `k_esft_layer`, `k_abs_layer`, and copying them to the device | 167 k-terms x 70 layers, 4 look-ups each | 100 us |
  | McICA generator and `set_*` | 64 sub-columns | 40 to 70 us |
  | continuum: `rescale_continuum` | 2 `pow` x 70 layers x 7 bands | 25 us |
  | the rest of `grey_opt_prop` (aerosol, cloud properties, zeroing) | a few tens of operations per layer and band | 15 us |
  | Planck | 141 polynomials of degree 4 per band | 5 us |

- **Moved: the gas tables** (`GasLayer`, column x layer x k-term). They are the largest part left, and the k-terms' absorption was also the largest array sent to the device in
  each band. `inter_pt_lookup` (where each point lies in the tables) stays on the host and is sent once per call; the tables are kept on the device per spectral
  file. A gas with another scaling (4 of 51 gas-bands in lw, 6 of 22 in sw, `ip_scale_power_quad` or `ip_scale_wenyi`; all of them in the `*_inc` files) is computed by the host as before and
  passed through, gas by gas, so this needs no fall-back. `LFRIC_RAD_DEVICE_GAS=host` sends everything that way.
- **Not moved.** Planck and the rest of `grey_opt_prop`: little work, many options (`grey_opt_prop` with its `opt_prop_*` is about 3000 lines), and the host needs the Planck fluxes for the tiles and
  `adjust_ir_radiance` anyway. The continuum's `pow` is next in line, but the grey extinction is summed in the order aerosol, continuum, scattering, so moving it means moving the end of
  `grey_opt_prop` with it. The McICA generator stays: its random numbers are a serial sequence down each column (the columns are independent, so it could run one thread per column).
- When a segment is refused after its band was prepared without the gases, the band is prepared again with them before the host solves it. By reading, `band_setup` sets everything it
  computes anew on this path; no suite case takes it.
- The generated `band_setup` differs from the host's `radiance_calc` in three marked places: the two gas branches and the allocation of `k_abs_layer`, which is left at one element when
  the kernels have all the gases.

Doubts of this stage, most serious first: (1) none of the kernels has been compiled for CUDA; (2) `MixSolve` is a rewrite of three host solvers with the layers counted differently and is where I
would look first if ral4 differs; (3) `sum_fields()` and the gas rule are lists made by reading, checked by the generator only as far as the names of the options go; (4) the estimates above.

To verify, after the first stage (branch device-radiation) has passed:

```
python3 tools/gen_rad_device.py --check
cmake --preset release && cmake --build --preset release -j8
ctest -R 'rad_host'                                              # the host code on these captures: first
ctest -R 'rad_device'                                            # then _hostsum and _hostgas tell which part differs
ctest -R 'kcap_(lw|sw)'
LFRIC_RAD_DEVICE=1 LFRIC_RAD_DEVICE_REQUIRE=1 ctest -R 'regression_atm_(glob_aqua|glob_gal10|lam_ral4_seuk)$'
# CUDA build, through gpu_run.py; look for nvcc warnings 20011, 20014 in rad_device.cpp
ctest -R 'rad_device_host$'
ctest -R 'rad_device$|rad_device_hostsum|rad_device_hostgas'
LFRIC_RAD_DEVICE=1 LFRIC_RAD_DEVICE_TIMING=1 LFRIC_PHYS_TIMING=1 ctest -V -R 'regression_atm_glob_gal10$'
```

## 2026-12-22 - Radiation on the device: tests without reference data, and a comparison of the sources (branch device-radiation-2)

**NOT BUILT, NOT TESTED.** `test_rad_device.cpp` and `rad_device.cpp` are syntax-checked as host C++. The one thing that was run is the Python script below, which
reads the sources and runs no C++.

- **`tests/test_rad_device.cpp`** (executable `rad_device_tests`, ctest `unit_rad_device`, `_hostsum`, `_hostgas`). Each kernel and the host routine it replaces get the same made-up
  inputs and the results are compared by their bits, smallest piece first, so that the first failure says where to look: layer coefficients, the solver of a column, the
  two solvers of clear and cloudy regions, `mix_column` as a whole, the gas tables, the sums, and then `radiance_calc` against the whole path. A CUDA build repeats
  every test on the GPU. Cloud tops: every layer from the top to the surface for 1, 2, 3, 6 and 8 layers, columns with different tops in one batch, layers without cloud
  below the top, overcast. The batches of the last test hold segments of 1 to 33 columns, one of them cloud-free. The cloudy arrays above the cloud top are NaN in
  the solver tests, so a kernel that reads there shows it.
- The last test also counts how many bands the kernels did, so it cannot pass on the fall-back, and has two cases that must fall back (one of them after the band was
  prepared without its gases, which no suite case does). For this `rad_device.hpp` has a new `run_tasks()`, and the band loop of `run_batch` became `run_bands`, which both use.
- **`tools/check_rad_kernels.py`** (ctest `lint_rad_kernels`, about a minute). It interprets the host's `solve_band_k_eqv_scl` with everything it calls, and the kernels, from their
  sources with symbols for the inputs, and compares the expressions of every output. Integers have their values, so a wrong layer index gives another expression. Only a+b = b+a,
  a*b = b*a and the moving of signs count as equal; nothing is reassociated. **This is the second derivation of `MixSolve`'s layer indexing**: it comes from the
  text of the host solvers, not from my reading of them. Result: 68 cases (lw and sw; no cloud, McICA, `solver_mix_direct_hogan`, `mix_app_scat`; every cloud top for 1, 2 and 4
  layers; slope, sub-bands, first and later bands, no clear sky), no difference; no kernel had to be changed.
- To see whether the script can find a fault, single mistakes were put into scratch copies of the sources (15 in the kernels, 3 in the host routines): all 18 were reported.
- **What the script does not show:** the arrays are laid out by the script, not by `rad_device.cpp`; it takes 0*x as zero, true for finite x only; decisions on real numbers are drawn
  at random, the same for the same expression on both sides, three draws per case; at most 4 layers and 2 columns; not the gas tables, not compilers, `exp` or CUDA. A
  misreading of C++ that is the same for both sides would not show either. The unit tests are for these.

To verify, before any capture or model run (Release build, then the CUDA build through gpu_run.py):

```
python3 tools/check_rad_kernels.py -v
cmake --preset release && cmake --build --preset release --target rad_device_tests -j8
ctest -R 'unit_rad_device|lint_rad'
```

## 2026-12-22 - UKCA and GLOMAP on the device: a survey on paper

Nothing was written or run. Sources read: `ukca/ukca/gen`, the cases' namelists, this journal.

### What the recorded timings say

**This journal has no split of UKCA's time.** The tables of `LFRIC_PHYS_TIMING` (2026-12-07, -09, -19) are all of glob-gal10 and glob-aqua, which run no UKCA, and
that option sees `aerosol_ukca` as one call: chemistry, GLOMAP and emissions together. What there is are whole tests:

| case (C12, 24 steps, 6 ranks on one GPU) | no MPS | MPS |
|---|---|---|
| glob_gal10 | 102.6 s | 39.9 s |
| gal10_ukca_long (offline oxidants, 7-mode GLOMAP, RADAER) | 153.2 s | 58.5 s |
| difference | 50.6 s, 33% of the run | 18.6 s, 32% |

and StratTrop, 1 rank, 65.4 s for 8 steps, against 18.6 s for the 4 steps of dump_ancil (other options too, start-up included in both). The differences hold more than UKCA:
the transport, convection and boundary-layer mixing of the extra tracers (80 for StratTrop alone), RADAER and the emission files. So UKCA is **at most** about a third of the offline-oxidant
run. The shares of ASAD, GLOMAP, emissions, photolysis and RADAER are **unknown**, and which one is the largest is not established. What follows about "largest" is
an expectation from operation counts, to be replaced by a measurement.

### How often each part runs, and what it is

| part | when (these cases) | independent unit | libm | expectation |
|---|---|---|---|---|
| ASAD solver (`asad_spmjpdriv`) | chemistry steps, every 2nd | column (see below) | `sqrt` of a constant | largest with StratTrop, small with offline oxidants |
| ASAD rates (`asad_bimol`, `asad_trimol`, `asad_hetero`) | chemistry steps | box | `exp`, `log`, `pow` | middling |
| GLOMAP (`ukca_aero_step`, 22 files, 11,000 lines, half of them `ukca_impc_scav_dust` with its tables) | chemistry steps | column (sedimentation uses the layer above); the others look like box by box | `exp`, `log`, `pow`, `erf` | largest with offline oxidants |
| FastJX and the stratospheric photolysis | chemistry steps, StratTrop only | column | `exp`, `log`, others not listed | second with StratTrop |
| emissions (`ukca_emiss_ctl`, with the boundary-layer mixing of the tracers) | not traced | column | not listed | small |
| activation (`ukca_activate`, Abdul-Razzak and Ghan) | with GLOMAP | not traced | `exp`, `log`, `erf` | small to middling |
| RADAER | radiation steps, every 2nd | box x mode x band | `log`, table look-ups | middling |

### The expected largest with StratTrop: ASAD's solver

- **Call tree:** `ukca_main1` > `ukca_chemistry_ctl_col` (loop over the columns) > `asad_cdrive` > `asad_spmjpdriv` (sub-steps) > `asad_spimpmjp` (Newton iteration) > `spfuljac` (sparse
  Jacobian), `splinslv2` / `spresolv2` (sparse LU in a fixed order, no pivoting), `asad_ftoy`, `asad_steady`, `asad_diffun` > `asad_prls`. About 1,700 lines.
- **State:** the module variables of `asad_mod` (about 240, not all used here). The maps of the sparse matrix, reaction and species lists are set once and only read, except `modified_map`, which each
  factorisation rebuilds with the same contents (its fill-in depends on the pattern, not on values), so it can be built once. The work arrays (`f`, `y`, `prk`, `prod`,
  `slos`, `spfj`, `deriv`) are also module variables, which is why the host cannot thread this either; a kernel needs them as arguments with a column index.
- **Size:** 864 columns x 70 layers = 60,480 boxes on C12. `spfj` is allocated with 1,000 slots (3,000 only for CRI-Strat), so up to 8 kB per box: 0.5 GB for the whole
  mesh if every slot is used. Batches of 256 columns need about 0.15 GB, plus some tens of species arrays.
- **Not independent by box.** Convergence is decided for all the boxes of a call together: `calc_error_norm` and `calc_residual_error` take the maximum over the column, the count of
  negative values is a sum over it, and the exits of the iteration depend on them. A box solved alone would take another number of iterations and give other bits. The unit is the column
  (`ukca_chem_seg_size` = `model_levels` by default). A device version iterates all columns of a batch and masks those that have finished. The maxima do not depend on the order of evaluation
  (without NaN), and the one ordered sum (quasi-Newton, over the species of a box) is serial in the box.
- **libm:** none in the solver; `sqrt(peps)` is a constant. So nothing of `lfric::dlibm` is involved.
- **Refusals needed:** a column that does not converge. The port throws there today (the halving of the step in `asad_spmjpdriv` is not ported), so the device returns a code per column and the host throws.

### GLOMAP, the expected largest with offline oxidants

Much wider: 11,000 lines, budget arrays, and `pow` and `exp` throughout. The segments are 4 columns (`ukca_mode_seg_size`). `umerf` is `std::erf`,
which `lfric::dlibm` does not have, so glibc's `erf` would have to be ported first (`ukca_remode`, `ukca_cloudproc`, `ukca_rainout`). Before a device port, running its segments on the host's threads looks like the better first
gain, because the work is already cut into segments with arrays of their own (`seg_*`); its module and `static` variables would have to be audited.

### Recommendation

1. **Measure before choosing.** No code is needed for the first level: `photol`, `aerosol_ukca`, `radaer` and `conv_gr` are call sites of their own. `perf` on the same runs splits
   `aerosol_ukca` by routine name.
2. **Do not start UKCA before the radiation, convection and boundary layer have run on a device.** On the present figures UKCA cannot give more than a third of an offline-oxidant run, and the radiation path is
   still unproven on a GPU, with the same techniques.
3. If StratTrop matters and the measurement shows ASAD first, **the first stage is `asad_spimpmjp` alone**, for a batch of columns: inputs `f`, `prk`, `dpd`, `dpw`, `y` and the maps, output `f`, `y` and the
   number of iterations. It is the best-shaped piece in UKCA: small, no libm, fixed sparsity. The rates stay on the host in stage 1. As with the radiation, a unit test
   against the host's solver on made-up columns comes with it, one of them needing many more iterations than its neighbours.
4. If GLOMAP comes first, thread it on the host first.

To measure (glob-gal10 for the baseline; on a quiet machine):

```
LFRIC_PHYS_TIMING=1 ctest -V -R 'regression_atm_glob_gal10(_ukca_long|_dump_strattrop|)$'
perf record -g -o /tmp/ukca.perf ctest -R 'regression_atm_glob_gal10_dump_strattrop$' && perf report -i /tmp/ukca.perf --no-children
```

## 2026-12-22 - The options the audit left: internal flux, idealised ancillaries, checkpoint dump (branch suite-options-3)

NOT BUILT, NOT TESTED (each changed file syntax-checked only). Based on review-fixes, where the three are refused by name.

- **`surf_temp_forcing='int_flux'`**: `AtmPhysics::surf_temp_forcing_alg` (internal_flux_kernel) before `jules_exp`; the flux uniform or from the file
  `int_flux_ancil`. The field is checkpointed.
- **`ancil_option='idealised'`**: `ancil::read_idealised_fields`, the gases whose `*_rad_opt` is 'ancil' from `gas_mmr_ancil`.
- **`init_option='checkpoint_dump'`**: `starts_from_checkpoint` is true for it and for a restart. A checkpoint dump is a new run otherwise: the random seed
  and the energy correction start afresh, `zero_w2v_wind` applies, the time-varying ancillaries are populated, `process_inputs_alg` does the sea ice, the sea
  surface temperature and the snow analysis. With it the ancillary orography and the sources 'surf' (one record, no interpolation).
- **`amip_ice_thick`** and daily series of the sea surface temperature and sea ice, which the climate tasks use.
- **Port errors fixed on the way:** the two sea axes were always yearly climatologies; a restart with an IAU added the analysis increments again;
  `fail_on_non_converged` and `adv_turb_field` were true when left out of the namelist (the Fortran: false; not all of the port's logicals followed it
  then, see the next entry); a record in the year before the calendar origin stopped
  the run; `iau_sst` stopped every checkpoint for a field that exists only with the ocean coupling.
- **Audit:** `OPTION_AUDIT.md` has a column for what was compared; `tools/option_coverage.py` lists the values of the suite that no reference case has.
- **Cases** (`make_glob_cases.sh`, stand-in inputs of `make_standin_option_inputs.py`; tests left out until the checksums exist): camembert, camembert-nonuni,
  gal10-ckptdump, gal10-ckptdump-anc, gal10-dump-ancil-upd-reynolds. Nothing was made or run except the stand-in files, in a scratch directory.
- **Doubts:** whether the Fortran runs camembert with the ga9 spectra (they lack hydrogen's bands; hd209458b runs with them); the yearly test of the sea axes asks XIOS
  for the field's axis after the context is closed, a call the port did not make before; the snow analysis' values are ours and may meet limits in JULES;
  no case has the internal flux in a checkpoint or a restart with an IAU.

To verify, in this order: build; the whole host suite (the changes to the time axes, the solvers' defaults and the IAU touch cases that ran); then in the reference tree
`bash lfric_apps/reference/scripts/make_glob_cases.sh camembert camembert-nonuni gal10-ckptdump gal10-ckptdump-anc gal10-dump-ancil-upd-reynolds`,
`bash lfric_apps/reference/scripts/run_atm.sh glob-<case>` for each, configure again, and
`ctest -R "atm_glob_(camembert|gal10_ckptdump|gal10_dump_ancil_upd_reynolds)"`. The two ckptdump cases need the checkpoint of
`glob-gal10-dump-ancil-ckpt-w2` (run it first if its restart file is not there).

## 2026-12-22 - Options left out of the namelist

NOT BUILT, NOT TESTED (each changed file syntax-checked only). The entry above corrected two logicals; seventeen places still took a left-out logical as true
(`monitor_convergence` of three solvers in both applications among them: a solver would have stopped at its tolerance where the Fortran runs all its iterations).

- **All logicals** left out are now false, as in the Fortran's configuration modules.
- **Enumerations, integers and reals** left out hold a missing-data value there. The port stops with the option's name when it is used and left out: the table
  `required_options` in `gungho_model.cpp` gives each with the conditions under which the Fortran uses it. gravity_wave has no table: of the options it
  reads with a fallback of another value, its namelists leave none out.
- **`tools/option_defaults.py`** compares every fallback with the Fortran's module and fails on one that is neither the same, nor required, nor listed with a
  reason. With `--against <revision>` it lists each changed fallback and the namelists that leave the option out.
- **No existing case changes**, by the script over the 401 reference namelists, the 101 configurations of the suite and the examples of gungho_model and lfric_atm. The
  affected options they do leave out: `sample_physics_scalars` and `_winds` (all without physics), `normal_only` (none with limited_area), `adv_turb_field` (none
  with the HoC scheme), `fail_on_non_converged` (looked at only by a solver that misses its tolerance, which stopped the run before).
- **`gungho_model/lam_example`** (the driver and the limited-area namelists of baroclinic and straka, not cases of ours) leaves out `monitor_convergence` and
  `share_stencil_extent`, now false. It also leaves out options that the Fortran has no value for (`theta_variable`, `min_val_method`, `horizontal_method`,
  `encorr_usage`, `partitioner` and others), so the port stops and names the first.
- **The gases' options** were read from `&radiation` instead of `&radiative_gases` in tracer_transport.cpp and atm_physics.cpp, which gave the fallback always.
- **Doubts:** the conditions of `required_options` were taken from the Fortran's uses by reading; one that is too wide stops a run that the Fortran makes. The
  script finds fallbacks by their form (`get_logical`, `get_string`, `raw(...) ? :`, `if (raw(...))`), and does not see one written otherwise.

To verify: build, then the whole host suite (every gungho_model case goes through the new check).
`python3 lfric_apps/tools/option_defaults.py --against origin/review-fixes <lfric_atm working dir>,<gungho_model working dir> lfric_apps/reference <suite>`

## 2026-12-22 - h2o_rad_opt 'prognostic' in a dry model: no effect

By reading only; the one change is NOT BUILT, NOT TESTED (syntax-checked only). `create_physics_prognostics` puts the chemistry field `h2o` in the advected collection
`pos_tracer_last_outer` for this combination, which looked like a transport the port lacks. It is not one, so there is nothing to port or refuse:

- **Transport:** `gungho_transport_control_alg` transports the tracer collections only if the moisture formulation is not dry. The port's `collections`
  returns none for a dry model either.
- **Radiation:** `radiation_alg` reads the field for `h2o_rad_opt` 'ancil' only, else `mr(imr_v)`; so does the port. (The Fortran's comment says otherwise: N66.)
- **Flexible chemistry:** it computes the field anew from pressure and temperature each step (`flexchem_bs1999`) and then writes the diagnostic, so it does not depend on the last step's.
- **Checkpoint:** the Fortran writes the field to it. The port refuses a checkpoint with this combination by name, as before.
- **Checksum:** rho, theta and u only in a dry model.
- **`scm-gal10_cbl_dry`** matches because, besides this, it has no radiation, no chemistry, no checkpoint, and `use_wavedynamics` false, so no transport at all. It is the only
  configuration with the combination (with its suite task).

The same gate showed a difference: with `transport_ageofair` in a dry model the port transported the age of air, the Fortran does not. The port now returns before it. No
reference or suite configuration has both.

To verify: build, then `ctest -R "atm_scm_gal10_cbl_dry|ageofair|ageenc"`, and the host suite with the parent branch.

## 2026-12-22 - Integration rehearsal, second round (branch integration-next)

NOT BUILT, NOT TESTED. One merge commit a branch, on the first round (f502d9f0), with the same checks after each: every generator's `--check`, the libm and
column-scratch lints, the boundary-layer traps, and that every line of every branch's version of this file is in it. From device-radiation-2 on also
`check_rad_kernels.py` (68 cases, none differs).

| branch | commit | conflicts beside this file |
|---|---|---|
| device-conv | 4c330a74 | `UPSTREAM_ISSUES.md` |
| coarse-rad-aerosol | a4918fee | none |
| aerosol-gaps | bcf72548 | none |
| device-physics-2 | 03823b2b | none |
| device-surface-2 (with device-surface) | 54def90a | none |
| device-gwd-bench (with device-bl-3) | 5db879ae | `dev_column.hpp`: device-surface-2's, of which the other is an earlier state |
| device-radiation-2 | a2b49c0b | none |
| suite-options-3 | 764438c1 | `ancil.cpp`, `ancil_fill.cpp`, `atm_physics.cpp`, `checkpoint.cpp`, `gungho_model.cpp`, `OPTION_AUDIT.md`, `UPSTREAM_ISSUES.md`, `make_glob_cases.sh` |
| dry-h2o | 1489e80f | none |

- **Refusals of what another branch ports.** suite-options-3 still refused the coarse ozone and aerosol ancillaries and a checkpoint with `coarse_rad_aerosol`;
  the other side still refused a checkpoint with `int_flux` and the sources 'surf'. All of these are gone. What stays refused: `coarse_orography_ancil`, and the
  narrower lists of each port. The aerosol mesh together with a checkpoint dump, or with the sources 'surf', has no case and was only read.
- **Options left out of the namelist.** `option_defaults.py` did not see a fallback that is a variable. Now it does, and it found one: `orography_mesh_name` left
  out was the prime mesh in the port, where the Fortran looks up a mesh without a name whenever `use_multires_coupling` is on. It is in `required_options` now.
  With `--against` the first round (f502d9f0) and against review-fixes the script finds no namelist, of the 353 `gungho_model` reference cases and the 101 of the
  suite, whose run changes.
- **Diagnostics.** aerosol-gaps' check at the start and `conv_gr`'s refusal of outputs that were never compared concern different fields; both stay.
- **`tests/bench`** knows the switches of `jules_imp` and `jules_extra`.
- **Correction:** the roadmap said that `LFRIC_PHYS_DEVICE=0` turns every new device path off. It does not turn off the radiation's, which looks at its own switch only.
- **Looked at and left:** two sets of Fortran-style arrays over the interleaved arena, `farray_dev_col.hpp` (boundary layer, off by default) and `farray_column.hpp`
  (surface and drag), in different namespaces and never included together. Three tools still have one purpose (`device_traps.py` with `device_checks.py`,
  `bl_device_traps.py`, the checks of `gen_conv_device.py`). With `LFRIC_BL2_DEVICE` five fields (`dqw`, `dtl`, `dqw_nt`, `dtl_nt`, `ct_ctq`) stay on the device between
  `bl_imp` and `bl_imp2`; `jules_imp` takes other fields (`dqw1`, `ct_ctq1`), so by reading its switch can be on at the same time.

Syntax-checked (g++, one file at a time): the files named in each merge commit. No CUDA code was seen by a compiler.

To verify: `verify/PLAN.md`, beside the worktrees.

### Later the same day: a check of the partitions of a multigrid chain. NOT RUN

- **`reference/scripts/partition_check.sh`** makes and runs the case that shows the change of the partitions: `gm-baroclinic-c24` (C24, C12, C6, C3) on 18 processes. Rank 0's
  shares by the Fortran's rule, worked out by hand from `get_auto_partition`: 24 x 8, 12 x 4, 6 x 2, 3 x 1. The old port had 2 x 6 on C6. The script reads the Fortran's own shares from its
  debug log, compares the port's run with the Fortran's by `compare.py`, and can run an older port, which should not match.
- It was tried with stand-ins for the model and for `mpirun` only, never with the real ones.
- **Not a ctest:** 18 processes do not fit on the GPU, and the GPU gate would take it up.
- **Doubt:** whether the Fortran runs with C3 in pieces of 3 x 1 cells and halos two cells deep. If not, `--chain3` leaves C3 out: 8 x 24, 4 x 12, 2 x 6, where the old port had 24 x 8 and 12 x 4 on the first two.

To verify: `reference/scripts/partition_check.sh -n`, then without `-n`, then `partition_check.sh --control <build/release of a tree without the change> control`.

## 2026-12-22 The start dump's options, planar output, and what still stops the suite (branch `start-dump-options`, from `aerosol-gaps` and `suite-options-3`; NOT BUILT, NOT TESTED)

- **From the start dump:** `read_w2h_wind`, `init_exner_method='dump'`, `orog_init_option='start_dump'` (read on a restart too) and `sst_source='start_dump'`, which the 13 regional tasks set; orography from a
  file with `coord_order` 1. **`sea_ice_source='start_dump'` stays refused:** the Fortran reads the dump's sea ice only when coupled to a sea ice model, and stops without. `nwp_gc6` and `clim_gc6` are
  coupled tasks (`lfric_atm_coupled`, NEMO, SI3, rivers, OASIS), so there is nothing to compare here. The atmosphere part alone was compared before (`glob-gc6`).
- **SUITE_STATUS.md** and `tools/suite_status.py`: the port's refusals over all 101 configurations. It found eight tasks, beside the coupled two, that nobody had listed; all eight are ported: a deep atmosphere
  with `regrav_interp`, `ancil_option='start_dump'`, `auto_nonuniform`, orography on a chain of partitioned meshes, and checkpoints of the HoC fields, the radiatively active gases and runs with random parameters.
- **Two stops found on the way, in every task with diagnostics.** XIOS output on planar meshes was refused (27 tasks; the single-column references have `write_diag` off, so it never showed). And
  the suite's `diag_active_files` names `lfric_diag`, which its XML does not define: the Fortran makes an empty file, the port stopped. `lfric_initial` is now registered as the Fortran does.
- **Diagnostics:** 60 of the 171 refused ones written (`made_diags.cpp`, `cld_diags.hpp`); 111 left, grouped by work in DIAGNOSTIC_AUDIT.md. 50 tasks still ask for one.
- **`row` on the cubed sphere** was taken as `auto` in silence; it is `row` now. No case has it.
- N55: `cld_diags_kernel` reads past the column.
- **Decisions.** The C12 dump lacks the four fields, so they are in a stand-in file beside it under the suite's XIOS ids, made from the dump's own wind, density and temperature. The regional case is wholly stand-in. The surface altitudes
  are low, because neither atmosphere is balanced over them.
- **Doubts.** (1) The sign of the face wind: LFRic's normals point into a cell on its W and N sides; with that the two cells of every edge agree on all 1728 edges of C12, but the stand-in is ours, and a real dump's convention is the file's.
  (2) Planar output: the Fortran scales the bounds arrays in place, so the second (`_cf`) domains have them scaled twice; reproduced. The closed file is patched by rank 0. (3) `regrav_preserve_t` and `cld_diags` have no captures.
  (4) A restart with random parameters makes them from the restart's date, by reading `xios_get_current_date`. (5) A diagnostic that is empty in a configuration stops the run, which the script cannot see.

**To verify**, in this order (needs `glob-gal10-dump`, `-dump-ancil` and their `-mpi6` cases, `scm-gal10_bomex`, `scm-hd209458b`, `lam-3dte-seuk`, `lam-ral4_ens-seuk` and the C12_MG_l2 and seuk_MG meshes):

```
cd lfric_apps
cmake --preset release && nice -n 10 cmake --build --preset release -j8
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500      # nothing existing may change: the XIOS output tests (lfric_initial) and the restarts with SPT first
python3 tools/suite_status.py <configurations> reference/src/lfric_apps --cases "$(ls -d reference/atm reference/gm-* | paste -sd,)" --check
cd reference/scripts
X=$PWD/../install/lfric_atm.xios-par-notrap
bash make_glob_cases.sh scm-gal10_bomex-out scm-gal10_bomex-out-mpi4 && bash run_atm.sh scm-gal10_bomex-out "$X" 1 && bash run_atm.sh scm-gal10_bomex-out-mpi4 "$X" 4
for v in "" -co1 -mg -ckpt-w2 -ckpt-r2; do                                        # (-r2 needs the -w2 run's checkpoint)
  bash make_glob_cases.sh gal10-dump-fields$v gal10-dump-fields$v-mpi6
  bash run_atm.sh glob-gal10-dump-fields$v "$X" 1; bash run_atm.sh glob-gal10-dump-fields$v-mpi6 "$X" 6
done
bash make_glob_cases.sh ral4-dump-seuk ral4-dump-2T-seuk && bash run_atm.sh lam-ral4-dump-seuk "$X" 1 && OMP_NUM_THREADS=2 bash run_atm.sh lam-ral4-dump-2T-seuk "$X" 8
for t in dump-regrav-off dump-regrav dump-sd; do bash make_glob_cases.sh gal10-$t && bash run_atm.sh glob-gal10-$t; done
bash make_glob_cases.sh gal10-nonuniform-np30 && bash run_atm.sh glob-gal10-nonuniform-np30 "" 30
for t in 3dte-seuk ral4_ens-seuk; do for c in w3 r3; do bash make_glob_cases.sh $t-ckpt-$c && bash run_atm.sh lam-$t-ckpt-$c; done; done
for c in w3 r3; do bash make_glob_cases.sh scm-hd209458b-ckpt-$c && bash run_atm.sh scm-hd209458b-ckpt-$c; done
# the diagnostics: the -fields-out cases of aerosol-gaps again (their field lists have grown)
cd ../.. && cmake --preset release
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R 'dump_fields|dump_seuk|dump_2T|regrav|dump_sd|nonuniform|ckpt|bomex_out|fields_out'
```

## 2026-12-22 - Integration rehearsal, third round: start-dump-options (branch integration-next)

NOT BUILT, NOT TESTED. start-dump-options (7c6d4dbc, which has aerosol-gaps and suite-options-3 in it) is merged on 6e842c5c, with the same checks as before, and `diagnostic_audit.py --cases`
(401 cases, none refused) and `suite_status.py --check` (350 cases, none refused).

- **Refusals:** its own merge of the two branches had none of those that the second round removed. The HoC scheme's checkpoint fields are ported there, so that refusal is gone. `w0_multigrid_mapping`
  is refused for the nudging and the aerosol mesh, now with orography from the start dump too.
- **This file:** git's union merge scrambled an entry this time, and had damaged two in the second round (a part of `conv_gr`'s stood in the middle of another entry; the end of a code block was lost). The check
  of single lines did not show it. Entries are now merged and compared whole; the two are repaired.
- **From the review of the branch:** with `ancil_option='start_dump'` the port ran `process_soil` at the start and the Fortran does not (fixed); the regional stand-in dump had no wind along y (fixed, before any
  reference was made from it; the global case takes the dump's own wind, 5.7 m/s along y on average); `suite_status.py` took a new refusal in silence in 26 of 33 files (now an error); SUITE_STATUS.md says which tasks its 26 are.
- **Tests on more than 10 processes:** the 30-rank case is the first. Its logs are called PET00, which `run_regression.cmake` did not know; `run_atm.sh` now asks Open MPI for more processes than cores;
  the case has no test in a CUDA build.

Syntax-checked: every changed .cpp of `gungho_model`, `xios_output.cpp`, `coordinates.cpp`, `global_mesh.cpp`, `config.cpp`, `test_partition.cpp`.

To verify: `verify/PLAN.md`, beside the worktrees.

## 2026-12-22 The rest of the suite's cheap diagnostics (branch `more-diagnostics`, from `start-dump-options` at 7c6d4dbc with `integration-next` merged in; NOT BUILT, NOT TESTED)

- **71 more of the ids the suite asks for:** 55 optional outputs of ported kernels, 7 wind stresses and neutral winds, 9 single algorithms. 40 are left (DIAGNOSTIC_AUDIT.md). SUITE_STATUS.md: 45 tasks still
  ask for one, 15 of them, the 13 regional tasks among them, only for the mean sea level pressure.
- **Mostly wiring.** The converted SOCRATES code already had the clear-sky, band and cloud diagnostics; `sw.cpp` stopped before pointing at them, and `set_weight_blue` did not take a wavelength (the ultraviolet's). The
  orographic drag had its stresses. New code: `mphys_reflec` (UM), `casim_reflec`, the snow melt and longwave fluxes in `jules_imp` and under it, `zht` and `oblen` in `bdy_expl2`, `column_diags.hpp`.
- **Convection** uses the outputs written on `device-conv` as they are, still behind `LFRIC_UNVERIFIED=1`: a run whose files ask for one stops without it. The `-opt-out` tests set it. When they have been compared, take the names out of
  `unverified_outputs` in `conv_gr.cpp`.
- **CoMorph, Lambert-Lewis and HoC** send their own lists under shared ids, and the port wrote none of them. With the lists in the table the refusal by scheme is gone. CoMorph's optional outputs have no switch like the one above and have
  never been compared either.
- **Device.** `jules_exp`, `jules_extra`, `conv_gr` and the radiation make the outputs there. `bl_exp`, `jules_imp`, `mphys` and `orographic_drag` with segments of several columns send the call to the host. The generators wrote the headers again;
  `mphys_reflec` is cut out of the microphysics' copy. No CUDA compiler has seen this.
- **Decisions.** Fields the Fortran leaves unset are 0 (N56, N57). `optional_diagnostic` makes a field only with `write_diag` and XIOS on, so a run without diagnostics keeps its paths. The `-fields-out` cases have the field lists they had on
  `start-dump-options`; the new ids are in the `-opt-out` cases, a file for each group, so that one wrong field does not hide the rest.
- **Doubts.** (1) Clear-sky and band sums on the device path of the radiation: read, never run for these outputs. (2) `radar`: `casim_reflec` calls `tidy_qin` on the column after its tendencies are out, as the Fortran does. (3) JULES' fluxes of tiles
  without points. (4) The derived fields used by the column diagnostics are those the port holds at the end of the step, the prognostics the model's own. (5) `integration-next` was merged by hand in seven files; its owner should merge this branch, not repeat it.

**To verify** (the bases `glob-gal10-dump-ancil`, `-mpi6`, `-murk-casim`, `glob-coma9`, `scm-llcs`, `lam-3dte-seuk` have references):

```
cd lfric_apps
cmake --preset release && nice -n 10 cmake --build --preset release -j8
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500        # nothing existing may change: the kernels' captures (kcap_*) first
for g in tools/gen_*_device.py; do python3 $g --check; done
cd reference/scripts
X=$PWD/../install/lfric_atm.xios-par-notrap
bash make_glob_cases.sh gal10-dump-ancil-opt-out gal10-dump-ancil-opt-out-mpi6 gal10-dump-ancil-murk-casim-opt-out coma9-opt-out scm-llcs-opt-out 3dte-seuk-opt-out
bash run_atm.sh glob-gal10-dump-ancil-opt-out "$X" 1; bash run_atm.sh glob-gal10-dump-ancil-opt-out-mpi6 "$X" 6
for c in glob-gal10-dump-ancil-murk-casim-opt-out glob-coma9-opt-out scm-llcs-opt-out lam-3dte-seuk-opt-out; do bash run_atm.sh $c "$X" 1; done
cd ../.. && cmake --preset release
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R 'opt_out|fields_out'
# then a CUDA build, and the same tests with LFRIC_CONV_DEVICE=1, LFRIC_RAD_DEVICE=1 and the surface kernels' switches (ATM_SUITE_ROADMAP.md)
```

### 2026-12-22 (more diagnostics, second part) - Guards, mean sea level pressure, pressure levels, potential vorticity (NOT BUILT, NOT TESTED)

Branch `more-diagnostics`. Syntax-checked only (host flags; nothing CUDA).

**Written**
- **One guard for everything uncompared.** `unverified_diagnostics.inc` lists 209 ids whose values come from code that no reference case or capture compares: CoMorph's and Gregory-Rowntree's optional
  outputs, the reflectivity, the other optional outputs, whatever `made_diags.cpp`, `cld_diags.hpp` and `column_diags.hpp` compute, and all that is new here. The check is with the refusal of
  unported ids at the start of the run; `LFRIC_UNVERIFIED=1` turns it into a warning. `conv_gr` keeps its own check, for captures replayed without a model. The list was made by comparing the
  table with the ids that existing reference cases sample (57 of 616), so no existing test is refused.
- **`processed__pmsl`** (`pmsl.cpp`, `pmsl_kernels.hpp`), with `processed__pmsl_unsmooth`.
- **Pressure levels** (`plev_diags.cpp`, `kernel/pres_lev_diags.hpp`), the aviation thicknesses and snow probability, `plev__mv_clim` and `plev__pv` (no suite file has these two).
- **`plev__xi3`, `aviation__uv_wind_divergence`, `processed__pv_on_theta_levs`, `processed__theta_on_pv2`** (`vorticity_diags.cpp`, `vorticity_kernels.hpp`): the vorticity in W2 (weak projection
  onto W1, strong curl) or W1, projected to longitude, latitude and radius components; Ertel's potential vorticity.
- `Output::axis_values` (get_axis_values) in the XIOS layer.
- Cases `gal10-dump-ancil-plev-opt-out` and `-plevclim-opt-out`, on 1 and 6 ranks; three more groups in `3dte-seuk-opt-out` (a limited area).
- From the review of `0ac0125e`: `turbulence__rdz_tq` of the HoC scheme named a dummy argument (its case would have stopped part-way); `diagnostic_audit.py` now stops on a field name nothing
  in the port has, on a convection output that only `conv_gr` would refuse, and when `--cases` finds no case; a call site whose optional diagnostics no file takes does nothing after its first step.

**Mean sea level pressure and the number of ranks.** Read, not run. The sweeps are Jacobi's, from one field into another, so the order of the cells does not matter, and a halo cell is computed from the same
numbers in the same order as its owner computes it. The one input that differs between ranks is `dx_at_w2` on a partition's edges, by the last bit (`calc_dA_at_w2` keeps the value of the cell visited last). The Fortran
exchanges it in the first sweep that reaches the halo, and the field is the model's shared one, so the diagnostic can alter the shear, the mixing and SKEB on several ranks, and its own later
values (UPSTREAM_ISSUES N58). The port shares the field the same way: `get_dx_at_w2`, and `stph_dx_exchanged` for SKEB's copy. `apply_viscosity` in `ffsl.cpp` still has a copy of its own.

**Decisions**
- The sweep is given a stencil of one cell, where the Fortran asks for depth + 1 and reads the nearest. The halo exchanged is the same depth.
- `plev__thetaw` and the thicknesses are made from fields already zeroed outside the model when the `_clim` form is asked for in the same step, as in the Fortran (N59). `-plevclim-opt-out` covers it.
- In a model no deeper than 200 m or 2000 m the Fortran's extrapolation level is unset; the port takes the top level.
- UKCA's five stay refused: they need its diagnostic request tables.
- `xi1`, `xi2`, `xi3` and `potential_vorticity` on model levels stay refused; no suite file has them.

**Least sure of**
- `dx_at_w2`'s halo state against the Fortran's over a long run, where other code exchanges the field too.
- The averages XIOS makes of the XML's products (`plev__uu_clim` and so on): the port relies on XIOS having the two factors active.
- The rounding of `MATMUL(TRANSPOSE(jac_inv), v)` in the potential vorticity: written as the W1 mass matrix has it.
- `x**0.5` as `pow`, not `sqrt`, for the modulus of the potential vorticity.

**To verify** (the 1-rank and 6-rank Fortran references first)
```
cd lfric_apps/reference/scripts
X=reference/install/lfric_atm.xios-par-notrap
bash make_glob_cases.sh gal10-dump-ancil-plev-opt-out gal10-dump-ancil-plevclim-opt-out 3dte-seuk-opt-out
bash make_glob_cases.sh gal10-dump-ancil-plev-opt-out-mpi6 gal10-dump-ancil-plevclim-opt-out-mpi6
for c in glob-gal10-dump-ancil-plev-opt-out glob-gal10-dump-ancil-plevclim-opt-out lam-3dte-seuk-opt-out; do bash run_atm.sh $c "$X" 1; done
for c in glob-gal10-dump-ancil-plev-opt-out-mpi6 glob-gal10-dump-ancil-plevclim-opt-out-mpi6; do bash run_atm.sh $c "$X" 6; done
cd ../.. && cmake --preset release && cmake --build --preset release
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500 -R 'opt_out|fields_out|aero_out|bomex_out'
flock ~/game-opt/.lfric-ctest.lock ctest --preset release -j4 --timeout 1500      # nothing else may change
# then a CUDA build: pmsl and the vorticity run on the device
```

## 2026-12-23 - Wrong results with device memory nearly full: the read-mostly advice (branch gpu-launch-check)

- **Seen:** with all the `LFRIC_*_DEVICE` switches, every atmosphere test on one rank that fits the 8 GB card matched the Fortran, but 35 of the first 40 on six ranks failed: other checksums, solvers that did
  not converge, illegal addresses, timeouts. Each switch alone passed `glob_aqua_mpi6`.
- **Cause:** `cudaMemAdviseSetReadMostly`, which `MirrorSet` (`LFRIC_BL2_DEVICE=1`) set on the kernels' inputs, together with `LFRIC_CONV_DEVICE=1` and a card so full that managed memory is evicted. Six ranks
  are not needed: `glob_aqua` on one rank with 5100 or 5300 MB held by another process was wrong in 7 of 8 runs with the advice and in none of 8 without. On six ranks, without it: 4 of 4 right with
  RAD + BL2 + CONV, and 1 of 1 with all nine. By CUDA's documentation the advice does not change results, so this may be a fault of the driver (595.112.07); that is not shown.
- **Fix:** the advice is gone. The first runs were not slower without it, but later ones on a nearly full card were: all nine switches, `glob_aqua`, 5100 MB held, took 34 s with
  the advice (wrong answer) and more than 1000 s without it (right for as long as it ran). With 4500 MB held it takes the normal time.
- **Checked** (145334ee): CPU suite 695 of 695; GPU 699 of 714, the 15 known failures. BL2 + CONV on a nearly full card: 9 of 12 right, 2 timeouts, 1 stopped by `check_launch` (out of
  memory), none wrong. All nine switches on one process: 156 of 158, the other two known. All nine on six processes still fail (8 of 33 passed; timeouts and illegal addresses, no wrong
  answers): `TESTING.md`, "The optional GPU switches on a nearly full card".
- **Ruled out** by runs that failed or passed all the same: MPS, Open MPI's single-copy transport, the deferred zeroing of fields, launches that fail unseen, scratch memory read before it is written.
- **Also added:** `check_launch` after every column launch and in the radiation's fences (a failed launch was not looked for there); `LFRIC_POISON_SCRATCH=1` (arenas, thread stacks and the radiation's
  buffers filled with 0xff before each launch); `tests/gpu_hold_memory.py` (a run with part of the card held).
- **Still so:** with the card fuller than that (6200 MB held) the model, also without any switch, stops with an illegal address instead of a message about memory.

## 2026-12-26 - more-diagnostics brought up to main, built and run on a CPU-only cloud machine (branch cloud/more-diagnostics-merge)

- **Merge.** main at 46bcd45 into more-diagnostics at 2fa898f. Only this file conflicted; both sides are kept. main's launch check, scratch poisoning and removal of the read-mostly advice are in shared headers, so
  the branch's generated device code takes them as it is: all nine `gen_*_device.py --check` pass, and `check_column_scratch.py` has no complaint. No CUDA compiler has seen the merge.
- **Machine.** 4-core Intel Xeon (AVX-512), 16 GB, no GPU, GCC 13, glibc 2.39; release preset with XIOS, and with `LFRIC_SYSTEMD_RUN=OFF` (no user bus). With `OMP_WAIT_POLICY=passive` four 4-thread runs at once
  take 4 s where they took over 100 s.
- **Suite:** 304 of 459 pass, on this branch and on plain main alike, and every number the tests print is the same on both. (`glob_thai_isot` was killed once here, when other runs had used up the memory; it passes
  on its own.) The 155 others: 94 stop and 30 are skipped, for files that are not in git; 31 differ from the committed references.
- **The Fortran lfric_atm built here** (unmodified) was then run in a copy of `reference/`; nothing in `reference/` itself was changed for a test. `make_glob_cases.sh` makes the IAU, nudging, LBC, checkpoint and COSP inputs without Met
  Office data, and gives the committed `configuration.nml` each time. With that, 76 of the 155 are IDENTICAL on both branches: 18 of the 19 atmosphere tests that differ, and 58 that had lacked files. The Fortran itself does
  not give the committed numbers for those 18, so the cause is the CPU. The other 79:
  - 65 need the start dump and its ancillaries, or the RADAER tables;
  - 12 dynamics tests: 8 `gm_moist_metoffice` and the 4 `alt2` ones on 6 ranks. The Fortran gungho_model built here does not reproduce their references either (the two C48 tests were not tried); the port, which follows the
    reference machine's `MATMUL`, matches neither (as on 2026-12-07);
  - `bip_rce`: the Fortran needs more memory than there is;
  - `lam_ral4_lbcfile_2T_seuk` (8 ranks): all log lines match, but the checksum of `mr2` is one unit in the last place off the Fortran's made here, on both branches. Not explained; it is not the number of threads or the order of the
    MPI sum, and the 1-rank case matches.
- **The new diagnostics against that Fortran,** with `LFRIC_UNVERIFIED=1`: bit for bit for the opt-out cases of `scm-llcs`, `glob-coma9` and `lam-3dte-seuk`, and for the `opt-out`, `plev` and `plevclim` groups on the analytic `glob-gal10`
  (1 and 6 ranks) in place of the start dump's. Two faults were found and fixed:
  - `plev__thetaw`: thetaw.F90's constants are single precision (N73).
  - The XIOS variable `DT` was never set, so fields that the XML makes with `$DT` were wrong. **main has this fault:** its accumulated rain and snow are 0.
- **Still wrong or missing**
  - The Fortran stops on the `rad` group of the opt-out cases: `processed__sw_aer_optical_depth_rts` and `processed__lw_aer_optical_depth_rts` take the same name in the file as the `radiation__` fields. They need a `name=` of their own in
    `make_glob_cases.sh`; the copy used here had one.
  - 18 CoMorph outputs that `glob-coma9-opt-out` asks for stop the port (`conv_comorph_kernel_mod.cpp`, not ported: entrainment and detrainment, `massflux_up_half`, cloud base and top, `lowest_cca_2d`, and the ICAO heights made from
    them). The case was compared without them.
- **Not run:** the kernel captures (`kcap_*`, not in git); the committed opt-out cases on the start dump, so CASIM's reflectivity; anything on a GPU.

## 2026-12-22 - Fields that stay on the device between the physics kernels (branch device-residency)

Written without a build; built and tested on 2026-12-28, all as listed under "To verify" (results in the last entry of this file).

Coding only: g++ `-fsyntax-only` on the host builds of every file that uses the store's fields, and on the changed device support with stand-ins for the CUDA
names. The CUDA side of `atm_fields.cpp` (the store's device loops) could not be checked that far. Opt-in by `LFRIC_RESIDENT=1`; without it the store
and the kernels take today's steps. This builds the lists of "Which fields go back and forth in a physics step" above.

- **Who has the current values** (`lfric_core/support/resident.hpp`, which states the rules). `Fld::r` is now a `ResidentArray`. Its values can only be reached through accessors
  and each accessor is the announcement: const access is a host read, non-const a host write, and a kernel or device loop asks for a device pointer. So the halo exchange, XIOS,
  the checkpoint, the IAU, the start dump, stochastic physics, the coarse aerosol store and the host loops of the driver are covered without a line in any of them. Nudging works
  on the model's own fields.
- **One copy, not two.** With `LFRIC_RESIDENT=1` the values stay in managed memory, which the driver keeps coherent, and the bookkeeping only decides where the pages are sent and
  what is not sent home. A missed announcement, or a kernel that falls back to the host in the middle of a step, then costs time and cannot give an old value. With
  a buffer on each side the same slip would be a silent wrong answer.
- **What the type cannot see** is a pointer kept from one access and used after a kernel. By reading there is none: I went through every use of `.r` in the application.
- **The check** (`LFRIC_RESIDENT=check`, any build) makes a second copy after all. In a CPU build the 15 kernels with a device version and the store's loops work on it, on the host's
  processor. Copies that are both current are compared before each read; the copy that is not current is filled with a pattern, which must still be there when it is refreshed. A
  difference stops the run with the field, what runs and what ran before. `tests/resident_check.cpp` provokes each kind of mistake.
- **Read or written?** From the metadata of the Fortran kernels and the intents of their dummy arguments (`tools/gen_atm_access.py`, `atm_access.inc`; 89 of 90 call sites, `cosp` counts as writing
  everything). A field is read only if both say so. On the host path the record is compared with the field, whatever the table says, and a change is taken as before.
- **The store's loops** (`setval`, `setval_X`, the sums, products and quotients, `import_field`, `export_field`) run on the device when a kernel there uses the field they write, or when an
  operand is current only there. Same operations in the same order per element. An unset value is a NaN, and a GPU makes other NaNs than x86, so `support/device_nan.hpp` gives
  the host's. A field made again each step (`create_like`) keeps its memory and its place.
- **The count** (`LFRIC_RESIDENT_BYTES=1`, `=2` for each step; any build). It prints MB per step each way, by field and by cause, and what launches that send every argument would move.
  Expected for `glob-gal10` at 864 columns on a step without a full radiation call, from the same simulation on paper as before: 362 to and 159 from the device for every argument,
  and with this branch about 8 each way. That is more than the 11 MB estimated above, which left out the host loops of `map_physics_fields`. What remains is `bl_exp_du`'s inputs from
  `interp_bl`, `map_physics_fields`, `pc2_homogeneous`, `fsd_condensate`, and the radiation's heating rates. The model's own fields, whose pages move by themselves, are not counted.

**Doubts, most serious first.**

1. With one managed copy the time depends on the driver: the read-mostly advice, prefetches of 0.5 MB fields, and page faults where the host reads single elements. If
   `LFRIC_RESIDENT_BYTES` shows little traffic and the run is still slow, this is where to look. Nothing here has been measured.
2. A host loop over `f.r[k]` now tests a flag for each element, also with the switch off. The store's own loops take the pointer once instead. The others (ancillaries,
   stochastic physics, a few in `atm_physics.cpp`) may run a little slower; the values are the same.
3. If both operands are NaNs with different bits, the host's result depends on the order the compiler gave them, and the device's need not agree.
4. The check cannot find a mistake that both copies share, for example a kernel whose device code is wrong. That is what the regressions are for.

To verify (from `lfric_apps`), in this order:

- `python3 tools/gen_atm_access.py --check`; `for g in mphys surface surface_imp surface_extra orographic_drag spectral_gwd; do python3 tools/gen_${g}_device.py --check; done`
- CPU build: `ctest -R "resident_"`, then the whole suite with the switch unset (every value must be as before; compare the times too)
- CPU build: `LFRIC_RESIDENT=check LFRIC_RESIDENT_BYTES=1 ctest -V -R "regression_atm_(glob_(aqua|gal10|gal10_dump_ancil_murk|gal10_stph|coma9)|scm_bomex|lam_ral4_seuk)$"`, and those with the
  IAU, a checkpoint, XIOS output, `coarse_rad_aerosol` and several ranks. They must give the reference's results, with no "LFRIC_RESIDENT=check:" line
- CUDA build: `ctest -R "resident_"` (it also tests the NaNs of `device_nan.hpp` on the GPU); then with all the device switches on, `LFRIC_RESIDENT` unset, `=check` and `=1`:
  `ctest -R "regression_atm_glob_(aqua|gal10|gal10_dump_ancil_murk)$"`
- the same with `LFRIC_PHYS_TIMING=1 LFRIC_RESIDENT_BYTES=1`, unset against `=1`

### Review of device-residency (same day; tested 2026-12-28)

- **The access table was wrong for written fields.** It trusted the metadata, but `bl_imp2` writes `m_s` and `rhokh_bl`, `jules_imp` writes `lake_evap` and `conv_comorph` writes `m_ci`, all declared GH_READ
  (UPSTREAM_ISSUES N70, N71). The check would have stopped correct runs; with `LFRIC_RESIDENT=1` the values would still have been right. The generator now reads the dummy arguments too and
  prints such cases. For the 15 kernels with a device version I compared the table with what each runner sends back: no runner writes a field that the table calls read, and the ones above are sent back.
- **`prefetch` of 0 bytes** returns at once.
- **Speed with the switch unset.** The loops over whole fields that run every step now take the pointer once: the W3 averages, `velocity_w2v`, `dtheta_rad`, the UKCA humidity, CASIM's ice increment, the lightning
  scheme, the halo exchange, stochastic physics' sums and the aerosol mesh's copies. Left with a test per element: loops at the start of the run (heights, grid factors, ancillaries, start dump),
  the IAU, and loops over surface points.
- **The check** also looks at every field at the start of each step's physics and at the end of the run, and its message comes out of threaded loops too (`resident_thread`).

### Merged with integration-next f830037e (same day)

- Only this file conflicted: it is theirs, with this entry added at the end. Whole entries were compared: none of either side is changed or missing.
- The access table and the six device headers come out the same.
- New uses of the store's fields, read against the rules of `resident.hpp`: the made diagnostics (`made_diags.cpp`) read fields through const references and work on copies, which are arrays of their
  own; the start dump's ozone and sea temperature, and the fields made for the soil diagnostics, go through `import_field`, `setval` and the accessors. No pointer is kept across a kernel or a
  store loop. The made diagnostics' loops test the flag for each element, on steps that write them only.
- To verify, besides the list above: `LFRIC_RESIDENT=check` with `regression_atm_scm_gal10_bomex_out`, `regression_atm_glob_gal10_dump_sd`, `regression_atm_glob_gal10_dump_fields` and `regression_atm_lam_3dte_seuk_ckpt_r3`.

### Merged with more-diagnostics-merge (2026-12-27)

- Conflicts: this file and UPSTREAM_ISSUES.md (both sides kept), `Store::orographic_drag` (the four stresses, which can be sampled now, are announced as written by the device kernel) and
  `device_mirror_cache.hpp`.
- **The read-mostly advice is gone here too.** main removed it from `MirrorSet` because results were wrong with it on a nearly full card (2026-12-23 above). This branch set it in six places of
  `resident.cpp`, which no conflict pointed at. Results do not depend on it by the rules of `resident.hpp`; a field that both sides read between two writes now moves on page faults, so doubt 1 above weighs more.
- `gen_atm_access.py --check` and the six `gen_*_device.py --check` pass.

## 2026-12-27 - The new diagnostics and cases against the Fortran on the reference machine

The Fortran was run for the cases prepared since 2026-12-22 (one and six ranks, eight for the regional ones; `lfric_atm.xios-par-notrap`), and 75 tests were added on them. 69 passed at the first run of the port.
What the six others and a closer look at the checkpoints found, all fixed:

- **The LBC wind on several ranks** (`lbc_file.cpp`). `lam_ral4_dump_2T_seuk` (8 ranks) gave another `mr2` in the last bits, and `lam_ral4_lbcfile_2T_seuk`, whose checksums pass, differed from the Fortran in 7 cells of its
  checkpoint after two steps. `combine_lbc_winds` multiplies the wind by dA up to the annexed faces and exchanges nothing. In the Fortran dA is one cached field: each rank's own values there in the first step, and the
  exchanged ones once the native-W2 wind transport or Smagorinsky's stencils have read it into the halo (Finding 13). The port kept a copy of its own, never exchanged. Both cases' checkpoints now match in every field (123 and 156).
  The cloud machine's unexplained `mr2` of `lam_ral4_lbcfile_2T_seuk` (2026-12-26) has the same signature; it was not run again there.
  How it was found: the 8-rank case with analytic LBCs is identical, so the file's path was at fault; switching single transport options changed nothing.
- **Checkpoints of planar periodic meshes** (`checkpoint.cpp`, the XIOS layer). There the Fortran uses its older layout (`gungho_model_mod.f90`, `legacy_W2` and the like: `u` whole, raw domains). `scm_hd209458b_ckpt_w3` and `_r3`.
  A limited area on a periodic mesh still stops the run.
- **`init_option='checkpoint_dump'`**: the Fortran makes no analytic wind then; the port did, and stopped on the sphere. `gal10_ckptdump` and `_anc`.
- **RADAER with one integration point** (`ukca_radaer_band_average`, through `hand/reapply.py`): the branch was a stop. `lam_ral4_dump_seuk`.
- **Snow layers from the ancillaries** (`ancil_fill.cpp`): `dzsnow` was read before JULES's own initialisation set it, so the land-ice tile's layer thickness and ice mass were missing-data values. No checksum shows it; the checkpoint does.
- **`lfric_initial.nc`** was never written: the output's clock was advanced by 0 instead of 1 at the start.

And before these: CoMorph's last optional outputs, and the sweeps of the pressure at mean sea level (N74).

- **Diagnostics:** `unverified_diagnostics.inc` is down from 209 rows to 70 (`DIAGNOSTIC_AUDIT.md` lists what is left and why).
- **Dropped:** `scm-gal10_bomex-out-mpi4`. **Left out:** the reference of the order-12 case on 30 ranks.
- The large output files and checkpoints of the new references are not in git; `make_glob_cases.sh` and `run_atm.sh` make them again. `run_regression.cmake` skips the comparison of a file that is not there.
- **Checked** before the commit: the 75 new tests and the 21 other regional ones pass (96 of 96, CPU), none with a comparison skipped.

**The full gates on 58d6b577** (reference machine, 2026-12-27 and -28):

- CPU, release build: 770 of 770 tests pass (442 regressions, 236 kernel captures, 92 others).
- GPU, default CUDA build (RTX 3070): 773 of 789 pass. 15 of the 16 failures are the known ones; the new one, `lam_ral4_dump_2T_seuk`, stops with "CUDA kernel launch
  failed: out of memory" like the two other cases on 8 processes. It is added to the list in `TESTING.md`. No GPU run of it that got as far as an answer exists yet.

## 2026-12-28 - Fields on the device and column scratch: tested and timed

Commit 4b08ab98 (device-residency with everything above merged in), reference machine, RTX 3070.

**`LFRIC_RESIDENT`**

- Unset: CPU suite 773 of 773; GPU, default build, 776 of 792, the 16 others being those of `TESTING.md`.
- `=check` on the CPU: 183 of 183 (the cases named in the 2026-12-22 entries, and every `lfric_atm` case with the IAU, a checkpoint, a coarse mesh, diagnostics or six processes).
- GPU with all nine device switches, `glob_aqua`, `glob_gal10` and `glob_gal10_dump_ancil_murk`: 3 of 3 with it unset, with `=check` and with `=1`.
- Time (one process, whole test, medians of four alternating runs): `glob_aqua` 27.0 s unset, 21.5 s with `=1`; `glob_gal10` 40.1 s and 35.3 s. Without any switch 25.8 s and 37.7 s. So the nine
  switches alone still lose to the default on C12, and with the fields kept on the device they win.
- Moved for each step on `glob_gal10`: 32 MB to the device and 41 MB to the host, where sending every argument is 357 and 156 (`glob_aqua`: 18 and 23, of 197 and 87). The estimate on paper was 8 each way. The largest
  are read or written by host loops: `f_arr`, `rhokm_w2`, `wetrho_in_w2`, `ngstress_w2` (1.4 to 1.5 MB each way) and the moisture fields; then about twenty PC2 increments of 0.5 MB each way. That is the next thing to look at.
- Of the kernels, `conv_gr` is the largest with all switches on: 4.5 s on the device, against 1.9 s on the host in the default run.

**`LFRIC_DYNAMIC_COLUMN_SCRATCH=ON`**

- All 16 tests that fail in the default CUDA build pass, `lam_ral4_dump_2T_seuk` among them (its first GPU run to the end). The rest of the suite was not run with it on this commit.
- Time against the default build, medians of four alternating runs: `glob_aqua` 25.7 s and 25.4 s, `glob_gal10` 38.0 s and 37.7 s; with the nine switches and `LFRIC_RESIDENT=1` 21.6 s and 21.3 s, 35.6 s and 35.3 s. About 1%.

Not done: `LFRIC_RESIDENT=1` on several processes on the GPU (the nine switches do not fit there on 8 GB), and larger meshes than C12.

## 2026-12-28 - Made ready for other readers

No model code changed. What a first visitor would have met was tried on a fresh clone, and put right:

- **Tests without their input.** Of the 537 tests a fresh clone registers (the kernel captures are not in git), 276 failed: 233 for want of SOCRATES's spectral files, 43 because the build had no XIOS. They are now skipped with the
  reason (`tests/run_regression.cmake`), and only when a run stops and an input is missing. On the reference machine no case counts as missing any, so there a stop is still a failure. The counts are in `TESTING.md`,
  "What a fresh clone runs".
- **Licence.** `LICENCE` did not mention the code that is included from elsewhere: the maths routines ported from the GNU C Library (LGPL 2.1 or later) and from CORE-MATH (MIT). It does now, with the LGPL's text in `lfric_core`.
- **Wrong or old statements.** `README.md` said that nothing had been run on real Met Office input; about 110 reference cases start from the suite's C12 dump. "Not built, not tested" stood beside several things of 2026-12-22 that have
  passed since. The code is 374,000 lines, not 292,000.
- **Documents.** A `README.md` and `LICENCE` at the top of the repository; `HPC_BENCHMARK_PROMPT.md` rewritten as `BENCHMARKING.md`.
- **Branches.** Every branch of the port is merged. The one commit still outside, on `psy-invoke` (2026-12-18, `regression_atm_glob_gal10`), had long been in main in a later form, so that merge changes no file.
- **Commit IDs** changed on this date (documents only, no code). The ones quoted in these documents were brought up to date.

## 2026-12-29 - Column scratch is the default for CUDA

- `LFRIC_DYNAMIC_COLUMN_SCRATCH` is now on in a CUDA build unless `LFRIC_MAX_COLUMN_LAYERS` is set, and off on the CPU as before (`lfric_core/CMakeLists.txt`). Configured and
  checked: CPU off; CUDA on; CUDA with `LFRIC_MAX_COLUMN_LAYERS=320` off; CUDA with the option given as `OFF` off. An existing build directory keeps its cached value.
- GPU, default CUDA build in a new directory (96583cf0, RTX 3070): **792 of 792 pass**, the 16 that failed in the old default among them. It is the first full pass of the default build; the last with the option set by hand was 714 of 714 on 2026-12-23.
- The CPU suite was not rerun: the CPU build has the same definitions as before. The last run is 773 of 773 (12e60b15).
