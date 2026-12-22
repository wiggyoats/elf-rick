# Brief: port one lfric_atm physics kernel to C++, bit for bit

You are porting a physics kernel of the Met Office's lfric_atm (Fortran) to
C++ inside the LFRic C++/Kokkos port in `~/game-opt/lfric-kokkos`. Paths below are
relative to its `lfric_apps/` folder; `../lfric_core` and `../jules` are the folders beside it. The port
already reproduces the Fortran dynamical core bit for bit; the physics is new.
The result must reproduce the Fortran **bit for bit** on calls captured from
the Fortran reference run. A close answer is a failure.

## What you have

- **The Fortran.** Read the preprocessed sources the reference was built from
  (macros already resolved), under
  `~/game-opt/lfric-kokkos/lfric_apps/reference/src/lfric_apps/applications/lfric_atm/working/`:
  the kernel is `kernel/<kernel>_kernel_mod.f90`; UM routines are in
  `boundary_layer/`, `large_scale_cloud/`, `large_scale_precipitation/`,
  `convection/`, `atmosphere_service/`, ...; JULES under `jules/`. Find a routine
  with `grep -rl "subroutine <name>" --include=*.f90 <working dir>`. Do not edit
  anything under `reference/`.
- **What actually runs.** `~/game-opt/lfric-kokkos/lfric_apps/reference/kcap/annotate.sh <file stem>`
  (e.g. `annotate.sh pc2_checks`) prints a source annotated with how often each
  line ran in the reference case ("#####" = never ran). Port every line that
  runs. Branches that never run and belong to other configurations may instead
  throw `std::runtime_error("<routine>: <option> not ported")` at the point the
  option is chosen; do not leave silent gaps.
- **Captured calls.** `reference/atm/scm-bomex/kcap/<key>_<n>_in.bin` and
  `_out.bin`: every argument of the kernel call before and after, for calls n.
  `<key>.args` lists the call's arguments in order (`A|recorded name|Fortran
  expression`, `L|literal`). The case is BOMEX (shallow cumulus, single column
  on a 2x2 periodic mesh, 4 identical-ish columns, 85 levels, dt 1200 s); its
  configuration is `reference/atm/scm-bomex/configuration.nml`. The same
  calls are also captured from `reference/atm/scm-bomex-rand` (theta randomly
  perturbed, so the 4 columns differ); `kcap_check.sh` runs both, and both
  must pass. In BOMEX the UM routines see all columns at once when the
  algorithm calls `um_sizes_init(ncells)` first (it resets `row_length` and the
  `tdims`/`tdims_l` bounds); check the calling algorithm
  (`working/algorithm/*_alg_mod.f90`) to know the bounds a UM routine really
  gets, and do not assume `row_length = 1`.
- **The harness.** `../lfric_core/support/kcap.hpp` (read its header comment: the
  record API and the conventions). `tools/kcap_check.sh <kernel> [extra
  .cpp files...]` compiles your kernel file with the test driver and runs it on
  every captured call, printing the first differing values (decimal and hex)
  per argument. That is your test; iterate until it prints `0 failed`.
- **Fortran-exact helpers**: `../lfric_core/support/fortran.hpp` (integer and real
  powers, SIGN, MAX/MIN, NINT).

## What to write

1. `interfaces/<physics_schemes, jules or socrates>_interface/kernel/<kernel>.cpp`: the kernel (`<kernel>_code`, the
   Fortran's argument order, raw pointers, maps 1-based as in Fortran) and its
   runner registered with `LFRIC_KCAP_KERNEL("<kernel>", runner)`. Declare the
   kernel in `interfaces/<physics_schemes, jules or socrates>_interface/kernel/<kernel>.hpp`. Namespace
   `lfric::physics`.
2. Each UM/JULES routine the kernel calls, in its own file named after the
   Fortran file: `science/physics_schemes/um/<fortran file stem>.{hpp,cpp}` (JULES:
   `../jules/jules/...`). Keep the Fortran's structure, loop order and
   variable names, with a one-line comment naming the Fortran routine. If the
   file already exists (another kernel's port), use it; you may add to it but
   do not change what is there without a test showing it was wrong.
3. Module state: UM routines read module variables (`use cloud_inputs_mod,
   only: ...`). Mirror each Fortran module you need as
   `science/physics_schemes/um/modules/<module name>.hpp` (namespace-scope `inline`
   variables with the Fortran's default values, plus parameters as `constexpr`).
   Values that LFRic sets from the namelist are set in
   `interfaces/physics_schemes_interface/source/support/um_physics_init_mod.f90`
   (and `jules_physics_init_mod`, `um_sizes_init_mod`, `planet_constants_mod`,
   ...); port the assignments you need into an `init(const lfric::NamelistFile&)`
   function in that module header (or a .cpp beside it), made idempotent, and
   call the inits your kernel needs at the start of your runner. If a module
   header already exists, add only what is missing. Module sizes
   (`row_length`, `rows`, `tdims`...) follow `um_sizes_init(ncells)` when the
   calling algorithm calls it (otherwise 1); `model_levels` = number of layers.
4. Your runner may only read the record and `ctx.config`; it must not use
   anything else captured (no peeking at outputs).

Build check: `tools/kcap_check.sh <kernel> science/physics_schemes/um/<your files>.cpp ...`
(list every .cpp you need besides the kernel file; kcap.cpp and the namelist
reader are included automatically).

## Bit-for-bit rules (learned the hard way on the dynamics)

- All UM/JULES reals are `double` (`-fdefault-real-8`); LFRic `r_def` is double.
  Watch for genuinely 32-bit variables (`real(real32)`, `r_single`) and keep them
  `float`.
- Same order of arithmetic as the Fortran, operation by operation: `a*b*c` is
  `(a*b)*c`; do not simplify, factor, hoist divisions into reciprocals, or
  reorder sums. Compiled with `-ffp-contract=off`, so no FMAs on either side.
- `x**n` (integer n): `fipow(x, n)`. `x**y` (real y, including `2.0`, `0.5`,
  `1.0/kappa`): `frpow(x, y)`. Never `std::sqrt` for `**0.5` (only for `SQRT`).
- `exp`, `log`, `log10`, `sqrt`, `sin`, `cos`, `tanh`, ... : the std:: versions call
  the same glibc libm as gfortran.
- Fortran `real` literals in UM code are double (`1.0` is 1.0, but `0.1_real32`
  is float). Integer division truncates as in C++.
- Uninitialised locals: the reference build fills uninitialised reals with
  signalling NaN and integers with 31173. If the Fortran reads a variable
  before setting it, reproduce that value (and note it in your report: it is a
  Fortran bug worth recording).
- Arrays: Fortran is column-major and 1-based. Keep index arithmetic explicit;
  a 3-D UM array `(row_length, rows, levels)` with row_length = rows = 1 is a
  1-D array over levels.
- When a value differs, find where: add temporary prints of intermediate values
  to your C++, and if needed compare with the Fortran by reasoning about the
  source; the hex output shows whether it is a last-bit (ordering/rounding)
  difference or a logic difference.

## When to stop

Stop when `kcap_check.sh` passes all captured calls, or after about 40
build-and-test attempts without getting there. Then report (under 300 words):
pass/fail per call, the files you created, the module headers you created or
extended, anything left unported (with the option that would need it), any
Fortran oddity you found (uninitialised reads, dead code, suspicious logic),
and, if failing, the exact remaining differences and your best diagnosis.

Do not commit, do not touch `CMakeLists.txt` or files outside
`interfaces/`, `science/physics_schemes/` and `../jules/jules/` (and `build/`), and do not edit other kernels' files.
