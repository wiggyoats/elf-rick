# Brief: wire the ported lfric_atm physics into the port's time step

Goal: the port's `gungho_model` program runs `reference/atm/scm-bomex` (lfric_atm's
BOMEX single column with the full physics: UM boundary layer, JULES surface,
UM microphysics, PC2 cloud, Gregory-Rowntree convection, temperature forcing)
**bit for bit**: `compare.py` reports every log line and checksum identical over
all 72 steps, and the same for `reference/atm/scm-bomex-rand` (theta perturbed,
columns differ). Then add both as regression tests beside
`regression_atm_scm_bomex_nophys`.

Paths below are relative to the repository's `lfric_apps/` folder.

## Where things stand

- Read `README.md`, `ATM_PLAN.md`, and the latest `JOURNAL.md` entries first.
- Stage 1 is done: with every scheme off, the port already runs this
  configuration bit for bit (`regression_atm_scm_bomex_nophys`; run with
  `--program-name=lfric_atm`). The physics-only step is `step_physics_only` in
  `applications/gungho_model/semi_implicit.cpp`, and `slow_physics`,
  `fast_physics`, `map_physics_fields` etc. are in `physics.cpp` and
  `column_physics.cpp`.
- **Every physics kernel BOMEX calls is ported and bit for bit** on captured
  Fortran calls: `interfaces/*_interface/kernel/<kernel>.cpp`, the UM, JULES and
  convection routines under `science/physics_schemes/um` and `../jules/jules`,
  module state under `.../modules`. They are tested by `ctest -R kcap`. Each
  kernel file has a *runner* registered with `LFRIC_KCAP_KERNEL`. It takes the
  kernel's arguments, by the names the Fortran capture recorded, from a
  `kcap::Record`, and calls the kernel (see `../lfric_core/support/kcap.hpp`).

## How to call a kernel from the port

Do not re-type the long argument lists. For each kernel call in the Fortran
algorithm:

1. Build a `kcap::Record` with every argument the call site passes, under the
   same recorded names and in the same order. `kcap::site_args("<key>")`
   (generated from the Fortran manifest) lists them. The keys are the Fortran
   call sites, e.g. `bl_exp`, `pc2_homogeneous.2`; see
   `reference/kcap/manifest.json` for each site's file and algorithm.
   - Field data: copy the port field's values into the record with `put_r8`
     (W3, Wtheta and W2 fields are the port's `lfric::Field`, whose host data
     you can read; the OpenMP backend keeps it in host memory).
   - Dofmaps: 1-based, as the Fortran passes them. For `map_xxx` give the whole
     map, shape `(ndf, ncells)`, and use the port's dofmap + 1.
   - `ndf_*`, `undf_*`, `nlayers_*`, `ncell_2d_no_halos`, `kcap_loop_start` and
     `kcap_loop_stop` (per-cell kernels) are integer scalars, as in the capture.
2. `kcap::call("<key>", rec, config)` runs the runner (which does any per-cell
   loop).
3. Copy every written argument back to the port's fields with `take_r8`.

Fields that only the physics uses, on the 2D surface mesh, or with several
values per cell (tiles, soil levels, `surf_interp`, ...), are not in the port's
`FunctionSpace` yet. Hold them as plain host arrays laid out per column, as
the Fortran does on one process, with 1-based maps (`map = (cell-1)*ndata*nlev
+ 1`). Check a captured map (`<key>_1_in.bin`, read it with
`reference/kcap/compare_captures.py`'s `read`) to confirm `ndf` and the
layout. Physics fields go in a new structure, e.g.
`applications/gungho_model/atm_fields.{hpp,cpp}`, with the algorithm ports
in e.g. `atm_physics.{hpp,cpp}`. Keep the Fortran's names: derived_fields,
turbulence_fields, convection_fields, cloud_fields, microphysics_fields,
surface_fields, soil_fields, snow_fields, ...

## What to port, in order

The Fortran, preprocessed: `reference/src/lfric_apps/applications/lfric_atm/working/`.
- `driver/create_physics_prognostics_mod.f90`: which fields exist, on which
  spaces.
- `algorithm/physics/*` and `algorithm/*_alg_mod.f90`: `init_*_fields_alg`,
  `slow_physics_alg`, `fast_physics_alg`, `bl_exp_alg`, `jules_exp_alg`,
  `bl_imp_alg`, `jules_imp_alg`, `mphys_alg`, `conv_gr_alg`,
  `pc2_*_alg`, `bm_tau_alg`, `fsd_condensate_alg`, `external_forcing_alg`,
  `physics_mappings_alg`, `map_physics_fields_alg`, ...
- The generated PSy layer, `*_alg_mod_psy.f90`, which shows exactly which
  builtins run, their loop bounds, and the halo exchanges.

`reference/kcap/annotate.sh <file stem>` shows what ran in the BOMEX reference
(gcov counts; "#####" = never ran). Only what runs needs porting; an option
that is not ported must throw `std::runtime_error` naming it.

Work in the order the step runs. Initialisation comes first: the fields and the
`initial_*` kernels; `process_soil.1` and `profile_interp` run at start-up.
Then the slow physics: forcing, microphysics, bm_tau, the explicit boundary
layer and surface. Then the fast physics: convection, PC2 coupling, the
implicit boundary layer and surface. Then the PC2 checks at the end of the
step.

## How to find what is wrong

Run the port with `LFRIC_KCAP_DIR=<empty dir>`. `kcap::call` then writes the
port's own captures for calls 1, 2, 3, 36 and 72 of every call site, and their
order. Then run:

    python3 reference/kcap/compare_captures.py <that dir> reference/atm/scm-bomex/kcap

It walks the port's calls in order and stops at the first one whose inputs or
outputs differ from the Fortran's, naming the arguments and the first
differing values.
- An input that differs means the integration is wrong (a field set up
  differently, a missing or misordered step, a builtin the PSy layer runs
  before the call).
- An output that differs with identical inputs means a kernel bug. That should
  not happen, because the kernels are tested. If it does, fix the kernel and
  keep `ctest -R kcap` passing.

The log comparison (`compare.py`, as in Stage 1) checks the min/max lines and
the final checksums.

## Rules

- Keep the Fortran's order of operations exactly (README "Why bit-for-bit
  worked"), including the builtins in the PSy layer.
- Do not break anything: before finishing, run the regression suite
  (`ctest --test-dir build/release -j 8`, a few minutes, in the
  background) and keep it at 100%. The kcap tests must keep passing too.
- Do not edit anything under `reference/` (you may create run directories
  under `run-port/`). Do not commit.
- Report (under 400 words): what you built (files, structure), how far the
  comparison gets (first differing call, or identical), the regression result,
  anything left unported or suspicious, and Fortran oddities you found. If you
  stop before the end, say exactly where you got to and what the next
  divergence is, so the work can continue.
