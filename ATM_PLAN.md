# Plan for `lfric_atm`: the full atmosphere model

Goal: port `lfric_atm`, the Met Office's full atmosphere model (gungho dynamics
plus UM physics, JULES, SOCRATES, CASIM and UKCA), bit for bit against the Fortran
built here, one physics scheme at a time, as was done for `gungho_model`.

## Where the code comes from (checked 2026-12-03)

Nothing needed is closed. The UM physics schemes are inside lfric_apps itself
(`science/physics_schemes`, about 190k lines; the LFRic interfaces to them
another 115k in `interfaces/`). The rest is cloned by the build from public
Met Office GitHub repositories at the commits pinned in
`lfric_apps/dependencies.yaml`: JULES (land surface), SOCRATES and
socrates-spectral (radiation), CASIM (microphysics), UKCA (chemistry and
aerosol), moci. `shumlib` (the UM shared library) is public too
(`MetOffice/shumlib`). The UM itself is not public and is not needed.

The local `dependencies.yaml` has its `git@github.com:` sources changed to
`https://github.com/`, so no GitHub login is used.

## The Fortran reference

- `reference/src/shumlib`, built serially (its parallel make races on `.mod`
  files) into `reference/install/shumlib`.
- `reference/scripts/build_lfric_atm.sh` → `install/lfric_atm.fast-debug`
  (about 5 minutes, first time, no source changes).
- `reference/scripts/build_lfric_atm_coverage.sh` → `install/lfric_atm.coverage`,
  gcov-instrumented, in its own working directory; it gives the same checksums.
  `reference/scripts/atm_coverage.py` lists which source lines a run executed.
- `reference/scripts/make_atm_case.sh <name>` makes a run directory in
  `reference/atm` from the app's canned example; `run_atm.sh <name>` runs it.
  The model reads `../metadata`, so `reference/atm/metadata` links to the app's.
  Same run-configuration changes as for `gungho_model`: `using_server` false,
  `write_diag` false.

## First case: BOMEX single column (`reference/atm/scm-bomex`)

The app's canned example, copied from the rose-stem `scm_gal9_bomex` test:
shallow trade-wind cumulus over the sea, on a 2x2 biperiodic mesh whose columns
are independent, 85 levels, 72 steps of 1200 s (24 hours). 6 s on one process.
Output: `fortran_run.log` (per-step min/max of the theta increments and winds)
and `lfric_atm-checksums.txt` (bit patterns of rho, theta, u and the moisture
species).

`dynamics = 'none'`: the physics-only step the port already has for the column
tests. Active: UM boundary layer (`Kprof`), JULES surface with prescribed
fluxes (`specified_surface`), UM large-scale precipitation, PC2 cloud,
Gregory-Rowntree convection, temperature-tendency forcing. No radiation,
aerosol, chemistry or gravity-wave drag.

What it executes (gcov, `reference/atm/scm-bomex/coverage.txt`; executable
lines, not source lines):

| Area | Lines run |
|---|---|
| Convection (`convection/`) | 5,165 |
| JULES (about 4k of it namelist set-up and printing) | 6,707 |
| Physics interface kernels (`kernel/`, BL, JULES, convection, microphysics, PC2) | ~3,500 |
| Large-scale precipitation | 2,214 |
| Physics algorithms (`algorithm/physics`) | 1,822 |
| Boundary layer (`boundary_layer/`) | 831 |
| Large-scale cloud (PC2) | 526 |
| Atmosphere service | 140 |

About 21k executable lines of physics for this one case, roughly 50k source
lines with declarations and comments. The generated namelist code (12.6k) and
the dynamics and infrastructure the port already has are not counted.

## Stages

Each with its own reference from the same case with schemes switched off in
`section_choice`, checked with checksums and hash probes, then committed with a
journal entry.

1. **The case with all physics off** except the forcing: the lfric_atm
   configuration, its namelists and initialisation through the port's
   physics-only step.
2. **Boundary layer and surface**: the BL explicit and implicit kernels, the
   JULES sea-surface path with prescribed fluxes (the BL needs the surface
   exchange).
3. **Microphysics** (UM large-scale precipitation, 10 iterations of 120 s per
   step) and **PC2 cloud** (initiation, homogeneous forcing, checks,
   convection coupling).
4. **Convection** (Gregory-Rowntree, the largest).
5. `scm-bomex` itself, all 72 steps.

After that: radiation (SOCRATES) on a case that uses it, then the global
aquaplanet configurations.

## The kernel harness (2026-12-03)

Kernels are ported one at a time, by Sonnet subagents following
`reference/kcap/BRIEF.md`. Each is checked bit for bit against kernel arguments
captured from the Fortran (`reference/kcap`, `port/tools/kcap_check.sh`) in two
cases: `scm-bomex`, and `scm-bomex-rand` (theta perturbed, so the columns
differ). Integration into the port's step follows (Stage 1 first).

## Status (2026-12-04, morning)

- **BOMEX with the full physics is bit for bit** through the port's own step:
  `regression_atm_scm_bomex` and `regression_atm_scm_bomex_rand`, plus
  `_nophys`. All 72 steps match, every log line and checksum, and every kernel
  call's arguments at calls 1, 2, 3, 36 and 72.
- Integration: `port/src/apps/gungho_model/atm_fields.*` and `atm_physics.*`;
  call sites from `tools/gen_atm_sites.py`.
- Limits: one process, `outer_iterations = 1`, BOMEX's options only (others
  throw).
- Next: cases that exercise more of the physics. Radiation (SOCRATES), ice
  microphysics and deep convection, land surface, then the global aquaplanet;
  and more processes and threads.
