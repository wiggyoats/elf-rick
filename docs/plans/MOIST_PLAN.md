# Moist dynamics: working notes (M1, M2 and physics done, 2026-11-28)

Goal (item 3 of the plan agreed on 2026-11-27): moisture in gungho_model's dynamical
core — the moisture fields, their transport and the moist terms in the equation of
state and the solver — bit for bit against the local Fortran.

Read LFRic sources from `reference/src` (the checkout the reference was built from),
not `~/lfric` (a different checkout).

## Target

The Met Office's moist sphere test (`rose-stem/app/gungho_model/opt/
rose-app-moist_baroclinic_orog.conf`, C48_MG) also needs physics (`use_physics`,
the `evap_condense` cloud scheme), a bell mountain and `eos_method='projected'`. Stage
M1 leaves those out.

### Stage M1 reference: `reference/gm-mb1-si`

`gm-dcmip200-c24` (C24, 30 dcmip levels, 600 s, multigrid, split FFSL with a
`moisture` transport entry) with:

- `moisture_formulation='traditional'`, `moisture_in_solver=.true.`
- `shallow=.false.` (deep atmosphere), `rotating=.true.`
- `test='deep_baroclinic_wave'`, initial wind `deep_baroclinic_steady`
- no orography, 3 steps, `write_diag=.false.`

The Fortran runs it in 44 s. Checksums now include `mr1`..`mr6` (vapour non-zero; the
others zero because there is no physics).

The deep baroclinic wave is the only analytic test on the sphere with non-zero
initial moisture (`analytic_moisture_profiles_mod`).

## What the port lacks (2026-11-27)

1. Deep atmosphere: `shallow` is used in compute_geopotential (ported),
   hydrostatic_exner_kernel, vert_balance_kernel, analytic_wind_profiles,
   analytic_temperature_profiles, deep_baroclinic_wave_mod, apply_wind_metrics
   (transport), split_transport_utils, dycore_constants, reference_profile.
2. Initial state: `deep_baroclinic_wave_mod` (222 lines), the analytic temperature,
   pressure, density and wind profiles for `deep_baroclinic_wave` /
   `deep_baroclinic_steady`.
3. Moisture fields: `mr` (6 Wtheta fields), `init_mr_fields` (initial_mr_kernel,
   then moist_dyn_factors_alg, hydrostatic_exner_kernel, init_rho_field again).
4. Moisture transport (the `moisture` entry: FFSL, consistent form on the shifted
   mesh like theta) and the moist_dyn update each step.
5. Moist terms in the semi-implicit step (`moisture_in_solver`) and the equation of
   state.
6. Checksums of mr1..mr6.

## Progress

- 2026-11-27: reference made; the port stops at "dry dynamics only".
- 2026-11-27 (later): stage M1 bit for bit — initial state (gm-mb0-notimestep), and the
  3-step moist run on 1, 1 x 8 and 6 x 2 (gm-mb1-si, gm-mb1-si-mpi6). See JOURNAL.

## Next (towards moist_baroclinic_orog)

1. `eos_method='projected'` (project_eos_operators, projected rho) and the bell mountain
   (`orography_bell_spherical`) — dry-dynamics pieces the Met Office test uses.
2. `use_physics` with only `cloud='evap_condense'` (the fast physics hook, the
   evaporation/condensation scheme, theta_moist_source, sample_physics_* options).
3. The Met Office configuration itself (C48_MG).

## Stage M2 status (2026-11-27)

References: `gm-mbo-c24` (Met Office moist test on C24 with physics), `gm-mb2-si`
(without physics), `gm-mb2-notimestep` (its initial state, bit for bit), bisection
cases `gm-mb1-dcmiplev-si`, `gm-mb1-bell-si` (bit for bit), `gm-mb1-p2tv-si` (+debug)
and `gm-mb2s-si` (differ), `gm-mb1-p2tv-dry-si` (bit for bit).

Open: moisture + p2theta_vert differs from the 4th solve of step 1 with identical
operators, state and rhs (JOURNAL). Next: fingerprints inside block GCR and the
multigrid preconditioner for that solve (instrument sci_iterative_solver_mod and
mixed_schur_preconditioner_alg_mod; backups in reference/instrumented-backup).
Then: solver_moisture_conservation, zero_w2v_wind, then physics (evap_condense).

- 2026-11-28: the p2theta_vert difference was the initial vapour (gfortran's
  `y**2.0` calls pow; GCC folds std::pow(y, 2.0) to y*y). Fixed; gm-mb1-p2tv-si bit for
  bit. Left: one face of theta's dispersion-corrected horizontal flux in gm-mb2-si
  (JOURNAL 2026-11-28); then solver_moisture_conservation, then physics.
- 2026-11-28 (later): stage M2 complete — gm-mb2-si bit for bit on 1, 1 x 8, 6 x 2.
  Next: physics with cloud='evap_condense' (gm-mbo-c24), then C48.
- 2026-11-28 (evening): physics done — gm-mbo-c24 (the Met Office test on C24 with
  use_physics, cloud='evap_condense') bit for bit on 1, 1 x 8, 6 x 2. Next: C48.
