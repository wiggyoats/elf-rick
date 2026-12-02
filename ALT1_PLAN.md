# Plan for `straka_200m-alt1-BiP256x4-200x200`

Goal: the Met Office rose-stem test `straka_200m-alt1` bit for bit, as the
earlier stages were. Rose-stem runs it on 8 processes for 180 steps (dt 5 s) with
a 64-bit solver build (`rsolver64`) only.

## The solver precision

With LFRic's default 32-bit solver the Fortran gives NaN from the first step
(JOURNAL 2026-12-02, Finding 20): the Helmholtz solver is BiCGStab with
`monitor_convergence = .false.`, and LFRic's BiCGStab then never tests for
convergence. It always runs `si_pressure_maximum_iterations` (400) iterations, and
once the residual is exactly zero the next one divides 0 by 0. With monitoring on
it converges in about 49 iterations. The Met Office test is the 64-bit build, so the
reference is made with `reference/scripts/build_gungho_model_rsolver64.sh`
(`install/gungho_model.fast-debug-rsolver64`), and the port needs a build with
`LFRIC_R_SOLVER_PRECISION_64`.

## What the options need (beyond what is ported)

From `rose-app-gungho-alt1-planar.conf` on top of `straka_200m`:

- **Split transport** (`scheme = 3`, `splitting = 2`: Strang V-H-V) whose
  horizontal steps are **method of lines** (`horizontal_method = 1`) and vertical
  steps are FFSL for density (`vertical_method = 2`) and **semi-Lagrangian**
  (`3`) for theta and the wind. The port's split path is FFSL in both directions
  only.
- **Horizontal method of lines in a split step** (`direction_h`): 2D
  reconstruction only (`ndata = 4`), `w3h_advective_update`, `hori_wt_update`;
  the **Koren limiter** for theta (`horizontal_monotone = 3`,
  `polyh_wtheta_koren`); MoL substeps per direction from
  `wind_precomputations`.
- **Vertical FFSL without `ffsl_unity_3d`**: departure distances and fractional
  winds from `wind_precomputations` rather than the unity flux precomputations;
  `log_space` for density.
- **Vertical semi-Lagrangian, advective** (`vertical_sl_advective_alg`): cubic
  (`vertical_sl_order = 'cubic'`), with the relaxed monotone limiter for theta
  (`vertical_monotone = 5`, `vertical_monotone_order = 3`) in log space, and for
  the wind components; coefficients and indices from `compute_sl_coefficients`.
- **The cheap update** (`cheap_update`): in outer iterations after the first,
  transport with half the change in wind (`transporting wind = (u_np1 - u_n)/2`),
  at first order (`vertical_order = 0`, first-order MoL), from the state already
  advanced by the previous increment (`rho_d_latest`, `wind_prev`), and add the
  previous increment back; in the stepper, the advected state is advanced by the
  increment and `wind_prev` kept.
- `use_density_predictor` (ported 2026-12-02, unverified).
- `min_val_method = 'iterative'` applies to moisture only; the test is dry.

## Stages

1. A 64-bit-solver Fortran build, and a port build with
   `LFRIC_R_SOLVER_PRECISION_64` (CMake option and preset), with a check that an
   already-ported test still matches in that precision.
2. Split transport with method-of-lines horizontal steps (density conservative,
   theta and wind advective, Koren for theta) and method-of-lines vertical steps
   for theta and the wind: a custom reference (`alt1` with `cheap_update` off,
   `vertical_method = 2,1,1,1`, no vertical monotonicity), which also checks
   the non-unity vertical FFSL for density.
3. Vertical semi-Lagrangian steps (cubic, relaxed monotone, log space): `alt1`
   with `cheap_update` off.
4. The cheap update: `alt1` itself, then 180 steps on 8 processes.

Each stage is compared against its own Fortran reference and committed with a
journal entry.

## Status (2026-12-02, evening)

- Stage 1 (64-bit builds) done: `straka_200m` bit for bit with both 64-bit builds.
- Stage 2 done: `gm-straka-alt1-s1-bip256x4` bit for bit on 1 and 1 x 4.
- Stage 3 done: `gm-straka-alt1-s2-bip256x4` bit for bit.
- Stage 4 done: `straka_200m-alt1` bit for bit on 1, 8 and 8 x 2 (10 steps) and
  on 8 over the full 180 steps (6,127 log lines). See JOURNAL 2026-12-02.

