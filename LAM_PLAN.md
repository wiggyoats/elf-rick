# Plan for `robert-moist-lam-BiP100x8-10x10`

Goal: the Met Office rose-stem test `robert-moist-lam` bit for bit. Rose-stem runs
it on 5 processes x 2 threads for 648 steps (dt 1.25 s), with LFRic's default
32-bit solver. Reference: `reference/gm-robert-moist-lam-bip100x8-mpi5` (10
steps, 5 processes).

It is Robert's moist bubble (`robert-moist-smag`, ported) with `limited_area` on,
analytic lateral boundary conditions (`lbc_option = 'analytic'`), Smagorinsky off,
no physics. The mesh is the biperiodic `BiP100x8-10x10`: `topology =
'fully_periodic'`, so every Fortran branch that needs `limited_area` *and* a
non-periodic mesh (blending-zone overwrites in transport, the physics predictor,
FFSL and SL edges) stays off. The boundary is defined by coordinates
(`lbc_method = 'coordinate_based'`): east and west boundaries 2 cells in from
the domain edges (`boundary_e = boundary_w = 2`), outer width 2, rim width 3,
nothing north-south (`boundary_n = boundary_s = 0`, `rim_width_ns = -1`),
`normal_only`, blending after every inner solve (`blend_frequency = 'inner'`).

Without these the port runs the case as an ordinary periodic one, and differs
from the first solve.

## What is active

1. **Masks** (`limited_area_constants_mod`, `limited_area_masks_alg_mod`,
   coordinate-based kernels): the solver masks for W2, W3, Wtheta
   (`create_limited_area_mask`), the W2 boundary mask (`create_boundary_mask`),
   the LBC masks and blending weights per space (`create_lbc_mask`,
   `create_blend_mask`), and the multigrid masks (restricted).
2. **LBC fields** (`init_gungho_lbcs_alg`, `gungho_model_mod`'s
   `process_lbc_fields`): the analytic driving fields and `boundary_u_driving`,
   `boundary_u_diff`; how they change in time.
3. **The semi-implicit step**: `lam_solver_lbc` and `calc_rhs_lbc` before the
   first solve of a step, `apply_mask_rhs` before every solve, `lam_blend_lbc`
   after every solve.
4. **The solver**: masks in the mixed operator, the Schur preconditioner, the
   pressure operator, the Helmholtz operator kernel, the multigrid
   preconditioner, and `si_operators`.

## Stages

Each checked against the 10-step reference (hash probes in an instrumented copy
of the Fortran where the log is not enough), then committed with a journal entry.

## Status (2026-12-03)

Done in one stage: bit for bit on 5 and 5 x 2 (10 steps) and on 5 over the full
648 steps. See JOURNAL 2026-12-03.

