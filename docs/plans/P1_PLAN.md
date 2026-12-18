# Higher-order elements: plan for the `p1` Skamarock-Klemp tests

Goal: the Met Office rose-stem tests `skamarock_klemp_gw_p1`, `_ph1pv0` and
`_ph0pv1` (BiP75x4-4000x2000, 5 layers, dt 10 s) bit for bit, as the earlier
stages were. The reference is `reference/gm-skamarock-klemp-p1-bip75x4`
(5 steps, 1 process, `install/gungho_model.fast-debug`).

What the tests use (from `rose-app-skamarock_klemp_gw_p1.conf`):

- `element_order_h`, `element_order_v` = 1 (or 1/0 and 0/1).
- `si_momentum_equation`, `vector_invariant`, `vorticity_in_w1` (the momentum
  formulation, ported at lowest order on 2026-12-01).
- `eos_method='projected'`, `eliminate_variables='analytic'`, `split_w=.false.`,
  no multigrid; Helmholtz solver BiCGStab with the diagonal preconditioner;
  mass-matrix solver CG with monitoring.
- Transport: `operators='fem'`, method of lines, equation forms conservative
  (density) and advective (theta, wind), `max_vert_cfl_calc='uniform'`.

## Stages

1. **Function spaces and constants at order k.** Basis functions for every space
   at k > 0 (W0 is still lowest-order only), `Model::fs` and `FemConstants` with
   the element orders (LFRic's `_fe` constants), quadrature with k + 2 and k + 3
   points, compile-time maxima in the kernels (W2 has 36 dofs at k = 1, W1 54,
   W3 8, Wtheta 12). Check: the initial state's log lines.
2. **Initial state at order k**: whichever FE projections the Fortran uses for
   theta, rho, exner and u at k > 0.
3. **The right-hand side** (`rhs_general_alg`) with general kernels: pressure
   gradient (cell and boundary), hydrostatic, KE gradient, vorticity in W1,
   vorticity advection, projected equation of state.
4. **The semi-implicit solver at order k**: SI operators without the lowest-order
   Helmholtz stencil (the pressure operator applied as a chain of operators),
   diagonal preconditioner, BiCGStab, the mixed operator with `split_w=.false.`.
5. **FEM transport** (`operators='fem'`): `sample_field` reconstruction,
   `fem_advective_update_alg`, `rtheta` kernels for Wtheta, the FEM flux form for
   density.
6. **Mixed orders**: `ph1pv0`, `ph0pv1`.

Each stage is checked against the Fortran log (debug level where useful) and
committed with a journal entry.

## Status (2026-12-01)

All six stages done: the three tests are bit for bit on 1 process and on their
rose-stem layouts. See JOURNAL.md, 2026-12-01 (evening).
