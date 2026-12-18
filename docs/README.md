# Finished plans and working notes

Kept for the record; `JOURNAL.md` refers to them. None describes work still to do: for
that, see `ATM_SUITE_ROADMAP.md` at the top of the repository.

`plans/`: the stage plans for `gungho_model` test families, each finished.

- `FFSL_PLAN.md`: FFSL transport for the Met Office `dcmip200` options (done 2026-11-27).
- `MOIST_PLAN.md`: moisture in the dynamical core and the generic physics (done 2026-11-28).
- `P1_PLAN.md`: higher-order elements, the `skamarock_klemp_gw_p1` tests (done 2026-12-01).
- `ALT1_PLAN.md`: `straka_200m-alt1`, split transport and the 64-bit solver (done 2026-12-02).
- `LAM_PLAN.md`: `robert-moist-lam`, the limited-area model on a periodic mesh (done 2026-12-03).

`notes/`:

- `PSY_REMAINING.md`, `PSY_RISK_VERDICTS.md`: moving hand-written loops onto the
  `psy::invoke` layer (2026-12-08 to 12-10), and checks of where they could have differed
  from the Fortran's generated PSy layer.
- `TESTS_PENDING.md`: tests a cloud session could not run, to run on the reference
  machine. Empty since 2026-12-09.
