# Brief: make the port run one more lfric_atm single-column case bit for bit

The port (`~/game-opt/lfric-kokkos`; paths below are relative to its `lfric_apps/` folder) already runs lfric_atm's BOMEX case bit
for bit with the full physics. Read `README.md`, `ATM_PLAN.md` (including the
"Single-column test survey"), and the latest `JOURNAL.md` entries first. Then
read the two briefs this one builds on:

- `reference/kcap/BRIEF.md`: how a physics kernel is ported and tested
  against captured Fortran calls (`tools/kcap_check.sh`, the
  bit-for-bit rules, where module state lives).
- `reference/kcap/INTEGRATION_BRIEF.md`: how the kernels are wired into the
  port's step (`applications/gungho_model/atm_fields.*`, `atm_physics.*`,
  `kcap::call`, `compare_captures.py`).

Your case: `reference/atm/scm-<case>`. Its Fortran reference
(`fortran_run.log`, `lfric_atm-checksums.txt`) and gcov summary
(`coverage.txt`) are in that directory, and its kernel captures are in its
`kcap/` (from `reference/scripts/capture_atm.sh`).

## Steps

1. **What is new.** Run the existing kernel ports on the case's captures:
   `build/release/tests/kcap_tests --dir reference/atm/scm-<case>/kcap
   --config reference/atm/scm-<case>/configuration.nml` (build the target
   `kcap_tests` first). A call that throws "not ported" or differs shows a
   branch the case needs. A key with no runner is a kernel not yet ported:
   `ls kcap/*.args`, then compare with `interfaces/*_interface/kernel`. Also compare
   `coverage.txt` with `reference/atm/scm-bomex/coverage.txt`.
2. **Port what is missing**, following BRIEF.md: new branches in existing
   ports, and new kernels. For large routines, use the Fortran-to-C++
   translator in `science/physics_schemes/f2c` (read its files; `gen.sh` shows how
   conv_gr was generated). Every kernel must pass on its captures in this case
   **and** in all earlier cases. `ctest -R kcap` covers BOMEX; also run
   `kcap_tests` on the other cases' `kcap/` directories that are already
   ported (listed in `tests/CMakeLists.txt` regression cases).
3. **Integrate**, following INTEGRATION_BRIEF.md: the new algorithms, fields
   and options in `atm_physics` and `atm_fields`, until `compare_captures.py`
   finds no difference and `compare.py` reports IDENTICAL for the whole run.
4. **Add a regression test** `regression_atm_scm_<case>` beside the other
   `atm_scm` ones in `tests/CMakeLists.txt`. Use
   `--program-name=lfric_atm`; if the case needs the SOCRATES spectral files,
   make sure the regression run directory gets the `spec` link.
5. **Run the whole suite** (`ctest --test-dir build/release -j 8`, in the
   background; about 20 minutes) and keep it at 100%.

## Rules

- Everything in BRIEF.md and INTEGRATION_BRIEF.md applies. Unported options
  throw; never guess a value from a capture. Keep the Fortran's order of
  arithmetic. Do not edit anything under `reference/`, except new scratch run
  directories. Do not commit.
- Other agents may be porting kernels under `interfaces/`, `science/physics_schemes/` and the physics libraries at the same
  time. Only add to shared files (module headers, `qsat_mod`, ...); never
  rewrite what another kernel uses without re-running its tests.
- A "Fortran bug" is a claim to prove from the source. If you find one, give
  the file, the lines and why.

## Report (under 400 words)

Pass or fail for the whole case, and for every earlier case and test. The new
kernels, branches and algorithms, with their files. What is left unported,
and which option would need it. Fortran oddities. If you stop early: exactly
where you got to, and the first remaining difference.
