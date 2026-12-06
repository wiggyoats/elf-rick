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

## Status (2026-12-04, afternoon) — verified by OpenCode/Strata pickup

The tree was picked up from the uncommitted radiation WIP (nothing committed;
HEAD still `8d781d1`; no source changed). Full `ctest --preset release`:
**276/281 pass**. The 5 red are `kcap_lw` (bomex, bomex-rand, gal10_bomex,
rad_gas) and `kcap_sw` (rad_gas), all `0 calls run` because `lw.cpp`/`sw.cpp`
are excluded from the linked `lfric_physics` (`LFRIC_PHYSICS_EXCLUDE`), so
`kcap_tests` has no runner. Details in `JOURNAL.md`.

- Radiation **set-up** kernels confirmed bit for bit on rad_gas / gal10_sahara
  / gal10_comp_tran_ref (illuminate, initial_surface, profile_interp, rand_seed,
  set_n_cloud_layer, set_rad_cloud, set_thermodynamic, lw_rad_tile, sw_rad_tile).
- SOCRATES solvers compiled standalone (`port/build/kcap/lw`, `sw`, all
  `src/physics/socrates/*.cpp` + `spectral_bands.cpp`): they compile and link.
  **`sw` passes all `rad_gas` captures** (fails sahara/comp_tran: no surface
  tiles / MCICA). **`lw` fails every `rad_gas`/`gal10_bomex` call.** `lw_mts`/
  `sw_mts` have no `.cpp` yet.
- **`lw` localised**: in rad_gas the band/flux/clear/clean diagnostic arrays are
  size-1 placeholders (count=1) and are **not compared** — only `lw_heating_rate`
  (284), `lw_down_surf`/`lw_up_surf`/`lw_up_toa` (4 each) and `lw_up_tile` (12)
  are, and all differ (`up_surf` ~3e-5, `down_surf` +0.34%, `up_toa` +4%,
  heating interior wrong, top level [1] matches). Because `sw` passes the same
  `rad_gas` case through the shared `runes`/`radiance_calc` core, the fault is
  **LW-specific**: the IR/Planck source or the level-temperature mapping
  (`ir_source`, `planck_flux_band_mod`, `inter_pt_lookup`,
  `diff_planck_source_mod`, `solve_band_k_eqv_scl`, `two_coeff_fast_lw`), or
  `t_layer`/`t_layer_boundaries` handling — not the shared solver.
- Also found: `gal10_sahara` `bl_exp` fails 1/4 (`zh_data` fortran 180.0 vs port
  13.333332; `level_heights_mod.hpp` already mid-fix in tree); `gal10_comp_tran_ref`
  `pc2_homogeneous` (3) and `profile_interp` (31) fail — MCICA branches unported.
- **FIXED (2026-12-04 evening):** `gal10_sahara` `bl_exp` now passes 4/4. The bug
  was `bdy_expl2`'s `zh` logic, not `kmkhz_9c`: `um_physics_init_mod` sets
  `l_fix_zh = .true.`, so the `forced_cu`/`zhnl` override must be skipped (BOMEX
  never takes that branch). Also allowed `i_rhcpt = imdi` and guarded the rhcpt
  block with `i_rhcpt == rhcpt_tke_based`. `bl_exp` still fails `gal10_dice2`,
  `gal10_snow`, `llcs` (later cases, own branches).

**LW clear-sky now PASSES (2026-12-04 evening):** `lw`/`rad_gas` is 5/5 bit for
bit and `sw`/`rad_gas` still 5/5 (fix came from the orphaned Strata
server-side session; verified independently, `SOC_FORCE_NOSCAT` hack removed).
A new `methox` kernel passes `gal10_seaice` 4/4. **Next:** review the socrates
diffs against the Fortran and strip the leftover `std::getenv("SOC_*")` debug
blocks; then enable `lw`+`sw`+`src/physics/socrates/*.cpp` in the build and add
`lw`/`rad_gas` (and `methox`/`gal10_seaice`) regressions; then wire
`regression_atm_scm_rad_gas` end to end. `lw` still fails the tiled-surface
`gal10_sahara`; `lw_mts`/`sw_mts` still unported.

## Single-column test survey

The Met Office's single-column `lfric_atm` tests (rose-stem group `lfric_atm_scm_azspice_developer`, all on
the BiP2x2-50000x50000 mesh) as Fortran references in `reference/atm/scm-<test>`. Made by
`reference/scripts/make_scm_survey_cases.sh`, which calls `make_rose_stem_atm_case.py` (base app, then the
resolution opt, then the task's `opt_confs` in order, `DT`/steps substituted; indexed namelists such as
`jules_pftparm` written one group each; `case_info.txt` in each directory records opts, dt and steps). Each has
`write_diag=.false.` and `using_server` false like `scm-bomex`. All start from `init_option='analytic'`, no ancils,
no start dump (the `start_dump_*` paths in the namelist are unused). Radiation cases link `spec -> src/socrates/data/spectra/ga9`
(`sp_lw_ga9`, `sp_sw_ga9`, `mcica_data`); those files are in the **socrates** repo at 2026.07.1 (sparse clone in
`reference/src/socrates`), not in socrates-spectral (which has only the exotic spectra). Run with fast-debug on one
process; 18 of 19 complete, each run twice with identical checksums, and the coverage binary gives the same
checksums. `coverage.txt` is in each directory; the lines-run column is extra lines executed over `scm-bomex`
(gal9 BOMEX, what the port does now), counted file by file (so it is rough), without generated `_psy` files and namelist readers.

| test | runs? | steps x dt | checksums repeat | physics added beyond BOMEX (rough extra executed lines) |
|---|---|---|---|---|
| gal10_cbl_dry | yes (3 s) | 48 x 600 | yes | no convection/cloud/microphysics/radiation, no forcing, dry BL with `specified_scalars` fluxes, u initial from a kernel (+43) |
| gal10_bomex | yes | 72 x 1200 | yes | gal10 options on BOMEX: more of LSP ice (`lsp_deposition`, `lsp_fall`, `lsp_tidy`), convection tails (+200) |
| llcs | yes | 48 x 1200 | yes | Lambert-Lewis convection `llcs` + `conv_ll` kernel, no cloud scheme (+450) |
| rad_gas | yes | 288 x 3600 | yes | SOCRATES radiation only (surface/BL/cloud off): `read_spectrum`, `radiance_calc`, `solve_band_k_eqv_scl`, `def_spectrum`, `socrates_set_*`, LW/SW kernels, gas mixing ratios (+5500: radiance_core 3260, interface_core 1100, algorithm/kernel 880, illumination 225) |
| gal10_sahara | yes | 36 x 900 | yes | radiation + JULES surface albedo/tile radiation (`sw_rad_tile`, `Jin11_osa`, land and sea-ice-surface albedo; +720 over rad_gas), no clouds, no convection |
| gal10_seaice | yes | 56 x 900 | yes | rad + methane oxidation (`methox`); sea ice itself adds almost nothing new (+70 over sahara) |
| gal10_comp_tran_ref | yes | 216 x 1200 | yes | clouds in radiation (MCICA: `mcica_*`, `socrates_set_cld*`, `socrates_cloud_gen`, ice optics), `bm_cld`, vertical-advection forcing (+1500 over rad_gas+sahara) |
| gal10_toga | yes (25 s) | 1368 x 1200 | yes | spectral (USSP) gravity wave drag (`gw_ussp*`, +250), downdraughts and mid-level convection (`dd_all_call`, `mid_conv`; +270) (+850) |
| gal10_gabls4 | yes (40 s) | 2160 x 60 | yes | JULES extra: snow layers, hydrology, rivers, fire, ECOSSE soil, water resources (`jules_extra_kernel`; +2150, mostly jules/control and jules/science), LW rad tile |
| gal10_dice2 | yes | 432 x 600 | yes | orographic drag (`gw_wave`, `gw_block`, `gw_setup`; +640), soil heat/hydrology, wetland methane (+1400) |
| gal10_snow | yes | 432 x 600 | yes | dice2 plus a snow initial state: only snow albedo changes (+35 over dice2) |
| ral4_urban2t | yes | 432 x 600 | yes | RAL4: CASIM microphysics (`micro_main`, `mphys_*`, `sedimentation`, +2460), bimodal cloud (`bm_*`), `sw_inc`/`lw_inc` radiation increments, 2-tile urban (+3450 in total) |
| ral4_moruses | yes | 432 x 600 | yes | urban2t plus MORUSES urban canyon (`canyonalb`, `get_us`, `urbanz0`, `urbanemis`; +280) |
| ral4_constrain | yes | 56 x 900 | yes | CASIM tails (ice accretion, melting, deposition, riming) and mixed overlap in radiation (`overlap_coupled`, `solver_mix_direct_hogan`, `mix_column`; +1100) |
| coma9_bomex | yes | 72 x 1200 | yes | CoMorph convection (`conv_comorph_kernel`, `comorph_ctl`, `conv_sweep_ctl`, closure, genesis, parcels; +6300), modified graupel in LSP, `precfrac`, new PC2 options (+7400) |
| coma9_toga | yes (45 s) | 1368 x 1200 | yes | coma9 plus radiation and spectral GWD; CoMorph melting/ice (+650 over coma9_bomex) |
| comorph_dev_bomex | yes | 72 x 1200 | yes | coma9 plus Smagorinsky 3D diffusion (`smagorinsky_*`, `diffusion_*_flux`, +450), more PC2/BM options (+550 over coma9_bomex) |
| comorph_dev_toga | yes (50 s) | 1368 x 1200 | yes | the above with radiation; CoMorph melt toggle, LSP riming/melting (+240) |
| ukca_land | **no** | 432 x 600 (crun 2) | - | UKCA/RADAER aerosol and chemistry; stops reading `lut/nml_ac_lw` |

`ukca_land` needs the RADAER look-up tables (`$BIG_DATA_DIR/um_aux/UKCA/radaer/ga7_1`, the `lut` directory) and the
precalculated spectral files (`um_aux/spectral/ga7_1`, `precalc`). They are Met Office internal data; I found them in neither the UKCA nor
the socrates repository. (`ukca_sea`, not in this group, needs the same.) The task also has `crun: 2`, which runs
the 432 steps as two restarted segments.

**Suggested port order** (a greedy order on new executed lines; each step adds the code the previous ones did not run):
1. `gal10_cbl_dry` (+43) and `gal10_bomex` (+200): gal10 options only, ports the section-off paths.
2. `llcs` (+450): one convection scheme.
3. `rad_gas` (+5500): all of SOCRATES' clear-sky machinery, with nothing else in the way; then
   `gal10_sahara` (+720, JULES albedo into the radiation) and `gal10_seaice` (+70, methane oxidation).
4. `gal10_comp_tran_ref` (+1500): clouds in the radiation (MCICA).
5. `gal10_toga` (+850): downdraughts, mid-level convection, spectral GWD, with 1368 steps for drift.
6. `gal10_dice2` (+1400, orographic drag, soil) then `gal10_snow` (+35); `gal10_gabls4` (+2150, JULES snow/hydrology;
   2160 steps at 60 s).
7. `ral4_urban2t` (+3450, CASIM), `ral4_moruses` (+280), `ral4_constrain` (+1100).
8. `coma9_bomex` (+7400, CoMorph, the biggest block), then `coma9_toga` (+650), `comorph_dev_bomex` (+550),
   `comorph_dev_toga` (+240).
9. `ukca_land` only if the RADAER data can be had.

The gcov data in `working-coverage` holds `scm-bomex` (the last coverage run was `scm-bomex`; its `coverage.txt`
re-derived identically). Per-case counts include only lines gcov can see; OpenMP regions give no counts.

## Status (2026-12-04, night) — radiation solvers landed; lw_mts/sw_mts ported
- `lw`/`sw`/`socrates/*` are now IN the linked `lfric_physics` build
  (`LFRIC_PHYSICS_EXCLUDE` empty); `kcap_lw_rad_gas` + `kcap_sw_rad_gas` pass.
  Fixed the kcap test-gen glob (`${k}_[_.][0-9]*`) that invented bogus `kcap_lw_bomex`.
- New `lw_mts` + `sw_mts` (model-timestep flux corrections) ported, bit for bit on
  rad_gas/sahara/comp_tran/seaice/toga; `bones` (grey + solar paths) ported.
- `profile_interp` comp_tran 34/34 (was 31 failing). `SOC_FORCE_NOSCAT` removed.
  (This entry also said the `SOC_*` debug hooks were stripped; they were not:
  `SOC_T0_STEPS`/`SOC_DUMP` stayed in `lw.cpp`, `sw.cpp` and `f2c_soc.py` until 2026-12-06.)
- **Next:** finish `socrates_init` (droplet_effective_radius=liu, non-flat orography),
  then wire the radiation algorithm into the step for the tiled-surface cases and
  `rad_gas` end-to-end (`regression_atm_scm_rad_gas`).

## Status (2026-12-04, late night) — suite 100% green with radiation
`ctest --preset release` = **280/280** with SOCRATES + `lw`/`sw`/`lw_mts`/`sw_mts`
linked in (new kernels `lw_mts`/`sw_mts` bit-for-bit on all 5 cases that capture
them). `socrates_init` droplet_effective_radius=liu and non-flat orography now
ported (completes on sahara). Next radiation blockers: `augment_channel` (MCICA /
augment radiance, lines 370-387) for the tiled/mcica solvers, then wire the
radiation algorithm into the step for `regression_atm_scm_rad_gas`.

## Status (2026-12-05, overnight) — conv_ll + many kernels bit-for-bit
Newly bit-for-bit this session (verified on captures): conv_ll (llcs), process_urban,
casim_ice_act, casim_activate, lsp_precfrac_checks, lw_mts, sw_mts, lw (rad_gas, sahara,
seaice only), sw (rad_gas, seaice only) (+ earlier
bl_exp, methox, profile_interp). f2c.py gained whole-array/elemental + sum/maxval/minval.
Two runner rules learned: set nlsizes model_levels; per-column kernels loop
undf/(nlayers+1) cells. Remaining kernels (bm, spectral_gwd, casim, conv_comorph,
lw_inc/sw_inc) need derived-type f2c support + atm_fields_bounds infrastructure — see
handoff.

## Status (2026-12-06) — check of the 12-04/05 work
Re-checked by running every kernel with a runner against every captured case
(555 kernel x case pairs; ctest covers only some of them):
- `ctest --preset release` 289/289 on a clean build; `kcap_main.cpp` unchanged; captures
  all dated 12-03 (none regenerated).
- 450/555 pairs bit for bit. All 105 failing pairs also fail at the 12-03 commit
  `8d781d1` (no regressions). 100 of them stop with an exception (mostly "not ported",
  plus 6 `ice_width`/3 `mp_dz_scal` namelist gaps and 5 arguments missing from a capture);
  5 run and give wrong values: `bl_exp` on gal10_dice2, gal10_gabls4, gal10_snow, llcs and
  `mphys_turb_gen` on gal10_snow.
- Radiation per case: `lw_mts`/`sw_mts` pass everywhere they are captured. `lw` passes
  rad_gas, gal10_sahara, gal10_seaice; `sw` passes rad_gas, gal10_seaice. Every other
  `lw`/`sw` case throws (`augment_channel`, `set_control`, `l_inc_radstep`, surface tiles).
- The `SOC_T0_STEPS`/`SOC_DUMP` debug hooks are now removed; the f2c tools and
  `reference/scripts/env.sh` find the repo from their own location instead of a home path.
  `f2c_soc.py` now needs `SOC_ANNOTATE` set: the per-case coverage script it used lived
  in /tmp and is gone, so it must be recreated before radiation code is regenerated.

## Status (2026-12-06, day) — kernel-level port at 534/558
`tools/kcap_matrix.sh` (every kernel x every captured case): **534/558 bit for bit**. Left:
- **CoMorph**: the `conv_comorph` kernel isn't ported. Its generated code is in `src/physics/comorph`, excluded from
  the build. This is the biggest piece left (coma9_*, comorph_dev_*).
- **JULES land**:
  - `jules_exp` gives wrong values on gal10_dice2/snow (calls 1-3, columns 3-4; suspect `raero`), and urban
    (`l_urban2t`, MORUSES) throws.
  - `jules_imp` land and `jules_extra` are not started.
- **CASIM**: wrong values on ral4_constrain from call 2.
- **Bimodal cloud `bm_ctl`** in `bl_imp2`: ral4_*.
- **comorph_dev BL**: `l_converge_ga` (ex_flux_tq), `pc2_homog_g_method rev`, Smagorinsky in `bl_imp_du`.
- **Kernels not started**: `bm`, `spectral_gwd`, `lw_inc`/`sw_inc`.
- **Integration**: only the BOMEX cases and gal10_bomex run through the port's step. Every other case still has to
  be wired (INTEGRATION_BRIEF.md) once its kernels pass.
