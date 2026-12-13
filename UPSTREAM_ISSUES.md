# Possible defects in the Fortran LFRic atmosphere model

Problems in the original Fortran (LFRic core, LFRic apps, UM physics, JULES, CASIM, UKCA, SOCRATES) found while
porting it to C++. They are collected here to be passed to the Met Office **anonymously**, so this file names no
person, account, machine or home directory. Keep it that way when adding entries. Whoever sends it does so
themselves, by their own route, not from this machine's logged-in GitHub account.

The port copies the Fortran's behaviour exactly, defects included, so that it stays bit for bit. An entry here is a
note about the Fortran, not a change to the port.

Paths are relative to the source trees at the commits pinned in `ATM_PLAN.md`:
- `core/` is lfric_core;
- `apps/` is lfric_apps;
- `um/` is `apps/science/physics_schemes/source`;
- `jules/`, `casim/` and `ukca/` are those libraries as built into lfric_atm.

Line numbers are approximate. "JOURNAL" points to this repository's `JOURNAL.md`, where the evidence is recorded.

**Status**
- **Confirmed:** the defect is in the code and its effect was shown by a run.
- **Confirmed (code):** the defect is plainly in the code, but its effect hasn't been shown, or there is none in
  the configurations run here.
- **Likely:** the code reads as a defect, but it may be intended.
- **Unconfirmed:** may be an artefact of the porting tools.

---

## Defects that change results

| # | Status | Where | What |
|---|---|---|---|
| 1 | Confirmed | `apps/applications/simple_diffusion/example/mesh_C24.nc`; `core` global mesh / `init_chi_transforms` | The shipped mesh lacks `equatorial_latitude`. The value stays at the missing-data marker, is converted from degrees to radians, and then no longer equals the marker, so the check meant to catch it passes. In native coordinates the mesh is stretched by a factor of 4.33, and the run overflows at step 220 of 300. With a regenerated mesh it is stable. **Fix:** check for the marker before converting units, and regenerate the example mesh. JOURNAL Stage 3, Finding 1. |
| 8 | Confirmed | `gravity_wave` shipped example namelist | `pert_centre` is omitted. LFRic neither defaults nor rejects it, so the perturbation is centred at the missing-data marker, -1073741824 degrees (296 °E), instead of 120 °E. Same pattern as #1: a missing input passes through as a large number. JOURNAL Finding 8. |
| 9 | Likely | `apps/.../rk_alg_timestep_mod` | The "ssp4" Runge-Kutta scheme does not combine its stages. `bundle_axpy(ak(stage,stages), rhs_prediction(:,stage), ...)` indexes the tendency by `stage`, not `stages`, so each stage uses its own tendency times the row sum of weights. The stored earlier tendencies are never used. Explicit RK option only. JOURNAL Finding 9. |
| 15 | Confirmed (code) | `compute_si_operators_common` | `qr` (`nqp_exact` = order + 3) is replaced inside the multigrid level loop by an order + 2 rule "for the topological operators" and never restored. So every level but the finest integrates the projected equation of state with the lower-order rule. JOURNAL Finding 15. |
| 16 | Confirmed (code) | Earth-like and hot-Jupiter theta forcing kernels | `strat_loc = minloc(...)` is one-based but is added to `map_wth(1)` as a zero-based offset. So `exner_strat` is taken one level above the level nearest `Z_STRAT`. JOURNAL Finding 16. |
| 17 | Confirmed | `compute_si_operators_common`, `sample_field_kernel` | Above lowest order, Exner on Wtheta is formed with the nodal multiplicity where `sample_field_kernel` expects its reciprocal. A level shared by two layers gets twice the sum of the two values instead of their mean. It feeds `q22` and `q2t`. JOURNAL Finding 17. |
| 20 | Confirmed | `core` BiCGStab solver | The convergence test is inside the `monitor_convergence` branch, so an unmonitored solve always runs `max_iter` iterations. Once the residual is exactly zero it divides 0 by 0. `straka_200m-alt1` (unmonitored, 400 iterations, default 32-bit solver) gives NaN from the first step; it converges in about 49 iterations when monitored. JOURNAL Finding 20. |
| 23 | Confirmed (code) | `jules/.../Jin11_osa_mod` | The wavelength table `wl_bw` ends `... 780.0, 790.0, 00.0, 5000.0`: `800.0` has lost its 8. Linear interpolation then runs over a non-monotonic table, so the Jin et al. (2011) sea-surface albedo is wrong between 790 nm and 5000 nm. JOURNAL Finding 23. |
| N1 | Likely | `apps/applications/lfric_atm/algorithm/bl_imp_alg_mod.x90` ~456–505 | `wspd10m` is described as "needed for coupling and ukca", and its own condition lists `glomap_mode_ukca`, `glomap_mode_dust_and_clim` and `l_esm_couple`. But it is nested inside `if (use_xios_io .and. outer == outer_iterations)`. `init_surface_fields_alg` sets it to 0, so with XIOS output off, UKCA (`u_scalar_10m`) and the coupler see zero wind. **Not verified:** no Fortran run with XIOS off. In dust_and_clim, UKCA's outputs were unchanged with zero wind, so the effect is probably on `glomap_mode='ukca'` wind-driven emissions and on coupled runs. **Fix:** compute it outside the XIOS condition when UKCA or coupling needs it. |
| N2 | Confirmed (code) | `jules/.../hydrol_jls_mod` ~959 | With a single soil tile, `sub_surf_roff_gb(:) = sub_surf_roff_soilt(:,m)` copies every land point. `sub_surf_roff_soilt` is set only at soil points, so land-ice points get an unset value: NaN in a debug build, garbage otherwise. It shows in the `sub_surface_runoff` output. The `soil_pts == 0` branch writes 0 there instead. Related: `top_crit_soilt` is also unset at non-soil points. JOURNAL 2026-12-09 (threading notes on jules_extra). |
| N3 | Confirmed (code) | `casim/micro_main.F90` ~749–765 | On columns where no process runs, the aerosol tendencies `da1..da17` are zeroed, except `da8` (`i_am5`), which is missing from the list. So `daerofields(:, i_am5, ...)` keeps a stale value. Only matters with prognostic aerosol that includes `i_am5`. Effect not measured. |
| N14 | Confirmed | `apps/.../stochastic_physics_config_mod` (`stph_spectral_dim`), `kernel/stph/get_Pnm_star_kernel_mod`, `physics_constants_mod::get_Pnm_star` | The spherical-harmonic table `Pnm_star` is a multidata W3 field with `stph_spectral_dim = (n_max+1)(n_max+2)/2 - 1` values per cell. The kernel writes `P(0,0)` at offset 0 and the highest mode `P(n_max,n_max)` at offset `n_max(n_max+3)/2`, one more than that, so it needs one more value per cell. Each cell's `P(n_max,n_max)` lands on the next cell's `P(0,0)`, and the cells run in order, so every owned cell except the last ends up with `P(n_max,n_max) = 1/sqrt(4 pi)` instead of its true value. The last owned cell writes one value past the end of the array (one rank) or into the first halo cell's slot (several ranks), and keeps its own value. SPT and SKEB both use the mode in `spectral_2_cs`, so the forcing pattern's highest sectoral wavenumber is wrong everywhere, and which cell escapes depends on the decomposition. Shown in the captured `Pnm_star` of case `glob-gal10-stph`: offset 275 of every cell holds 0.28209479177387814. The same case run on 1 and on 6 ranks gives different checksums after 4 steps (rho, theta, u and the moisture all differ), so the result depends on the number of processes. **Fix:** make `stph_spectral_dim` `(n_max+1)(n_max+2)/2` (that is, count `n = 0`). |
| N21 | Likely | `apps/.../algorithm/stph_rp_main_alg_mod.x90` (leaf area index) | On each call the leaf area index is divided by the multiplier from the previous random value and multiplied by the new one. On the first call the field has never been multiplied, but it is still divided by the multiplier from `stph_rp_init_alg`'s random value. So the unperturbed LAI is never recovered: after the first call it is LAI x (new / initial multiplier) rather than LAI x new. **Fix:** use a previous multiplier of 1 on the first call. Found porting case `lam-ral4_ens-seuk`. |

## Defects in diagnostics, error handling or memory

| # | Status | Where | What |
|---|---|---|---|
| 18 | Confirmed | transport Lipschitz diagnostic | Above lowest order, the lowest-order finite-volume divergence is applied to order-1 fields. It writes one of each cell's eight W3 dofs, and the logged min/max come from the other seven, which are uninitialised. The logged numbers can't be reproduced. JOURNAL Finding 18. |
| 21 | Confirmed | `um/.../bl_exp_kernel` / `alloc_bl_expl` | `bl_diag%l_weight1d = .true.` is set, then `alloc_bl_expl` resets it from STASH and allocates `weight1d(1,1)`. The kernel then reads `weight1d(i,2)` for every column, past the end of the array. lfric_atm is built with bounds checking off, so it goes unnoticed. Only the `bl_weight_1dbl` diagnostic is affected. JOURNAL Finding 21. |
| 22 | Confirmed | `rad_tile_alg`, `socrates_init_mod` | With radiation off, `n_lw_band` is never set, but `rad_tile_alg` still sizes `tile_lw_albedo` with `n_lw_band * n_surf_tile` values per cell. In a debug build that is 31173 bands per tile: 11 GB in one global case, so the Fortran needs about 38 GB on one rank. JOURNAL Finding 22 and 2026-12-10. |
| N4 | Confirmed (code) | `casim/activation.F90` ~391–401 | The diagnostics read `dnccn_all(2)` and `aerophys%N(1:2)` whatever the number of aerosol modes. With fixed-number activation (`aero_index%nccn = 0`) those arrays have fewer elements, so the reads are out of bounds. With `activate_in_cloud == 2`, `smax = smax_act` copies a value that only the aerosol-based options set. The `ait_cdnc`/`accum_cdnc` outputs also hold `tau` and `smax_cloud`, which may be deliberate. Diagnostics only. |
| N5 | Confirmed (code) | `jules/.../urbanz0.F90` ~150–163 | On the error path ("wrong calling of resistance network"), and when called for a tile that is neither roof nor canyon, the routine prints a message and returns without setting its `INTENT(OUT)` argument `zth`, so the run carries on with an undefined roughness length. It should either set `zth` or stop. |
| N6 | Confirmed (code) | `um/large_scale_precipitation/lsp_tidy.F90` ~299–308 | Without prognostic precipitation fraction, `rainfrac(i)` is set to zero and then `rftransfer(i) = rftransfer(i) - rainfrac(i) * one_over_tsi`, so the transfer update is always zero. The old `rainfrac` was presumably meant. Whether `rftransfer` feeds anything but diagnostics hasn't been checked. |
| N7 | Unconfirmed | `jules_exp` stencil dofmap (case `glob-gal10-glomap`) | In the Fortran's argument capture some stencil dofmap entries are 2141192192, which looks unset; the port has 0. This may be the capture tool reading past the part of the stencil that is used. Check before reporting. |

## Latent defects (no effect in the configurations run)

| # | Status | Where | What |
|---|---|---|---|
| 7 | Confirmed (code) | `gw_pressure_precon_alg_mod` | The logical `extend_mesh` is passed to the W3 mass-matrix kernel without ever being set; the sister module sets it to `.false.`. No change in results was measurable, because only det J is used and it is rounded to 32 bits. JOURNAL Finding 7. |
| 13 | Confirmed (code) | `analytic_orography_spherical_native` | `chi_3 + domain_surface` is passed to `chi2llr`, which adds the radius itself, so the radius is added twice. Only longitude and latitude are used, so nothing is visible except the last bits of the angles. JOURNAL Finding 13. |
| 14 | Confirmed (code) | `initial_u_code` | On the sphere every wind profile gets `(u0, sbr_angle_lat, sbr_angle_lon)`, so `constant_uv`'s northward wind is `sbr_angle_lat` and `v0` is ignored. The Met Office test sets them all to zero. JOURNAL Finding 14. |
| 19 | Confirmed (code) | geostrophic forcing | `du_forcing` is handed to `set_wind`, which zeroes its output, so an earlier `wind_forcing` or `wind_relaxation` increment would be lost. No shipped configuration combines them. JOURNAL Finding 19. |
| N8 | Confirmed (code) | `casim/aerosol_routines.F90` ~101 | `allocate_aerosol` has `if (present(initphys)) aerochem(k)=initchem`: it tests the wrong optional argument. With only `initphys` present it reads an absent argument; with only `initchem` present it ignores it. No current caller passes either. |
| N9 | Confirmed (code) | `casim/mphys_switches.F90` ~791 | `thresh_tidy(i_m3g)` (graupel third moment) is computed from `qs_tidy`/`ns_tidy` (snow) instead of `qg_tidy`/`ng_tidy`. A copy-paste slip; the default values are equal, so no effect unless they are changed. |
| N10 | Confirmed (code) | `um/boundary_layer/excf_nl_9c.F90` ~1312 | `do ii = pdims%j_start, pdims%i_end, ...` uses `j_start` where every other loop uses `i_start`. Harmless while both are 1. |
| N11 | Confirmed (code) | `apps/.../support/um_physics_init_mod.f90` ~1062 | With CoMorph, the integers `cldbase_opt_dp` and `cldbase_opt_sh` are set to `rmdi` (the real missing-data value, -1073741824 as an integer) instead of `imdi`. Any test against `imdi` then fails. |
| N12 | Confirmed (code) | `apps/.../kernel/jules_imp_kernel_mod.f90` ~557, 826–848, 1273 | `ssi_pts`, `sice_pts` and `sea_pts` are set only when `loop == 1`, but are passed to `surf_couple_implicit` on both loops. They are unset on the second. The second stage (`l_correct`) of `jules_ssi_sf_implicit` doesn't read them, so no effect was found. |
| N13 | Likely | `apps/.../large_scale_precipitation/CASIM/aerosol_extract_convert_mod.f90` ~445–480 | The hygroscopicity is set to `rmdi` where the mode is empty, but the Aitken test is on the mode's volume while the accumulation and coarse tests are on the unnormalised hygroscopicity itself (`abs(AccumSolBk) < epsilon`). The two thresholds differ by orders of magnitude, so an accumulation or coarse mode with a small but real mass gets `Bk = rmdi` (about -1.07e9) where an Aitken mode would get a value. CASIM's `examine_aerosol` then takes that as the mode's hygroscopicity whenever its number and mass pass the tidy thresholds, and `AbdulRazzakGhan2000` takes `sqrt(Bk)`. The UM-side `examine_ukca_aerosol_column` uses `volume > 0` for all modes and sets 0, not `rmdi`. Not shown to change results in the glob-gal10-casim-ukca run. |
| N15 | Confirmed (code) | `apps/.../algorithm/spt_main_alg_mod.x90` (`spt_moisture_conservation_kernel_type` invoke) | The invoke passes `(dmv_spt, mv, dz_wth, rho_in_wth, ...)`, but the kernel and its metadata declare `(dmv, mv, rho_wth, dz_wth, ...)`, so the kernel's `rho_wth` is the layer depth and its `dz_wth` is the density. They are only multiplied together, so the results differ just in rounding (the products are formed `dz*mv*rho` instead of `rho*mv*dz`). Harmless today, but a trap for anyone who changes the kernel. Found in case `glob-gal10-stph`. **Fix:** swap the two actual arguments. |
| N16 | Confirmed (code and run) | `lfric_core global_mesh_mod.F90` ~378–383 with `sci_chi_transform_mod.F90` ~93–102 | A lon-lat mesh in degrees has its `north_pole`, `null_island` and `equatorial_latitude` converted to radians on reading, including when they hold the missing-data value `rmdi`. `init_chi_transforms` then fails to recognise the missing value (`abs(equator_latitude - rmdi) < EPS` tests the unconverted value) and sets `to_stretch = abs(equator_latitude) > EPS`, which is true. The run log of the rotated-pole SE-UK limited area (`mesh_seuk_MG`, which has no equatorial latitude) shows "Stretching to equator latitude = -0.18740E+08" (rmdi in radians) and a Schmidt stretch factor computed from `sin` of it. No effect found there: the stretch is applied only on the cubed-sphere branches, and a limited area uses the lon-lat branch. A mesh in degrees that lacks the attribute and takes a cubed-sphere branch would be stretched by a meaningless factor (not verified: the global meshes used here set it). **Fix:** convert only values that are not `rmdi`, or test for `rmdi` before converting. Found in case `lam-ral4-seuk`. |
| N17 | Likely | `apps/.../algorithm/timestepping/tr_bdf2_timestep_alg_mod.x90` ~1456–1463 | With `blend_frequency = 'outer'` the BDF2 stage blends the LBCs when `inner == inner_iterations_bdf2(outer_iterations)`, the last outer iteration's count, at every outer iteration. The semi-implicit stepper tests `inner == inner_iterations_si(outer)`, the current outer iteration's count. When the counts differ between outer iterations (as `inner_iterations_tr=2,1` shows they may), TR-BDF2 blends at the wrong inner iteration or not at all in some outer iterations. No effect when every outer iteration has the same count (`inner_iterations_bdf2=1,1` in `tr_bdf2_big_ral`) or with `blend_frequency='inner'`. The TR stage never blends, which may be intended. **Fix:** test `inner_iterations_bdf2(outer)`. Found porting case `lam-ral4-tr_bdf2-seuk`. |
| N18 | Confirmed (code) | `um/.../stochastic_physics/stochastic_physics_run_mod.F90`, `apps/.../support/um_physics_init_mod.f90` ~1966–2015, `um/.../large_scale_precipitation/lspcon-lspcon3c.F90` ~489–493 | With `use_random_parameters`, `um_physics_init` sets most of the random-parameter arrays from the namelist but never `x1r_rp` or `zhloc_depth_fac_rp`, which keep their default `rmdi` (-1073741824). The RP2b scheme then sets `x1r = x1r_rp(rp_idx)` in `lspcon`, so every microphysics constant built from the rain size distribution's `x1r` (`constp(33)`, `(42)`, `(46)`, `(49)`, `(50)` and others) is computed from the missing-data marker. `bdy_expl2` would likewise set `zhloc_depth_fac = rmdi` with `l_fix_dyndiag`. **Fix:** set both from the namelist (or leave `x1r` and `zhloc_depth_fac` alone when no perturbation is configured). In `lam-ral4_ens-seuk` the constants built from `x1r` turn out not to be used (the run is unchanged whether `x1r` is overwritten or not), so the effect there is nil; it would matter wherever those rain constants are used. Found porting case `lam-ral4_ens-seuk`. |
| N19 | Likely | `apps/.../algorithm/stph_rp_main_alg_mod.x90` (end), `um/.../boundary_layer/excf_nl_9c.F90` ~738–757 | `stph_rp_main_alg` stores each perturbed value with whole-array assignments such as `a_ent_1_rp = rp_bl_a_ent_1_pert`. These arrays hold (min, value, max), so all three entries become the perturbed value. `excf_nl_9c` then reads `a_ent_1_rp(rp_min_idx)` and `a_ent_1_rp(rp_max_idx)` to scale `a_ent_shr` across the range. Once the scheme has run they are equal, so the extended `a_ent_shr` range is never used and `a_ent_shr = a_ent_shr_rp * a_ent_1 / 0.23` always. **Fix:** assign only `(rp_idx)`. Found porting case `lam-ral4_ens-seuk`. |
| N20 | Confirmed (code) | `apps/.../algorithm/stph_rp_main_alg_mod.x90` | `rp_mp_ndrop_surf_pert` is set only `if (droplet_tpr)`, but `ndrop_surf_rp = rp_mp_ndrop_surf_pert` is done unconditionally, so without `droplet_tpr` an undefined local is stored (and `casim_activate_kernel` reads `ndrop_surf_rp(rp_idx)` whenever `l_rp2`). **Fix:** guard the assignment. Found porting case `lam-ral4_ens-seuk`. |
| N21 | Likely | `apps/.../algorithm/init_chemistry_fields_alg_mod.x90` ~280–300, `driver/create_physics_prognostics_mod.F90` (the `emiss_*` chemistry fields) | When no start dump or ancillary provides them, the StratTrop tracers get fixed values ("for SCM testing or when no values are provided by the initial dump") and the GLOMAP emissions get defaults, but the twelve StratTrop emission fields (`emiss_c2h6`, `emiss_c3h8`, `emiss_c5h8`, `emiss_ch4`, `emiss_co`, `emiss_hcho`, `emiss_me2co`, `emiss_mecho`, `emiss_meoh`, `emiss_nh3`, `emiss_no`, `emiss_no_aircrft`) are set only by the ancillary and dump readers. An analytic start with StratTrop then reads uninitialised memory: a run of `glob-gal10-strattrop` (gal10-ukca with `chem_scheme='strattrop'` and prescribed photolysis) stopped with SIGFPE in `ukca_set_emission` (`ukca_emiss_api_mod` ~556) on the first chemistry step. **Fix:** set them (e.g. to 0) with the other defaults. Found probing case `glob-gal10-strattrop`. |

## Observations about reproducibility (not defects)

These explain why answers vary between machines, compilers and decompositions. They may be useful to the Met
Office, but they aren't bugs:
- **#2, #6, #10:** gfortran's `MATMUL` fuses multiply and add depending on the CPU. Its summation order depends on
  precision, length and call form, and for two matrices it varies with the element's position.
- **#3:** `calc_dA_at_w2` depends on cell order when neighbouring cells disagree about a shared face.
- **#4:** the published `gravity_wave` checksums are reproduced here to about 9 digits.
- **#5:** the solvers default to 32-bit (`R_SOLVER_PRECISION ?= 32`).
- **#11:** three differently factored formulas for the cubed-sphere Jacobian.
- **#12:** annexed dofs on partition edges have two copies that differ in the last bit and are never reconciled.
- The Fortran's own 1-rank and 4-rank checksums differ (in the 5th digit of u in `bip_rce`).

## Checked and not defects

Reported as possible bugs during the port (some by helper agents) and refuted on checking the source:
- **`mphys_turb_gen` mixing columns:** `um_sizes_init` resets the bounds first.
- **`z0_soil` read uninitialised in `nvg_sparm`:** the line writes it.
- **`q10_soil`/`kaps` left at `rmdi`:** `jules_physics_init` sets both unconditionally.
- **`bm_ctl` given `qcf_total` as `qcf`:** total ice appears intended.
- **CASIM `kgraup` uninitialised:** `setup_reflec_constants` sets it.
- **`helmholtz_operator` reading cell 0:** the Fortran skips missing neighbours through `smap_w2_sizes`.
- **SOCRATES `set_orbit` defaults:** the orbital elements don't affect `solang`.

Also not reported, because the Met Office already flags it in the code: the UKV drainage-flow behaviour in the
boundary layer (`sg_shear_enh_lambda`, lambdah not enhanced as in `ex_coef`).

## How to add an entry

When a Fortran problem turns up during porting, add it here at once, even if it is only suspected. Give the
place, what happens, the evidence, what isn't verified, and a status. Treat a helper agent's "Fortran bug" as a
hypothesis until it has been checked in the source. Leave out anything that identifies who found it.
