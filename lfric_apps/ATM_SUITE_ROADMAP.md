# lfric_atm rose-stem suite: porting roadmap

Goal: the whole of lfric_atm in C++, taking the Met Office rose-stem suite
(`reference/src/lfric_apps/rose-stem`, task list `site/common/lfric_atm/tasks_lfric_atm.cylc`) as the
list of configurations to cover. The suite has 102 lfric_atm tasks; many are the same science at other
resolutions, thread counts or node counts, so they come down to about 45 distinct configurations.

Each configuration needs, in order: (1) inputs that exist locally, (2) a Fortran reference run on this
machine (the suite's own KGO checksums come from Met Office compilers and machines, so they cannot be
matched bit-for-bit), (3) the port running it to the end, and (4) the port matching the reference.

Survey of 2026-12-10: each configuration generated with `make_rose_stem_atm_case.py <task> <dir> 1`
and run for one time step with `reference/scripts/probe_port_case.sh`. The global ones that start from
Met Office data are switched to an analytic start by `reference/scripts/make_analytic_atm_case.sh`
(the `no_aerosol` opt, no ancillaries or orography, a US Standard Atmosphere temperature profile up to 90 km;
the 40 km profile of `make_glob_cases.sh` loses all its pressure below an 80 km top, which the Fortran
also fails on); that shows what the port refuses beyond the data. "Ran" means one step ran, not that it
matches anything yet. Runs that need several ranks (the extended mesh of `mol`) are probed with
`NP=6 probe_port_case.sh`.

## Inputs: what is and is not available here

- Available: the rose-stem apps and opts, the mesh generators (any `BiP*`/`C*` mesh can be made),
  SOCRATES `ga9` spectra, XIOS metadata.
- Not available (Met Office `$BIG_DATA_DIR`): start dumps, ancillaries (orography, land, soil,
  vegetation, ozone, SST/sea ice, aerosol climatologies, UKCA emissions and oxidants, CMIP6 volcanic),
  the radiation-aerosol tables (`um_aux/UKCA/radaer/ga7_1`, `um_aux/spectral/ga7_1`), LBC files from
  um2lfric, DA checkpoint dumps. Supplied since (2026-12-14, git-ignored in `reference/data-incoming/`): the
  radiation-aerosol tables and FastJX data, the suite's C12 L70 start dump `nwp-gal9_N320L70_C12L70.nc`, and two
  older basic-gagl C12 L38 dumps; the C12 ancillaries (`ancils/basic-gal/yak/C12`) are still missing.
- Not in the checkout but possibly obtainable: the `socrates-spectral` repository (exoplanet spectra
  `gj1214b`, `hd209458b`, `thai`).

So only the configurations with an analytic start and no ancillaries can be run exactly as the suite
runs them. The rest can be run with an analytic start and no ancillaries, which exercises their
dynamics and physics options but not the data paths.

## Tier A: runnable as the suite runs them (no Met Office data)

| Configuration | Reference here | Port (one step) |
|---|---|---|
| SCM gal10 bomex, cbl_dry, comp_tran_ref, dice2, gabls4, sahara, seaice, snow, toga; coma9 bomex/toga; comorph_dev bomex/toga; llcs; rad_gas; ral4 constrain/moruses/urban2t | yes (tests) | passes, bit-for-bit |
| scm_gal10_cbl | yes (test `regression_atm_scm_gal10_cbl`) | passes, bit-for-bit |
| scm_gal10_constrain | yes (test `regression_atm_scm_gal10_constrain`) | passes, bit-for-bit |
| scm_ral4_comp_tran_ref | yes (test `regression_atm_scm_ral4_comp_tran_ref`) | passes, bit-for-bit |
| scm_ral4_dice2 | yes (test `regression_atm_scm_ral4_dice2`) | passes, bit-for-bit |
| scm_ukca_land, scm_ukca_sea | yes (tests; RADAER tables supplied 2026-12-14) | as the suite runs them, RADAER on: all 432 steps bit for bit (`atm_scm_ukca_land`, `atm_scm_ukca_sea`, 2026-12-14) |
| scm_hd209458b | yes (test `regression_atm_scm_hd209458b`; ga9 spectra in place of socrates-spectral hd209458b, no diagnostic file) | with the ga9 spectra, all 120 steps bit for bit (2026-12-16) |
| rce-BiP64x64 (radiative-convective equilibrium) | yes (test `regression_atm_bip_rce`, 4 ranks, 2 steps) | passes, bit-for-bit |
| comp_tran_ref_3d_l120-BiP64x64 | yes (test `regression_atm_bip_comp_tran_3d`, 4 ranks, 2 steps) | passes, bit-for-bit |
| camembert_case3_gj1214b-C12 | no (needs socrates-spectral) | stops on the missing spectral file. Its options are ported (2026-12-22, NOT BUILT, NOT TESTED); case `glob-camembert`, with other spectra, is not made yet |
| hd209458b-C24 | yes (test `regression_atm_glob_hd209458b`; ga9 spectra, no diagnostic file, 6 ranks, all 120 steps, ~115 s) | with the ga9 spectra, all 120 steps on 6 ranks as the task runs it, bit for bit (2026-12-16) |
| thai_ben1-C48_MG | no (needs socrates-spectral) | with the ga9 spectra, bit for bit (`regression_atm_glob_thai_isot`, 4 steps, 2026-12-14) |

## Tier B: global, from Met Office data (run here with an analytic start)

| Configuration | Port (one step, analytic start) |
|---|---|
| aquaplanet-C12 | ran (already a test as glob-aqua) |
| nwp_gal10 (C12, C48, C224, short, debug, 1T/2T/4T, 3n, oper, ls_and_jedi, vernier) | **matches the Fortran**: test `regression_atm_glob_gal10_80km` (C12, 24 steps, identical checksums) |
| nwp_gal10_regrav, nwp_gal10-pert (C12) | **match the Fortran**: tests `regression_atm_glob_gal10_regrav`, `regression_atm_glob_gal10_pert` (24 steps) |
| nwp_gal10_coarse_aero (C48) | **matches the Fortran** over 2 steps, but without the aerosol scheme: the port stopped on `coarse_rad_aerosol` with aerosol 'um' until 2026-12-22, so the aerosol mesh was not exercised (see "The aerosol mesh") |
| nwp_coma9-C12, nwp_comorph_tb-C12 | **match the Fortran**: tests `regression_atm_glob_coma9`, `regression_atm_glob_comorph_tb` (24 steps) |
| nwp_comorph_dev-C12 | **matches the Fortran** over 4 steps |
| nwp_gal10_mol | **matches the Fortran on 6 ranks**: test `regression_atm_glob_gal10_mol` (2 steps). 1 rank: "Invalid panel edge", as the Fortran (the extended mesh needs each rank within one panel) |
| nwp_gal10_ragged (C48) | **matches the Fortran** over 2 steps (orographic drag in segments of `gw_segment` columns) |
| nwp_casim | **matches the Fortran**: test `regression_atm_glob_casim` (24 steps) |
| nwp_gal10-tr_bdf2 | **matches the Fortran on 6 ranks**: test `regression_atm_glob_gal10_trbdf2` (C12, 12 steps; XIOS diagnostics off) |
| nwp_gal10-chebyshev | **matches the Fortran**: test `regression_atm_glob_gal10_chebyshev` (24 steps). clim_gal10-chebyshev needs UKCA |
| nwp_gal10_nudging (newtonian, spectral, coarse) | newtonian, spectral and both coarse variants ported, tested on a stand-in ERA5 file (`glob-gal10-nudge-newtonian`, `-spectral`, `-newtonian-coarse`, `-spectral-coarse`: C12 with a C3 multigrid_l2 nudging mesh, 1 rank); also bit for bit on 6 ranks (2026-12-16, `lfric_atm.xios-par`: `glob-gal10-nudge-newtonian-mpi6`, `-spectral-mpi6`, `-newtonian-coarse-mpi6`, `-spectral-coarse-mpi6`, 8 steps); coarse nudging also bit for bit (2026-12-17, 1 rank, 8 steps) with analytic orography on every mesh (`-coarse-orog`; the nudging mesh gets its own heights), and with nudging meshes C4 and C6 on C12 (ratios 3 and 2, `-coarse-r3`, `-coarse-r2`), both methods; and the same three variants on 6 ranks (2026-12-17, `lfric_atm.xios-par`, NetCDF-4 inputs: `-coarse-{orog,r3,r2}-mpi6`, both methods, no port change); coarse nudging with ancillary orography (`orog_init_option 'ancil'`, surface altitude mapped to the nudging mesh) ported 2026-12-20, bit for bit (`glob-gal10-nudge-{newtonian,spectral}-coarse-aorog`; the case sets `stretching_height` to 80000 so the orography reaches the tropopause search, and a build without the assignment fails); still refused: the prime mesh as the nudging mesh with `coarse_nudging` on (the Fortran itself stops: "Identical source and target meshes.") |
| nwp_gc6-C48_MG | **matches the Fortran without the aerosol scheme** (the case has `aerosol='none'`; the task has 'um' with `glomap_mode='climatology'`, refused until 2026-12-22: "The tasks with the GLOMAP climatology") at C24 with sea ice in all five categories: test `regression_atm_glob_gc6` (12 steps; the lake water correction off, since the analytic start has no wet soil and the Fortran divides by zero) |
| nwp_gal10 with GLOMAP dust (glob-gal10-glomap: `aerosol='um'`, `glomap_mode='dust_and_clim'`, analytic start, RADAER off) | **matches** (`regression_atm_glob_gal10_glomap`, 4 steps): bit for bit, and all 270 kernel calls in the model run (UKCA's `aerosol_ukca` and `glomap_aerosol` included) identical to the Fortran's captures |
| nwp_gal10 with full UKCA (glob-gal10-ukca: `glomap_mode='ukca'`, 7-mode GLOMAP, `chem_scheme='offline_ox'`, GC5 emissions, analytic start, RADAER on since 2026-12-14) | **matches** (`regression_atm_glob_gal10_ukca`, 4 steps, and `regression_atm_glob_gal10_ukca_mpi6` on 6 ranks): bit for bit with RADAER on; a 24-step run matches to step 11 and stops at step 12 in the unported `ukca_calcnucrate`. Earlier, with RADAER off, and all 135 kernel calls the port captures in the model run identical to the Fortran's (orographic_drag and profile_interp run without the capture hook) |
| CASIM with full UKCA aerosol (glob-gal10-casim-ukca: the ukca opt with `casim`, `casim_activation='arg'`, `casim_aerosol_option` soluble/insoluble modes, `l_ukca_aerosol`, RADAER on since 2026-12-14) | **matches** (`regression_atm_glob_gal10_casim_ukca`, 4 steps): bit for bit with RADAER on; earlier, with RADAER off, all 138 kernel calls the port captures in the model identical to the Fortran's; `kcap_casim`, `kcap_casim_arg_act`, `kcap_casim_conv_inc` 4 of 4 |
| Stochastic physics (glob-gal10-stph: nwp_gal10 with the climate suites' `lowres_stp` settings, SPT with MSE and moisture conservation, SKEB with the finite-difference options and convective dissipation, at the fast placement) | **matches** on 1 rank (`regression_atm_glob_gal10_stph`, 4 steps) and on 6 ranks against the Fortran on 6 (`regression_atm_glob_gal10_stph_np6`): the two differ from each other (UPSTREAM_ISSUES N14); the 13 stph kernels 4 of 4 on the case's captures. The finite-element SKEB options (`skeb_numerical_dissipation`, `skeb_rot_du`, `skeb_div_du` = 'fe', which no rose-stem configuration uses) match too (2026-12-17, 4 steps): each alone on 1 rank (`glob-gal10-stph-fe-nd`, `-fe-rot`, `-fe-div`), all three on 1 rank (`-fe-all`) and on 6 ranks against the Fortran on 6 (`-fe-all-np6`). Restarts: the random state and spectral arrays are checkpointed and restart bit for bit on 1 rank (2026-12-17, `glob-gal10-stph-ckpt-*`) |
| clim_gal10 (C12, C48, 1T/2T/4T, short), clim_gal10_chem (and tr_bdf2), clim_gc6, clim_casim_ukca | full UKCA (offline_ox, 7-mode GLOMAP) and CASIM's ARG activation from GLOMAP run in the model; these need their start dumps and ancillaries (Tier B), and strattrop chemistry for clim_gal10_chem |
| Checkpoint and restart (glob-gal10, 1 rank, 2026-12-17) | **matches**: checkpoints at steps 4 and 5 bit for bit against the Fortran's (`regression_atm_glob_gal10_ckpt_w4`, `_w5`); restarts from the Fortran's checkpoints to step 8 equal the Fortran restart's log and checksums (`_r4`, `_r5`). Stochastic-physics state (`glob-gal10-stph-ckpt-*`), energy correction and age of air (`glob-gal10-ageenc-ckpt-*`) also match, on 1 rank. The climate case (offline oxidants, aerosol precursors, GLOMAP-UKCA, emissions, radaer diagnostics) matches too, with no port change (`glob-gal10-clim-ckpt-*`, 188 and 215 variables, 2026-12-17). Also matching on 1 rank (2026-12-19): restart from a start dump with fixed and updating ancillaries (`glob-gal10-dump-ancil-ckpt-*`), casim with UKCA (`glob-gal10-casim-ukca-ckpt-*`), StratTrop chemistry (`glob-gal10-dump-strattrop-ckpt-*`, restarts at steps 4 and 5, and a step-6 checkpoint), COSP (`glob-gal10-clim-cosp-ckpt-*`) and the limited area with analytic LBCs and with LBCs from file (`lam-ral4-seuk-ckpt-*`, `lam-ral4-lbcfile-seuk-ckpt-*`, boundary-layer perturbations included). The prognostic murk is checkpointed too (`glob-gal10-dump-ancil-murk-upd-ckpt-{w2,w3}`, header and data bit for bit); restarting a murk run is not possible to compare, because the Fortran's own restart stops with SIGFPE (UPSTREAM_ISSUES N39). Also matching on 6 ranks (2026-12-19, `lfric_atm.xios-par-notrap`): restart from a start dump with ancillaries (`glob-gal10-dump-ancil-ckpt-*-mpi6`), casim with UKCA, StratTrop chemistry and COSP (`-mpi6` forms of the 1-rank cases). Not ported: a restart with murk (N39), COSP with `n_cosp_step` other than 1 (the Fortran fails, UPSTREAM_ISSUES N38), the 6-rank forms of the stochastic-physics, age-of-air, climate (no COSP) and LAM checkpoint cases (1 rank only). 6 ranks (2026-12-18, Fortran `lfric_atm.xios-par-notrap`, run by the owner): checkpoints at steps 4 and 5 bit for bit (`regression_atm_glob_gal10_ckpt_w4_mpi6`, `_w5_mpi6`) and restarts to step 8 equal the Fortran's log and checksums (`_r4_mpi6`, `_r5_mpi6`), with no port change. The Fortran's 6-rank restarts are not reproducible (they differ from its straight run, and from each other): the straight run builds the physics' cell-centre winds from u before its annexed faces are reconciled by a halo exchange (`map_physics_winds` before `split_wind_alg`), a restart from the owners' values; the port reproduces this (JOURNAL.md 2026-12-18) |
| nwp_gal10_da, nwp_gal10_eda, nwp_gal10_eda_jada | need DA checkpoint dumps and JEDI; not probed. `init_option='checkpoint_dump'` is ported (2026-12-22, NOT BUILT, NOT TESTED); cases `glob-gal10-ckptdump` and `-anc` are not made yet |

## Tier C: limited-area (RAL), from Met Office data and LBC files

ral4 (seuk, uk, ukv, melbourne, uk_672; 2T, ens, mixmol, tr_bdf2, ls_and_jedi), ral_dev, 3dte: spherical
rotated LAM meshes with stretching, start dumps, orography from the dump, and LBCs from um2lfric files.
All 13 have `aerosol='um'` with `glomap_mode='climatology'`; every LAM case below ran with `aerosol='none'`, because the port refused that until 2026-12-22
(see "The tasks with the GLOMAP climatology").
Without the LBC files these can only be approximated (analytic LBCs on a generated regional mesh). Done
2026-12-12: ral4 on the rotated-pole seuk_MG mesh with an analytic start and analytic LBCs (`lam-ral4-seuk`,
`-nobl`, `-blpert`): lon-lat coordinates, onion-layer boundaries, native W2 wind transport on the sphere, the
blending-zone overwrites of transport and the physics predictors, and the boundary-layer perturbations. Also
2026-12-12: `lam-ral4-tr_bdf2-seuk` (the TR-BDF2 stepper on a LAM) and `lam-ral_dev-seuk` (`blend_cth_shcu_only`,
Smagorinsky at the end of the step with the UM boundary layer). Method-of-lines transport on a LAM
(`lam-ral4_mixmol-seuk`, with rose-stem's block GCR mixed solver) is bit for bit (2026-12-12). `lam-ral4_ens-seuk` (the random-parameters scheme, RP2b) is
bit for bit. `lam-3dte-seuk` (the HoC boundary layer with Mellor-Yamada level 3 closure, 3D TKE blending with
Smagorinsky, the TKE-based Leonard term, the Smith cloud scheme, advected turbulence fields, McCaul lightning and
blpert) is bit for bit (2026-12-12). LBCs read from file (`um2lfric_file`) are bit for bit on the stand-in file of `lam-ral4-lbcfile-seuk` (2026-12-15). The moist conservation diagnostics are bit for bit (`glob-gal10-cons`,
2026-12-13), also with TR-BDF2. `transport_overwrite_freq='all'` is
bit for bit (2026-12-13). `lam-ral4-2T-seuk` (8 ranks, 2
threads) is bit for bit (2026-12-13). The variable-resolution `lam-ral4-var_seuk` is bit for bit (2026-12-13).

## Order of work

1. ~~Fix the gc6 crash~~ (done 2026-12-10: physics fields on surface tiles and sea-ice categories were sized
   from the captures' tile counts; they now take the run's size of their multidata axis).
2. ~~Extrusions~~ (done 2026-12-10: every UM level set of gungho_extrusion_mod; the physics takes its eta from
   the mesh).
3. ~~`wind_mono_top`~~ (done 2026-12-10: the Nirvana vertical flux takes `monotone_above`; gal10 at 80 km is a test).
4. ~~coma9 and comorph_tb differences, comorph_dev's `melt_ctl` branch~~ (done 2026-12-11: graupel is
   transported when `graupel_scheme='modified'`; CoMorph's melting switch-off branches ported).
5. ~~Tier A SCM cases without references~~ (done 2026-12-11: cbl, constrain, ral4_comp_tran_ref and ral4_dice2 are
   tests, every log line and checksum identical).
6. **Global configurations with an analytic start**, each as a glob-* test with a Fortran reference:
   done: gal10 with the conservation diagnostics and the climate opt's energy correction (2026-12-13; with age of air; COSP and RADAER not ported), gal10 at 80 km, coma9, comorph_tb, regrav, pert, casim, chebyshev, ragged, mol, gc6, tr_bdf2 (2026-12-11). Nudging (newtonian and spectral, coarse and not, 2026-12-15, stand-in file) is done. The rest of the global set needs UKCA (item 7).
7. **Large schemes**: UKCA chemistry and GLOMAP aerosol (`chemistry='um'`, `aerosol='um'`), which
   unblock the clim_* set, the UKCA SCMs and the exoplanet chemistry. Done for GLOMAP dust and for full UKCA with
   offline oxidants (2026-12-11, `glob-gal10-glomap` and `glob-gal10-ukca`), and CASIM fed by the GLOMAP aerosol with
   Abdul-Razzak and Ghan activation (`glob-gal10-casim-ukca`); RADAER is done (2026-12-14, with the suite's tables, on the UKCA single-column tasks and the global ukca and casim-ukca cases, 1 and 6 ranks). UKCA nucleation (Vehkamaki and boundary layer) is done (2026-12-14): 24 steps bit for bit on 1 rank
   (`atm_glob_gal10_ukca_long`, `atm_glob_gal10_clim_cosp_long`) and on 6 ranks (`atm_glob_gal10_ukca_long_mpi6`, after Finding 13: the physics
   now uses the local dA unless the Fortran exchanges it). StratTrop chemistry remains: the Fortran now runs it from the dump with stand-in emission ancillaries (case `glob-gal10-dump-strattrop`, 2026-12-14, so N21 is avoided), and the port now has the 80 chemistry tracers, the emission time axes, UKCA's StratTrop set-up and the chemistry (aerosol_ukca matches on all 8 steps when fed the Fortran's photolysis output, 2026-12-15); FastJX photolysis followed, and the 8-step StratTrop run is bit for bit with no help (test atm_glob_gal10_dump_strattrop, 2026-12-15; the solar cycle file and non-PC2 convective cloud followed on 2026-12-20 (`..._solcyc`, `..._solcyc_avg`, `..._nopc2`; the Fortran never applies the solar cycle, N41); the prescribed pseudo_photol scheme cannot be run by the Fortran (N40); see reference/kcap/ANCIL_PORT_NOTES.md). ~~The Smagorinsky Leonard term (rce)~~
   (done 2026-12-11, with native W2 wind transport, blended mixing, `bl_mix_w` and McCaul lightning;
   comp_tran_ref_3d followed, with f-plane Coriolis and `liquid_and_ice` radiative cloud).
8. **Exoplanets**, if socrates-spectral can be obtained. The thai task's configuration (isot_dry_atm, tidally
   locked TRAPPIST-1e) is bit for bit with the ga9 spectra (`glob-thai-isot`, 2026-12-14). The two hd209458b tasks
   (`chemistry='um'`, `chem_scheme='flexchem'`, `flexchem_opt='bs1999'`, a dry 9000 km deep hot Jupiter) are bit for
   bit with the ga9 spectra (2026-12-16: `scm-hd209458b`, 120 steps; `glob-hd209458b`, C24, 6 ranks, 120 steps). Not ported:
   `flexchem_opt` other than `bs1999`/`none` (no suite task uses one); and the suite's own spectra
   (socrates-spectral hd209458b, camembert_case3_gj1214b still stops on its missing spectral file).
9. **Limited-area**: ~~spherical rotated LAM~~ (done 2026-12-12, analytic LBCs; with blpert, TR-BDF2, ral_dev,
   ral4_ens with random parameters); ~~3dte~~ (done 2026-12-12); ~~ral4-2T on 8 ranks~~ (done 2026-12-13); ~~mixmol~~ (done 2026-12-12), ~~variable-resolution meshes~~ (done 2026-12-13 on var_seuk; the ukv mesh is too big to run here),
   ~~LBCs from file~~ (done 2026-12-15 with a synthetic stand-in file; the Met Office data is item 11; on 8 ranks too, 2026-12-16: `lam-ral4-lbcfile-2T-seuk`, 8 steps bit for bit).
10. **COSP** (`l_cosp`, the climate opt): done 2026-12-14, ISCCP and CALIPSO bit for bit (`atm_glob_gal10_clim_cosp`; the
   the COSP fields' XIOS output with `write_diag` (`output_diags_for_cosp`) is done 2026-12-16: `lfric_cosp.nc` bit for bit on 1 and 6 ranks (`atm_glob_gal10_clim_cosp_out`, `_mpi6`), against the Fortran `install/lfric_atm.xios-par-notrap` (the parallel-NetCDF XIOS, and no FPE trap, which `calipso_total_backscatter` needs: UPSTREAM_ISSUES N35). 2026-12-17: also the ISCCP-only set-up, `diag_always_on_sampling` and the 24-step case (`atm_glob_gal10_clim_cosp_{isccp,always,long}_out`, 1 rank, bit for bit; the 24-step case found that icarus.f90 line 373 is evaluated in double precision by the LFRic build, UPSTREAM_ISSUES N36, which the port now copies). Level 0 of that field is never set in the Fortran and the no-trap build writes heap leftovers there, so the test leaves that one level out and requires NaN in the port's file; see JOURNAL 2026-12-16). Diagnostics only. The Fortran runs it only on steps when a COSP
   diagnostic is sampled for XIOS output, and nothing it computes feeds back. Only the ISCCP and CALIPSO simulators
   are on. Assessed 2026-12-14 at roughly 8–12 days: (0) a Fortran coverage run and kcap capture of the `cosp` site
   with the climate opt and the COSP diagnostics on; (1) plumbing: `cosp_this_tstep`, `rad_cloud_alg` on COSP steps,
   the kernel's two `runes` calls and cloud diagnostics; (2) ISCCP (icarus); (3) CALIPSO (lidar simulator,
   quickbeam optics, stats); (4) XIOS output comparison. Verifiable only through the captures, since no checksum or
   log line carries it.
11. **Data paths** (start dumps, ancillaries, updating ancillaries, DA): ported code can be checked
   only against the Fortran reading the same files, so these need the Met Office data or files made
   with the same formats.
   Start dump: done on 1 rank (2026-12-14): `glob-gal10-dump` starts nwp_gal10 at C12 L70 from the suite's
   `nwp-gal9_N320L70_C12L70.nc` with `ancil_option='none'` and flat orography, and matches bit for bit
   (`regression_atm_glob_gal10_dump`). Also on 6 ranks (2026-12-16): the Fortran `install/lfric_atm.xios-par`, linked against the parallel-NetCDF XIOS (the serial one aborts there), made `glob-gal10-dump-mpi6`, and `regression_atm_glob_gal10_dump_mpi6` matches bit for bit over 4 steps. The dump's soil, snow, tile and sea-ice reads, which need the C12
   ancillaries. Ancillaries: stand-in C12 files (`make_standin_ancils.py`) and a Fortran reference
   (`glob-gal10-dump-ancil`, ancil_option 'fixed') match bit for bit (`atm_glob_gal10_dump_ancil`, 2026-12-14); 'updating' ancillaries match too (`atm_glob_gal10_dump_ancil_upd`, 8 steps across a record boundary,
   2026-12-14; the observed albedo, offline oxidant, UKCA emission and easy-aerosol updates match too, `atm_glob_gal10_dump_ancil_clim`, 2026-12-15; the prognostic murk (emission, mixing, advection, scavenging, 2026-12-19, with CASIM and on 6 ranks); the murk visibility diagnostics (`bl_extra_diags`: visibility with and without precipitation and dust, fog fraction, 5 km visibility probability, dew point, gusts, thermal speed; `glob-gal10-dump-ancil-murk-vis-out`, 2026-12-20, bit for bit in the written file; not ported: the 3D `aerosol__murk` output and CASIM rain and snow numbers in the visibility); not ported: the snow analysis (the Fortran cannot run it from a start dump, UPSTREAM_ISSUES N31), murk restart (N39); easyaerosol_cdnc and GC3 emissions are ported, 2026-12-20: `atm_glob_gal10_dump_ancil_clim_cdnc`, `_gc3`). The ancillary cases are also bit for bit on 6 ranks (2026-12-16, against `lfric_atm.xios-par`, with the stand-in files converted to NetCDF-4 for the parallel XIOS): `glob-gal10-dump-ancil-mpi6`, `-upd-mpi6`, `-clim-mpi6` and `glob-gal10-dump-strattrop-mpi6` (4 to 8 steps; the orography ancillary needed the halo exchange of the surface altitude's W0 field, see JOURNAL 2026-12-16). LBCs from file are done (item 9; also on 8 ranks). DA: the incremental analysis update
   is ported (2026-12-16) for the analysis increments (wet and dry density) in the modes instantaneous, time_window and time_mixed, with PC2 or not, the control-pert increments, additive inflation and bias correction (all with tendency forms), the multifile reads, level_one_temp, iau_surf and iau_sst; bit for bit on 1 rank on stand-in increments from `make_standin_iau.py`: `glob-gal10-iau`, `-inst` (4-step window), `-da` (instantaneous + addinf/bcorr multifile), `-mixed` (time_mixed + pertinc + level_one_temp + dry density + snow), `-eda` (time_window + 3-file ainc multifile + pertinc + addinf + bcorr + level_one_temp + iau_surf + iau_sst, on the dump-ancil base; 8 steps each);
   on 6 ranks too (2026-12-16, `lfric_atm.xios-par`): `-iau-mpi6`, `-iau-inst-mpi6`, `-iau-da-mpi6`, `-iau-mixed-mpi6` and `-iau-eda-mpi6`, 8 steps, bit for bit; `iau_outerloop` with the instantaneous and DA-window modes ported 2026-12-20 (`glob-gal10-iau-{inst,da}-outer`; the other window modes stop in the Fortran, UPSTREAM_ISSUES N45, and the port refuses them); not ported: `iau_ts_start > 1` (UPSTREAM_ISSUES N27), the coupled-only sea_surf_temp_pert part of iau_sst (see ANCIL_PORT_NOTES.md). The suite's DA tasks need Met Office checkpoint dumps.

Each step ends with the configuration's next refusal recorded here.

## Options the suite reaches that still hit a refusal (survey 2026-12-21)

About 2,285 "not ported" refusals exist, but almost all guard options no suite task uses. The 101 suite tasks' configurations (made with
`make_rose_stem_atm_case.py`) were compared with every value the reference cases cover; this is what is left, task by task.

| Option (value) | Suite task(s) | Fortran runs it here? | Decision |
|---|---|---|---|
| `topography='horizon'` (16 horizon directions, 1 layer) | all 13 RAL tasks (ral4-seuk, 3dte, ral4-2T, ral_dev, ral4_ens, ral4_mixmol-seuk/uk, ral4-tr_bdf2, ral4-seuk_ls_and_jedi, ral4-uk, ral4-uk_672, ral4-melbourne, ral4-ukv) | yes, from the start dump with stand-in ancillaries (`set_topography` runs only for a start dump) | **ported 2026-12-21** (`glob-gal10-dump-ancil-horizon`, 1 and 6 ranks) |
| `lake_water_conservation=.true.` | nwp_gc6, clim_gc6 | yes (needs diagnostics on: the Fortran writes `surface__lake_evap` unconditionally) | **ported 2026-12-21** (`glob-gal10-dump-ancil-lake`, 1 and 6 ranks) |
| CASIM rain and snow numbers in the visibility diagnostics (`beta_precip`) | ral4-uk_MG | yes | **ported 2026-12-21** (`glob-gal10-dump-ancil-murk-casim-vis-out`) |
| 3D `aerosol__murk` output | ral4-uk_MG | yes | **ported 2026-12-21** (`glob-gal10-dump-ancil-murk-3d-out`) |
| `coarse_rad_aerosol=.true.` (the aerosol and RADAER chain on a coarser mesh, coarse ozone and aerosol ancillaries) | nwp_gal10_coarse_aero, nwp_gal10_coarse_aero_threaded | not run yet (the cases `glob-gal10-dump-ancil-caero*` are in the generator, not made) | **written 2026-12-22, NOT BUILT, NOT TESTED**: see "The aerosol mesh" below |
| `iau_ts_start` > 1 | none (the suite uses 1; 2 tasks) | the Fortran stops with a division by zero for the non-instantaneous modes (N27) | skipped: no task reaches it |
| `flexchem_opt` other than `bs1999` | none | - | skipped |
| `h2o_rad_opt='prognostic'` | 97 tasks | yes | already supported (the old roadmap line was out of date); `'ancil'` is the exoplanet tasks' (camembert, hd209458b, thai) |
| orographic drag: scale-aware, nonhydrostatic, moisture options; `gw_segment` > 1 | none: every task has `include_moisture='lowmoist'`, no scale-aware or nonhydrostatic option; the ragged `gw_segment` case is done | - | skipped |
| time-varying radiative gases with `l_inc_radstep` (`lw_inc`/`sw_inc`) | none: the 16 climate tasks that vary the gases never use the incremental radiation step (the RAL tasks do) | - | skipped (unreachable) |
| restart with the murk (N39), snow analysis (N31) | - | no: Fortran-blocked | skipped, confirmed |
| `ls_ppn_segment`, `ussp_segment`, `gw_segment` 32, `n_radstep` 5, energy correction `reset_hours` 24, glomap climatology, `activation_scheme` off, `n_radaer_step` 4, `output_lbcs` | many | - | column chunking or plumbing the port already supports; nothing to port |
| DA tasks (checkpoint dump and the surface sources), Met Office data paths | - | no data here | not verifiable here |

## The aerosol mesh (`coarse_rad_aerosol`): design (2026-12-22, NOT BUILT, NOT TESTED)

What the Fortran does, and where the port does it (`applications/gungho_model/coarse_aerosol.cpp` unless named).

**The mesh.** `&multires_coupling aerosol_mesh_name` names a mesh of the mesh file (the suite: `multigrid_l2`, C12 under C48, 4 x 4 fine cells
to a coarse one) that must have a direct map to the prime mesh. It gets halo depth 2, coordinates of the non-prime order, its own
orography (`setup_orography_alg`: the surface altitude restricted from the prime mesh, then averaged to W0), a shifted mesh, and XIOS domains
`<name>_face` and so on. If the multigrid chain holds the same mesh the Fortran shares one mesh object; the port makes a second one
(`Model::aerosol_level`, `aerosol_shifted`), as for the nudging mesh. The suite's C48_MG runs also have a multigrid chain, so
`ancil::map_surface_altitude_to_chain` now gives the chain's meshes their orography in `create_map_list`'s order (it was refused before).

**What lives on it.** `create_physics_prognostics` puts these on the aerosol mesh: the 17 GLOMAP climatology fields (`n_ait_sol` to `ait_ins_om`) and the
derived `drydp_*`, `wetdp_*`, `rhopar_*`, `pvol_*`. The dust (`n_acc_ins`, `acc_ins_du`, `n_cor_ins`, `cor_ins_du`: advected),
`cloud_drop_no_conc`, `sulphuric`, `ozone` and the radiation's `aer_*` stay on the prime mesh. The port holds the coarse ones in a second `atm::Store`; the
prime store keeps unused fields of the same names, because the convection and UKCA kernels are passed them (with `dust_and_clim` they read only the dust).

**Order in a step** (`slow_physics_alg`):

| Step | Down to the aerosol mesh | On the aerosol mesh | Back up |
|---|---|---|---|
| state | theta, exner, exner_in_wth: mean (`map_scalar_field`); rho: volume-weighted (`map_rho_intermesh`); vapour and snow: rho m on the shifted meshes, volume-weighted, over the shifted coarse rho, clipped at 0 (`map_mr_bundle_intermesh`) | rho_in_wth sampled from the coarse rho with the coarse heights (`map_physics_scalars`) | |
| `locate_tropopause_alg` | | trop_level | |
| `glomap_aerosol_alg` | bulk_fraction, liquid_fraction, cloud_drop_no_conc: mean | the kernel (the dust: see N51) | cloud_drop_no_conc |
| `strat_aerosol_alg` | | sulphuric | sulphuric |
| `radaer_alg` (radiation steps) | lit_fraction_rts: mean; the four dust fields: as the mixing ratios | the `aer_*` fields zeroed, the kernel | the seven `aer_*` fields, value by value, with lit_fraction_rts as mask |

Up is `prolong_scalar_simple`: linear about each coarse value from its four neighbours (`recovery_order 'linear'`, `reconstruction 'simple'`), or
injection (`'constant'`, or `lowest_order_aero_flag`). A multidata field is linear only where the coarse cell and its four neighbours are all lit.
A cell with fewer than four neighbours (a cubed-sphere corner) takes the coarse value.

**Halo exchanges.** Only the linear prolongation reads a halo: depth 1 of the coarse field, and of the mask. The restrictions read the owned fine
cells under owned coarse cells.

**Start-up and updates.** `coarse_ozone_ancil` and `coarse_aerosol_ancil` take the two files from `coarse_ancil_directory`, and `init_ancils` puts both time axes on
the aerosol mesh. Each population interpolates in time there, then `map_scalar_intermesh` takes the values to the model field's mesh: the
aerosols are copied, the ozone is prolonged. The start-up call does not pass `lowest_order_aero_flag`, so it is always linear; the updates do pass it.
The coarse ancillaries also work without `coarse_rad_aerosol` (the C768_MG and C896_MG options).

**Checkpoints and diagnostics.** The 17 climatology fields are written and read on the aerosol mesh's domain; the case's iodef must include
`grid_def_aero_coarse.xml` and `grid_def_radaer_coarse.xml`. The GLOMAP and RADAER diagnostics
(`aerosol_diags.cpp`, NOT BUILT, NOT TESTED) are written on the prime mesh. On the aerosol mesh only the optical depths, the tropopause level, the dust and the droplet
number are; the other fields' XIOS ids have the prime mesh's grid, so a file that requests them is refused.

**Refused** (`read_aerosol_mesh` in `gungho_model.cpp`): no `use_multires_coupling`; the prime mesh as the aerosol mesh; `reconstruction` other than
`'simple'`; an orography mesh other than the prime mesh; `coarse_aerosol_transport`; a limited area; one of the two coarse ancillary flags without the
other; and with `coarse_rad_aerosol` also `glomap_mode` other than `climatology` and `dust_and_clim`, CASIM, CoMorph, and `sample_physics_scalars` off.
`glomap_mode 'climatology'` is accepted with or without `coarse_rad_aerosol` (see "The tasks with the GLOMAP climatology").

## The tasks with the GLOMAP climatology

`glomap_mode='climatology'` (written 2026-12-22, NOT BUILT, NOT TESTED): every GLOMAP mode comes from the aerosol ancillary, interpolated in time once a day; the ancillary
has no dust, so the four dust fields stay zero, are not transported, mixed or scavenged, and there is no UKCA step at the end of the step and no soil dust file. `glomap_aerosol_alg` makes the
particle properties and, with `activation_scheme='jones'`, the droplet number, RADAER the optical properties. The checkpoint holds the 17 climatology fields and the four (zero) dust fields, not the
soil or dust-source fields. By reading, the port already did all of this for `dust_and_clim` or for the aerosol mesh; only the refusal stood in the way. It is accepted now, with the cases
`glob-gal10-dump-ancil-nodust` (and `-upd`, `-casim`, `-ckpt-*`, `-aero-out`), on 1 and 6 ranks, prepared but not made.

What stops each of the 15 tasks, found by evaluating the port's refusals over their configurations by hand (not run):

| tasks | stopped by |
|---|---|
| nwp_gal10_coarse_aero_threaded-C48_MG | nothing more found |
| nwp_gc6-C48_MG | `sea_ice_source='start_dump'` |
| ral4-seuk_MG, ral4-2T-seuk_MG, ral4-tr_bdf2-seuk_MG, ral4_ens-seuk_MG, ral4_mixmol-seuk_MG, ral4_mixmol-uk_MG, ral4-uk_MG, ral4-uk_672_MG, ral4-ukv_MG, ral4-melbourne_MG, ral4-seuk_ls_and_jedi, ral_dev-seuk_MG, 3dte-seuk_MG | `read_w2h_wind=.true.` (first), `orog_init_option='start_dump'`, `init_exner_method='dump'`, `sst_source='start_dump'` |

All need Met Office start dumps, ancillaries and (RAL) LBC files, and with `write_diag` on their diagnostic files ask for fields the port refuses (DIAGNOSTIC_AUDIT.md).

## GPU (CUDA) backend

The port builds with CUDA (in `build/cuda` under lfric_apps, configure line in TESTING.md: CUDA 13.1, Kokkos AMPERE86,
`--fmad=false`, which lfric_core adds itself). Fields live in managed memory
(`lfric::View` = `Kokkos::SharedSpace`).

Done (2026-12-16):
- On the RTX 3070, every unit test and every one-rank regression and kcap test under about 4 GB matches the CPU bit for bit.
- Kernels that call libm run on the device through `lfric::dlibm`, bit-for-bit ports of glibc 2.43's double-precision exp, log,
  pow, sin, cos, tan, asin, acos, atan, atan2 and log10 (2026-12-18). Single-precision exp, log, pow and
  tan followed on 2026-12-19, and double-precision tanh and expm1 on 2026-12-21.
  No kernel declares `host_libm` any more: the last three, `nudging_ecmwf_vert_interp_kernel` (`nudging_kernels.hpp`),
  `dg_convert_hdiv_field_kernel` and `project_ws_to_w1_operator_kernel` (`skeb_kernels.hpp`), were moved on 2026-12-22 (NOT BUILT, NOT TESTED).

Done since (2026-12-17, see JOURNAL.md):
- **Multi-rank on the GPU**: every 6-rank atm case matches. The cause of the earlier failures was per-thread column arrays sized
  for 512 layers (CUDA's local-memory reservation failed and launches silently did nothing); `lfric::max_column_layers` is 128
  on CUDA builds, and a failed launch now throws. The LAM, BiP and planar multi-rank cases match too, within the card's memory.
- **Speed** (1 rank): glob_aqua 86 s to 29 s, glob_gal10 132 s to 47 s, by prefetching managed memory to the space each loop
  runs in and pooling field allocations. 6 ranks under NVIDIA MPS (`tests/gpu_mps_run.sh`): glob_aqua_mpi6 82 s to 31 s,
  glob_gal10_mpi6 102 s to 40 s.

Done since (2026-12-18): all 20 6-rank atm cases pass bit for bit with and without MPS (967 s without, 409 s with; JOURNAL.md).
**Run multi-rank GPU tests under MPS**: `flock <mpi lock> gpu_run.py -- tests/gpu_mps_run.sh ctest -R <cases>`.

Done since (2026-12-19 to 2026-12-21, details in JOURNAL.md):
- **Field allocation and halo exchange (2026-12-20)**: field zero-fills are deferred and batched (alloc 1.4 s to 0.12 s on glob_aqua),
  and the halo exchange gathers and scatters on the device, with a GPU-aware MPI path (`LFRIC_GPU_AWARE_MPI`). That path has not
  run with a CUDA-aware MPI or on any card but the RTX 3070.
- **Host physics on threads (2026-12-19)**: the translated physics splits its columns into fixed chunks over the host threads
  (`../lfric_core/support/column_chunks.hpp`), with the same bits for any thread count: run GPU atm jobs with `OMP_NUM_THREADS=8` (cases
  `atm_glob_aqua_threads_8`, `atm_glob_gal10_threads_8`). glob_aqua 24.4 s to 21.4 s (physics 7.9 s to 3.0 s), glob_gal10 39.0 s
  to 30.5 s (physics 14.2 s to 6.0 s).
- **Physics on the device, started**: a kernel marked `LFRIC_KCAP_DEVICE_KERNEL` runs one thread per column, on fields used in place
  in managed memory (`../lfric_core/support/device_physics.hpp`), with its scratch in managed memory too (`bl_exp` and `bl_imp`: a
  per-thread arena, `../lfric_core/support/dev_arena.hpp`). `LFRIC_PHYS_DEVICE=0` runs the host code instead. Four kernels so far, all bit for bit:

  | kernel | since | against the host code on the C12 cases |
  |---|---|---|
  | `pc2_checks`, `pc2_conv_coupling` | 2026-12-20 | no gain (pc2_checks 0.083 s, host 0.081 s) |
  | `bl_exp` | 2026-12-21 | slower: glob_aqua 0.301 s, host 0.255 s; glob_gal10 0.635 s, host 0.434 s |
  | `bl_imp` | 2026-12-21 | slower: glob_aqua 0.387 s, host 0.087 s; glob_gal10 0.622 s, host 0.123 s |

  C12 has a few hundred columns, too few per launch to pay for the launch and the page moves; whether more columns per rank
  change that has not been measured. The device code of `bl_exp` and `bl_imp` is generated from the host code by
  `tools/gen_bl_device.py`. `bl_exp` stays on the host with `l_use_surf_in_ri`, `cldbase_opt_dp` or `cldbase_opt_md` 3, `l_rp2`
  or a non-scalar `zht`, `oblen` or `cape` argument (no suite case).

Written on 2026-12-22, NOT BUILT, NOT TESTED, and off unless asked for (all in one CUDA build; `LFRIC_PHYS_DEVICE=0` turns every one off but the radiation):

| switch | what runs on the device |
|---|---|
| `LFRIC_CONV_DEVICE=1` | `conv_gr` (not UKCA tracers, nor deep convection) |
| `LFRIC_MPHYS_DEVICE=1` | `mphys`; an earlier version matched glob_aqua bit for bit and was slower than the host |
| `LFRIC_RAD_DEVICE=1` | the k-term loop of `lw`, `sw`, `lw_inc` and `sw_inc`, the sums over the k-terms and the gas tables (`=host`: the same kernels on the host; `LFRIC_RAD_DEVICE_REQUIRE=1`: no silent fall-back; `LFRIC_RAD_DEVICE_SUMS=host`, `LFRIC_RAD_DEVICE_GAS=host`: that part on the host) |
| `LFRIC_BL2_DEVICE=1` | `sw_rad_tile`, `bl_exp_du`, `bl_imp_du`, `bl_imp2` (all three cloud schemes), and fewer transfers for `bl_exp` and `bl_imp` |
| `LFRIC_SURFACE_DEVICE=1` | `jules_exp` |
| `LFRIC_SURFACE_IMP_DEVICE=1` | `jules_imp` (not with 1.5 m diagnostics) |
| `LFRIC_SURFACE_EXTRA_DEVICE=1` | `jules_extra` |
| `LFRIC_OROGRAPHIC_DEVICE=1` | `orographic_drag` |
| `LFRIC_SPECTRAL_DEVICE=1` | `spectral_gwd` |
| `LFRIC_RESIDENT=1` | the fields stay on the device between the kernels above that are on (`=check`: the bookkeeping proved, in any build; `LFRIC_RESIDENT_BYTES=1`: what was moved) |

The tests `kcap_*_rad_device*` and `unit_rad_device*` choose the radiation's device path themselves, so in a CUDA build they run the new code
without any switch. `tests/bench` measures from how many columns each switch pays.

`LFRIC_UNVERIFIED=1` is something else: it lets `conv_gr` write optional outputs that were never compared with the Fortran, on host and device.

Not done:
- **Physics still on the host** (without those switches): `lw` and `sw` (SOCRATES), `mphys`, `conv_gr`, `sw_rad_tile`, `bl_imp2`, `bl_exp_du`, `bl_imp_du`, the JULES kernels, the two drag schemes and every other
  physics kernel not in the table above. What stands in the way is `std::vector` scratch, module variables and deep call trees; the `_du` kernels
  also update dofs shared between cells, so their columns are not independent. This is the next speed lever: before the threads, the
  physics was a third of the time steps' 22 s (glob_aqua) and 34 s (glob_gal10).
- **Cases too big for the 8 GB card or the default 128 layers**: three 10-rank planar tests run out of memory. The 8-rank LAM cases
  (`lam_ral4_2T_seuk`, `lam_ral4_lbcfile_2T_seuk`) pass in a build with `LFRIC_MAX_COLUMN_LAYERS=80`, the 150-layer planar cases with 160
  and `agnesi_mountain` with 320 (2026-12-20). The 300-level 10-rank case cannot run on this card.
- **Device libm**: cbrt, sinh, cosh and the float versions of everything but exp, log, pow, tan, sin and acos are unported and must not be
  called from device kernels (`tools/check_device_libm.sh`, the ctest `lint_device_libm`).
- **After the split**: the CUDA suite has not been rerun on the six separate repositories; it passed (apart from the 15 cases above) on
  the monorepo with identical trees.
- Tried without gain: device-formed inner products (`LFRIC_DEVICE_PRODUCTS=1`: bit for bit, no faster), prefetching before the host
  physics, dropping fences between device loops, batch prefetch, skipping repeat prefetches.
