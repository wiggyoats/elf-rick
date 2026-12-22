# COSP port: phase 0 notes (roadmap item 10)

Facts from the Fortran run with COSP on. No port code yet.

## The case and how to run it

`reference/scripts/make_glob_cases.sh gal10-clim-cosp` makes `reference/atm/glob-gal10-clim-cosp`: gal10-clim
(C12, 70 levels, 4 steps of 1800 s, `l_cosp=.true.`, `n_cosp_step=1`, `n_subcol_gen=64`, `n_radstep=2`) plus an XIOS
file `lfric_cosp` in the case's own `iodef.xml` with the 16 `cosp__*` fields (average, `freq_op` 1ts, `output_freq`
4ts). `iodef*.xml` is gitignored, so `make_glob_cases.sh` regenerates it. `capture_atm.sh` and `case_coverage.sh` use
the case's `iodef.xml` when it contains `lfric_cosp`; otherwise they copy the example one (no COSP diagnostic sampled,
so no COSP).

- Fortran reference: `reference/atm/glob-gal10-clim-cosp/{fortran_run.log,lfric_atm-checksums.txt}`.
- Capture: `KCAP_KERNELS=cosp KCAP_CALLS=1,2,3,4 nice -n 19 reference/scripts/capture_atm.sh glob-gal10-clim-cosp`
  (50 s; it checks the capture run's checksums equal the case's). Output:
  `reference/atm/glob-gal10-clim-cosp/kcap/cosp_{1..4}_{in,out}.bin` + `cosp.args` (~50 MB per file, ~400 MB total;
  `reference/atm/*/kcap/` is gitignored; never `git add` it).
- Coverage: `nice -n 19 reference/kcap/case_coverage.sh glob-gal10-clim-cosp` (1 min 55 s; the existing
  `install/lfric_atm.coverage` of 2026-12-03 already has the COSP sources, no rebuild). Tree:
  `reference/coverage/glob-gal10-clim-cosp` (gitignored). Per file: run `gcov -t -o <dir> <file>.gcno` from the tree's
  root (as `annotate_case.sh` does).

## Did COSP run, and what did it change

- `cosp_alg` ran on all 4 steps (4 `cosp` kernel calls captured on 1 rank; `KCAP_CALLS=1..8` gave exactly 4). Nothing in
  the log says so (the call is at debug level); the evidence is the capture and the coverage counts.
- `rad_cloud_alg` ran its full branch on all 4 steps: steps 1 and 3 are radiation steps (`n_radstep=2`), steps 2 and 4 only
  because `cosp_this_tstep`.
- Checksums: `lfric_atm-checksums.txt` is byte-identical to `glob-gal10-clim`'s (4 steps), and the fortran_run.log
  differs only in timestamps. The capture run's checksums also equal the case's. So COSP and `rad_cloud_alg` on the extra
  steps change no prognostic state, as the journal said. Only the XIOS client buffer size differs.
- Step 1 has no cloud (start dump): `n_cloud_layer` is 0 in all 864 columns, so only the `k=0` runes/cosp calls run and the
  ISCCP and cloud diagnostics are all zero (CALIPSO backscatter/CFAD and the masks are not). Steps 2-4 have clouds in all
  864 columns (`n_cloud_layer` up to 16-17), 449-452 sunlit columns, ISCCP histogram 1775-2111 non-zero entries of 42336.
  So the case does exercise the `k>0` paths from call 2 on.

## Executed lines (gcov, this run; executed / executable)

Run-time files ported side: `kernel/cosp_kernel_mod` 145/152; `algorithm/cosp_alg_mod` 40/46;
`algorithm/cosp_diags_mod` 22/57 (`output_diags_for_cosp`, lines 204-290, never runs: the case has `write_diag=.false.`,
so the fields are sampled-active in XIOS, which is all `cosp_this_tstep` needs, but are never sent; XIOS output of the COSP
fields (phase 4) needs a variant with `write_diag=.true.`); `algorithm/rad_cloud_alg_mod` 35/48 (the empty-data branch for
steps without radiation or COSP, which this case never has, and the non-combined cloud representation); the unrun
`cosp_alg_mod` lines are the CASIM `mr_ice`/`n_ice` branch and profiling.

COSP library (`socrates/cosp_control`, `socrates/cosp_github`):

| file | executed / lines |
|---|---|
| cosp_control/cosp_mod.f90 (`cosp`) | 294 / 371 (79%) |
| cosp_control/cosp_types_mod.f90 | 309 / 390 (79%) |
| cosp_control/cosp_radiation_mod.f90 | 15 / 51 (29%; only the CALIPSO `lidar_optics` call, the whole CloudSat block 103-181 does not run) |
| cosp_control/cosp_constants_mod.f90 | 40 / 40 |
| cosp_control/cosp_diagnostics_mod.f90 | 4 / 6 |
| cosp_github/src/cosp.f90 | 433 / 2534 (17%): `cosp_simulator` 33.5% of 910, `cosp_init` 82%, `cosp_cleanup` 100%, `cosp_errorcheck` 7% of 1566, the rest is the output type's copy/finalise |
| cosp_github/src/cosp_stats.f90 | 61 / 173 (`cosp_change_vertical_grid` 89%, `hist1d`, `hist2d` 100%; 199-459 not run) |
| simulator/icarus/icarus.f90 | 143 / 191 (`icarus_subcolumn` 90%, `icarus_column` 97%, `cosp_simulator_optics` 75%) |
| simulator/actsim/lidar_simulator.f90 | 426 / 567 (`lidar_subcolumn` 100%, `lidar_column` 82%, `cosp_cldfrac` 66%, `cosp_opaq` 98%) |
| optics/cosp_optics.f90 (`lidar_optics`) | 93 / 138 (92% of the routine) |
| simulator/cosp_calipso_interface, cosp_isccp_interface | 5/6, 4/5 |
| simulator/cosp_parasol_interface | 2 / 16 |
| quickbeam_optics.f90 | 8 / 406 (init only) |
| optics_lib, math_lib, mrgrnk, array_lib, quickbeam.f90, MODIS, MISR, parasol, cloudsat/modis/misr/atlid/grLidar interfaces, rttov stubs | 0 (never run: CloudSat, MODIS, MISR, PARASOL, RTTOV are off) |

So the port needs ISCCP (`icarus`, 143 lines), CALIPSO (`lidar_simulator` + `lidar_optics`), `cosp_stats` (vertical-grid
regrid and 1d/2d histograms), `cosp_mod`/`cosp_types_mod` glue, and the `runes` cloud generator for the LW and SW
diagnostics. quickbeam/CloudSat is not needed. `cosp_errorcheck` only validates (7% ran); a port can keep the checks that
guard branches that ran.

## The `cosp` kernel's arguments (the `cosp.args` order; kernel is `operates_on = DOMAIN`, one call per step per rank)

Dimensions on this case: 864 columns (`ncell_2d_no_halos`), `nlayers` = 70, `n_subcol_gen` = 64, 40 CloudSat levels.
In (Wtheta, 0..nlayers per column): pressure, temperature, rho, height; (W3): pressure, height; Wtheta fields: mv, mcl
(`mr_1`), mcf (`mr_ice` = snow+ice mr, `mr` + CASIM ci if casim), n_ice (`ni+ns` under casim), radiative_cloud_fraction,
liquid_fraction, frozen_fraction, radiative_conv_fraction, conv_liquid/frozen_fraction, conv_liquid/frozen_mmr,
conv_frozen_number, sigma_ml, sigma_mi, cloud_drop_no_conc, ls_rain_3d, conv_rain_3d, conv_snow_3d; 2D: lit_fraction_cosp
(real), rand_seed and n_cloud_layer (integer); scalars: n_subcol_gen, x1r, x2r, x1g, x2g, x4g (`mphys_inputs`/`mphys_psd`).
Out (all `GH_WRITE`, initialised by `initialise_diags_for_cosp`, sizes for this case): sunlit_mask (864), isccp_ctp_tau
(7x7 per column = 42336), calipso_{low,mid,high}_cloud and `_mask` (864 each), calipso_cf_40_lvls_{liq,ice,undet,mask}
(40 per column = 34560), calipso_total_backscatter ((nlayers+1)x64 per column = 3926016), calipso_cfad_sr_40_lvls (15
SR bins x 40 per column = 518400), cloud_thermal_absorptivity and cloud_solar_extinction (Wtheta, 61344). An
unrequested diagnostic is `empty_real_data`, which the kernel tests with `associated`; the capture has all 16 on.
Step 1's outputs are mostly zero (no cloud), so compare calls 2-4 as the real tests (but all four).

Kernel body (606 lines, 145 run): `runes` LW (thermal, MCICA, `n_subcol_gen`) per cloud-layer group `k=0..nlayers`
with `profile_list = pack(n_cloud_layer == k)`, outputting `lw_diag` (n_subcol_cloud, liq_subcol_scaling,
total_cloud_fraction, liq/ice_incloud_mmr, liq_dim, ice_re, parts and cloud_thermal_absorptivity at 11 um); `runes` SW
(illuminate, homogeneous) for `cloud_solar_extinction`; d_mass, surface values, sunlit from `lit_fraction > 0`;
`cosp()` per `k` group (1 subcolumn when `k=0`).

## Phase 1: plumbing (no COSP maths)

The port's `AtmPhysics` already has: `cosp_diags_this_tstep` logic with the 16 ids (`atm_physics.cpp` ~1241; refuses a
sampled COSP diagnostic), `rad_cloud_alg(rad_this, rad_inc)` (~885), `lit_fraction_cosp` in the illumination kernel.
Needed:
1. `cosp_this_tstep` as a third argument of `rad_cloud_alg` (Fortran line 123: `rad .or. rad_inc .or. cosp`), and the
   `cosp_alg` call after PC2 in the slow-physics order (`slow_physics_alg_mod.x90` 811-823), only when the radiation
   scheme is Socrates and placement is slow (the flag is set inside that branch). Steps 2 and 4 of this case are
   COSP-only: `rad_cloud_alg` must run there and leave state unchanged (checksums equal confirms).
2. `rad_cloud_alg` on a non-radiation step creates the fields (rand_seed from `xios_get_current_date`, `n_cloud_layer`)
   that the radiation steps also use; nothing else reads them on those steps.
3. In `cosp_alg`: `pressure_in_w3 = p_zero * exner^(1/kappa)`; `mr_ice = mr(imr_s)` (+ `mr(imr_ci)` and `n_ice = ni_mphys +
   ns_mphys` only with CASIM); `height_wth`/`height_w3` from `get_height_fv`; x1r.. from `mphys_inputs`/`mphys_psd`
   as reals; diagnostics initialisation (`initialise_diags_for_cosp`, see `cosp_diags_mod.x90`).
4. The kernel's two `runes` calls: the port's `runes` has `profile_list`, `n_layer_stride`, `n_cloud_layer`,
   `n_subcol_gen`, `l_invert`, `l_profile_last`; check that its `strdiag` outputs the fields the kernel needs
   (`n_subcol_cloud`, `liq_subcol_scaling`, `total_cloud_fraction`, `liq_dim`, `liq_part_frac`, `liq_incloud_mmr`,
   `ice_re`, `ice_part_frac`, `ice_incloud_mmr`, `cloud_thermal_absorptivity`, `cloud_absorptivity_wavelength`,
   `cloud_solar_extinction`); if not, add them. Gate: the captured inputs/outputs of `runes` are not captured here,
   so phase 1 can verify `rad_cloud` inputs (`rand_seed`, `n_cloud_layer`, cloud fractions) at kcap level through the
   `cosp` call's inputs (`cosp_{1..4}_in.bin`), which hold exactly the integration's results.
5. Replace the refusal by running; keep refusing `n_cosp_step != 1` and radiation-not-slow. Add the case to the ctest
   list only when phase 4 can compare outputs; until then phase 1 is checked with `compare_captures.py` on the `cosp`
   key (inputs of calls 1-4 must match bit for bit).

## Phase 2: ISCCP

`cosp_mod::cosp` builds `cosp_hmodel` (mr_hydro, reff) and the optical inputs, then `cosp_simulator` runs
`cosp_isccp_interface` -> `icarus_subcolumn`/`icarus_column` (143 lines run), then the `cosp_diag` fill of
`cosp_ctp_tau_histogram` (cosp_mod 744-790; the `sunlit` mask and `n_subcol_cosp`). The subcolumn generator is the
Socrates MCICA one inside `runes` (`n_subcol_cloud`, `liq_subcol_scaling`); `cosp()` itself uses no random numbers.
Gate: `isccp_ctp_tau` and `sunlit_mask` of calls 2-4 (non-zero entries 2111/1978/1775; the histogram's zero in call 1).
CALIPSO (phase 3) shares `cosp_types_mod`, `cosp_stats` (vertical regrid, `hist2d`) and `lidar_optics`.

## Likely Fortran defects

None found that matter here. `cosp_radiation_mod.f90` assigns `0.0_wp` to the integer `cloudsat_preclvl_index` (benign,
CloudSat only, not run). `cosp_kernel_mod` `d_mass(1,l)` uses `hgt_full_levels(0,l)` (the surface) as the lower bound for
layer 1 where the other layers use W3 heights: deliberate, not an error.

## Phase 1 status: done (plumbing up to the COSP library call)

Port: `slow_physics` computes `cosp_this_tstep` (l_cosp and any COSP diagnostic sampled; refuses `n_cosp_step != 1` when it
runs), `rad_cloud_alg(rad, rad_inc, cosp)` runs on COSP-only steps, `AtmPhysics::cosp_alg` runs after the PC2 response
(`atm_physics.cpp`; site "cosp" in `hand_site_table` of `atm_fields.cpp`), the kernel is `interfaces/socrates_interface/kernel/cosp.cpp`
(`cosp_code`: the LW and SW `runes` calls, `sunlit_mask`, `d_mass`/surface values). `sampled()` now honours a
time-averaging field group's `freq_op` (the lfric_cosp file is sampled every step). `cosp_config_mod::n_subcol_gen`,
the four COSP XIOS axes in `multidata_axis_dimensions` (with l_cosp) and the two `ice_re` / `ice_conv_re` stubs of
`socrates_set_diag` (diameter to radius) were missing.

The kernel throws "COSP simulators not ported (phase 2)" where the Fortran calls `cosp()`; with `LFRIC_COSP_PHASE1_ONLY=1`
it returns there instead, which is how the inputs are captured:
`LFRIC_COSP_PHASE1_ONLY=1 LFRIC_KCAP_DIR=<dir> LFRIC_KCAP_CALLS=1,2,3,4 OMP_NUM_THREADS=1 gungho_model configuration.nml
--program-name=lfric_atm --reference-order` from a scratch copy of the case (no kcap, no xios_client files), then
`compare_captures.py <dir> reference/atm/glob-gal10-clim-cosp/kcap --all` (the other kernels report "no Fortran capture").
Result (calls 1-4): every input of `cosp` identical bit for bit; outputs `sunlit_mask`, `cloud_thermal_absorptivity`,
`cloud_solar_extinction` identical (non-zero: 449-452 / 0, 2592, 2412, 2316 / the same counts); the other outputs differ
only because the library call is missing (NaN unset fill against the Fortran's values). Checksums of the 4 steps equal the
Fortran's.

Phase 2 starts from the loop `do k = 0, nlayers ... call cosp(...)` after the `LFRIC_COSP_PHASE1_ONLY` check in
`cosp_code`: `lw_diag`/`sw_diag` (n_subcol_cloud, total_cloud_fraction, liq/ice_incloud_mmr, liq_dim, ice_re,
liq/ice_part_frac, liq_subcol_scaling, cloud_thermal_absorptivity, cloud_solar_extinction), `d_mass`, `t_surf`, `p_surf`,
`hgt_surf`, the `p_`/`hgt_`/`t_`/`q_full_levels` views and `cosp_crain`/`cosp_csnow` are already built; the `CospDiag`
pointers into the diagnostics (cosp_kernel_mod 460-520 of the Fortran) and the 40 / 15 / 7x7 sizes are not.

## Phase 2 status: done (ISCCP bit for bit)

Port: `interfaces/socrates_interface/kernel/cosp_mod.{hpp,cpp}` (new: `cosp_mod::cosp`, the part of the COSP driver ISCCP reaches),
`interfaces/socrates_interface/kernel/cosp.cpp` (the `CospDiag` pointers, the `do k = 0, nlayers` loop calling `cosp()`; `cosp_code` gained the
`ndf/undf/map` triples of the four diagnostic function spaces `ads2_isccp_ctp_tau`, `a3_co_cf_40_ls_lq`, `a4_co_tl_br`,
`a5_co_cd_sr_40_ls`, from which the `ptau_1`/`c40_1`/`subcol_0`/`atb40_1` offsets come).

What is ported, all hand-written (nothing machine-translated: icarus is 190 lines, and its whole-array `where`/`merge`/`sum`
expressions are per-profile independent, so they became per-profile loops in the same order): cosp_mod's input
population (`l_profile_last = .true.` branch only, the only one LFRic uses), `cosp_isccp_init`, `icarus_subcolumn` (top
height method 1, the one that runs; others throw), `icarus_column` (joint histogram part), `hist2D`, the pressure-bin
reversal and the `0.01 * isccp_fq` fill of `cosp_ctp_tau_histogram` (r_undef -> 0). Not ported because nothing can read them
(cosp_mod sets every other ISCCP flag false and they go to dummy arrays): mean albedo / cloud-top pressure / tau / total cloud
area / mean TB, `boxttop`, `levmatch`. `cosp_errorCheck` (validation only), the setup of types for instruments that are off
and `cosp_microphys_init`/`quickbeam_optics_init`/`cosp_hydroclass_init` (CloudSat, not run) are left out.

COSP is single precision: `cosp_kinds` has `wp = sp`, so everything inside `cosp()` and `icarus` is `float`, with `RealExt`
(double) only at the interface. Mixed expressions follow gfortran's typing: `tau_067 = (float)(clw_sub_full (double) *
cosp_temp (float, promoted))`, `emiss_11 = (float)(1.0f - exp(-((double)(1.666f*cosp_temp1) * clw)))` (double `exp`),
`0.01 (double) * (double)isccp_fq` for the output. `tauchk = -log(0.9999999f)` is a compile-time constant in the Fortran
(computed here as the float rounding of the double log). All constants are `f` literals (`isccp_histTau`, `pres_binBounds`
are default-real literals in a `wp` array: float 0.3, 1.3, ...). `-ffp-contract=off` applies, as elsewhere in the port.

CALIPSO gate: the Fortran's `cosp()` always runs CALIPSO here (`latb532` etc. are set from the associated diagnostics), so
the port's `cosp()` throws "the CALIPSO simulator is not ported (phase 3)" when any CALIPSO diagnostic is requested, unless
`LFRIC_COSP_PHASE2_ONLY=1`, which fills ISCCP and leaves the CALIPSO diagnostics untouched. The default therefore still
refuses. `LFRIC_COSP_PHASE1_ONLY=1` still returns before the library call (input captures).

Check (calls 1-4 of `glob-gal10-clim-cosp`; port run as in phase 1 but with `LFRIC_COSP_PHASE2_ONLY=1`, scratch copy of the
case with `using_server` false in `iodef.xml` as `capture_atm.sh` does; `compare_captures.py <port cap> reference/atm/.../kcap
--all`): all inputs identical; `isccp_ctp_tau` (non-zero entries 0 / 2111 / 1978 / 1775), `sunlit_mask`,
`cloud_thermal_absorptivity`, `cloud_solar_extinction` identical bit for bit on all four calls. The CALIPSO outputs
(`calipso_*`) differ (NaN unset fill against the Fortran's values), as expected. Run time of the 4 steps with COSP ISCCP: 22 s.

## Phase 3 (CALIPSO) starts from

`cosp_mod.cpp` already builds, when a CALIPSO diagnostic is requested (`lcalipso`): `cosp_column_in` (`pfull`, `phalf`,
`hgt_matrix`, `hgt_matrix_half`, `at`, `qv`, `skt`, `surfelev`; float, (np, nlevels[+1]), level 1 = top) and the host-model
arrays `lidar_optics` reads: `mr_hydro` (lscliq, lscice; the other classes are zero), `reff_gbx` (lscliq, lscice), `tca_gbx`
(unverified until the lidar path exists). What is missing, in call order (coverage in the table above):
1. `cosp_radiative_properties` -> `lidar_optics` (cosp_optics.f90, 92% of the routine runs; inputs `cosp_lidar_ice_type` = 0,
   frequency 532, `cvcliq`/`cvcice` are zero) filling `beta_mol_calipso`, `betatot_*`, `tau_mol_calipso`, `tautot_*`,
   `tautot_s_liq/ice`; needs `cosp_optical_in%` CALIPSO arrays (allocated zero in `construct_cosp_optical_inputs`).
2. `cosp_init` CALIPSO part: `use_vgrid`, `Nlvgrid = 40`, `vgrid_zl/zu` (zstep 480 m, CloudSat grid; `cosp_nlr` = 40) and
   `cosp_calipso_init` (`cosp_use_vgrid = lcloudsat .or. lcalipso`).
3. `cosp_simulator`: `lidar_subcolumn` (100%) -> `calipso_beta_tot` (and `cospOUT%calipso_beta_tot(ij:ik,:,nlevels:1:-1)`),
   then `lidar_column` (82%) with `cosp_change_vertical_grid` (cosp_stats, 89%) -> `calipso_cfad_sr`,
   `calipso_lidarcldphase`, `calipso_cldlayer`; `cosp_cldfrac`, `cosp_opaq` (inside lidar_simulator.f90).
4. The `cosp_mod` fill (lines ~625-870 of cosp_mod.f90): masks via `create_mask(r_undef, ...)`, low/mid/high cloud x 0.01,
   `calipso_beta_tot` to `cosp_calipso_tot_backscatter` with `ubound(...,2)` zero fill of the uncalculated subcolumns (note
   k=0 groups have 1 subcolumn), CFAD SR (15 x 40), cf_40 liq/ice/undet x 0.01, and the cf_40 mask logic (called for all
   three phases in turn; the last call, liquid, wins).
`CospDiag` already carries the output pointers (`calipso_*`, with the leading dimensions in the header comment). Everything
is float inside; `lidar_simulator` has the same whole-array style as icarus (per-profile independent). (The `LFRIC_COSP_PHASE2_ONLY` gate was removed in phase 3.) Likely Fortran defect, not triggered here: none found
in the ISCCP path (in `icarus_subcolumn` the `fluxtopinit` variable is read only where it was set; `levmatch` is real-zero
assigned to an integer, harmless).

## Phase 3 status: done (CALIPSO bit for bit; COSP no longer refused)

Port: `interfaces/socrates_interface/kernel/cosp_mod.cpp` (hand-ported, float throughout like phase 2): the vertical grid of `cosp_init` (40 levels,
480 m, stored top first) and `cosp_calipso_init` (alpha/beta/gamma), `lidar_optics` (532 nm, `cosp_lidar_ice_type` 0; ice type 1
throws), `lidar_subcolumn` (with the phase optics: `cmp_backsignal`, `cmp_beta`, the perpendicular signal),
`cosp_change_vertical_grid` (no log units), `hist1D`, `lidar_column` (regrid to the 40 levels, SR, `cosp_cldfrac`'s cloud detection,
layered fractions and phase, CFAD, x100), and the `cosp_mod` fill of the diagnostics in the Fortran's order (masks through
`create_mask`, which also zeroes the undefined value in the field it reads: low/mid/high, then the cf_40 mask called for ice, undet,
liquid, the last winning, then low/mid/high x0.01, total backscatter with the zero fill of uncalculated subcolumns and element 0 of
the `(0:nlayers, n_subcol_gen, n_profile)` array left alone, the 15 x 40 CFAD, cf_40 liq/ice/undet x0.01). `lidar_column` runs only
when a diagnostic other than the total backscatter is requested (the Fortran's `Lcalipso_column`). The `LFRIC_COSP_PHASE2_ONLY` gate
is removed (`cosp()` no longer throws; with any COSP diagnostic sampled the model now runs COSP); `LFRIC_COSP_PHASE1_ONLY` stays,
it is how the kernel's inputs are captured.

Not ported because nothing reads the result: `cosp_opaq` (OPAQ cloud types; it has intent(out) outputs only), the cloud-temperature
and low/mid/high phase outputs of `cosp_cldfrac` (`lidarcldtemp`, `cldlayerphase`, phases 4-6 of `lidarcldphase`; this also skips the
`print *` consistency check on `cldlayerphase` (line 1130), which prints nothing in this case's log), `lidarcld`, `tautot_S_liq/ice`
(PARASOL inputs), `cosp_beta_mol`. The `lidar_optics` convective hydrometeors are zero in LFRic, so they are carried as zero arrays and
their terms add +0.

Check (calls 1-4 of `glob-gal10-clim-cosp`, run as in phase 2 without `LFRIC_COSP_PHASE2_ONLY`): `compare_captures.py --all`: every
input and output of `cosp` identical bit for bit on all four calls, the 12 `calipso_*` arrays, `isccp_ctp_tau`, `sunlit_mask`, the
two cloud diagnostics. Non-zero entries (calls 1/2/3/4): `calipso_low_cloud` 0/864/864/863, `calipso_cf_40_lvls_liq` 0/1728/1717/1531,
`_undet` 0/178/362/247, `calipso_cfad_sr_40_lvls` 34560/44131/45093/42050, `calipso_total_backscatter` 115776/3926016 (x2 more),
`calipso_*_mask` all set. Full run: log (221 numeric lines) and checksums identical to the Fortran's; run time of the 4 steps about 23 s.
The test `atm_glob_gal10_clim_cosp` (1 rank) uses the case's own `iodef.xml` (`run_regression.cmake` copies `*.xml` from the case dir).

What this case does NOT exercise (written from the Fortran, untested): mid and high CALIPSO cloud are zero on all four calls and the
ice and the "ice below 273.15 K" / "liquid below 231.15 K" phase branches (`calipso_cf_40_lvls_ice` is zero; only the liquid-above-231 K,
false-ice-above-273 K and undefined phases occur), and the phase classification for levels 1-23 (above 8.16 km; `cldy` and
`ATBperp > 0` is never true there). A run with ice cloud or high cloud would test them.

Likely Fortran defect (not triggered, evidence): `lidar_simulator.f90` line 806 (`cosp_cldfrac`, section 4.1) reads `p1 = pplay(1,nlev)`,
the pressure of the first point, where the 4.2 loop reads `pplay(i,nlev)` (line 918). It only feeds the `cldlayphase` low/mid/high
split, which LFRic never reads, and the loop body never runs here. Also `lidar_column` passes `hgt_matrix_half` (np x (nlevels+1)) to the
`zlev_half(npoints, nlevels)` dummy, so by sequence association the last (surface) half level is dropped; the port reproduces this (the
captures match). Probably intended as the first `nlevels` half levels, so not a defect to fix.

### Phase 3 addendum: the untested branches, checked on `glob-gal10-clim-cosp-hi` (11 steps)

The first 4 steps have no cloud aloft. With more steps it develops: Fortran captures (non-zero counts, of 864 / 34560 / 518400
entries) call 5: mid 1, high 3, ice 29; call 8: mid 59, high 103, ice 936; call 11: mid 135, high 456, ice 2927, liq 1408,
undet 859, CFAD 55930 (calls 12/24/36/48 of a 48-step run: ice 2157-5151, mid 42-178, high 288-701). Case
`glob-gal10-clim-cosp-hi` (`make_glob_cases.sh gal10-clim-cosp-hi`: gal10-clim-cosp with `timestep_end=11`, nothing else changed;
Fortran 1 min 29 s, port 45 s; ctest `atm_glob_gal10_clim_cosp_hi`). `compare_captures.py --all` on calls 5, 8, 11: every input and
output of `cosp` identical bit for bit (so the lidar and fill code is right for mid/high cloud, ice and cold phases); log and
checksums of the full run identical (`compare.py`: IDENTICAL). Branch counts in `lidar_column`'s `classify` over calls 1-11 (counted
with a temporary counter in the port, not kept): ice above 273.15 K 466, ice at or below 273.15 K 65666, liquid above 231.15 K
89106, liquid at or below 231.15 K ("false liquid" = ice) 0; classified at levels 1-23 62364, at 24 and below 92874. So all
branches are now exercised except liquid below 231.15 K, which never occurs (it only does `ph[0][k] += 1`, the same line as the
ice-below-273 branch).
The port cannot run past step 11 of this case: step 12 reaches `ukca_calcnucrate` lines 377-394 (Vehkamaki nucleation) and 409-435
(boundary-layer nucleation, `ibln`), not ported. Reaching step 11 needed three UKCA branches, ported from the Fortran in the
same generated style: `ukca_impc_scav` snow scavenging (Fortran 728-742: `deln3`, `deln4`), `ukca_remode` budget accumulation for
nucleation/accumulation-mode merging (291-299, 327-353) and the low-number else branch (401-406). Their results are verified only through
the full-run checksums of this case.

Phase 4 (still to do): the XIOS output of the COSP fields. `write_diag = .false.` in the case, so `output_diags_for_cosp` (cosp_diags_mod
204-290) never runs; it needs a case variant with `write_diag = .true.` and the port's XIOS writer for the 16 `cosp__*` fields.
