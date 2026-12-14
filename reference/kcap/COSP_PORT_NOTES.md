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
(`atm_physics.cpp`; site "cosp" in `hand_site_table` of `atm_fields.cpp`), the kernel is `physics/kernels/cosp.cpp`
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
