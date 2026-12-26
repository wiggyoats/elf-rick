# Porting the ancillary path (case glob-gal10-dump-ancil, ancil_option 'fixed')

Research notes, checked against the Fortran in reference/src (2026-12-14). Reference: the case's
`fortran_run.log` and `lfric_atm-checksums.txt`; stand-in files from `reference/scripts/make_standin_ancils.py`.

## Init order with ancil_option='fixed' (gungho_init_fields_mod)
- `init_physics_prognostics_alg` skips the process_soil invoke and the z0msea init.
- `init_fd_prognostics_dump` reads extra dump variables: dd_mf_cb, soil_sat_frac, water_table,
  wetness_under_soil, surface_conductance, soil_temperature and soil_moisture (4 levels), can_water_in,
  land_tile_temp (9 tiles), tstar_sea_ice, sea_ice_temperature, and the snow set (tile_snow_mass_in,
  n_snow_layers_in, snow_depth_in, rgrain, under_canopy, snowpack_density, snow_soot, the 27-entry snow_layer_*).
- Then `init_variable_fields` reads the time-varying ancils, `read_state` the static ones, and
  `process_inputs_alg` runs:
  - invoke_0: process_land, then multi_insert of land_tile_temp, tstar_sea_ice, can_water_in;
  - invoke_1: process_ssi, then multi_insert of tstar_sea;
  - invoke_3: process_soil (same signature as the port's "process_soil.1" site, after stdev_topog_index is filled);
  - invoke_4: multi_insert and int_multi_insert of the snow fields, then process_snow;
  - invoke_5: set_topography (socrates radiation with topography 'slope').
- Kernels: reference/src/lfric_apps/applications/lfric_atm/working/kernel/ and
  socrates/interface_core/socrates_set_topography.f90.
- process_snow: land ice (tile `ice`) gets at least 5e4 kg of snow, other tiles are capped at 5e3; nsmax layers
  are rebuilt from dzsnow, with rgrain 150 and layer temperature min(soil_temperature level 1, tm-1).

## Files and variables
Names come from rose-stem `file_def_ancil_{main,gal,hadisst}.xml`: 16 GLOMAP aerosol climatologies (AiSo___103
and so on), plant functional types (canopy_height, leaf_area_index, 5 types), ozone (71 levels), sea
(chlorophyll), sst, sea ice. Layout is by gid, as in applications/gungho_model/start_dump.cpp.

## Time axis (lfric_xios_time_axis_mod.f90)
'yearly', interpolating, read once at init. The file's year is shifted to the model year and records rotated
until record 1 <= model date < record 2; for 2021-03-24 that is March and April (records 3 and 4).
Value = f1 + (window_time_sec * (dt_recip * (f2 - f1))), dt_recip = 1/window_dt_sec, seconds as real Gregorian
differences.

## Orography from the ancil
- Read surface_altitude as W3; average to W0 (order 1,1) per surface_altitude_alg: setval 0, multiplicity,
  average_w3_to_w0.
- ancil_orography_spherical_sph sets chi_3 per cell and level: eta = z2eta_linear(chi_3, 0, domain_depth), then
  chi_3 = eta2z_smooth(eta, surface_height, ...) with stretching_height 17507 (or eta2z_linear).
- W0(1,1) nodes (0, 0.5, 1) coincide with the order-2 chi nodes, so surface_height at a chi node is the averaged
  value at that node.
- Log: "Initialise surface altitude: Read surface altitude from ancil." and the min/max of srf_alt_w3/w0
  (fortran_run.log line ~575). Template: assign_analytic_orography in gungho_model.cpp.

## Port edits expected
New ancil.{hpp,cpp} (CMakeLists.txt after start_dump.cpp); remove the throw at gungho_model.cpp ~465 and parse
ancil_option, orog_init_option 'ancil' and the sources; extend start_dump.cpp; skip process_soil.1 in
atm_physics.cpp in ancil mode; wire ozone, aerosol climatologies, chlorophyll, canopy height and LAI. Test: line
near tests/CMakeLists.txt and `ancil` in run_regression.cmake's data_link list.

## Progress (glob-gal10-dump-ancil matches)

Done and checked against fortran_run.log for glob-gal10-dump-ancil:
- applications/gungho_model/ancil.{hpp,cpp}: gid-keyed netCDF reader, surface_altitude W3 -> W0 (cell-order vertex/edge/interior
  averaging by multiplicity) -> chi_3 (ancil_orography_spherical_sph). srf_alt min/max lines and the assign_orography lines match;
  prognostic, u, v and w_in_wth min/max lines match.
- Settings: ancil_option 'none'/'fixed' (updating: see the last section), orog_init_option 'ancil', ancil_directory, orography_order.
- Finding: Wchi nodal order in the port has y fastest. Classify nodes from fs.nodal_coords(df), never assume x fastest
  (the wrong guess gave chi_3 jumps of up to 1400 m across cells).
- Test harness: run_regression.cmake links `ancil` and makes `<build>/src` -> reference/src (the iodef includes ../../src/lfric_apps/...
  XML). run_case.sh needs the same symlink by hand. capture_atm.sh links dump/ancil and uses the case's own iodef.xml.
- compare.py aborts if checksum files are missing; for a log-only diff pass /dev/null for the checksum args.

Step 2 done: glob-gal10-dump-ancil now matches over the 4 steps (218 numeric log lines and all checksums identical; test
atm_glob_gal10_dump_ancil added). Code: applications/gungho_model/ancil_fill.cpp (init_physics_fields: dump reads, static and
time-varying fills, process_inputs kernels), science/physics_schemes/um/dust_srce.{hpp,cpp} (CLASSIC dust emission for jules_exp, i_dust_flux).
Bugs found on the way:
- glomap_clim_init: the l_fix_* flags of glomap_config must be false on the climatology path (Fortran never runs init_ukca_configuration).
- ukca_check_md_nd lines 181-190 only print (throw only if printstatus >= prstatus_oper).
- jules_exp: diff_frac is indexed by column, not land point; sea_ice_temperature is read from the dump.
- bdy_expl2: l_fix_dyndiag is always .true. (um_physics_init), so the dynamic-diagnosis points get ntml = 1, not ntop.
- ukca_prim_du lines 209-228 ported by hand into the generated ukca_prim_du_mod.cpp (re-running f2c.py would drop it).
- aerosol namelist us_am and horiz_d are now read (aerosol_config_mod).

## ancil_option 'updating' (case glob-gal10-dump-ancil-upd matches)

Case (`make_glob_cases.sh gal10-dump-ancil-upd`): glob-gal10-dump-ancil with `ancil_option='updating'`, 8 steps of 1800 s from
`calendar_start` 2021-04-15 21:00 with `calendar_origin` 2021-03-16 00:00. The XIOS date at the end of step n is start + n dt.
How the Fortran updates (lfric_xios_time_axis_mod, variable_fields_mod, update_ancils_alg_mod; gungho_driver_mod.f90:479 calls
them last in the step):
- `step()`: next_population advances (by the axis's pop_freq: daily everywhere here, ozone monthly) while it is behind the model
  date; if next_update <= date the window is re-read (`update_fields`: records index_data(1:3), current_window = 1) and
  next_update = date + the file's `output_freq`; if the date has reached the second record the records rotate one place
  (year + 1 on the wrapped one) and current_window += 1 (the 3-record window is not re-read).
- `populate_fields()` is true only when next_population <= date after that advance, i.e. at exactly origin + k days (or months):
  the fields are then interpolated between window entries current_window and current_window + 1 at the date.
  Population dates are counted from the calendar ORIGIN, so a short run needs an origin that is not the start (origin 03-16,
  start 04-15 21:00: midnight at step 6 is a daily and a monthly population date and the April record boundary).
- `update_ancils_alg`: after the loop, a populated sea_ice_time axis runs process_ssi (sea ice fraction into the tile fractions)
  and sst_time multi_inserts tstar_sea into the sea tile temperature.
- The update frequency is the iodef `output_freq` of the file (suite: 1mo; the aerosol file 1ts). The aerosol file (cyclic
  false, operation once) cannot be read twice by XIOS ("all the records of the field have been already read",
  lfric_xios_read_mod.f90:368 from update_fields), so the case's iodef makes it cyclic and gives the aerosol and ozone files
  `output_freq` 2h and 3h: re-reads at steps 4 and 8 (aerosols) and at step 6 for ozone, which falls on the record boundary
  (the re-read comes before the shift; window_time 0 then returns the April record exactly).
- Dates: nothing else in lfric_atm may assume start == origin. gas_calc_all counts seconds from the origin's date, the illuminate,
  jules_exp and UKCA dates are start + n dt.
Port: `ancil::Updater` (ancil.hpp, ancil_fill.cpp) holds the Axis state (time_data, index_data, window, next dates) and is
stepped by `AtmPhysics::update_ancils` at the end of `step` (gungho_model.cpp); the start-up reads use the same axes. The update
frequency is read from the case's iodef.xml (includes expanded, last definition wins). Not ported with 'updating': a window moving past its 3 records between re-reads (the other axes: the section on glob-gal10-dump-ancil-clim).
Result: all 431 numeric log lines and every checksum identical over the 8 steps (ctest atm_glob_gal10_dump_ancil_upd); with
`fixed` on the same case the run first differs at step 7, so the update is exercised.

## The other updating paths (case glob-gal10-dump-ancil-clim): albedo, oxidants, easy aerosol match (murk later: see below); snow analysis, cdnc, GC3 not

Case (`make_glob_cases.sh gal10-dump-ancil-clim`): glob-gal10-dump-ancil with `glomap_mode='ukca'` (7-mode GLOMAP, RADAER, GC5 emissions,
`chem_scheme='offline_ox'`), `l_albedo_obs`, `easyaerosol_sw` and `_lw`, `ancil_option='updating'`, `sst_source='ancillary'`. 8 steps from 2021-04-15 21:00
with `calendar_origin` 2021-01-16, so that the five-day, the monthly and the daily populations all fall at midnight (step 6) with the April record
boundary. Stand-ins (`make_standin_ancils.py --glomap-emissions --albedo --oxidants --easy-aerosol --calendar-start=...`, synthetic values) in `ancil/`
(40 files, 353 MB, git-ignored). Fortran run 78 s, 6.8 GB peak (GNU time). The iodef gives the oxidant, easy and albedo files `output_freq` 3h so they are re-read at step 6.
Where the Fortran does these (init_ancils_mod.f90; time axes in the order: pft, sea, sst, sea_ice, [snow], albedo_vis, albedo_nir, ozone, [murk],
aerosols, emissions, oxidants, easy aerosol):
- **Albedo** (`l_albedo_obs`, :308-326): axes `albedo_vis_time`/`albedo_nir_time` (file ids `albedo_vis_ancil`/`albedo_nir_ancil`, monthly climatology,
  pop daily), fields `albedo_obs_vis/nir` (2D, one value). Variables `surface_diffuse_albedo_of_photosynthetically_active_radiation_assuming_no_snow` and
  `..._of_near_infra_red_radiation_assuming_no_snow`. Also needs per-PFT `alnirl alparl omegal omnirl alniru alparu omegau omniru` and `albsnf_nvgl/u_io`
  (CHECK_JULES_PFTPARM and CHECK_COMPATIBLE_OPTIONS abort without; the case takes the suite's version31_32 values). Use: sw_rad_tile (reads the obs albedos
  at land points, `jules_land_albedo` scales the model snow-free albedo to them, writes `albedo_obs_scaling`, :592-596, :723-733) and jules_exp (:1207-1218, hands
  the scaling to `physiol`: albpft_call 2). In `jules_land_albedo` the embedded-snow `albpft` call is albpft_call 2 (not 0) with l_albedo_obs (:817).
- **Offline oxidants** (:636-690; only with glomap ukca, ancil updating, chem_scheme offline_ox): five yearly axes `h2o2_limit_time`... `oh_time` (files
  `<name>_ancil`, pop daily), 3D wtheta fields `h2o2_limit ho2 no3 o3 oh`, variables `H2O2 HO2 NO3 O3 OH` (time, levels, face).
- **EasyAerosol** (`easyaerosol_sw/lw` with updating, :693-760): axes `easy_{asymmetry,absorption,extinction}_{sw,lw}_time`, pop `five_days` (5 d from the
  origin), files `easy_*_ancil` in `ea_ancil_directory`, fields with `ndata` = n_sw_band / n_lw_band, ndata_first (file dims (bands, time, levels, face); a cell's
  value of level k and band i at k*ndata + i). Read by `easyaerosol_alg` (slow_physics_alg, after radaer_alg, every n_radaer_step*n_radstep steps): the aer kernel sets
  aer_mix_ratio of the last mode (0 at k=0, 1 above), sw/lw put absorption = easy_abs/rho, scattering = (ext-abs)/rho, asymmetry = easy_asym into mode n_radaer_mode+1 of
  each band (sw: zero at unlit points when n_radaer_step is 1). `mode_dimen` = n_radaer_mode + 1 (um_physics_init), so the aer_* radiation fields grow by a mode.
- Port: `ancil_fill.cpp` (axes, `fill_time_ndata_first`, `five_days`), `time_axis.hpp` (`AxisField::ndata_first`), `interfaces/physics_schemes_interface/kernel/easyaerosol.cpp` (three kernels),
  `AtmPhysics::easyaerosol_alg`, the allocated list for albedo_obs_* and easy_*, `jules_land_albedo`/`set_soil_alb_components`/`physiol`/`sw_rad_tile`/`jules_exp`
  for l_albedo_obs. `atm_sites.inc` gained the easyaerosol sites and layouts from a capture of this case (`ATM_SITES_CASES=glob:gal10-dump-ancil-clim
  tools/gen_atm_sites.py`; only those rows merged: the generator reports layout CONFLICTs for the aer_* fields, whose sizes the mode axes override).
- **Result**: bit for bit over the 8 steps (431 numeric log lines and every checksum identical; `atm_glob_gal10_dump_ancil_clim`, 1635 MB peak). First run differed
  at sw_rad_tile (vegetation tiles) until the embedded-snow `albpft_call = 2` was added; every kernel call of calls 1,2,3,6,7 then identical.
- **Not done**:
  - **Snow analysis** (`snow_source='surf'`, axis `snow_time`, file `snow_analysis_ancil`, window 1, single record, yearly false): blocked in the Fortran. With
    `init_option='fd_start_dump'` `read_state(ancil_fields)` (gungho_init_fields_mod.X90:986) reads the `*_in` snow fields by their own names, which have no XIOS
    field ids ("object tile_snow_mass_in not found"); with ids supplied it next fails in `remove_field` of the `_in` fields from the depository (:1054-1056).
    The suite uses `surf` only with `init_option='checkpoint_dump'` (it skips that read), which the port cannot read. UPSTREAM_ISSUES N31, N32.
  - **Murk** (`murk`, `murk_prognostic`): ported (2026-12-19): emission ancillary, `murk_alg` (emission scaling and boundary-layer mixing), advection, scavenging (large-scale precipitation and CASIM), checkpoint; bit for bit on 1 and 6 ranks
    (JOURNAL 2026-12-19, cases `glob-gal10-dump-ancil-murk*`). Not possible to compare: a restart with murk (the Fortran's own restart stops with SIGFPE, UPSTREAM_ISSUES N39).
  - **easyaerosol_cdnc** (`cloud_drop_no_conc`, 3D, five_days) and **GC3 emissions** (so2_high and the 3D biomass fields): ported 2026-12-20 on branch chem-options (cases `glob-gal10-dump-ancil-clim-cdnc` and `-gc3`, stand-in ancillaries from `make_standin_ancils.py --cdnc` and `--gc3-emissions`; time axes in `ancil_fill.cpp`, file list in `ancil.cpp`, the GC3 checkpoint list in `checkpoint.cpp`).
  - 6 ranks (the Fortran needs per-rank files from this XIOS, as for every ancillary case).

## StratTrop (case glob-gal10-dump-strattrop): the Fortran runs, the port does not yet

Result (2026-12-14): the Fortran runs StratTrop with FastJX photolysis for 8 steps (about 2 min, under 8 GB) from the dump with
stand-in ancillaries, so UPSTREAM_ISSUES N72 is avoided without editing the Fortran. The port stops at start-up:
`physics option not ported: chemistry='um'` (gungho_model.cpp ~166 accepts only offline_ox). No test is registered.

Case (`make_glob_cases.sh gal10-dump-strattrop`; reference in `reference/atm/glob-gal10-dump-strattrop`): glob-gal10-dump-ancil-upd
(8 steps from 2021-04-15 21:00, `updating`) with the opts `ukca,chemistry`, and:
- **Emissions are read only with ancil_option 'updating'** (init_ancils_mod.f90 ~763-874, gungho_setup_io_mod.f90 ~486-540): 12 StratTrop
  files (emiss_c2h6 ... emiss_no_aircrft, paths `ukca_emiss_fixed/...nc.ugrid`, XIOS adds `.nc`; variables emissions_<X> on
  monthly_climatology, the aircraft NO 3D on 3D_monthly_grid). `make_standin_ancils.py --ukca-emissions` writes them.
- **glomap_mode must be 'ukca'.** With the NWP default `dust_and_clim`, um_ukca_init_mod.f90:764 takes the dust-only branch and never
  calls ukca_init (:773), so `n_phot_spc` (set at ~1164) stays unset and `photol_rates` (multidata_field_dimensions_mod.F90:276-279)
  is allocated with a garbage ndata (31173: 15 GB, field_real64_mod.f90:330). So the case has the suite's GC5 aerosol emissions too: 13
  more files (BC, OC, SO2 time series on emiss_axis, DMS, monoterpene, ocean DMS, natural SO2), `--glomap-emissions`. The time-series
  files hold 36 monthly records (2020-2022; non-yearly axes need real dates around the model date, lfric_xios_time_axis_mod align()).
  The axis dimension must be named `time` (read_time_data, lfric_xios_utils_mod.f90:148).
- **The StratTrop tracers come from the dump** (create_fd_prognostics_mod.f90:341-503 puts 80 chemistry fields in the dump read, and XIOS
  aborts at closeDefinition, "Field 'o3p' has incorrect dimension", on a variable missing from the file). The NWP dump has none, so the
  suite's chemistry fields of `read_lfric_fd_dump_field_group` (iodef_gal_clim_chem.xml) go in a file of their own in the case's iodef
  (`read_chem_start`, file `ancil/chem_start/chem_start.nc`, written by `--chem-start`: synthetic profiles, ours). The Fortran is unchanged.
- FastJX: link `fastj` (-> data-incoming um_aux UKCA/fastj, never copied); run_regression.cmake now links it.
- The Fortran log shows only gfortran "array temporary" warnings from fastjx_photoj.f90 (234, 282, 381): harmless.

Ported (2026-12-14, items 1-3; the port runs step 1 up to the first UKCA call and stops there):
1. Setup accepts chemistry='um' / chem_scheme 'strattrop' (gungho_model.cpp, atm_physics.cpp `init_condition`/`allocated`/photol_species axis of 60,
   atm_fields.cpp, tracer_transport.cpp: the dump tracers are advected except o1d, no2, bro, hcl, iso2, macro2, and the RO2 ones with l_ukca_ro2_ntp).
   The new chemistry_fields.hpp holds the 80 tracer names and the 12 StratTrop emission names.
2. The 80 tracers are read from the second start file (start_dump.cpp `start_dump_chemistry_fields`, path from the iodef `read_chem_start` file);
   iso2 and macro2 are not in it and get the 1e-15 fixed values.
3. Emission ancillaries on the updating path (ancil_fill.cpp): 12 GLOMAP + 12 StratTrop emission axes, the non-yearly axis (`Axis::yearly`,
   real-date align with a single-record case within 24 h), static emiss_so2_nat, soil clay/sand/dust_mrel for ukca. Throws for GC3 emissions,
   offline_ox with updating, and easyaerosol with updating (not ported).
Checked against the Fortran (capture_atm.sh, step 1 and calls 6-8 of aerosol_ukca): every kernel up to conv_gr call 1 `in` is identical
(jules_exp differs only in stencil_dofmap halo entries, a capture-order artefact, not an input). With um_ukca_init bypassed (temporary hack, removed),
conv_gr in/out is identical and the aerosol_ukca step-1 inputs match for all emission fields (dms_conc_ocean, 12 GLOMAP and 12 StratTrop
emissions incl. emiss_no_aircrft, emiss_so2_nat), h2o2_limit, photol_rates (60 x 864 x 71, zero) and the GLOMAP fields. The 80 tracers after step 1 and iso2/macro2 (2026-12-14, second pass): the differences were NOT in the transport or the boundary-layer mixing but in
**conv_gr's convective tracer transport**. conv_gr call 2 (the last outer iteration, `outer == outer_iterations`; call 1 carries no tracers) copies
the tracers of `ukca_get_tracer_varlist` into `tot_tracer`, convects them (convec2_6a, and ukca_plume_scav) and copies them back, with level 0 =
level 1 (conv_gr_kernel_mod.f90 1195-1220, 2844+); in the Fortran that changes 5504 of 61344 values of every chemistry tracer (the convective
columns plus their level 0), and iso2/macro2 by one ulp (1e-15 -> 9.999999999999999e-16, through the real(r_um) round trip) in 56 values. The port had
no tracer list: ukca_tracer_names (um_ukca_init.cpp) needs UKCA's set-up, which stops for StratTrop. The earlier "conv_gr in/out identical" check
only looked at call 1. Fix: `um_ukca_init_strattrop_tracers` (um_ukca_init.cpp, called from conv_gr's init instead of um_ukca_init when
chem_scheme is strattrop) gives ukca_tracer_names the StratTrop list (the 80 minus o1d, no2, bro, hcl, age_of_air, plus iso2, macro2, the GLOMAP
tracers, passive_o3; the RO2 class dropped with l_ukca_ro2_ntp) and sets ukca_plume_scav's state; the generated ukca_plume_scav needs UKCA's mode
set-up, so `ukca_scavenging_mod.cpp` uses its hand version for this case (`tracers_only`), which accepts a mode tracer only while it is all zero
(true on step 1; it throws "not ported" otherwise). To be replaced by `ukca_get_tracer_varlist` and the generated scavenging when UKCA's
StratTrop set-up is ported. Checked with kernel captures (um_ukca_init's photolysis check and aerosol_ukca bypassed temporarily, since removed):
conv_gr calls 1 and 2 in and out, bl_imp calls 1 and 2 in and out, and aerosol_ukca call 1 in (all 80 tracers, iso2, macro2, emissions, photol_rates)
are bit for bit identical to the Fortran, so tracer transport (ffsl/mol, group, options) and tr_mix were right. aerosol_ukca call 1 out and later
differ because UKCA is bypassed in that check, as expected.
Ported (2026-12-15, items 4 and part of 5's set-up): UKCA's StratTrop set-up and chemistry.
- um_ukca_init.cpp reads photol_scheme, top_bdy_opt, fastjx_mode/numwavel/prescutoff, fjx_solcyc_type/months into the chemistry_config_mod mirror;
  ukca_init (um_ukca_init_ukca_init) now runs the StratTrop branch (top-boundary option, ukca_setup, ukca_get_photol_reaction_data, photol_setup,
  photol_get_environ_varlist). conv_gr uses ukca_get_tracer_varlist and the generated ukca_plume_scav (the stand-in tracer list and the
  tracers-only scavenging are gone); the tracer H2O (fldname_ch2o: a tracer of the list that is not transported) is copied in as zero and not copied out, as in
  conv_gr_kernel_mod.f90:1534 / 2947.
- `case_coverage.sh` now links fastj and ancil as well as spec lut precalc dump. Coverage: `reference/coverage/glob-gal10-dump-strattrop` (5.5 min).
  Translation: `COVCASE=glob-gal10-dump-strattrop python3 ../ukca/ukca/f2c/f2c.py <scratch dir> <all routines declared in ukca/gen/*.hpp>`
  (30 s), then, per file: where the old file's non-stub lines are all in the fresh one (125 of 173 files) the fresh file replaces it; otherwise
  `tools/splice_stubs.py` fills the stub blocks, new routines are added, and the new gen files (photol_setup_mod, photol_config_specification_mod,
  photol_environment_mod, fastjx_data, ukca_light, ukca_light_ctl, ukca_scenario_*, ukca_conserve_mod, ukca_transform_halogen, ukca_chem_defs_mod, asad_fyfixr)
  and module headers are new files. (The block-wise splice of aerosol_ukca_kernel_mod's case chains must be keyed by case label: a context-based
  splice moved the copy-out loops into the copy-in chain; difflib splices mis-align there.) Hand edits: ukca/hand/reapply.py (asad_flux_dat 9347 / 9502,
  photol_setup's copy_config_value, asad_spimpmjp:574 DOT_PRODUCT, the fastjx_inphot include), hand/copy_config_value.hpp, hand/fastjx_inphot.hpp.
- (At that stage the FastJX data was not read: fastjx_inphot was a no-op; see the FastJX section below, which supersedes this.)
Result: **aerosol_ukca calls 1 to 8 (in and out, every argument) are bit for bit identical to the Fortran** when the output of the photolysis
kernel (photol_rates and surf_albedo, which photol_kernel also writes) of each chemistry step (2, 4, 6, 8) is the Fortran's (checked with a
temporary read of the captured arrays into the fields, since removed; the whole 8-step run's log and checksums were then IDENTICAL). So the ASAD
sparse (quasi-Newton) solver, the tropospheric / stratospheric chemistry as the case runs it, the heterogeneous chemistry and the top-boundary
overwrite match; step 1 (not a chemistry step: l_chem_timestep = step mod (3600/1800)) matches without any help. ukca_trop_hetchem, ukca_stratf, ukca_top_boundary,
ukca_hetero_mod and ukca_deriv have no executed lines in this case's coverage (the port's translation of the lines that did run matches).
### FastJX photolysis (item 5, 2026-12-15): done, glob-gal10-dump-strattrop matches bit for bit

The whole 8-step run's log and checksums are identical to the Fortran's with no injection (regression test `atm_glob_gal10_dump_strattrop`, about 65 s, 2.1 GB);
the kernel captures `photol` 1 to 4, `calc_albedo` 1 to 4 and `aerosol_ukca` 1 to 8 (in and out, every argument) are identical (`compare_captures.py`).
What was added:
- Translated (f2c, case coverage `glob-gal10-dump-strattrop`): photol_kernel_mod, photol_step_control, photol_ctl_mod, photol_check_environment_mod, ukca_fastjx,
  fastjx_{photoj,opmie,miesct,jratet,sphere,extral,set_aer,solar2}, the stratospheric photolysis (ukca_um_strat_photol_mod, calcjs, inijtab, fill_spectra, the acs*
  cross sections, ukca_um_dissoc_mod and the photolib tables), photol_calc_ozonecol. 56 new gen files; fastjx_data regenerated (set_limits, allocate_memory).
- f2c.py/f2c_parse.py/f2c_ext.py: implied-do array constructors with a constant value, RESHAPE parameter arrays of rank 2 and above, `[...] * scalar` into an array section.
- Hand: hand/fastjx_inphot.hpp (reads FJX_spec_Nov11.dat and FJX_scat.dat by Fortran formatted-read rules; fastjx_dir/fjx_spec_file/fjx_scat_file/fjx_solar_file are read into
  the chemistry_config_mod mirror, and chem_timestep, which was never read: photol_setup's chem_timestep was garbage, so the stratospheric zenith angle was wrong),
  hand/fastjx_set_arrays.hpp (fastjx_set_arrays is CONTAINed in ukca_fastjx and uses its host's arguments), hand/ukca_stdto3_table.hpp (inijtab's list-directed READs).
  Other hand edits (all in reapply.py): photol_solang => ukca_solang rename, check_environ_group generic, the fastjx_solar2 `pi_over_180*longitude` actual, and
  fastjx_photoj's row actuals `rz_block(ix,:)`, `od600(ix,:)`, `pz_block(ix,:)`, `tz_block(ix,:)`: stride kpcx, which the Fortran passes as contiguous copies and the
  translation passed as the address of the first element (a general f2c hazard: a section with a non-unit stride passed to an explicit-shape dummy; the other cases so far were contiguous). Since fixed in the translator itself (ukca/f2c/f2c_ext.py `pack_section`: a contiguous copy, copied back unless intent(in)); the hand edit is gone, see JOURNAL.md 12-15.
- Port: interfaces/physics_schemes_interface/kernel/photol.cpp (photol runner; calc_albedo and msat by hand), atm_physics.cpp (invoke_7 builtins, msat and rel_humid_frac, calc_albedo, photol on the chemistry steps),
  atm_sites.inc (photol and calc_albedo sites, from the glob capture) and a hand site for msat.1 (atm_fields.cpp).
- Not ported (thrown): the prescribed photolysis (pseudo_photol; the Fortran cannot run it, UPSTREAM_ISSUES N40), fastjx_numwavel /= 18, Blocking_Mode /= 2. Ported 2026-12-20 (branch chem-options): the solar cycle file reader (`fjx_solcyc_type` 1 and 2; the cycle itself is never applied by the Fortran, N41) and the convective cloud fields without PC2 (case `glob-gal10-dump-strattrop-nopc2`, bimodal cloud).
Debugging recipe that found the last two faults: the Fortran fast-debug binary (reference/install/lfric_atm.fast-debug) under gdb in a scratch copy of the case at reference/atm/.<name>
(its iodef.xml's relative includes need that depth), break at fastjx_photoj and print the module arrays of one column (locals of OpenMP outlined functions are optimized out; module
variables are not), then print the same from the port.

## LBCs read from file (lbc_option 'um2lfric_file')

- Options: `initialization.lbc_option`, `files.lbc_directory` and `lbc_filename` (file `<dir>/<name>.nc`), `boundaries.lbc_bal_meth` (only `keep_exner_eos_lev` works with the suite's file_def: it comments out `rho_r2`), `lbc_eos_height`, `lbc_sort_theta`, `aerosol.murk_lbc` (must exist: the step reads it).
- XIOS file id `lbc` (rose-stem `file_def_lbcs.xml`, `output_freq` the update frequency): theta (full levels), exner (half levels), h_wind (half-level edges, W2H), upward_wind, q, qcl, qcf, qrain, on the `*_time_grid` grids; dims (time, level, face or edge). Needs a `time` variable with a "seconds|hours|days since" unit.
- Time axis `lbc_time` (gungho_time_axes_mod `make_lbc_time_axis`): not yearly, interpolating, window of 3 records, population every second; interpolation f1 + t*(dt_recip*(f2-f1)) as the ancillary axes. The update is at the start of `gungho_driver` step n, after the clock tick, for the date start + n*dt (init uses the start date).
- Processing (`init_lbcs_file_alg`, then every step `update_lbcs_file_alg`): lbc_v_u = 0; `combine_lbc_winds` (combine_w2_field kernel, then times dA); `map_lbc_inputs`: qsum = 1-q-qcl-qcf-qrain, m_x = q_x/qsum; moist_dyn gas_law from m_v, total_mass = 1+m_v, water = 1; lbc_rho = 0.2 then `hydrostatic_balance` (recompute_rho, exner kept, masked by the W3 LBC mask, at `lbc_eos_height`); `define_boundary_u` (boundary_u_driving = lbc_u * w2_boundary_mask).
- Blending (`lam_blend_lbc`, um2lfric case): u, exner, rho, theta, and only m_v, m_cl, m_s, m_r; with CASIM the number fields nr, ns, ni, ng get 1e4 in the blending zone (overwrite_blending_zone, depth rim_width). `overwrite_blending_zone` in the transport and physics predictors uses lbc_u and lbc_theta unchanged.
- Port: `applications/gungho_model/lbc_file.cpp`. Case `lam-ral4-lbcfile-seuk` with the stand-in file from `reference/scripts/make_standin_lbcs.py`.
- Several ranks (2026-12-16): case `lam-ral4-lbcfile-2T-seuk` (8 ranks, 2 threads, as `lam-ral4-2T-seuk`; Fortran `install/lfric_atm.xios-par`; the stand-in file converted with `nccopy -k 4`). The port needed no change beyond lifting the refusal: the reads are by global cell and edge id, and the hydrostatic balance and blending were already parallel. Bit for bit over 8 steps (the window of records is re-read at steps 4 and 8).

## Incremental analysis update (IAU, section_choice iau)

Source: `physics_schemes_interface/source/algorithm/iau/` (iau_main_alg, update_iau_inc_alg, iau_humidity_inc_alg, iau_pc2_assimilation_alg, dry_rho_alg), `kernel/iau/`,
`gungho/source/driver/gungho_driver_mod.F90` (~280-330, ~486), `gungho_init_fields_mod.X90` (~1188), `iau_time_control_mod.F90`, `create_iau_fields_mod.F90`, `iau_multifile_io_mod.F90`.

- **Namelists**: `&section_choice` `iau`, `iau_sst`, `iau_surf`; `&iau` `iau_mode` (`instantaneous`, `time_window`, `time_mixed`), `iau_ts_start`, `iau_window_length` (s), `iau_tendency_ainc`
  (weight dt instead of 1/ts_num), `iau_wet_density`, `iau_pc2`, `iau_use_pertinc`, `iau_use_addinf`, `iau_use_bcorr`, `iau_use_level_one_temp`, `iau_outerloop`, `iau_ainc_multifile`;
  `&files` `iau_path` (`<path>.nc`, XIOS file id `iau`; also `iau_pert`, `iau_surf`, `iau_sst` in the suite's `file_def_iau.xml`).
- **Files and fields**: the `iau` file holds u_in_w3, v_in_w3, exner, rho_r2 (half levels), q, qcf, qcl, theta (full levels) and dust1_mmr, dust2_mmr (full levels; XIOS reads every field of the
  file definition, so a file without them stops the run at `close_context_definition`). Read at `initialise_model_data` into `iau_fields` as `u_in_w3_inc` ... `rho_r2_inc`
  (log "IAU: read file in initialise", "Reading X_inc"). There is no `rho_inc` field in any file definition, so dry density increments cannot be read.
- **Window**: `ts_num = nint(window_length / dt) + 1`, `ts_end = ts_start + ts_num - 1`; `iau_main_alg` (start of each step, after the LBC update, before `stph_rp_main_alg`) activates ainc
  for `ts_start <= step <= ts_end`; the weight is 1/ts_num (dt with `iau_tendency_ainc`; 1 for 'instantaneous'). 'instantaneous' and 'time_mixed' add the increments once, in the driver's
  initialise (after `initialise_model`; not with `checkpoint_read` or `iau_outerloop`), then remove `iau_fields`. addinf and bcorr (multifile io, their own XIOS contexts) are active all run.
- **update_iau_alg**: log "IAU: calling iau on timestep N" (I10); INFO "Min/max X = " lines in the order theta, exner, u_in_w3, v_in_w3, q, qcl, qcf, rho_r2 (`_inc`); mean/rms lines;
  `calc_total_inc_alg` (tot = 0, then tot += weight * inc; log "IAU: weight used for analysis increments = " F16.8); `add_iau_inc`; `moist_dyn_factors_alg`; `map_physics_fields_alg`.
- **add_iau_inc**: save theta and the six m_X; theta += inc, exner += inc, exner_wth = sample to Wtheta; wind: `set_wind(u_inc, u_tot, v_tot, 0)`, dof 6 of every cell zeroed, u += u_inc;
  `iau_humidity_inc` (q = m / total_mass, q_v += q_tot, q_cl += qcl_tot, q_s += qcf_tot (the file's qcf goes to snow), `q_limit_test` (floor 1e-8, zero fractions with zero condensate),
  one_minus_qs = 1 - sum q, m = q / one_minus_qs); `iau_pc2_assimilation` if `iau_pc2` (`pc2_homog_iau` with the earlier T and p, `iau_pc2_cff`, `pc2_checks`, lower and upper bounds, acf = bcf);
  T = exner_wth * theta, p = p_zero * (T/theta)**(1/kappa); `locate_tropopause`; `iau_humidity_checks` (saturation limit with qsat_wat_mix; tropopause limits: RH floor 0.01 below, reset to the
  earlier m_v and zero condensate above); `dry_rho` (wet: rho_r2 inc / (R+z)^2 times one_minus_qs, rho += that). In dry_rho the multiplication mixes W3 and Wtheta layouts (UPSTREAM_ISSUES N28).
- **Suite DA configs** (`rose-app-da.conf`, `-eda`, `-eda_jada`; tasks nwp_gal10_da, _eda, _eda_jada, C12, 144 steps of 1800 s, 6 ranks): all `iau_wet_density` and `iau_pc2`; da: instantaneous with
  addinf and bcorr; eda: time_window (ts_start 1, 21600 s) with multifile, pertinc, level_one_temp, iau_sst and iau_surf; eda_jada: time_mixed. All start from `checkpoint_dump` Met Office data.
- **Port** (`applications/gungho_model/iau.cpp`, 2026-12-16): analysis increments (wet or dry density), 'instantaneous', 'time_window' and 'time_mixed' (ts_start 1), `iau_pc2`, tendency weights, `iau_use_pertinc`, `iau_use_addinf`, `iau_use_bcorr`, the multifile reads, `iau_use_level_one_temp`, `iau_surf`, `iau_sst`. Several processes are ported (2026-12-16): the Fortran reference for them is `install/lfric_atm.xios-par` (the serial-NetCDF XIOS prints "Using non parallel version of netcdf, switching in multiple_file mode for file : iau/iau_inc" and aborts at `close_context_definition`), and the stand-in increment files must be NetCDF-4 for it. Refused: `iau_outerloop`, `iau_ts_start > 1` (the Fortran segfaults: UPSTREAM_ISSUES N27), a missing file path, multifile use without `&io multifile_io`.
- **Cases** (all from `make_standin_iau.py`, synthetic values, git-ignored under `reference/atm/*/iau/`; 8 steps of 1800 s, window 5400 s unless stated): `glob-gal10-iau`, `-inst` (see above); `-da` (instantaneous, addinf and bcorr as tendencies every step, first files read at the initialisation and replaced at steps 3, 4 and 5); `-mixed` (time_mixed: the analysis increments at the initialisation, control-pert increments over the window as tendencies, level_one_temp with snow on four tiles, dry-density increments; the case's `file_def_iau.xml` gets `rho_inc` and `rho_pert_inc` fields); `-eda` (on the dump-ancil base, 80 km L70: time_window with the analysis increments in three files, pertinc, addinf, bcorr, level_one_temp, iau_surf, iau_sst). All match the Fortran bit for bit.
- **Facts found by running the Fortran**:
  - Multifile: a context with start time T takes effect at step n = nint(T/dt) + 1 (setup_step_multifile_io runs before iau_main_alg) and replaces the collection's fields at once. The addinf and bcorr first files are read at initialisation; the analysis increments start from `iau_path`. `&iau_*_io` instances without a `name` key are ignored (the Fortran logs "missing profile name"). Needs `&io multifile_io`.
  - NetCDF names: the XML-defined files (`iau`, `iau_pert`) use the file_def names (`u_in_w3`, ..., `rho_r2` for `iau`; `<field>_inc` for `iau_pert`); the files XIOS registers on the fly (multifile and first files) use the model's field names (`u_in_w3_inc`, `q_inc`, ..., `rho_r2_inc` or `rho_inc`).
  - Weights: ainc 1 (instantaneous, not tendency; also forced to 1 under time_mixed), dt (tendency), else 1/(nint(window/dt)+1). The total is zeroed once and the sources added in the order ainc, addinf, bcorr, pertinc (the earlier port zeroed per call).
  - Window logic: time_mixed with pertinc keeps only the pert increments active inside the window (the analysis increments went in at the initialisation); after the window the collection is removed. addinf and bcorr are active every step.
  - level_one_temp: the temperature increment is T(after) - T(before) of add_iau_inc, taken at the second Wtheta level, applied per column to the land tile, soil (first level) and snow temperatures (kernel rules in `iau.cpp`). The port needs `dzsnow` (jules_physics_init) and `lake` (jules_surface_types) set at that point: the physics's own init comes later in the port, so `level_one_temp_inc` initialises them.
  - iau_surf: soil moisture increments apply only where the grid-box snow mass is at most 0.05, then soil moisture is clamped between 0.1 * wilt and sat (times dzsoil * 1000). **The soil temperature and moisture increments reach only the first three soil levels** (swapped `sm_levels`/`nsmax` arguments, UPSTREAM_ISSUES N34); the port reproduces it. iau_sst adds the file's `tstar` to the sea tile's temperature.
  - Dry density (`iau_wet_density = .false.`) needs `rho_inc` and `rho_pert_inc` fields in the XML-defined files; the suite's `file_def_iau.xml` has none.
- The iau kernels have no kcap capture sites.

## Nudging (theta_forcing / wind_forcing = 'nudging')

- **Where**: `external_forcing_alg` (from `slow_physics_alg`, `time_now` = step * dt). Spin-up factor: 0 before `nudging_spinup_start` hours, linear to `spinup_end`, 1 until `nudging_stop_time`, then 0.
  If it is above 0: `set_nudging_reference_fields` (`nudging_ecmwf_vert_interp_kernel`), `set_nudging_trop_level` (`locate_tropopause_alg`; `max(min_tropopause_level, trop)` when it is below `taper_top`),
  then theta (Wtheta, weight `dt * factor / (3600 * relax_time_theta)`) and u, v (W3, in `u_in_w3`/`v_in_w3`) are relaxed and `set_wind` turns the increments into `du_forcing`.
- **Newtonian kernel**: `inc[k] = ((ref - in) * time_weight) * vert_weights[k]`, k from `max(taper_bottom,0)` to `max(min(taper_top, trop-2+ndf, nl),0)`. Vertical weights (`get_nudging_weights`): 0 below
  taper_bottom, ramp to level_bottom, 1 to level_top, ramp to taper_top (W3 offset 0.5).
- **Spectral ('convolution')**: `convolution_2d_weights_kernel` gives each cell the weights of its REGION stencil (depth `spectral_stencil_extent`, (2d+1)^2 values; shorter at cube corners):
  Legendre sum from kmin to kmax of the central angle of the cell centres times `exp(-0.5 (dist/sigma)^2)`, normalised. `convolution_2d_kernel`: `filtered += (ref-in)(stencil i) * w(i)`, then times time and vertical weights.
  The mesh stencil depth is `max(depth, spectral_stencil_extent)` (check_configuration_mod.F90 ~838).
- **File** (`nudging`, time axis `nudging_time`, interpolating, window of 3 records): `surface_pressure_nudging_ext_ref` (LNSP), `temperature_...` (T), `u_...` (U), `v_...` (V); W3 multidata, 137 values a cell
  (file dims reversed: levels, time, face; LNSP time, face). Level 0 of the file is ECMWF level 137. Pressure from the hybrid A/B half levels; theta = T (p0/p)**kappa; interpolation linear in ln p, clamped to [-1, 2];
  the first search loops use level 1 not 0 (replicated). Updated every step (log "Updating"), re-read every `output_freq`.
- **Hazard**: update frequency over twice the record spacing reads wrong slots with no error (UPSTREAM_ISSUES N29). The cases use `output_freq` equal to the record spacing; the port throws.
- **Port**: `nudging.cpp/hpp`, `ecmwf_levels.hpp`; settings in gungho_model.cpp. Refused: a nudging mesh other than dynamics without coarse_nudging, sources other than ecmwf, other level counts than 137/88.
- **Coarse nudging** (`coarse_nudging`, `nudging_mesh_name='multigrid_l2'`, `multires_coupling_mesh_tags='dynamics','multigrid_l2'`, iodef_gal_nwp_coarse_nudging.xml with grid_def_nudging_coarse.xml; the suite's
  nudging-newtonian-coarse / nudging-spectral-coarse on C48_MG, 48,24,12,6, so the nudging mesh is C12; spectral extent 4): the file's fields and the reference fields are on the nudging mesh (a
  stand-in file with `make_standin_nudging.py --prefix multigrid_l2`). `nudging_alg`: `map_scalar_intermesh` (a restriction, `restrict_scalar_unweighted`) of the field to be nudged, the kernel on the coarse
  columns (coarse tropopause level, vertical and convolution weights of the nudging mesh), then `prolong_scalar_simple` with `recovery_order_linear` (`prolong_scalar_linear_kernel`, a depth-1 cross stencil,
  a constant where the stencil has fewer than 5 cells). `set_nudging_reference_fields` restricts exner (W3) and exner_in_wth, `set_nudging_trop_level` restricts theta and exner_in_wth and uses the nudging
  mesh's `get_height_fv`. The mesh file needs the direct map dynamics:multigrid_l2 (the suite's C48_MG has it, the C12_MG opt does not; `orography` crashes without it, UPSTREAM_ISSUES N30), and the mesh generator
  takes only (n_meshes-1)! map entries (rose-meta bounds `gamma(n_meshes)`), so the cases' mesh `reference/mesh-C12_MG_l2` (C12, C6, C3) lists dynamics:l1 and dynamics:l2.
  Port: the nudging mesh is made in `nudging_initialise` (`init_mesh`, `init_fem`, `init_mesh_map`, depth max(2, spectral extent)); refused: orography, `coarse_nudging` with the prime mesh.
  Cases `glob-gal10-nudge-newtonian-coarse` and `-spectral-coarse`: both match bit for bit.
- **Several ranks** (2026-12-16; cases `glob-gal10-nudge-newtonian-mpi6`, `-spectral-mpi6`, `-newtonian-coarse-mpi6`, `-spectral-coarse-mpi6`, 6 ranks, 8 steps, `lfric_atm.xios-par`, the reference file converted with `nccopy -k 4`): bit for bit. The coarse C3 mesh gives each rank a 3x3 block; the Fortran accepts the spectral extent 4 there (each rank then holds 53 of the 54 cells, the 54th a ghost). What the port had to do as the Fortran does:
  - `invoke_convolution_2d_kernel_type` (psykal_lite_mod.f90, not generated) loops over the owned cells (`get_last_edge_cell`) and exchanges the difference field to the depth of the stencil extent (`halo_exchange(depth=spectral_stencil_extent)`); the port had exchanged one halo layer, so the far cells of each stencil were stale (a 3e-8 relative effect in `dtheta fast` from step 3). The convolution weights are likewise made on owned cells only (those of a halo cell reach outside the halo).
  - `prolong_scalar_linear` loops over the owned coarse cells (the Fortran's intergrid loop) and leaves the fine halos dirty: a halo coarse cell's fine cells need not exist on the process, and the port wrote through a missing cell (heap corruption with extent 4).

## Several ranks (2026-12-16; Fortran `install/lfric_atm.xios-par`)
- The cases `glob-gal10-dump-mpi6`, `-dump-ancil-mpi6`, `-dump-ancil-upd-mpi6`, `-dump-ancil-clim-mpi6`, `-dump-strattrop-mpi6`, `-iau-mpi6`, `-iau-inst-mpi6`, `-iau-da-mpi6`, `-iau-mixed-mpi6` and `-iau-eda-mpi6` (`make_glob_cases.sh`) match bit for bit on 6 ranks, 4 to 8 steps.
- The parallel XIOS opens a file on several ranks with `nc_open_par`, which refuses a NetCDF classic file ("Attempt to use feature that was not turned on when netCDF was built"). The stand-in ancillaries and IAU files are classic, so the 6-rank cases hold copies converted with `nccopy -k 4` (same names and values; `ancil/` and `iau/` stay git-ignored). The Met Office start dump is HDF5 and opens as it is.
- Orography from the ancillary: `surface_altitude_alg` sums over the cells to halo depth 1, so the vertices and edges on the outside of that ring hold partial sums. `assign_orography_field` then halo-exchanges `surf_alt_w0` to the full halo depth ("Ensure halo is clean"), which gives every halo node its owner's value. The port does the same exchange on W0 of order 1 (the dofmap order of a cell on the 2D mesh, as `FunctionSpace` builds it: face, horizontal edges W S E N, vertices SW SE NE NW, bottom level first). The `Min/max srf_alt_w3` and `srf_alt_w0` lines are global values over the owned cells.
- LBCs from file and nudging (also coarse) are ported on several processes too (see the sections above).
