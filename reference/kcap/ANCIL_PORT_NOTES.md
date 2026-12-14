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
(chlorophyll), sst, sea ice. Layout is by gid, as in port/src/apps/gungho_model/start_dump.cpp.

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
New ancil.{hpp,cpp} (port/CMakeLists.txt after start_dump.cpp); remove the throw at gungho_model.cpp ~465 and parse
ancil_option, orog_init_option 'ancil' and the sources; extend start_dump.cpp; skip process_soil.1 in
atm_physics.cpp in ancil mode; wire ozone, aerosol climatologies, chlorophyll, canopy height and LAI. Test: line
near port/tests/CMakeLists.txt:348 and `ancil` in run_regression.cmake's data_link list.

## Progress (glob-gal10-dump-ancil matches)

Done and checked against fortran_run.log for glob-gal10-dump-ancil:
- port/src/apps/gungho_model/ancil.{hpp,cpp}: gid-keyed netCDF reader, surface_altitude W3 -> W0 (cell-order vertex/edge/interior
  averaging by multiplicity) -> chi_3 (ancil_orography_spherical_sph). srf_alt min/max lines and the assign_orography lines match;
  prognostic, u, v and w_in_wth min/max lines match.
- Settings: ancil_option 'none'/'fixed' (updating: see the last section), orog_init_option 'ancil', ancil_directory, orography_order.
- Finding: Wchi nodal order in the port has y fastest. Classify nodes from fs.nodal_coords(df), never assume x fastest
  (the wrong guess gave chi_3 jumps of up to 1400 m across cells).
- Test harness: run_regression.cmake links `ancil` and makes `<build>/src` -> reference/src (the iodef includes ../../src/lfric_apps/...
  XML). run_case.sh needs the same symlink by hand. capture_atm.sh links dump/ancil and uses the case's own iodef.xml.
- compare.py aborts if checksum files are missing; for a log-only diff pass /dev/null for the checksum args.

Step 2 done: glob-gal10-dump-ancil now matches over the 4 steps (218 numeric log lines and all checksums identical; test
atm_glob_gal10_dump_ancil added). Code: port/src/apps/gungho_model/ancil_fill.cpp (init_physics_fields: dump reads, static and
time-varying fills, process_inputs kernels), physics/jules/dust_srce.{hpp,cpp} (CLASSIC dust emission for jules_exp, i_dust_flux).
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
frequency is read from the case's iodef.xml (includes expanded, last definition wins). Not ported with 'updating': the other
axes (albedo, snow analysis, murk, UKCA emissions, easy aerosol), a window moving past its 3 records between re-reads.
Result: all 431 numeric log lines and every checksum identical over the 8 steps (ctest atm_glob_gal10_dump_ancil_upd); with
`fixed` on the same case the run first differs at step 7, so the update is exercised.
