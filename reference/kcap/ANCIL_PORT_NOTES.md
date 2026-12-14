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
